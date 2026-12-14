// SPDX-License-Identifier: AGPL-3.0-or-later
//! Transport of the phase fraction α with a bounded compressive scheme.
//!
//! One call to [`advance`] moves α through one flow time step `dt` with the given volume
//! fluxes. It sub-cycles so that the Courant number of every α sub-step stays below
//! [`AlphaSettings::max_courant`], and in each sub-step:
//!
//! 1. computes a low-order (upwind) α flux, which is bounded but smears the surface;
//! 2. computes a high-order compressive face value (HRIC or CICSAM) from the normalised
//!    variable of the donor cell, with the virtual upwind–upwind value of Jasak (1996) so the
//!    scheme works on any polyhedral mesh;
//! 3. limits the difference between the two fluxes cell by cell (Zalesak's FCT limiter), so
//!    α stays inside [0, 1] and inside the range of its neighbours;
//! 4. updates α explicitly from the limited fluxes. The update is exactly conservative:
//!    Σ α V changes only through the boundary fluxes.
//!
//! The returned face fluxes of α (averaged over the sub-cycles) are what the momentum
//! equation needs for a mass flux consistent with the α transport (ρφ = ρ_air φ +
//! (ρ_water − ρ_air) α φ), which matters at density ratios of 1000.

use crate::field::{Bc, ScalarField};
use crate::{grad, par, FvMesh, V3};
use fluidcraft_mesh::geom::{dot, norm, sub};
use rayon::prelude::*;

/// How the face value of α is formed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum InterfaceScheme {
    /// First-order upwind: bounded, but smears the surface over many cells.
    Upwind,
    /// High Resolution Interface Capturing (Muzaferija & Perić), the scheme STAR-CCM+ uses.
    /// Smears more than CICSAM in the tests (see VALIDATION.md).
    Hric,
    /// Compressive Interface Capturing Scheme for Arbitrary Meshes (Ubbink 1997). The default.
    Cicsam,
}

#[derive(Clone, Copy, Debug)]
pub struct AlphaSettings {
    pub scheme: InterfaceScheme,
    /// Largest Courant number of one α sub-step (cell outflow volume over cell volume).
    pub max_courant: f64,
    /// Limit the high-order fluxes so α stays bounded (strongly recommended).
    pub limiter: bool,
    /// Upper bound on sub-cycles per flow step (protects against a runaway Δt).
    pub max_sub_cycles: usize,
}

impl Default for AlphaSettings {
    fn default() -> Self {
        AlphaSettings {
            scheme: InterfaceScheme::Cicsam,
            max_courant: 0.25,
            limiter: true,
            max_sub_cycles: 50,
        }
    }
}

/// What happened during one [`advance`].
#[derive(Clone, Copy, Debug, Default)]
pub struct AlphaStats {
    pub sub_cycles: usize,
    /// Largest cell Courant number of the whole flow step (before sub-cycling).
    pub courant: f64,
    /// Smallest and largest α after the step.
    pub min: f64,
    pub max: f64,
    /// Water volume Σ α V after the step.
    pub volume: f64,
    /// Net water volume that left through the boundary during the step.
    pub boundary_outflow: f64,
}

/// Cell Courant numbers Δt Σ_out F / V.
pub fn cell_courant(m: &FvMesh, flux: &[f64], dt: f64) -> Vec<f64> {
    let own = m.mesh.owner();
    let ni = m.n_internal();
    let vol = m.mesh.cell_volumes();
    // Each cell gathers its outgoing fluxes (in face order, as the serial face loop adds them).
    par::map(m.n_cells(), |c| {
        let mut o = 0.0;
        for &f in m.mesh.cell_faces(c) {
            let fl = flux[f];
            if own[f] == c {
                if fl > 0.0 {
                    o += fl;
                }
            } else if f < ni && fl <= 0.0 {
                o -= fl;
            }
        }
        o * dt / vol[c]
    })
}

/// The cells at the free surface (α between 0.01 and 0.99 in the cell or a face neighbour).
pub fn interface_cells(m: &FvMesh, alpha: &ScalarField) -> Vec<bool> {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let ni = m.n_internal();
    let a = &alpha.cells;
    (0..m.n_cells())
        .map(|c| {
            (a[c] > 0.01 && a[c] < 0.99)
                || m.mesh.cell_faces(c).iter().any(|&f| f < ni && (a[own[f]] - a[nb[f]]).abs() > 0.01)
        })
        .collect()
}

/// Largest Courant number among cells at the free surface (α between 0.01 and 0.99 in the
/// cell or a face neighbour). This is the "interface Courant number" the time-step control
/// keeps at or below 0.25 during water impact.
pub fn interface_courant(m: &FvMesh, alpha: &ScalarField, flux: &[f64], dt: f64) -> f64 {
    let co = cell_courant(m, flux, dt);
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let ni = m.n_internal();
    let a = &alpha.cells;
    let mixed = |x: f64| x > 0.01 && x < 0.99;
    let near = |c: usize| {
        mixed(a[c])
            || m.mesh
                .cell_faces(c)
                .iter()
                .any(|&f| f < ni && (a[own[f]] - a[nb[f]]).abs() > 0.01)
    };
    co.par_iter()
        .enumerate()
        .with_min_len(par::MIN_LEN)
        .filter(|(c, _)| near(*c))
        .map(|(_, &x)| x)
        .reduce(|| 0.0, f64::max)
}

/// Move α through one flow time step. `flux` is the volume flux through each face
/// (positive out of the owner). Boundary faces take α from the field's boundary values on
/// inflow (set them with a `Fixed` condition on inlets) and the owner value on outflow.
pub fn advance(
    m: &FvMesh,
    alpha: &mut ScalarField,
    flux: &[f64],
    dt: f64,
    s: &AlphaSettings,
) -> (Vec<f64>, AlphaStats) {
    advance_substeps(m, alpha, flux, dt, s, 1)
}

/// The largest Courant number of any cell in one α sub-step when the sub-step count is given
/// ([`advance_substeps`]): above 1 a cell would give away more than it holds and even the
/// upwind step is no longer monotone.
pub const MAX_FORCED_SUBSTEP_COURANT: f64 = 1.0;

/// [`advance`] with a chosen number of sub-steps ("alpha sub-stepping", the idea of an implicit
/// multi-step VOF: the flow step is set by the flow, the interface moves in several smaller
/// steps with the same volume flux). `substeps` ≤ 1 is [`advance`]: the count follows the
/// Courant number of the cells ([`AlphaSettings::max_courant`], at most
/// [`AlphaSettings::max_sub_cycles`]). With `substeps` > 1 exactly that many sub-steps of
/// `dt / substeps` are taken, and the Courant number of the cells is not used to cut them
/// further (the caller chose the count from the Courant number at the free surface, where it
/// matters); only a cell above [`MAX_FORCED_SUBSTEP_COURANT`] adds sub-steps. Each sub-step is
/// bounded and conservative (the same limited step); the returned α face flux is the mean over
/// the sub-steps, so ρφ = ρ_air φ + Δρ ⟨αφ⟩ carries exactly the mass the α field gained.
pub fn advance_substeps(
    m: &FvMesh,
    alpha: &mut ScalarField,
    flux: &[f64],
    dt: f64,
    s: &AlphaSettings,
    substeps: usize,
) -> (Vec<f64>, AlphaStats) {
    let co = cell_courant(m, flux, dt).into_iter().fold(0.0, f64::max);
    let n_sub = if substeps <= 1 {
        ((co / s.max_courant).ceil() as usize).clamp(1, s.max_sub_cycles.max(1))
    } else {
        let forced = (co / MAX_FORCED_SUBSTEP_COURANT).ceil() as usize;
        substeps.max(forced).min(s.max_sub_cycles.max(substeps))
    };
    let dts = dt / n_sub as f64;
    let nf = m.mesh.n_faces();
    let ni = m.n_internal();
    let mut alpha_flux = vec![0.0; nf];
    let mut outflow = 0.0;
    for _ in 0..n_sub {
        let af = sub_step(m, alpha, flux, dts, s, None);
        for f in 0..nf {
            alpha_flux[f] += af[f] / n_sub as f64;
        }
        outflow += (ni..nf).map(|f| af[f]).sum::<f64>() * dts;
    }
    let vol = m.mesh.cell_volumes();
    let stats = AlphaStats {
        sub_cycles: n_sub,
        courant: co,
        min: alpha.cells.par_iter().cloned().reduce(|| f64::INFINITY, f64::min),
        max: alpha.cells.par_iter().cloned().reduce(|| f64::NEG_INFINITY, f64::max),
        volume: alpha.cells.iter().zip(vol).map(|(a, v)| a * v).sum(),
        boundary_outflow: outflow,
    };
    (alpha_flux, stats)
}

/// [`advance`] for a flux that is not divergence free. Where liquid turns into vapour or back
/// (cavitation, [`super::cavitation`]) the mixture expands or shrinks, ∇·u ≠ 0, and the
/// conservative update ∇·(αu) = u·∇α + α ∇·u is no longer bounded: a cell full of liquid
/// that expands would lose liquid faster than it has it. This moves α by its bounded part,
/// u·∇α (each cell's update is Σ F (α_f − α_P)), so a uniform α stays uniform whatever the
/// flux and the bounds of [`advance`] hold; the caller takes the compensation α ∇·u out again
/// together with the mass transfer it belongs to. The sub-steps keep the larger of a cell's
/// inflow and outflow Courant numbers below [`AlphaSettings::max_courant`].
///
/// Returns the face fluxes of α (Σ F α_f, averaged over the sub-steps, for the mass flux of
/// the momentum equation), the statistics, and for every cell the volume α_P (Σ F)_P Δt that
/// the compensation put in over the step (positive where the mixture expands).
pub fn advance_divergent(
    m: &FvMesh,
    alpha: &mut ScalarField,
    flux: &[f64],
    dt: f64,
    s: &AlphaSettings,
) -> (Vec<f64>, AlphaStats, Vec<f64>) {
    let out = cell_courant(m, flux, dt).into_iter().fold(0.0, f64::max);
    let reversed: Vec<f64> = flux.iter().map(|f| -f).collect();
    let inflow = cell_courant(m, &reversed, dt).into_iter().fold(0.0, f64::max);
    let co = out.max(inflow);
    let n_sub = ((co / s.max_courant).ceil() as usize).clamp(1, s.max_sub_cycles.max(1));
    let dts = dt / n_sub as f64;
    let nf = m.mesh.n_faces();
    let ni = m.n_internal();
    let vol = m.mesh.cell_volumes();
    let div = crate::ops::divergence(m, flux);
    let mut alpha_flux = vec![0.0; nf];
    let mut outflow = 0.0;
    let mut compensated = vec![0.0; alpha.cells.len()];
    for _ in 0..n_sub {
        // the compensation α_P (Σ F)_P of this sub-step, from α at its start
        for ((c, a), d) in compensated.iter_mut().zip(&alpha.cells).zip(&div) {
            *c += a * d * dts;
        }
        let af = sub_step(m, alpha, flux, dts, s, Some(&div));
        for f in 0..nf {
            alpha_flux[f] += af[f] / n_sub as f64;
        }
        outflow += (ni..nf).map(|f| af[f]).sum::<f64>() * dts;
    }
    let stats = AlphaStats {
        sub_cycles: n_sub,
        courant: co,
        min: alpha.cells.iter().cloned().fold(f64::INFINITY, f64::min),
        max: alpha.cells.iter().cloned().fold(f64::NEG_INFINITY, f64::max),
        volume: alpha.cells.iter().zip(vol).map(|(a, v)| a * v).sum(),
        boundary_outflow: outflow,
    };
    (alpha_flux, stats, compensated)
}

/// Normalised face value α̃_f from the donor's normalised value α̃_D, the face Courant
/// number and the angle between the surface normal and the donor–acceptor line.
pub(crate) fn compressive(scheme: InterfaceScheme, ad: f64, c: f64, cos_theta: f64) -> f64 {
    if !(0.0..=1.0).contains(&ad) || scheme == InterfaceScheme::Upwind {
        return ad;
    }
    match scheme {
        InterfaceScheme::Upwind => ad,
        InterfaceScheme::Hric => {
            // Bounded downwind (the normalised-variable diagram's upper boundary) ...
            let af = if ad < 0.5 { 2.0 * ad } else { 1.0 };
            // ... blended towards upwind for large Courant numbers ...
            let af = if c < 0.3 {
                af
            } else if c < 0.7 {
                ad + (af - ad) * (0.7 - c) / 0.4
            } else {
                ad
            };
            // ... and for faces nearly parallel to the surface (θ = 90°: the face is aligned
            // with the flow along the surface, where compression would wrinkle it).
            let w = cos_theta.max(0.0).sqrt();
            af * w + ad * (1.0 - w)
        }
        InterfaceScheme::Cicsam => {
            let c = c.clamp(1e-12, 1.0);
            // Convection boundedness criterion: the most compressive bounded value.
            let cbc = (ad / c).min(1.0);
            // ULTIMATE-QUICKEST: less compressive, for faces along the surface.
            let uq = (c * ad + (1.0 - c) * (6.0 * ad + 3.0) / 8.0).min(cbc);
            // Weight from the angle between the surface normal and the face direction:
            // γ = min(k (cos 2θ + 1)/2, 1) with k = 1, i.e. cos² θ.
            let g = (cos_theta * cos_theta).min(1.0);
            g * cbc + (1.0 - g) * uq
        }
    }
}

/// One bounded sub-step. `div` (the net outflow Σ F of every cell): move α by u·∇α instead of
/// ∇·(αu) (see [`advance_divergent`]); None is the plain conservative update.
fn sub_step(
    m: &FvMesh,
    alpha: &mut ScalarField,
    flux: &[f64],
    dt: f64,
    s: &AlphaSettings,
    div: Option<&[f64]>,
) -> Vec<f64> {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let cc = m.mesh.cell_centres();
    let vol = m.mesh.cell_volumes();
    let ni = m.n_internal();
    let nf = m.mesh.n_faces();
    let nc = m.n_cells();
    alpha.update_boundary(m, None);
    let g = if s.scheme == InterfaceScheme::Upwind {
        vec![[0.0; 3]; nc]
    } else {
        grad::least_squares(m, alpha)
    };
    let a = &alpha.cells;

    // Low-order fluxes and high-order corrections (antidiffusive fluxes), positive out of the owner.
    // Low-order fluxes and high-order corrections per face, in parallel.
    let (low, anti): (Vec<f64>, Vec<f64>) = (0..nf)
        .into_par_iter()
        .with_min_len(par::MIN_LEN)
        .map(|f| {
            let fl = flux[f];
            if f >= ni {
                let low = match alpha.bc_of(m, f) {
                    Bc::Empty => 0.0,
                    _ if fl > 0.0 => fl * a[own[f]],
                    _ => fl * alpha.boundary[f - ni].clamp(0.0, 1.0),
                };
                return (low, 0.0);
            }
            if fl == 0.0 {
                return (0.0, 0.0);
            }
            let (d, acc) = if fl > 0.0 { (own[f], nb[f]) } else { (nb[f], own[f]) };
            let low = fl * a[d];
            if s.scheme == InterfaceScheme::Upwind {
                return (low, 0.0);
            }
            let dv: V3 = sub(cc[acc], cc[d]);
            let au = (a[acc] - 2.0 * dot(dv, g[d])).clamp(0.0, 1.0);
            let den = a[acc] - au;
            if den.abs() < 1e-9 {
                return (low, 0.0);
            }
            let ad = (a[d] - au) / den;
            let c = fl.abs() * dt / vol[d];
            let gn = norm(g[d]);
            let cos_theta = if gn > 1e-300 {
                (dot(g[d], dv) / (gn * norm(dv))).abs()
            } else {
                0.0
            };
            let af = compressive(s.scheme, ad, c, cos_theta);
            let face = au + af * den;
            (low, fl * (face - a[d]))
        })
        .unzip();

    // Low-order solution.
    let net = par::net_out(m, &low);
    // With a divergent flux each cell also takes back α_P Σ F (the u·∇α form).
    let atd: Vec<f64> = par::map(nc, |c| match div {
        Some(d) => a[c] - dt / vol[c] * (net[c] - a[c] * d[c]),
        None => a[c] - dt / vol[c] * net[c],
    });

    let mut limited = anti;
    if s.limiter && s.scheme != InterfaceScheme::Upwind {
        // Allowed range of each cell: the extremes of the old and the low-order values in the
        // cell and its face neighbours, inside [0, 1].
        // Each cell gathers its faces (in face order, as the serial face loop did): the allowed
        // range from its neighbours and the inflow boundary values, and the sums of incoming
        // (P+) and outgoing (P−) antidiffusive fluxes.
        let (rp, rm): (Vec<f64>, Vec<f64>) = (0..nc)
            .into_par_iter()
            .with_min_len(par::MIN_LEN)
            .map(|c| {
                let (mut hi, mut lo) = (a[c].max(atd[c]), a[c].min(atd[c]));
                let (mut pp, mut pm) = (0.0, 0.0);
                for &f in m.mesh.cell_faces(c) {
                    if f >= ni {
                        if flux[f] < 0.0 && !matches!(alpha.bc_of(m, f), Bc::Empty) {
                            let b = alpha.boundary[f - ni].clamp(0.0, 1.0);
                            hi = hi.max(b);
                            lo = lo.min(b);
                        }
                        continue;
                    }
                    let o = if own[f] == c { nb[f] } else { own[f] };
                    hi = hi.max(a[o].max(atd[o]));
                    lo = lo.min(a[o].min(atd[o]));
                    let x = limited[f];
                    if own[f] == c {
                        if x > 0.0 {
                            pm += x;
                        } else {
                            pp -= x;
                        }
                    } else if x > 0.0 {
                        pp += x;
                    } else {
                        pm -= x;
                    }
                }
                let rp = if pp > 1e-300 {
                    ((hi.min(1.0) - atd[c]).max(0.0) * vol[c] / dt / pp).min(1.0)
                } else {
                    0.0
                };
                let rm = if pm > 1e-300 {
                    ((atd[c] - lo.max(0.0)).max(0.0) * vol[c] / dt / pm).min(1.0)
                } else {
                    0.0
                };
                (rp, rm)
            })
            .unzip();
        par::update(&mut limited[..ni], |f, x| {
            let (p, n) = (own[f], nb[f]);
            let k = if x > 0.0 { rm[p].min(rp[n]) } else { rp[p].min(rm[n]) };
            k * x
        });
    }

    let mut total = low;
    par::update(&mut total[..ni], |f, x| x + limited[f]);
    let net = par::net_out(m, &total);
    par::update(&mut alpha.cells, |c, x| match div {
        Some(d) => x - dt / vol[c] * (net[c] - x * d[c]),
        None => x - dt / vol[c] * net[c],
    });
    total
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compressive_schemes_stay_in_the_bounded_region() {
        for scheme in [InterfaceScheme::Hric, InterfaceScheme::Cicsam] {
            for i in 0..=20 {
                let ad = i as f64 / 20.0;
                for c in [0.05, 0.25, 0.5, 0.9] {
                    for ct in [0.0, 0.5, 1.0] {
                        let af = compressive(scheme, ad, c, ct);
                        assert!(af >= ad - 1e-12 && af <= 1.0 + 1e-12, "{scheme:?} {ad} {c} {ct}: {af}");
                    }
                }
            }
        }
    }
}
