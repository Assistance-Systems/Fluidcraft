// SPDX-License-Identifier: AGPL-3.0-or-later
//! The discrete ordinates method: the radiative transfer equation of a gray medium with
//! isotropic scattering,
//!
//! ```text
//! s·∇I = −β I + κ I_b + (σ_s / 4π) G,    I_b = n² σ T⁴ / π,    G = ∫ I dΩ ≈ Σ w_m I_m
//! ```
//!
//! solved along the directions s_m of a level-symmetric S_N set ([`super::quadrature`]).
//! Integrated over a cell with the step scheme (the intensity on a face is the upwind cell's)
//! it reads, for each direction,
//!
//! ```text
//! (Σ_out s·S_f + β V) I_P = Σ_in |s·S_f| I_upwind + (κ I_b + σ_s G/4π) V
//! ```
//!
//! which is positive and bounded on any polyhedral mesh. Each direction is swept through the
//! cells in the order of their centres along s (upstream first): one sweep is exact on meshes
//! where that order is upwind and a Gauss–Seidel step elsewhere. Scattering and wall
//! reflection couple the directions; the sweeps repeat until G settles (source iteration).
//!
//! A diffuse gray wall sends I_w = ε I_b(T_w) + (1 − ε) H / W into the medium, H being the
//! radiation arriving at the wall (Σ over the directions towards it of w I |s·n|) and W the same
//! sum of weights for the directions leaving it (π for an axis-aligned wall): an isothermal
//! enclosure is then in exact equilibrium, whatever the emissivities and the mesh. An opening
//! is black at its radiation temperature; a symmetry plane (normal to an axis) mirrors the
//! intensity specularly. On a 2D mesh only the directions with s_z > 0 are solved, at double
//! weight: the solution is symmetric in z, and what enters a cell through its empty back face
//! leaves through its front.
//!
//! Known limits of the method (Chai, Lee & Patankar 1993, Numer. Heat Transfer B 24, 373–389;
//! Raithby 1999, Numer. Heat Transfer B 36, 241–264): the *ray effect* — in optically thin
//! media small hot surfaces are seen only along the set's directions, which shows as streaks;
//! higher orders reduce it — and *false scattering* — the step scheme smears beams across
//! cells, which finer meshes reduce.
//!
//! Sources: Fiveland (1984), "Discrete-ordinates solutions of the radiative transport equation
//! for rectangular enclosures", J. Heat Transfer 106, 699–706; Chui & Raithby (1993),
//! "Computation of radiant heat transfer on a nonorthogonal mesh using the finite-volume
//! method", Numer. Heat Transfer B 23, 269–288 (the cell balance on unstructured meshes);
//! Modest, *Radiative Heat Transfer* (3rd ed., 2013), the chapter on the discrete ordinates
//! method.

use super::quadrature::{self, Direction};
use super::{Medium, Surface, SIGMA};
use crate::{FvMesh, PatchKind};
use fluidcraft_mesh::geom::{dot, norm};
use std::f64::consts::PI;

/// The discrete ordinates of a mesh: directions, intensities, sweep orders and wall sums.
#[derive(Clone, Debug)]
pub struct Dom {
    pub dirs: Vec<Direction>,
    /// Intensity of each direction in each cell, W/(m²·sr).
    pub intensity: Vec<Vec<f64>>,
    /// Cells of each direction in sweep order.
    order: Vec<Vec<u32>>,
    /// For each patch that is a symmetry plane, the mirror image of each direction.
    mirror: Vec<Option<Vec<usize>>>,
    /// Per boundary face: Σ w s·n_in over the directions leaving the face into the medium.
    w_out: Vec<f64>,
    /// Per boundary face: radiation arriving from the medium, Σ w I s·n_out, W/m².
    pub h: Vec<f64>,
    /// Stop the source iteration when G changes by less than this (relative).
    pub tolerance: f64,
    pub max_iter: usize,
    started: bool,
    /// Radiant power that sources inside the fluid give off on top of its own emission, W/m³
    /// per cell (a fire's radiative part), isotropic: e/(4π) in every direction's source.
    pub emission: Option<Vec<f64>>,
}

impl Dom {
    /// The S_N set of `order` (4, 6 or 8) on mesh `m` with boundary patches `surfaces`.
    pub fn new(m: &FvMesh, order: usize, surfaces: &[Surface]) -> Result<Dom, String> {
        let ni = m.n_internal();
        let sf = m.mesh.face_areas();
        let unit = |f: usize| {
            let a = norm(sf[f]);
            [sf[f][0] / a, sf[f][1] / a, sf[f][2] / a]
        };
        // a 2D mesh has empty front and back faces normal to z
        let mut two_d = false;
        for p in m.mesh.patches().iter().filter(|p| p.kind == PatchKind::Empty) {
            if p.faces().any(|f| unit(f)[2].abs() < 1.0 - 1e-6) {
                return Err(format!("patch {}: radiation on a 2D mesh needs its empty front and back normal to z", p.name));
            }
            two_d |= !p.faces().is_empty();
        }
        let dirs = quadrature::level_symmetric(order, two_d).ok_or_else(|| format!("discrete ordinates take order 4, 6 or 8, not {order}"))?;
        let cc = m.mesh.cell_centres();
        let order: Vec<Vec<u32>> = dirs
            .iter()
            .map(|d| {
                let mut o: Vec<u32> = (0..m.n_cells() as u32).collect();
                o.sort_by(|&a, &b| dot(d.s, cc[a as usize]).total_cmp(&dot(d.s, cc[b as usize])));
                o
            })
            .collect();
        let mut mirror = vec![None; surfaces.len()];
        for (k, p) in m.mesh.patches().iter().enumerate() {
            if surfaces[k] != Surface::Symmetry || p.faces().is_empty() {
                continue;
            }
            let n = unit(p.start);
            if p.faces().any(|f| dot(unit(f), n).abs() < 1.0 - 1e-6) || !n.iter().any(|c| c.abs() > 1.0 - 1e-6) {
                return Err(format!("patch {}: a symmetry plane for radiation must be flat and normal to x, y or z", p.name));
            }
            mirror[k] = Some(
                dirs.iter()
                    .map(|d| {
                        let sn = dot(d.s, n);
                        quadrature::nearest(&dirs, [d.s[0] - 2.0 * sn * n[0], d.s[1] - 2.0 * sn * n[1], d.s[2] - 2.0 * sn * n[2]])
                    })
                    .collect(),
            );
        }
        let nb = m.mesh.n_faces() - ni;
        let w_out = (0..nb)
            .map(|b| {
                let n = unit(b + ni);
                // the directions leaving the face into the medium point against its outward normal
                dirs.iter().map(|d| (-dot(d.s, n)).max(0.0) * d.w).sum()
            })
            .collect();
        Ok(Dom {
            intensity: vec![vec![0.0; m.n_cells()]; dirs.len()],
            dirs,
            order,
            mirror,
            w_out,
            h: vec![0.0; nb],
            tolerance: 1e-6,
            max_iter: 200,
            started: false,
            emission: None,
        })
    }

    /// Carry on from intensities set from outside (a checkpoint).
    pub(crate) fn resume(&mut self) {
        self.started = true;
    }

    /// Solve with cell temperatures `t` and boundary face temperatures `tw` (walls), starting
    /// from the last solution. Fills `g` per cell, and per boundary face the net flux into the
    /// medium `q` (W/m²) and the coefficients `coeff` of q = a σ T_w⁴ − b. Returns the source
    /// iterations and the last relative change of G.
    #[allow(clippy::too_many_arguments)]
    pub fn solve(&mut self, m: &FvMesh, medium: &Medium, surfaces: &[Surface], t: &[f64], tw: &[f64], g: &mut [f64], q: &mut [f64], coeff: &mut [[f64; 2]]) -> (usize, f64) {
        let n = m.n_cells();
        let ni = m.n_internal();
        let nb = m.mesh.n_faces() - ni;
        let (own, nbr) = (m.mesh.owner(), m.mesh.neighbour());
        let sf = m.mesh.face_areas();
        let vol = m.mesh.cell_volumes();
        let n2 = medium.refractive_index.powi(2);
        let (kappa, sigma_s, beta) = (medium.absorption, medium.scattering, medium.extinction());
        let ib: Vec<f64> = t.iter().map(|x| n2 * SIGMA * x.powi(4) / PI).collect();
        // what each boundary face emits into the medium (walls: ε I_b; openings: I_b)
        let emit: Vec<f64> = (0..nb)
            .map(|b| match surfaces[m.face_patch[b]] {
                Surface::Wall { emissivity } => emissivity * n2 * SIGMA * tw[b].powi(4) / PI,
                Surface::Open { temperature } => n2 * SIGMA * temperature.powi(4) / PI,
                _ => 0.0,
            })
            .collect();
        if !self.started {
            // start from equilibrium with the medium
            for i in self.intensity.iter_mut() {
                i.copy_from_slice(&ib);
            }
            for b in 0..nb {
                self.h[b] = ib[own[b + ni]] * self.w_out[b];
            }
            for (c, gc) in g.iter_mut().enumerate() {
                *gc = 4.0 * PI * ib[c];
            }
            self.started = true;
        } else {
            for (c, gc) in g.iter_mut().enumerate() {
                *gc = self.dirs.iter().zip(&self.intensity).map(|(d, i)| d.w * i[c]).sum();
            }
        }
        let mut src = vec![0.0; n];
        let mut g_new = vec![0.0; n];
        let mut h_new = vec![0.0; nb];
        let (mut iterations, mut change) = (0, f64::INFINITY);
        while iterations < self.max_iter {
            iterations += 1;
            for c in 0..n {
                src[c] = kappa * ib[c] + sigma_s * g[c] / (4.0 * PI);
            }
            if let Some(e) = &self.emission {
                for c in 0..n {
                    src[c] += e[c] / (4.0 * PI);
                }
            }
            g_new.iter_mut().for_each(|v| *v = 0.0);
            h_new.iter_mut().for_each(|v| *v = 0.0);
            for di in 0..self.dirs.len() {
                let Direction { s, w } = self.dirs[di];
                for &c in &self.order[di] {
                    let c = c as usize;
                    let mut num = src[c] * vol[c];
                    let mut den = beta * vol[c];
                    for &f in m.mesh.cell_faces(c) {
                        let a = if own[f] == c { dot(s, sf[f]) } else { -dot(s, sf[f]) };
                        if f < ni {
                            if a > 0.0 {
                                den += a;
                            } else if a < 0.0 {
                                let up = if own[f] == c { nbr[f] } else { own[f] };
                                num -= a * self.intensity[di][up];
                            }
                            continue;
                        }
                        let b = f - ni;
                        let k = m.face_patch[b];
                        if surfaces[k] == Surface::Empty {
                            continue;
                        }
                        if a > 0.0 {
                            den += a;
                        } else if a < 0.0 {
                            let iu = match surfaces[k] {
                                Surface::Wall { emissivity } => emit[b] + (1.0 - emissivity) * self.h[b] / self.w_out[b].max(1e-300),
                                Surface::Open { .. } => emit[b],
                                Surface::Symmetry => match &self.mirror[k] {
                                    Some(mi) => self.intensity[mi[di]][c],
                                    None => 0.0,
                                },
                                Surface::Empty => 0.0,
                            };
                            num -= a * iu;
                        }
                    }
                    self.intensity[di][c] = if den > 0.0 { num / den } else { 0.0 };
                }
                let i = &self.intensity[di];
                for c in 0..n {
                    g_new[c] += w * i[c];
                }
                for (b, h) in h_new.iter_mut().enumerate() {
                    let f = b + ni;
                    let a = dot(s, sf[f]);
                    if a > 0.0 {
                        *h += w * i[own[f]] * a / norm(sf[f]);
                    }
                }
            }
            let top = g_new.iter().fold(0.0f64, |x, v| x.max(v.abs())).max(1e-300);
            change = g_new.iter().zip(g.iter()).fold(0.0f64, |x, (a, b)| x.max((a - b).abs())) / top;
            let htop = h_new.iter().fold(0.0f64, |x, v| x.max(v.abs())).max(1e-300);
            change = change.max(h_new.iter().zip(&self.h).fold(0.0f64, |x, (a, b)| x.max((a - b).abs())) / htop);
            g.copy_from_slice(&g_new);
            self.h.copy_from_slice(&h_new);
            if change < self.tolerance {
                break;
            }
        }
        for b in 0..nb {
            let wo = self.w_out[b];
            (q[b], coeff[b]) = match surfaces[m.face_patch[b]] {
                Surface::Wall { emissivity } => {
                    let ib_wall = n2 * SIGMA * tw[b].powi(4) / PI;
                    (emissivity * (ib_wall * wo - self.h[b]), [emissivity * n2 * wo / PI, emissivity * self.h[b]])
                }
                Surface::Open { .. } => (emit[b] * wo - self.h[b], [n2 * wo / PI, self.h[b]]),
                _ => (0.0, [0.0; 2]),
            };
        }
        (iterations, change)
    }
}
