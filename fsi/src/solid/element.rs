// SPDX-License-Identifier: AGPL-3.0-or-later
//! The 27-node (triquadratic, "Q2") hexahedron in the total Lagrangian description, with the
//! St. Venant–Kirchhoff and compressible neo-Hookean material laws.
//!
//! Kinematics (Bonet & Wood 2008, Nonlinear Continuum Mechanics for Finite Element Analysis,
//! 2nd ed., ch. 6 and 8; Belytschko, Liu, Moran & Elkhodary 2014, Nonlinear Finite Elements for
//! Continua and Structures, 2nd ed., ch. 4 and 5): the deformation gradient F = I + Σ u_a ⊗
//! ∇₀N_a, the right Cauchy–Green tensor C = FᵀF and the Green–Lagrange strain E = (C − I)/2.
//! The second Piola–Kirchhoff stress S = ∂W/∂E gives the internal nodal forces
//! f_ai = ∫ F_iJ S_JK ∂N_a/∂X_K dV₀, and the consistent tangent is the sum of the material part
//! Bᵀ D B (D = ∂S/∂E, B the strain-displacement matrix at the current configuration) and the
//! initial-stress part δ_ik ∫ ∇₀N_a · S ∇₀N_b dV₀ (Bathe 2014, Finite Element Procedures, 2nd
//! ed., §6.3.2, table 6.4; Zienkiewicz, Taylor & Fox 2014, The Finite Element Method for Solid
//! and Structural Mechanics, 7th ed., ch. 14).
//!
//! Why Q2: the quadratic element does not lock in bending (one or two elements through a
//! flap's thickness are enough), is far less sensitive to nearly incompressible material
//! (ν = 0.4–0.49) than the trilinear one, and is what Turek & Hron (2006) used for their
//! reference solutions. It integrates with 3 × 3 × 3 Gauss points (full integration).
//!
//! Local node l = i + 3 j + 9 k, with i, j, k = 0, 1, 2 at ξ, η, ζ = −1, 0, +1.

use fluidcraft_case::fsi_solid::SolidMaterialLaw;

pub type V3 = [f64; 3];

/// Nodes and unknowns of the element.
pub const NN: usize = 27;
pub const ND: usize = 81;

/// 1-D quadratic shape functions at ξ.
#[inline]
pub fn shape1(x: f64) -> [f64; 3] {
    [0.5 * x * (x - 1.0), 1.0 - x * x, 0.5 * x * (x + 1.0)]
}

/// Their derivatives.
#[inline]
pub fn dshape1(x: f64) -> [f64; 3] {
    [x - 0.5, -2.0 * x, x + 0.5]
}

/// Shape functions of the 27 nodes at (ξ, η, ζ).
pub fn shape(xi: V3) -> [f64; NN] {
    let (a, b, c) = (shape1(xi[0]), shape1(xi[1]), shape1(xi[2]));
    let mut n = [0.0; NN];
    for k in 0..3 {
        for j in 0..3 {
            for i in 0..3 {
                n[i + 3 * j + 9 * k] = a[i] * b[j] * c[k];
            }
        }
    }
    n
}

/// Derivatives of the shape functions with respect to ξ, η, ζ.
pub fn dshape(xi: V3) -> [[f64; 3]; NN] {
    let (a, b, c) = (shape1(xi[0]), shape1(xi[1]), shape1(xi[2]));
    let (da, db, dc) = (dshape1(xi[0]), dshape1(xi[1]), dshape1(xi[2]));
    let mut n = [[0.0; 3]; NN];
    for k in 0..3 {
        for j in 0..3 {
            for i in 0..3 {
                n[i + 3 * j + 9 * k] = [da[i] * b[j] * c[k], a[i] * db[j] * c[k], a[i] * b[j] * dc[k]];
            }
        }
    }
    n
}

/// The 27 Gauss points (3 × 3 × 3) and weights.
pub fn gauss() -> Vec<(V3, f64)> {
    let g = (3.0f64 / 5.0).sqrt();
    let pts = [(-g, 5.0 / 9.0), (0.0, 8.0 / 9.0), (g, 5.0 / 9.0)];
    let mut v = Vec::with_capacity(27);
    for &(z, wz) in &pts {
        for &(y, wy) in &pts {
            for &(x, wx) in &pts {
                v.push(([x, y, z], wx * wy * wz));
            }
        }
    }
    v
}

/// Shape functions and derivatives at the Gauss points, computed once.
#[derive(Clone, Debug)]
pub struct Tables {
    pub w: Vec<f64>,
    pub n: Vec<[f64; NN]>,
    pub dn: Vec<[[f64; 3]; NN]>,
}

impl Default for Tables {
    fn default() -> Self {
        Tables::new()
    }
}

impl Tables {
    pub fn new() -> Tables {
        let g = gauss();
        Tables { w: g.iter().map(|x| x.1).collect(), n: g.iter().map(|x| shape(x.0)).collect(), dn: g.iter().map(|x| dshape(x.0)).collect() }
    }
}

/// Voigt order of the symmetric tensor components: 11, 22, 33, 12, 23, 13.
const PAIR: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2)];

/// The material: Lamé constants and the law.
#[derive(Clone, Copy, Debug)]
pub struct Material {
    pub lambda: f64,
    pub mu: f64,
    pub law: SolidMaterialLaw,
}

fn inv3(a: &[[f64; 3]; 3]) -> Option<([[f64; 3]; 3], f64)> {
    let c00 = a[1][1] * a[2][2] - a[1][2] * a[2][1];
    let c01 = a[1][2] * a[2][0] - a[1][0] * a[2][2];
    let c02 = a[1][0] * a[2][1] - a[1][1] * a[2][0];
    let det = a[0][0] * c00 + a[0][1] * c01 + a[0][2] * c02;
    if !det.is_finite() || det == 0.0 {
        return None;
    }
    let id = 1.0 / det;
    let r = [
        [c00 * id, (a[0][2] * a[2][1] - a[0][1] * a[2][2]) * id, (a[0][1] * a[1][2] - a[0][2] * a[1][1]) * id],
        [c01 * id, (a[0][0] * a[2][2] - a[0][2] * a[2][0]) * id, (a[0][2] * a[1][0] - a[0][0] * a[1][2]) * id],
        [c02 * id, (a[0][1] * a[2][0] - a[0][0] * a[2][1]) * id, (a[0][0] * a[1][1] - a[0][1] * a[1][0]) * id],
    ];
    Some((r, det))
}

impl Material {
    /// Strain energy density W(C), J/m³ (per undeformed volume). None for a collapsed element.
    pub fn energy(&self, c: &[[f64; 3]; 3]) -> Option<f64> {
        match self.law {
            SolidMaterialLaw::SaintVenantKirchhoff => {
                let mut e = [[0.0; 3]; 3];
                for i in 0..3 {
                    for j in 0..3 {
                        e[i][j] = 0.5 * (c[i][j] - if i == j { 1.0 } else { 0.0 });
                    }
                }
                let tr = e[0][0] + e[1][1] + e[2][2];
                let ee: f64 = (0..3).flat_map(|i| (0..3).map(move |j| (i, j))).map(|(i, j)| e[i][j] * e[i][j]).sum();
                Some(0.5 * self.lambda * tr * tr + self.mu * ee)
            }
            SolidMaterialLaw::NeoHookean => {
                let (_, det) = inv3(c)?;
                if det <= 0.0 {
                    return None;
                }
                let lnj = 0.5 * det.ln();
                Some(0.5 * self.mu * (c[0][0] + c[1][1] + c[2][2] - 3.0) - self.mu * lnj + 0.5 * self.lambda * lnj * lnj)
            }
        }
    }

    /// Second Piola–Kirchhoff stress S(C) and, when asked, the material tangent D = ∂S/∂E in
    /// Voigt form (engineering shear). None for a collapsed element (det C ≤ 0).
    pub fn stress(&self, c: &[[f64; 3]; 3], want_d: bool) -> Option<([[f64; 3]; 3], [[f64; 6]; 6])> {
        let (l, m) = (self.lambda, self.mu);
        let mut s = [[0.0; 3]; 3];
        let mut d = [[0.0; 6]; 6];
        match self.law {
            SolidMaterialLaw::SaintVenantKirchhoff => {
                let tr = 0.5 * (c[0][0] + c[1][1] + c[2][2] - 3.0);
                for i in 0..3 {
                    for j in 0..3 {
                        s[i][j] = 2.0 * m * 0.5 * (c[i][j] - if i == j { 1.0 } else { 0.0 }) + if i == j { l * tr } else { 0.0 };
                    }
                }
                if want_d {
                    for p in 0..3 {
                        for q in 0..3 {
                            d[p][q] = l;
                        }
                        d[p][p] += 2.0 * m;
                    }
                    for p in 3..6 {
                        d[p][p] = m;
                    }
                }
            }
            SolidMaterialLaw::NeoHookean => {
                let (ci, det) = inv3(c)?;
                if det <= 0.0 || !det.is_finite() {
                    return None;
                }
                let lnj = 0.5 * det.ln();
                for i in 0..3 {
                    for j in 0..3 {
                        s[i][j] = m * ((i == j) as u8 as f64 - ci[i][j]) + l * lnj * ci[i][j];
                    }
                }
                if want_d {
                    let k = m - l * lnj;
                    for (p, &(i, j)) in PAIR.iter().enumerate() {
                        for (q, &(kk, ll)) in PAIR.iter().enumerate() {
                            d[p][q] = l * ci[i][j] * ci[kk][ll] + k * (ci[i][kk] * ci[j][ll] + ci[i][ll] * ci[j][kk]);
                        }
                    }
                }
            }
        }
        Some((s, d))
    }
}

/// Jacobian of the reference geometry at Gauss point `g`, its determinant, and ∇₀N_a.
fn reference_gradients(x0: &[V3; NN], dn: &[[f64; 3]; NN], grads: &mut [[f64; 3]; NN]) -> Result<f64, String> {
    // J_iα = Σ_a x_ai ∂N_a/∂ξ_α
    let mut j = [[0.0; 3]; 3];
    for a in 0..NN {
        for i in 0..3 {
            for al in 0..3 {
                j[i][al] += x0[a][i] * dn[a][al];
            }
        }
    }
    let (ji, det) = inv3(&j).ok_or("an element of the solid has no volume")?;
    if det <= 0.0 {
        return Err("an element of the solid is inverted in the undeformed state".into());
    }
    // ∂N/∂X_i = Σ_α J⁻¹_αi ∂N/∂ξ_α
    for a in 0..NN {
        for i in 0..3 {
            grads[a][i] = (0..3).map(|al| ji[al][i] * dn[a][al]).sum();
        }
    }
    Ok(det)
}

/// Internal nodal forces of one element for displacements `u` (3 per node), and, when `k` is
/// given, the consistent tangent stiffness (81 × 81, row-major). Returns the strain energy.
pub fn internal(t: &Tables, mat: &Material, x0: &[V3; NN], u: &[f64; ND], f: &mut [f64; ND], mut k: Option<&mut [f64]>) -> Result<f64, String> {
    f.fill(0.0);
    if let Some(k) = k.as_deref_mut() {
        k.fill(0.0);
    }
    let mut energy = 0.0;
    let mut g = [[0.0; 3]; NN];
    let mut b = vec![0.0; 6 * ND];
    let mut db = vec![0.0; 6 * ND];
    for q in 0..t.w.len() {
        let det = reference_gradients(x0, &t.dn[q], &mut g)?;
        let wd = t.w[q] * det;
        // F = I + Σ u_a ⊗ ∇₀N_a
        let mut fg = [[0.0; 3]; 3];
        for i in 0..3 {
            fg[i][i] = 1.0;
        }
        for a in 0..NN {
            for i in 0..3 {
                for jj in 0..3 {
                    fg[i][jj] += u[3 * a + i] * g[a][jj];
                }
            }
        }
        let mut c = [[0.0; 3]; 3];
        for i in 0..3 {
            for jj in 0..3 {
                c[i][jj] = (0..3).map(|r| fg[r][i] * fg[r][jj]).sum();
            }
        }
        let (s, dm) = mat
            .stress(&c, k.is_some())
            .ok_or("an element of the solid is crushed flat (its volume reached zero): the loads are too large for this material, or the time step too long")?;
        energy += wd * mat.energy(&c).unwrap_or(0.0);
        // f_ai = wd Σ F_iJ S_JK G_aK
        let mut fs = [[0.0; 3]; 3]; // F S
        for i in 0..3 {
            for kk in 0..3 {
                fs[i][kk] = (0..3).map(|jj| fg[i][jj] * s[jj][kk]).sum();
            }
        }
        for a in 0..NN {
            for i in 0..3 {
                f[3 * a + i] += wd * (0..3).map(|kk| fs[i][kk] * g[a][kk]).sum::<f64>();
            }
        }
        if let Some(k) = k.as_deref_mut() {
            // B (6 × 81): the variation of the Green–Lagrange strain per unit displacement
            for a in 0..NN {
                for i in 0..3 {
                    let col = 3 * a + i;
                    let (fi, ga) = (fg[i], g[a]);
                    b[col] = fi[0] * ga[0];
                    b[ND + col] = fi[1] * ga[1];
                    b[2 * ND + col] = fi[2] * ga[2];
                    b[3 * ND + col] = fi[0] * ga[1] + fi[1] * ga[0];
                    b[4 * ND + col] = fi[1] * ga[2] + fi[2] * ga[1];
                    b[5 * ND + col] = fi[0] * ga[2] + fi[2] * ga[0];
                }
            }
            for p in 0..6 {
                for col in 0..ND {
                    db[p * ND + col] = (0..6).map(|r| dm[p][r] * b[r * ND + col]).sum();
                }
            }
            for row in 0..ND {
                for col in row..ND {
                    let mut v = 0.0;
                    for p in 0..6 {
                        v += b[p * ND + row] * db[p * ND + col];
                    }
                    k[row * ND + col] += wd * v;
                }
            }
            // initial-stress part: δ_ik G_a · S G_b
            for a in 0..NN {
                let sg: [f64; 3] = [
                    s[0][0] * g[a][0] + s[0][1] * g[a][1] + s[0][2] * g[a][2],
                    s[1][0] * g[a][0] + s[1][1] * g[a][1] + s[1][2] * g[a][2],
                    s[2][0] * g[a][0] + s[2][1] * g[a][1] + s[2][2] * g[a][2],
                ];
                for bb in a..NN {
                    let v = wd * (sg[0] * g[bb][0] + sg[1] * g[bb][1] + sg[2] * g[bb][2]);
                    for i in 0..3 {
                        k[(3 * a + i) * ND + 3 * bb + i] += v;
                    }
                }
            }
        }
    }
    if let Some(k) = k {
        for row in 0..ND {
            for col in 0..row {
                k[row * ND + col] = k[col * ND + row];
            }
        }
    }
    Ok(energy)
}

/// Consistent mass of one element for density `rho`: the scalar matrix ρ ∫ N_a N_b dV₀
/// (27 × 27, row-major); each displacement component carries it.
pub fn mass(t: &Tables, rho: f64, x0: &[V3; NN]) -> Result<Vec<f64>, String> {
    let mut m = vec![0.0; NN * NN];
    let mut g = [[0.0; 3]; NN];
    for q in 0..t.w.len() {
        let wd = t.w[q] * reference_gradients(x0, &t.dn[q], &mut g)? * rho;
        for a in 0..NN {
            for b in 0..NN {
                m[a * NN + b] += wd * t.n[q][a] * t.n[q][b];
            }
        }
    }
    Ok(m)
}

/// Volume of the element in the reference configuration.
pub fn volume(t: &Tables, x0: &[V3; NN]) -> Result<f64, String> {
    let mut g = [[0.0; 3]; NN];
    let mut v = 0.0;
    for q in 0..t.w.len() {
        v += t.w[q] * reference_gradients(x0, &t.dn[q], &mut g)?;
    }
    Ok(v)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn unit_cube(h: V3) -> [V3; NN] {
        let mut x = [[0.0; 3]; NN];
        for k in 0..3 {
            for j in 0..3 {
                for i in 0..3 {
                    x[i + 3 * j + 9 * k] = [0.5 * i as f64 * h[0], 0.5 * j as f64 * h[1], 0.5 * k as f64 * h[2]];
                }
            }
        }
        x
    }

    fn mat(law: SolidMaterialLaw) -> Material {
        let (e, nu) = (1.4e6, 0.4);
        Material { lambda: e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)), mu: e / (2.0 * (1.0 + nu)), law }
    }

    #[test]
    fn shape_functions_partition_unity_and_reproduce_linear_fields() {
        let xi = [0.3, -0.6, 0.45];
        let n = shape(xi);
        assert!((n.iter().sum::<f64>() - 1.0).abs() < 1e-14);
        let x0 = unit_cube([2.0, 3.0, 5.0]);
        let x: f64 = (0..NN).map(|a| n[a] * x0[a][0]).sum();
        assert!((x - 1.0 * (xi[0] + 1.0)).abs() < 1e-14);
        let d = dshape(xi);
        for al in 0..3 {
            assert!(d.iter().map(|r| r[al]).sum::<f64>().abs() < 1e-14);
        }
        let t = Tables::new();
        let m = mass(&t, 3.0, &x0).unwrap();
        assert!((m.iter().sum::<f64>() - 3.0 * 30.0).abs() < 1e-10, "mass of the block");
        assert!((volume(&t, &x0).unwrap() - 30.0).abs() < 1e-12);
    }

    #[test]
    fn tangent_is_the_derivative_of_the_forces() {
        // finite differences of the internal forces against the consistent tangent, for both laws,
        // on a stretched, sheared and rotated state
        let t = Tables::new();
        let x0 = unit_cube([0.4, 0.3, 0.2]);
        for law in [SolidMaterialLaw::SaintVenantKirchhoff, SolidMaterialLaw::NeoHookean] {
            let m = mat(law);
            let mut u = [0.0; ND];
            for a in 0..NN {
                let x = x0[a];
                u[3 * a] = 0.05 * x[0] + 0.08 * x[1] - 0.02 * x[2] + 0.01 * x[1] * x[1];
                u[3 * a + 1] = -0.06 * x[0] + 0.03 * x[1] + 0.02 * x[2] * x[0];
                u[3 * a + 2] = 0.02 * x[0] - 0.01 * x[1] + 0.04 * x[2];
            }
            let mut f = [0.0; ND];
            let mut k = vec![0.0; ND * ND];
            internal(&t, &m, &x0, &u, &mut f, Some(&mut k)).unwrap();
            let scale = k.iter().fold(0.0f64, |a, b| a.max(b.abs()));
            for col in [0, 7, 31, 50, 80] {
                let h = 1e-6;
                let (mut up, mut um) = (u, u);
                up[col] += h;
                um[col] -= h;
                let (mut fp, mut fm) = ([0.0; ND], [0.0; ND]);
                internal(&t, &m, &x0, &up, &mut fp, None).unwrap();
                internal(&t, &m, &x0, &um, &mut fm, None).unwrap();
                for row in 0..ND {
                    let fd = (fp[row] - fm[row]) / (2.0 * h);
                    assert!((fd - k[row * ND + col]).abs() < 1e-6 * scale, "{law:?} ({row},{col}): {fd} vs {}", k[row * ND + col]);
                }
            }
            // symmetric
            for r in 0..ND {
                for c in 0..ND {
                    assert!((k[r * ND + c] - k[c * ND + r]).abs() <= 1e-12 * scale);
                }
            }
        }
    }

    #[test]
    fn rigid_rotation_costs_no_energy_and_no_force() {
        // a finite rigid rotation: the Green–Lagrange strain is zero (what a linear element gets wrong)
        let t = Tables::new();
        let x0 = unit_cube([1.0, 0.5, 0.25]);
        let (c, s) = (0.6f64, 0.8f64);
        let mut u = [0.0; ND];
        for a in 0..NN {
            let x = x0[a];
            u[3 * a] = c * x[0] - s * x[1] - x[0] + 0.3;
            u[3 * a + 1] = s * x[0] + c * x[1] - x[1] - 0.2;
        }
        for law in [SolidMaterialLaw::SaintVenantKirchhoff, SolidMaterialLaw::NeoHookean] {
            let mut f = [0.0; ND];
            let w = internal(&t, &mat(law), &x0, &u, &mut f, None).unwrap();
            assert!(w.abs() < 1e-8 && f.iter().all(|v| v.abs() < 1e-8), "{law:?}: energy {w}");
        }
    }
}
