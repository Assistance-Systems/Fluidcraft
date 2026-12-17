// SPDX-License-Identifier: AGPL-3.0-or-later
//! A geometrically nonlinear finite-element solid behind the [`StructuralSolver`] trait
//! ("Solid Stress" in STAR-CCM+): a block of elastic material meshed with 27-node (quadratic)
//! hexahedra, in the total Lagrangian description with Green–Lagrange strain and second
//! Piola–Kirchhoff stress, St. Venant–Kirchhoff or compressible neo-Hookean (see [`element`]).
//!
//! * Solution. Newton–Raphson with the consistent tangent and a back-tracking step when an
//!   iteration makes the force imbalance worse. A *static* solve (steady flow) applies the load
//!   in increments (the first time from rest; later solves take the whole change and cut it
//!   when Newton's method fails). A *dynamic* solve integrates in time with the generalized-α
//!   method (Chung & Hulbert 1993, J. Appl. Mech. 60:371–375; Newmark 1959 for the average
//!   acceleration rule): the equilibrium M a(n+1−αm) + C v(n+1−αf) + f_int(d(n+1−αf)) =
//!   f_ext(n+1−αf) is solved for d(n+1) with the Newmark relations (Bathe 2014, Finite Element
//!   Procedures, 2nd ed., §9.2 and §6.5; Belytschko et al. 2014, §6.2). ρ∞ = 1 (the default) is
//!   the trapezoidal rule, which conserves the energy of free vibration; lower values damp
//!   the highest frequencies. The linear systems are solved directly, in skyline storage
//!   ([`skyline`]).
//! * Mesh. A structured box (corner, size, divisions) with clamped sides, an optional
//!   plane-strain constraint and body loads ([`Grid`]).
//! * Coupling. The generalised displacements are the free nodal displacements. A point of the
//!   wet surface moves with the shape functions of the element it lies in (the exact finite-
//!   element interpolation, which reproduces rigid translations and linear fields), or with
//!   its nearest node; the transposed map takes face forces to the nodes with their total
//!   force and moment (Farhat, Lesoinne & Le Tallec 1998). Fluid loads are dead loads on the
//!   nodes during a solve (they follow the structure through the coupling iterations).

pub mod element;
pub mod skyline;

use self::element::{Material, Tables, ND, NN};
use self::skyline::Skyline;
use crate::linalg::{dot, gen_eigen, norm};
use crate::structure::{GenAlpha, StructuralSolver, V3};
use crate::transfer::{Mapping, Transfer};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::fsi_solid::{SolidAxis, SolidSide, SolidSpec};

const FREE: usize = usize::MAX;

/// The structured hexahedral mesh of a box: Q2 nodes and element connectivity.
#[derive(Clone, Debug)]
pub struct Grid {
    /// Elements per axis.
    pub ne: [usize; 3],
    /// Nodes per axis (2 ne + 1).
    pub nn: [usize; 3],
    /// Element edge lengths.
    pub h: [f64; 3],
    pub corner: [f64; 3],
    pub size: [f64; 3],
    stride: [usize; 3],
    pub nodes: Vec<V3>,
    pub conn: Vec<[usize; NN]>,
}

impl Grid {
    pub fn new(corner: [f64; 3], size: [f64; 3], ne: [usize; 3]) -> Grid {
        let nn = [2 * ne[0] + 1, 2 * ne[1] + 1, 2 * ne[2] + 1];
        // number the nodes with the axis of most nodes slowest, so the skyline stays narrow
        let mut order = [0usize, 1, 2];
        order.sort_by(|&a, &b| nn[b].cmp(&nn[a]).then(a.cmp(&b)));
        let mut stride = [0; 3];
        stride[order[2]] = 1;
        stride[order[1]] = nn[order[2]];
        stride[order[0]] = nn[order[1]] * nn[order[2]];
        let total = nn[0] * nn[1] * nn[2];
        let mut nodes = vec![[0.0; 3]; total];
        for k in 0..nn[2] {
            for j in 0..nn[1] {
                for i in 0..nn[0] {
                    let id = i * stride[0] + j * stride[1] + k * stride[2];
                    nodes[id] = [
                        corner[0] + size[0] * i as f64 / (nn[0] - 1) as f64,
                        corner[1] + size[1] * j as f64 / (nn[1] - 1) as f64,
                        corner[2] + size[2] * k as f64 / (nn[2] - 1) as f64,
                    ];
                }
            }
        }
        let mut conn = Vec::with_capacity(ne[0] * ne[1] * ne[2]);
        for ez in 0..ne[2] {
            for ey in 0..ne[1] {
                for ex in 0..ne[0] {
                    let mut c = [0; NN];
                    for k in 0..3 {
                        for j in 0..3 {
                            for i in 0..3 {
                                c[i + 3 * j + 9 * k] = (2 * ex + i) * stride[0] + (2 * ey + j) * stride[1] + (2 * ez + k) * stride[2];
                            }
                        }
                    }
                    conn.push(c);
                }
            }
        }
        let h = [size[0] / ne[0] as f64, size[1] / ne[1] as f64, size[2] / ne[2] as f64];
        Grid { ne, nn, h, corner, size, stride, nodes, conn }
    }

    /// Node at grid position (i, j, k) along x, y, z.
    pub fn node_id(&self, ijk: [usize; 3]) -> usize {
        ijk[0] * self.stride[0] + ijk[1] * self.stride[1] + ijk[2] * self.stride[2]
    }

    /// Grid position of a node.
    pub fn node_ijk(&self, id: usize) -> [usize; 3] {
        let mut r = [0; 3];
        for a in 0..3 {
            r[a] = (id / self.stride[a]) % self.nn[a];
        }
        r
    }

    /// Nodes on a side of the block.
    pub fn side_nodes(&self, side: SolidSide) -> Vec<usize> {
        let a = side.axis();
        let at = if side.is_max() { self.nn[a] - 1 } else { 0 };
        (0..self.nodes.len()).filter(|&id| self.node_ijk(id)[a] == at).collect()
    }

    /// The element containing a point (clamped to the block) and its local coordinates in
    /// [−1, 1]³, and how far outside the block the point is.
    pub fn locate(&self, x: V3) -> (usize, V3, f64) {
        let mut e = [0usize; 3];
        let mut xi = [0.0; 3];
        let mut out2 = 0.0;
        for a in 0..3 {
            let t = (x[a] - self.corner[a]) / self.h[a];
            let tc = t.clamp(0.0, self.ne[a] as f64);
            out2 += ((t - tc) * self.h[a]).powi(2);
            let ei = (tc.floor() as usize).min(self.ne[a] - 1);
            e[a] = ei;
            xi[a] = (2.0 * (tc - ei as f64) - 1.0).clamp(-1.0, 1.0);
        }
        (e[0] + self.ne[0] * (e[1] + self.ne[1] * e[2]), xi, out2.sqrt())
    }
}

/// Newton iteration outcome.
struct Evaluated {
    r: Vec<f64>,
    k: Option<Skyline>,
    /// The size the residual is judged against.
    scale: f64,
}

/// The accepted or trial state of the structure.
#[derive(Clone, Debug)]
struct State {
    d: Vec<f64>,
    v: Vec<f64>,
    a: Vec<f64>,
    /// The total external load the state is in balance with.
    f: Vec<f64>,
}

/// The finite-element solid.
pub struct Solid {
    pub spec: SolidSpec,
    pub grid: Grid,
    tables: Tables,
    material: Material,
    /// Equation number of each nodal unknown (3 node + component), or FREE when held.
    eq_of: Vec<usize>,
    neq: usize,
    mass: Skyline,
    /// Stiffness at rest (kept for Rayleigh damping) and the damping coefficients C = ra M + rb K₀.
    k0: Option<Skyline>,
    rayleigh: [f64; 2],
    /// Gravity as a force on every unknown.
    body: Vec<f64>,
    scheme: GenAlpha,
    freqs: Vec<f64>,
    tip: V3,
    acc: State,
    trial: Option<State>,
    dt: Option<f64>,
    /// The accepted state has an acceleration in balance with the loads (or nothing has happened).
    started: bool,
    /// Newton iterations of the latest solve.
    pub iterations: usize,
}

impl Solid {
    pub fn new(spec: &SolidSpec) -> Result<Solid, String> {
        if let Some(p) = spec.problem() {
            return Err(p);
        }
        let grid = Grid::new(spec.corner, spec.size, spec.divisions);
        let nnodes = grid.nodes.len();
        let mut held = vec![false; 3 * nnodes];
        for side in &spec.clamped {
            for id in grid.side_nodes(*side) {
                for c in 0..3 {
                    held[3 * id + c] = true;
                }
            }
        }
        if let Some(p) = spec.plane_strain {
            for id in 0..nnodes {
                held[3 * id + p.index()] = true;
            }
        }
        let mut eq_of = vec![FREE; 3 * nnodes];
        let mut neq = 0;
        for (u, h) in held.iter().enumerate() {
            if !h {
                eq_of[u] = neq;
                neq += 1;
            }
        }
        if neq == 0 {
            return Err("every unknown of the solid is held: clamp fewer sides".into());
        }
        // the profile
        let mut first: Vec<usize> = (0..neq).collect();
        for c in &grid.conn {
            let eqs: Vec<usize> = c.iter().flat_map(|&n| (0..3).map(move |k| 3 * n + k)).map(|u| eq_of[u]).filter(|&e| e != FREE).collect();
            if let Some(&mn) = eqs.iter().min() {
                for &e in &eqs {
                    if mn < first[e] {
                        first[e] = mn;
                    }
                }
            }
        }
        let profile = Skyline::from_profile(first);
        let (lambda, mu) = spec.lame();
        let material = Material { lambda, mu, law: spec.material };
        let tables = Tables::new();
        // mass and weight
        let mut mass = profile.zeros_like();
        let mut body = vec![0.0; neq];
        for c in &grid.conn {
            let x0 = Self::coords(&grid, c);
            let m = element::mass(&tables, spec.density, &x0)?;
            for a in 0..NN {
                let rowsum: f64 = (0..NN).map(|b| m[a * NN + b]).sum();
                for comp in 0..3 {
                    let ea = eq_of[3 * c[a] + comp];
                    if ea == FREE {
                        continue;
                    }
                    body[ea] += rowsum * spec.gravity[comp];
                    for b in 0..NN {
                        let eb = eq_of[3 * c[b] + comp];
                        if eb != FREE && ea <= eb {
                            mass.add(ea, eb, m[a * NN + b]);
                        }
                    }
                }
            }
        }
        let tip = Self::tip_of(spec);
        let mut solid = Solid {
            spec: spec.clone(),
            grid,
            tables,
            material,
            eq_of,
            neq,
            mass,
            k0: None,
            rayleigh: [0.0; 2],
            body,
            scheme: GenAlpha::new(spec.rho_inf),
            freqs: vec![],
            tip,
            acc: State { d: vec![0.0; neq], v: vec![0.0; neq], a: vec![0.0; neq], f: vec![0.0; neq] },
            trial: None,
            dt: None,
            started: false,
            iterations: 0,
        };
        // the modes of the structure at rest, when they are cheap to find
        if neq <= 6000 && !spec.clamped.is_empty() {
            let zero = vec![0.0; neq];
            let ev = solid.assemble(&zero, true)?;
            let mut kf = ev.1.ok_or("no stiffness")?;
            let k0 = kf.clone();
            kf.factor()?;
            let w2 = lowest_modes(&kf, &solid.mass, 4.min(neq));
            solid.freqs = w2.iter().map(|l| l.max(0.0).sqrt() / (2.0 * std::f64::consts::PI)).collect();
            if spec.damping_ratio > 0.0 && solid.freqs.len() >= 2 {
                let z = spec.damping_ratio;
                let w1 = 2.0 * std::f64::consts::PI * solid.freqs[0];
                let w2 = solid.freqs.iter().map(|f| 2.0 * std::f64::consts::PI * f).find(|w| *w > 1.0001 * w1).unwrap_or(2.0 * w1);
                solid.rayleigh = [2.0 * z * w1 * w2 / (w1 + w2), 2.0 * z / (w1 + w2)];
                solid.k0 = Some(k0);
            }
        }
        Ok(solid)
    }

    fn coords(grid: &Grid, c: &[usize; NN]) -> [V3; NN] {
        let mut x = [[0.0; 3]; NN];
        for l in 0..NN {
            x[l] = grid.nodes[c[l]];
        }
        x
    }

    /// Default monitor point: the middle of the block's face across from the clamped side (the
    /// tip of a cantilever), or the middle of the block when it is held at several sides or none.
    fn tip_of(spec: &SolidSpec) -> V3 {
        let mut p = [spec.corner[0] + 0.5 * spec.size[0], spec.corner[1] + 0.5 * spec.size[1], spec.corner[2] + 0.5 * spec.size[2]];
        if let [s] = spec.clamped.as_slice() {
            let a = s.axis();
            p[a] = if s.is_max() { spec.corner[a] } else { spec.corner[a] + spec.size[a] };
        }
        p
    }

    /// Number of unknowns (free nodal displacements).
    pub fn n_eq(&self) -> usize {
        self.neq
    }

    fn gather(&self, c: &[usize; NN], d: &[f64]) -> [f64; ND] {
        let mut u = [0.0; ND];
        for l in 0..NN {
            for k in 0..3 {
                let e = self.eq_of[3 * c[l] + k];
                if e != FREE {
                    u[3 * l + k] = d[e];
                }
            }
        }
        u
    }

    /// Internal forces (and the tangent stiffness when asked) at displacements `d`; with the strain energy.
    fn assemble(&self, d: &[f64], tangent: bool) -> Result<(Vec<f64>, Option<Skyline>, f64), String> {
        let mut fint = vec![0.0; self.neq];
        let mut kmat = tangent.then(|| self.mass.zeros_like());
        let mut energy = 0.0;
        let mut f = [0.0; ND];
        let mut k = vec![0.0; if tangent { ND * ND } else { 0 }];
        for c in &self.grid.conn {
            let x0 = Self::coords(&self.grid, c);
            let u = self.gather(c, d);
            energy += element::internal(&self.tables, &self.material, &x0, &u, &mut f, if tangent { Some(&mut k) } else { None })?;
            let eqs: Vec<usize> = (0..ND).map(|r| self.eq_of[3 * c[r / 3] + r % 3]).collect();
            for r in 0..ND {
                let er = eqs[r];
                if er == FREE {
                    continue;
                }
                fint[er] += f[r];
                if let Some(km) = kmat.as_mut() {
                    for cc in 0..ND {
                        let ec = eqs[cc];
                        if ec != FREE && er <= ec {
                            km.add(er, ec, k[r * ND + cc]);
                        }
                    }
                }
            }
        }
        Ok((fint, kmat, energy))
    }

    /// Strain energy of the displacements `d`, J.
    pub fn strain_energy(&self, d: &[f64]) -> Result<f64, String> {
        Ok(self.assemble(d, false)?.2)
    }

    /// Kinetic energy ½ vᵀ M v of velocities `v`, J.
    pub fn kinetic_energy(&self, v: &[f64]) -> f64 {
        0.5 * dot(v, &self.mass.mul(v))
    }

    /// Total mass of the free nodal unknowns' share, kg: 1ᵀ M 1 over one direction.
    pub fn mass_along(&self, dir: usize) -> f64 {
        let ones: Vec<f64> = (0..self.neq).map(|e| if self.component_of(e) == dir { 1.0 } else { 0.0 }).collect();
        dot(&ones, &self.mass.mul(&ones))
    }

    /// The component (0, 1, 2) of equation `e`.
    pub fn component_of(&self, e: usize) -> usize {
        self.eq_of.iter().position(|&q| q == e).map_or(0, |u| u % 3)
    }

    /// The position of a node in the reference configuration, and its equations (x, y, z; None
    /// when held).
    pub fn node_equations(&self, id: usize) -> [Option<usize>; 3] {
        let mut r = [None; 3];
        for k in 0..3 {
            let e = self.eq_of[3 * id + k];
            if e != FREE {
                r[k] = Some(e);
            }
        }
        r
    }

    /// The generalised forces of a uniform traction (N/m²) on a side of the block.
    pub fn side_load(&self, side: SolidSide, traction: V3) -> Vec<f64> {
        let a = side.axis();
        let others: Vec<usize> = (0..3).filter(|&i| i != a).collect();
        let (p, q) = (others[0], others[1]);
        let w1 = [1.0 / 6.0, 4.0 / 6.0, 1.0 / 6.0];
        let mut f = vec![0.0; self.neq];
        let at = if side.is_max() { self.grid.nn[a] - 1 } else { 0 };
        for ip in 0..self.grid.ne[p] {
            for iq in 0..self.grid.ne[q] {
                for lp in 0..3 {
                    for lq in 0..3 {
                        let mut ijk = [0; 3];
                        ijk[a] = at;
                        ijk[p] = 2 * ip + lp;
                        ijk[q] = 2 * iq + lq;
                        let id = self.grid.node_id(ijk);
                        let w = w1[lp] * w1[lq] * self.grid.h[p] * self.grid.h[q];
                        for k in 0..3 {
                            let e = self.eq_of[3 * id + k];
                            if e != FREE {
                                f[e] += w * traction[k];
                            }
                        }
                    }
                }
            }
        }
        f
    }

    /// Newton–Raphson from `d0`. `eval(d, tangent)` gives the residual (and its tangent) at `d`.
    /// Converged when the force imbalance is below the tolerance times the loads, or (where
    /// rounding in a slender structure's stiffness keeps the imbalance above that) when the
    /// energy of the correction, δdᵀ R, is below tol² of the loads times the displacement (the
    /// energy criterion, Bathe 2014, §8.4.4).
    fn newton<F: FnMut(&[f64], bool) -> Result<Evaluated, String>>(&self, d0: &[f64], mut eval: F, what: &str) -> Result<(Vec<f64>, usize), String> {
        let tol = self.spec.newton_tolerance;
        let maxit = self.spec.newton_iterations;
        let mut d = d0.to_vec();
        let mut ev = eval(&d, true)?;
        let mut rn = norm(&ev.r);
        for it in 0..=maxit {
            if !rn.is_finite() {
                return Err(format!("{what}: the force imbalance is not a number (the solid has been deformed beyond what the material law allows)"));
            }
            if rn <= tol * ev.scale.max(1e-300) {
                return Ok((d, it));
            }
            if it == maxit {
                break;
            }
            let mut k = ev.k.take().ok_or("no tangent")?;
            k.factor()?;
            let step = k.solve(&ev.r);
            let energy = dot(&step, &ev.r).abs();
            if energy <= (tol * tol).max(1e-20) * ev.scale * (norm(&d) + norm(&step)) {
                for (x, s) in d.iter_mut().zip(&step) {
                    *x += s;
                }
                return Ok((d, it + 1));
            }
            // take the step, with an energy line search (Matthies & Strang 1979): the
            // component of the new residual along the step, g(η) = δdᵀ R(d + η δd), should have
            // fallen to half of g(0); if not, interpolate for its zero
            let g0 = dot(&step, &ev.r);
            let mut fac = 1.0;
            let mut tries = 0;
            loop {
                let trial: Vec<f64> = d.iter().zip(&step).map(|(x, s)| x + fac * s).collect();
                match eval(&trial, true) {
                    Ok(e2) => {
                        let g = dot(&step, &e2.r);
                        let good = g.is_finite() && (g.abs() <= 0.5 * g0.abs() || g * g0 >= 0.0 || tries >= 5);
                        if good {
                            rn = norm(&e2.r);
                            d = trial;
                            ev = e2;
                            break;
                        }
                        fac *= (g0 / (g0 - g)).clamp(0.1, 0.9);
                    }
                    Err(e) => {
                        if tries >= 5 {
                            return Err(e);
                        }
                        fac *= 0.5;
                    }
                }
                tries += 1;
            }
        }
        Err(format!("{what}: Newton's method did not converge in {maxit} iterations (the force imbalance is {:.1e} of the loads)", rn / ev.scale.max(1e-300)))
    }

    fn eval_static(&self, d: &[f64], f: &[f64], tangent: bool) -> Result<Evaluated, String> {
        let (fint, k, _) = self.assemble(d, tangent)?;
        let r: Vec<f64> = f.iter().zip(&fint).map(|(a, b)| a - b).collect();
        Ok(Evaluated { r, k, scale: norm(f).max(norm(&fint)) })
    }

    /// Static equilibrium for load `f`, from the accepted state in load increments.
    fn solve_static(&mut self, f: &[f64]) -> Result<State, String> {
        let virgin = self.acc.d.iter().all(|x| *x == 0.0) && self.acc.f.iter().all(|x| *x == 0.0);
        let n_inc = if virgin { self.spec.load_steps } else { 1 };
        let mut d = match &self.trial {
            Some(t) if !virgin => t.d.clone(),
            _ => self.acc.d.clone(),
        };
        // a good guess first: the whole change at once from the last trial
        let f0 = self.acc.f.clone();
        let mut iters = 0;
        let whole = if n_inc == 1 { self.newton(&d, |x, t| self.eval_static(x, f, t), "the static solve") } else { Err(String::new()) };
        match whole {
            Ok((x, it)) => {
                d = x;
                iters = it;
            }
            Err(_) => {
                d = self.acc.d.clone();
                let (mut done, mut dl) = (0.0f64, 1.0 / n_inc as f64);
                let mut guard = 0;
                while done < 1.0 - 1e-12 {
                    guard += 1;
                    if guard > 400 || dl < 1e-5 {
                        return Err("the static solve did not converge, even in very small load increments: the load is too large for the structure (it may buckle or be crushed), or the structure is not held in place".into());
                    }
                    let step = dl.min(1.0 - done);
                    let lam = done + step;
                    let ft: Vec<f64> = f0.iter().zip(f).map(|(a, b)| a + lam * (b - a)).collect();
                    match self.newton(&d, |x, t| self.eval_static(x, &ft, t), "the static solve") {
                        Ok((x, it)) => {
                            d = x;
                            iters += it;
                            done = lam;
                            dl = (dl * 1.5).min(1.0);
                        }
                        Err(_) => dl *= 0.5,
                    }
                }
            }
        }
        self.iterations = iters;
        let n = self.neq;
        Ok(State { d, v: vec![0.0; n], a: vec![0.0; n], f: f.to_vec() })
    }

    /// The residual and tangent of the dynamic step to `dn1` (displacement at the end of the step).
    fn eval_dynamic(&self, dn1: &[f64], h: f64, f_new: &[f64], tangent: bool) -> Result<Evaluated, String> {
        let s = self.scheme;
        let n = self.neq;
        let (d, v, a, f_old) = (&self.acc.d, &self.acc.v, &self.acc.a, &self.acc.f);
        let c1 = 1.0 / (s.beta * h * h);
        let a_new: Vec<f64> = (0..n).map(|i| c1 * (dn1[i] - d[i] - h * v[i]) - (1.0 - 2.0 * s.beta) / (2.0 * s.beta) * a[i]).collect();
        let v_new: Vec<f64> = (0..n).map(|i| v[i] + h * ((1.0 - s.gamma) * a[i] + s.gamma * a_new[i])).collect();
        let d_af: Vec<f64> = (0..n).map(|i| (1.0 - s.alpha_f) * dn1[i] + s.alpha_f * d[i]).collect();
        let a_am: Vec<f64> = (0..n).map(|i| (1.0 - s.alpha_m) * a_new[i] + s.alpha_m * a[i]).collect();
        let v_af: Vec<f64> = (0..n).map(|i| (1.0 - s.alpha_f) * v_new[i] + s.alpha_f * v[i]).collect();
        let (fint, kt, _) = self.assemble(&d_af, tangent)?;
        let inertia = self.mass.mul(&a_am);
        let [ra, rb] = self.rayleigh;
        let mut damp = vec![0.0; n];
        if ra != 0.0 || rb != 0.0 {
            let mv = self.mass.mul(&v_af);
            for i in 0..n {
                damp[i] = ra * mv[i];
            }
            if let Some(k0) = &self.k0 {
                let kv = k0.mul(&v_af);
                for i in 0..n {
                    damp[i] += rb * kv[i];
                }
            }
        }
        let mut r = vec![0.0; n];
        let mut fext_norm2 = 0.0;
        for i in 0..n {
            let fe = (1.0 - s.alpha_f) * f_new[i] + s.alpha_f * f_old[i];
            fext_norm2 += fe * fe;
            r[i] = fe - inertia[i] - damp[i] - fint[i];
        }
        let scale = fext_norm2.sqrt().max(norm(&fint)).max(norm(&inertia));
        let k = kt.map(|mut k| {
            k.scale(1.0 - s.alpha_f);
            k.axpy((1.0 - s.alpha_m) * c1 + (1.0 - s.alpha_f) * s.gamma / (s.beta * h) * ra, &self.mass);
            if let Some(k0) = &self.k0 {
                k.axpy((1.0 - s.alpha_f) * s.gamma / (s.beta * h) * rb, k0);
            }
            k
        });
        Ok(Evaluated { r, k, scale })
    }

    /// One generalized-α step of `h` seconds under load `f_new`, from the accepted state.
    fn solve_dynamic(&mut self, h: f64, f_new: &[f64]) -> Result<State, String> {
        let s = self.scheme;
        let n = self.neq;
        let guess: Vec<f64> = match &self.trial {
            Some(t) => t.d.clone(),
            None => (0..n).map(|i| self.acc.d[i] + h * self.acc.v[i] + h * h * (0.5 - s.beta) * self.acc.a[i]).collect(),
        };
        let (d, it) = self.newton(&guess, |x, t| self.eval_dynamic(x, h, f_new, t), "the dynamic solve").or_else(|e| {
            // a second try from the accepted state
            self.newton(&self.acc.d, |x, t| self.eval_dynamic(x, h, f_new, t), "the dynamic solve").map_err(|_| format!("{e}; try a shorter time step or a lower ρ∞"))
        })?;
        self.iterations = it;
        let (dd, v, a) = (&self.acc.d, &self.acc.v, &self.acc.a);
        let c1 = 1.0 / (s.beta * h * h);
        let a_new: Vec<f64> = (0..n).map(|i| c1 * (d[i] - dd[i] - h * v[i]) - (1.0 - 2.0 * s.beta) / (2.0 * s.beta) * a[i]).collect();
        let v_new: Vec<f64> = (0..n).map(|i| v[i] + h * ((1.0 - s.gamma) * a[i] + s.gamma * a_new[i])).collect();
        Ok(State { d, v: v_new, a: a_new, f: f_new.to_vec() })
    }

    /// Start from the displacement `d` at velocity `v` with the loads `f` (generalised forces;
    /// the weight is added), the acceleration in balance: for free vibration and for restarts
    /// from a known state.
    pub fn set_state(&mut self, d: Vec<f64>, v: Vec<f64>, f: Vec<f64>) -> Result<(), String> {
        if d.len() != self.neq || v.len() != self.neq || f.len() != self.neq {
            return Err("the state has the wrong size".into());
        }
        let total: Vec<f64> = f.iter().zip(&self.body).map(|(a, b)| a + b).collect();
        self.acc = State { a: self.acceleration_in_balance(&d, &total)?, d, v, f: total };
        self.started = true;
        self.trial = None;
        Ok(())
    }

    fn acceleration_in_balance(&self, d: &[f64], f: &[f64]) -> Result<Vec<f64>, String> {
        let (fint, _, _) = self.assemble(d, false)?;
        let r: Vec<f64> = f.iter().zip(&fint).map(|(a, b)| a - b).collect();
        let mut m = self.mass.clone();
        m.factor()?;
        Ok(m.solve(&r))
    }

    /// Displacement of the accepted state at point `x` of the reference configuration.
    pub fn displacement_at(&self, x: V3) -> V3 {
        let t = self.transfer_points(&[x], Mapping::Rbf).expect("a point");
        t.displacements(&self.acc.d)[0]
    }

    fn transfer_points(&self, points: &[V3], mapping: Mapping) -> Result<Transfer, String> {
        let tol = 0.5 * self.grid.h.iter().cloned().fold(f64::INFINITY, f64::min);
        let mut rows = Vec::with_capacity(points.len());
        for (i, p) in points.iter().enumerate() {
            let (el, xi, out) = self.grid.locate(*p);
            if out > tol {
                return Err(format!(
                    "point {i} of the wet surface, ({:.4}, {:.4}, {:.4}) m, is {out:.3e} m outside the solid's block: the solid block (corner, size) must coincide with the structure's wetted surfaces",
                    p[0], p[1], p[2]
                ));
            }
            let c = &self.grid.conn[el];
            let mut w = element::shape(xi);
            if mapping == Mapping::Nearest {
                let best = (0..NN).max_by(|&a, &b| w[a].total_cmp(&w[b])).unwrap_or(0);
                w = [0.0; NN];
                w[best] = 1.0;
            }
            let mut row = Vec::with_capacity(3 * NN);
            for l in 0..NN {
                if w[l] == 0.0 {
                    continue;
                }
                for k in 0..3 {
                    let e = self.eq_of[3 * c[l] + k];
                    if e != FREE {
                        let mut v = [0.0; 3];
                        v[k] = w[l];
                        row.push((e, v));
                    }
                }
            }
            rows.push(row);
        }
        Ok(Transfer { n_dof: self.neq, rows })
    }
}

/// The smallest `count` eigenvalues ω² of K φ = ω² M φ by subspace iteration (Bathe 2014,
/// §11.6) with the factored stiffness `kf`.
fn lowest_modes(kf: &Skyline, m: &Skyline, count: usize) -> Vec<f64> {
    let n = kf.n;
    let p = (count + 4).min(n).max(count.min(n));
    let mut seed = 12345u64;
    let mut rnd = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((seed >> 33) as f64 / (1u64 << 31) as f64) - 0.5
    };
    let mut x: Vec<Vec<f64>> = (0..p).map(|_| (0..n).map(|_| rnd()).collect()).collect();
    let mut last = vec![f64::INFINITY; count];
    let mut vals = vec![];
    for _ in 0..60 {
        let mx: Vec<Vec<f64>> = x.iter().map(|v| m.mul(v)).collect();
        let y: Vec<Vec<f64>> = mx.iter().map(|v| kf.solve(v)).collect();
        let my: Vec<Vec<f64>> = y.iter().map(|v| m.mul(v)).collect();
        let mut kr = vec![0.0; p * p];
        let mut mr = vec![0.0; p * p];
        for i in 0..p {
            for j in 0..p {
                kr[i * p + j] = dot(&y[i], &mx[j]);
                mr[i * p + j] = dot(&y[i], &my[j]);
            }
        }
        for i in 0..p {
            for j in i + 1..p {
                let (a, b) = (0.5 * (kr[i * p + j] + kr[j * p + i]), 0.5 * (mr[i * p + j] + mr[j * p + i]));
                kr[i * p + j] = a;
                kr[j * p + i] = a;
                mr[i * p + j] = b;
                mr[j * p + i] = b;
            }
        }
        let Ok((v, q)) = gen_eigen(p, &kr, &mr) else {
            break;
        };
        x = (0..p).map(|j| (0..n).map(|r| (0..p).map(|i| y[i][r] * q[i * p + j]).sum()).collect()).collect();
        vals = v;
        let ok = (0..count.min(vals.len())).all(|i| (vals[i] - last[i]).abs() <= 1e-9 * vals[i].abs());
        let k = count.min(vals.len());
        last[..k].copy_from_slice(&vals[..k]);
        if ok {
            break;
        }
    }
    vals.truncate(count);
    vals
}

impl StructuralSolver for Solid {
    fn name(&self) -> String {
        format!("Solid (finite elements), {} quadratic hexahedra, {}", self.grid.conn.len(), self.spec.material.label())
    }
    fn dofs(&self) -> usize {
        self.neq
    }
    fn transfer(&self, points: &[V3], mapping: Mapping) -> Result<Transfer, String> {
        self.transfer_points(points, mapping)
    }
    fn begin_step(&mut self, dt: Option<f64>) -> Result<(), String> {
        if let Some(h) = dt {
            if !(h.is_finite() && h > 0.0) {
                return Err(format!("the structure's time step must be above zero (got {h})"));
            }
            if !self.started {
                // the weight acts from the start: begin in balance with it (an acceleration, not a jump)
                let body = self.body.clone();
                let d = self.acc.d.clone();
                let v = self.acc.v.clone();
                self.acc.a = self.acceleration_in_balance(&d, &body)?;
                self.acc.f = body;
                self.acc.v = v;
                self.started = true;
            }
        }
        self.dt = dt;
        self.trial = None;
        Ok(())
    }
    fn solve(&mut self, forces: &[f64]) -> Result<Vec<f64>, String> {
        if forces.len() != self.neq {
            return Err(format!("the solid expects {} generalised forces, got {}", self.neq, forces.len()));
        }
        let f: Vec<f64> = forces.iter().zip(&self.body).map(|(a, b)| a + b).collect();
        let st = match self.dt {
            None => self.solve_static(&f)?,
            Some(h) => self.solve_dynamic(h, &f)?,
        };
        if st.d.iter().any(|x| !x.is_finite()) {
            return Err("the structure's displacement is not a number: the loads diverged".into());
        }
        let d = st.d.clone();
        self.trial = Some(st);
        Ok(d)
    }
    fn end_step(&mut self) -> Result<(), String> {
        if let Some(t) = self.trial.take() {
            self.acc = t;
            if self.dt.is_none() {
                self.started = false;
            }
        }
        Ok(())
    }
    fn displacement(&self) -> Vec<f64> {
        self.acc.d.clone()
    }
    fn frequencies(&self) -> Vec<f64> {
        self.freqs.clone()
    }
    fn monitor_point(&self) -> Option<V3> {
        Some(self.tip)
    }
    fn save(&self, w: &mut Writer) {
        w.f64s("d", &self.acc.d);
        w.f64s("v", &self.acc.v);
        w.f64s("a", &self.acc.a);
        w.f64s("f", &self.acc.f);
        w.f64("started", if self.started { 1.0 } else { 0.0 });
    }
    fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        r.f64s_into("d", &mut self.acc.d)?;
        r.f64s_into("v", &mut self.acc.v)?;
        r.f64s_into("a", &mut self.acc.a)?;
        r.f64s_into("f", &mut self.acc.f)?;
        self.started = r.f64("started")? != 0.0;
        self.trial = None;
        Ok(())
    }
}

/// The axis an element of the plane-strain constraint is held along, for messages.
pub fn axis_label(a: SolidAxis) -> &'static str {
    a.label()
}

#[cfg(test)]
mod tests;
