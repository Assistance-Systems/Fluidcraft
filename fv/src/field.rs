//! Cell-centred scalar fields with boundary conditions.

use crate::{FvMesh, PatchKind, V3};
use fluidcraft_mesh::geom::{dot, norm, scale, sub};

/// Boundary condition on one patch.
#[derive(Clone, Debug, PartialEq)]
pub enum Bc {
    /// The boundary face values are given (set them with [`ScalarField::set_patch`]).
    Fixed,
    /// Zero normal gradient.
    ZeroGradient,
    /// A fixed normal gradient (outward), the same on every face of the patch.
    Gradient(f64),
    /// Front and back of a 2D mesh: no flux at all. Set automatically on `Empty` patches.
    Empty,
}

#[derive(Clone, Debug)]
pub struct ScalarField {
    pub name: String,
    /// One value per cell.
    pub cells: Vec<f64>,
    /// One value per boundary face (indexed by `f − n_internal_faces`).
    pub boundary: Vec<f64>,
    /// One condition per patch.
    pub bcs: Vec<Bc>,
    /// Cell values at the previous time level (set by [`ScalarField::store_old`]).
    pub old: Option<Vec<f64>>,
    /// Cell values two time levels back, for BDF2.
    pub old_old: Option<Vec<f64>>,
    /// Boundary faces with a zero normal gradient whatever their patch has, by boundary face (empty where there are
    /// none): the faces of an outlet that are closed to what would flow back in, for the pressure.
    pub shut: Vec<bool>,
    /// Whether the flow carries this quantity. What leaves through a face with a given value then takes its own along: the value is
    /// that of what comes in there, as through an inlet whose flow turns, or on the lee side of a domain with a wind given all
    /// round. Not for the pressure, which is on the face what it is given to be, whichever way the fluid goes.
    pub carried: bool,
}

impl ScalarField {
    /// A uniform field. Patches get `default` unless they are `Empty` (always `Bc::Empty`) or
    /// `Symmetry` (zero gradient for a scalar).
    pub fn uniform(m: &FvMesh, name: &str, value: f64, default: Bc) -> ScalarField {
        let bcs = m
            .mesh
            .patches()
            .iter()
            .map(|p| match p.kind {
                PatchKind::Empty => Bc::Empty,
                PatchKind::Symmetry => Bc::ZeroGradient,
                _ => default.clone(),
            })
            .collect();
        ScalarField {
            name: name.into(),
            cells: vec![value; m.n_cells()],
            boundary: vec![value; m.mesh.n_faces() - m.n_internal()],
            bcs,
            old: None,
            old_old: None,
            shut: Vec::new(),
            carried: false,
        }
    }

    /// [`ScalarField::uniform`] for a quantity that the flow carries ([`ScalarField::carried`]).
    pub fn carried(m: &FvMesh, name: &str, value: f64, default: Bc) -> ScalarField {
        ScalarField { carried: true, ..ScalarField::uniform(m, name, value, default) }
    }

    /// Start a new time step: the current values become the old level and the old level
    /// becomes the one before it.
    pub fn store_old(&mut self) {
        self.old_old = self.old.take();
        self.old = Some(self.cells.clone());
    }

    /// Set the condition on a patch by name. Panics if the patch does not exist.
    pub fn set_bc(&mut self, m: &FvMesh, patch: &str, bc: Bc) {
        let k = m
            .mesh
            .patches()
            .iter()
            .position(|p| p.name == patch)
            .unwrap_or_else(|| panic!("no patch {patch}"));
        self.bcs[k] = bc;
    }

    /// Make a patch `Fixed` with values from a function of the face centre.
    pub fn set_patch(&mut self, m: &FvMesh, patch: &str, value: impl Fn(V3) -> f64) {
        let p = m
            .mesh
            .patch(patch)
            .unwrap_or_else(|| panic!("no patch {patch}"))
            .clone();
        self.set_bc(m, patch, Bc::Fixed);
        let ni = m.n_internal();
        for f in p.faces() {
            self.boundary[f - ni] = value(m.mesh.face_centres()[f]);
        }
    }

    /// Make every non-empty patch `Fixed` with values from a function of the face centre.
    pub fn fix_all(&mut self, m: &FvMesh, value: impl Fn(V3) -> f64) {
        let names: Vec<String> = m
            .mesh
            .patches()
            .iter()
            .filter(|p| p.kind != PatchKind::Empty)
            .map(|p| p.name.clone())
            .collect();
        for n in names {
            self.set_patch(m, &n, &value);
        }
    }

    /// Bring the boundary values of non-fixed patches (and of the faces that are [`ScalarField::shut`]) up to date with
    /// the cell values.
    /// With a cell gradient the extrapolation to the face is second-order accurate. What the flow carries ([`ScalarField::carried`]) keeps less of it
    /// out through an opening where it would leave the cell with little of its own value there (`grad::openings`).
    pub fn update_boundary(&mut self, m: &FvMesh, grad: Option<&[V3]>) {
        let kept = m.kept_along_openings().filter(|_| self.carried && grad.is_some());
        self.extrapolate(m, grad, kept);
    }

    /// The boundary values of [`ScalarField::update_boundary`], where the faces keep `kept` of the gradient along the boundary.
    fn extrapolate(&mut self, m: &FvMesh, grad: Option<&[V3]>, kept: Option<&[f64]>) {
        let ni = m.n_internal();
        let own = m.mesh.owner();
        let sf = m.mesh.face_areas();
        for (k, p) in m.mesh.patches().iter().enumerate() {
            let bc = &self.bcs[k];
            let given = *bc == Bc::Fixed;
            if given && self.shut.is_empty() {
                continue;
            }
            for f in p.faces().filter(|f| !given || self.shut[f - ni]) {
                let c = own[f];
                let n = scale(sf[f], 1.0 / norm(sf[f]));
                let d = m.delta[f];
                let dn = dot(d, n);
                // Tangential part of the owner-to-face vector, corrected with the gradient.
                let tangential = match grad {
                    Some(g) => dot(g[c], sub(d, scale(n, dn))),
                    None => 0.0,
                };
                self.boundary[f - ni] = match bc {
                    Bc::Gradient(gn) => self.cells[c] + tangential + gn * dn,
                    _ => self.cells[c] + kept.map_or(tangential, |k| k[f - ni] * tangential),
                };
            }
        }
    }

    /// [`ScalarField::update_boundary`] for a quantity the flow `flux` carries: what comes in through an opening that gives no
    /// value of its own is like the fluid in the cell it comes into. (Taken out to the face with the gradient, it would bring
    /// in what the cell has more of than its neighbours, or less, and a little more each time round.) `wall` says which faces
    /// are of a wall that holds the fluid: one that moves along itself has a flux there of the size of a rounding, in or out.
    pub fn update_carried(&mut self, m: &FvMesh, grad: &[V3], flux: &[f64], wall: impl Fn(usize) -> bool) {
        self.extrapolate(m, Some(grad), m.kept_along_openings());
        let (ni, own) = (m.n_internal(), m.mesh.owner());
        for f in ni..m.mesh.n_faces() {
            if flux[f] < 0.0 && *self.bc_of(m, f) == Bc::ZeroGradient && !wall(f) {
                self.boundary[f - ni] = self.cells[own[f]];
            }
        }
    }

    /// Value on face `f`: interpolated (internal) or the boundary value.
    pub fn face_value(&self, m: &FvMesh, f: usize) -> f64 {
        let ni = m.n_internal();
        if f < ni {
            let w = m.weight[f];
            w * self.cells[m.mesh.owner()[f]] + (1.0 - w) * self.cells[m.mesh.neighbour()[f]]
        } else {
            self.boundary[f - ni]
        }
    }

    /// The condition that applies to boundary face `f`.
    pub fn bc_of(&self, m: &FvMesh, f: usize) -> &Bc {
        let b = f - m.n_internal();
        if self.shut.get(b) == Some(&true) {
            return &Bc::ZeroGradient;
        }
        &self.bcs[m.face_patch[b]]
    }
}
