// SPDX-License-Identifier: AGPL-3.0-or-later
//! Temperature-dependent properties in the pressure-based solver: the density, viscosity,
//! conductivity, specific heat and gas diffusivities of every cell from its temperature (and
//! composition), worked out at the start of every outer iteration, steady or in time, by the
//! material's laws ([`fluidcraft_case::property_law`], `Material::laws`) or a gas mixture's
//! transport ([`fluidcraft_case::properties::mixture`]).
//!
//! * Density: with the constant density model, a material whose density has a law of the
//!   temperature gets variable density ([`crate::density`], [`density_law`]), its buoyancy
//!   (ρ(T)/ρ_ref − 1) g exact at any density ratio.
//! * Momentum: the laminar viscosity μ(T) on every face, ∇·(μ(∇u + ∇uᵀ)) with the
//!   (∇u)ᵀ·∇μ part as an explicit force; with variable density through the density model's
//!   viscosity, which this model sets.
//! * Energy (the temperature equation per ρ_ref c_p,ref): the conductivity λ(T) on every face;
//!   the specific heat c_p(T) through the sensible enthalpy h(T) = ∫ c_p dT: the transport of
//!   Δ = h/c_p,ref − (T − T°) (time, convection, turbulent diffusion) goes to the right-hand
//!   side and its diagonal times (c_p/c_p,ref − 1) to both sides, so that a converged run
//!   solves ∂(ρh)/∂t + ∇·(ρuh) = ∇·(λ∇T) + … exactly (conduction acts on the temperature).
//!   Reacting runs do this with their own mixture ([`crate::combustion`]).
//! * A gas mixture with mixture transport ([`fluidcraft_case::properties::mixture`]): μ by
//!   Wilke, λ by Mathur–Saxena, c_p = Σ Y_k c_p,k, each gas's diffusivity mixture-averaged,
//!   at a constant Lewis or Schmidt number, or constant; and the enthalpy the gases carry as
//!   they diffuse, −∇·(Σ h_s,k J_k) with J_k = −ρ D_k ∇Y_k and the carrier taking −Σ J_k
//!   (Poinsot & Veynante 2005, §1.1; Kee, Coltrin & Glarborg 2003, §3.6), explicit.
//! * Walls: the wall law of the temperature and the gases (Kader) takes the wall's own
//!   molecular Prandtl or Schmidt number, and the wall shear the wall's viscosity.
//!
//! Turbulent runs keep their turbulent Prandtl and Schmidt numbers; the turbulence models' own
//! equations (k, ω, ε, ν̃ and their wall treatment) keep the laminar viscosity of the reference
//! temperature, while the momentum equation and the wall shear take μ(T).
//!
//! A run whose material has no law (or only `Constant` ones) and no mixture transport builds
//! none of this: it is the constant-property solver, bit for bit. The material's `sutherland`
//! (what the density-based solver takes) does not act here; a law of the viscosity does.
//!
//! Written from the textbooks and papers cited, not from any CFD code.

// Solver errors carry a location and a hint for the user; they are rare, so size does not matter.
#![allow(clippy::result_large_err)]

use crate::field::{Bc, ScalarField};
use crate::grad;
use crate::ops::{self, Convection, TimeScheme};
use crate::scalar::{LinearSource, ScalarKind};
use crate::simple::Simple;
use crate::turbulence::TurbBc;
use fluidcraft_case::field::FieldInfo;
use fluidcraft_case::properties::mixture::{Mixture, Scratch, Transport};
use fluidcraft_case::properties::{self as cp, MixtureTransport, State};
use fluidcraft_case::property_law::{Property, PropertyLaw};
use fluidcraft_case::setup::{Continuum, Material, ThermalProperties};
use fluidcraft_case::solver::SolverError;
use fluidcraft_case::species::{DensityModel, STANDARD_PRESSURE, STANDARD_TEMPERATURE};
use fluidcraft_case::NodePath;
use rayon::prelude::*;

fn err(message: impl Into<String>, node: &str, hint: &str) -> SolverError {
    SolverError { node: Some(NodePath(node.into())), hint: Some(hint.into()), ..SolverError::new(message) }
}

/// What the properties follow (one per run, so the material's size does not matter).
#[derive(Clone, Debug)]
#[allow(clippy::large_enum_variant)]
enum Source {
    /// The laws of one material.
    Laws(Material),
    /// The transport of a gas mixture: its gases, the scalar of every gas but the carrier, each
    /// one's constant diffusivity, and the thermodynamic pressure (Pa).
    Mixture { mix: Mixture, transport: MixtureTransport, gases: Vec<usize>, constant: Vec<f64>, pressure: f64 },
}

/// The property state of a run whose properties follow the temperature.
#[derive(Clone, Debug)]
pub struct Properties {
    source: Source,
    /// The temperature scalar (None: no heat; everything at the reference temperature).
    temperature: Option<usize>,
    t_ref: f64,
    rho_ref: f64,
    /// The specific heat of the temperature equation, J/(kg·K).
    c_ref: f64,
    /// What varies: the viscosity, the conductivity, the specific heat.
    viscosity: bool,
    conductivity: bool,
    specific_heat: bool,
    /// Reactions do the enthalpy's correction themselves.
    reacting: bool,
    /// Dynamic viscosity, conductivity and specific heat in the cells and on the boundary faces.
    pub mu: Vec<f64>,
    pub lambda: Vec<f64>,
    pub cp: Vec<f64>,
    mu_b: Vec<f64>,
    lambda_b: Vec<f64>,
    cp_b: Vec<f64>,
    /// μ/ρ_ref and λ/(ρ_ref c_ref) on every face, m²/s.
    nu_face: Vec<f64>,
    alpha_face: Vec<f64>,
    /// Every gas's diffusivity (not the carrier's) in the cells and on every face, m²/s.
    d_cells: Vec<Vec<f64>>,
    d_face: Vec<Vec<f64>>,
    /// Every gas's sensible enthalpy less the carrier's, J/kg, in the cells and on the
    /// boundary faces.
    h_cells: Vec<Vec<f64>>,
    h_b: Vec<Vec<f64>>,
    /// The (∇u)ᵀ·∇ν force per unit mass of each velocity component in every cell.
    transpose: [Vec<f64>; 3],
}

/// Whether the laws of material `mat` act in physics `phys` (the checks say why not).
fn material_laws(phys: &Continuum, mat: &Material) -> bool {
    mat.laws.any()
        && mat.laws.problem().is_none()
        && phys.equation_of_state.is_constant_density()
        && !phys.free_surface()
        && mat.phase_change.is_none()
        && phys.species.as_ref().is_none_or(|s| s.transport.is_none())
}

/// The dynamic viscosity (Pa·s) of material `mat` at `t` K in physics `phys`, when its viscosity
/// follows a law of the temperature there (None: the constant one applies).
pub fn viscosity_at(phys: &Continuum, mat: &Material, t: f64) -> Option<f64> {
    (material_laws(phys, mat) && phys.energy.is_some() && acts(mat, Property::Viscosity) && mat.non_newtonian.is_none()).then(|| evaluated(mat).viscosity_at_temperature(t))
}

/// Whether property `p` of `mat` has a law other than `Constant`.
fn acts(mat: &Material, p: Property) -> bool {
    mat.laws.law(p).is_some_and(|l| *l != PropertyLaw::Constant)
}

/// The material the laws are worked out with: without a law of the viscosity it keeps its
/// constant viscosity (its `sutherland` is for the density-based solver), so that a law of the
/// conductivity that follows the viscosity takes the viscosity the momentum equation has.
fn evaluated(mat: &Material) -> Material {
    if mat.laws.viscosity.is_some() {
        return mat.clone();
    }
    Material { sutherland: None, ..mat.clone() }
}

/// The variable density of a material whose density follows its law of the temperature, in
/// physics `phys` of constant density with heat (`temperature`: the temperature scalar). None
/// when the density stays constant: no density law, no heat, a non-Newtonian or melting
/// material, a mixture's transport, or overset meshes (which take constant density).
pub fn density_law(m: &crate::FvMesh, phys: &Continuum, mat: &Material, temperature: Option<usize>, overset: bool) -> Option<crate::density::VariableDensity> {
    let t = temperature?;
    if overset || !material_laws(phys, mat) || mat.non_newtonian.is_some() || !acts(mat, Property::Density) {
        return None;
    }
    let law = crate::density::Law::Material { temperature: t, material: Box::new(evaluated(mat)) };
    Some(crate::density::VariableDensity::new(m, law, crate::density::ViscosityLaw::Constant(mat.viscosity), mat.density, phys.gravity))
}

/// The mixture transport of physics `phys`, when it has one.
fn mixture_transport(phys: &Continuum) -> Option<(MixtureTransport, Mixture)> {
    let sp = phys.species.as_ref()?;
    let t = sp.transport?;
    Some((t, Mixture::of(sp)?))
}

/// The thermodynamic pressure of the gas laws, Pa.
fn reference_pressure(phys: &Continuum) -> f64 {
    match phys.density {
        DensityModel::IdealGas { reference_pressure } => reference_pressure,
        _ => STANDARD_PRESSURE,
    }
}

fn reference_temperature(phys: &Continuum) -> f64 {
    phys.energy.as_ref().map_or(STANDARD_TEMPERATURE, |e| e.reference())
}

/// The surroundings' mass fractions of a mixture (the carrier last).
fn surroundings(phys: &Continuum) -> Vec<f64> {
    let sp = phys.species.as_ref().expect("a mixture");
    let mut y: Vec<f64> = sp.components.iter().map(|c| c.initial.clamp(0.0, 1.0)).collect();
    y.push((1.0 - y.iter().sum::<f64>()).max(0.0));
    y
}

/// The material of a run whose properties follow the temperature: its viscosity, conductivity
/// and specific heat at the reference temperature (a mixture's at the surroundings'
/// composition), which become the reference values of the momentum and temperature equations.
/// Unchanged when no law acts.
pub fn reference_material(phys: &Continuum, mat: Material) -> Material {
    let t = reference_temperature(phys);
    if let Some((tr, mix)) = mixture_transport(phys) {
        let y = surroundings(phys);
        let (mut s, mut out) = (Scratch::default(), Transport::default());
        mix.evaluate(t, reference_pressure(phys), mat.density, &y, tr.diffusion, &[], &mut s, &mut out);
        let th = mat.thermal.map(|th| ThermalProperties { specific_heat: out.specific_heat, conductivity: out.conductivity, ..th });
        return Material { viscosity: out.viscosity, thermal: th, ..mat };
    }
    if !material_laws(phys, &mat) {
        return mat;
    }
    let s = State::at(&evaluated(&mat), t);
    let viscosity = if acts(&mat, Property::Viscosity) && mat.non_newtonian.is_none() { s.viscosity } else { mat.viscosity };
    let heat = acts(&mat, Property::Conductivity) || acts(&mat, Property::SpecificHeat);
    let thermal = mat.thermal.map(|th| if heat { ThermalProperties { specific_heat: s.specific_heat, conductivity: s.conductivity, ..th } } else { th });
    // the density law: the reference density is its value at the reference temperature
    let density =
        if acts(&mat, Property::Density) && phys.density == DensityModel::Constant && phys.energy.is_some() && mat.non_newtonian.is_none() { s.density } else { mat.density };
    Material { density, viscosity, thermal, ..mat }
}

/// Build the property state of physics `phys` (material `mat` from [`reference_material`])
/// into `flow`, after its temperature, gases and density model; `reacting`: the run has
/// reactions. Nothing when no law acts.
pub fn build(flow: &mut Simple, phys: &Continuum, mat: &Material, reacting: bool, pnode: &str) -> Result<(), SolverError> {
    let temperature = phys.energy.as_ref().and_then(|_| flow.scalar_index("T"));
    let c_ref = mat.thermal.map_or(1.0, |t| t.specific_heat);
    let (source, viscosity, conductivity, specific_heat) = if let Some((transport, mix)) = mixture_transport(phys) {
        let snode = format!("{pnode}/species/transport");
        let sp = phys.species.as_ref().expect("a mixture");
        let gases = sp
            .components
            .iter()
            .map(|c| flow.scalar_index(&format!("{} mass fraction", c.label())).ok_or_else(|| err(format!("gas {} is not transported", c.label()), &snode, "check the mixture")))
            .collect::<Result<Vec<_>, _>>()?;
        let constant = sp.components.iter().map(|c| c.diffusivity.value).collect();
        (Source::Mixture { mix, transport, gases, constant, pressure: reference_pressure(phys) }, mat.non_newtonian.is_none(), temperature.is_some(), temperature.is_some())
    } else if material_laws(phys, mat) {
        let viscosity = acts(mat, Property::Viscosity) && mat.non_newtonian.is_none();
        // a conductivity that follows the viscosity or the specific heat changes with them
        let conductivity = acts(mat, Property::Conductivity)
            || (viscosity || acts(mat, Property::SpecificHeat)) && matches!(mat.laws.conductivity, Some(PropertyLaw::Prandtl { .. } | PropertyLaw::Eucken { .. }));
        let specific_heat = acts(mat, Property::SpecificHeat);
        // without heat the properties stay at the reference temperature (reference_material);
        // a law of the density alone acts through the density model ([`density_law`])
        if temperature.is_none() || !(viscosity || conductivity || specific_heat) {
            return Ok(());
        }
        (Source::Laws(evaluated(mat)), viscosity, conductivity, specific_heat)
    } else {
        return Ok(());
    };
    let m = &flow.m;
    let n = m.n_cells();
    let nf = m.mesh.n_faces();
    let nb = nf - m.n_internal();
    let ng = match &source {
        Source::Mixture { gases, .. } => gases.len(),
        Source::Laws(_) => 0,
    };
    // variable density: the density model's viscosity is this model's from now on
    if viscosity {
        if let Some(d) = flow.density.as_mut() {
            d.viscosity = crate::density::ViscosityLaw::Given;
        }
    }
    let mut p = Properties {
        source,
        temperature,
        t_ref: reference_temperature(phys),
        rho_ref: mat.density,
        c_ref,
        viscosity,
        conductivity,
        specific_heat,
        reacting,
        mu: vec![mat.viscosity; n],
        lambda: vec![0.0; n],
        cp: vec![c_ref; n],
        mu_b: vec![mat.viscosity; nb],
        lambda_b: vec![0.0; nb],
        cp_b: vec![c_ref; nb],
        nu_face: vec![0.0; nf],
        alpha_face: vec![0.0; nf],
        d_cells: vec![vec![0.0; n]; ng],
        d_face: vec![vec![0.0; nf]; ng],
        h_cells: vec![vec![0.0; n]; ng],
        h_b: vec![vec![0.0; nb]; ng],
        transpose: [vec![0.0; n], vec![0.0; n], vec![0.0; n]],
    };
    p.evaluate(flow);
    p.update_faces(flow);
    p.set_density_viscosity(flow);
    flow.properties = Some(Box::new(p));
    Ok(())
}

impl Properties {
    /// The temperature in the cells and on the boundary faces.
    fn temperatures(&self, flow: &Simple) -> (Vec<f64>, Vec<f64>) {
        match self.temperature {
            Some(i) => (flow.scalars[i].field.cells.clone(), flow.scalars[i].field.boundary.clone()),
            None => (vec![self.t_ref; flow.m.n_cells()], vec![self.t_ref; flow.m.mesh.n_faces() - flow.m.n_internal()]),
        }
    }

    /// Work out the properties of every cell and boundary face.
    fn evaluate(&mut self, flow: &Simple) {
        let (t, tb) = self.temperatures(flow);
        match &self.source {
            Source::Laws(mat) => {
                let cells: Vec<State> = t.par_iter().with_min_len(crate::par::MIN_LEN).map(|&t| State::at(mat, t)).collect();
                let bound: Vec<State> = tb.par_iter().with_min_len(crate::par::MIN_LEN).map(|&t| State::at(mat, t)).collect();
                for (c, s) in cells.iter().enumerate() {
                    self.mu[c] = s.viscosity;
                    self.lambda[c] = s.conductivity;
                    self.cp[c] = s.specific_heat;
                }
                for (b, s) in bound.iter().enumerate() {
                    self.mu_b[b] = s.viscosity;
                    self.lambda_b[b] = s.conductivity;
                    self.cp_b[b] = s.specific_heat;
                }
            }
            Source::Mixture { mix, transport, gases, constant, pressure } => {
                let ng = gases.len();
                let y_at = |c: usize, boundary: bool| -> Vec<f64> {
                    let mut y: Vec<f64> =
                        gases.iter().map(|&s| if boundary { flow.scalars[s].field.boundary[c] } else { flow.scalars[s].field.cells[c] }.clamp(0.0, 1.0)).collect();
                    y.push((1.0 - y.iter().sum::<f64>()).max(0.0));
                    y
                };
                let rho = |c: usize, boundary: bool| -> f64 { self.rho_ref * flow.density.as_ref().map_or(1.0, |d| if boundary { d.boundary[c] } else { d.cells[c] }) };
                let eval = |c: usize, boundary: bool, ws: &mut (Scratch, Transport)| -> (f64, f64, f64, Vec<f64>, Vec<f64>) {
                    let y = y_at(c, boundary);
                    let tc = if boundary { tb[c] } else { t[c] };
                    mix.evaluate(tc, *pressure, rho(c, boundary), &y, transport.diffusion, constant, &mut ws.0, &mut ws.1);
                    let o = &ws.1;
                    let hc = o.enthalpy[ng];
                    (o.viscosity, o.conductivity, o.specific_heat, o.diffusivity[..ng].to_vec(), o.enthalpy[..ng].iter().map(|h| h - hc).collect())
                };
                let n = t.len();
                let cells: Vec<_> = (0..n).into_par_iter().with_min_len(256).map_init(|| (Scratch::default(), Transport::default()), |ws, c| eval(c, false, ws)).collect();
                let bound: Vec<_> = (0..tb.len()).into_par_iter().with_min_len(256).map_init(|| (Scratch::default(), Transport::default()), |ws, b| eval(b, true, ws)).collect();
                for (c, (mu, l, cp, d, h)) in cells.into_iter().enumerate() {
                    self.mu[c] = mu;
                    self.lambda[c] = l;
                    self.cp[c] = cp;
                    for k in 0..ng {
                        self.d_cells[k][c] = d[k];
                        self.h_cells[k][c] = h[k];
                    }
                }
                for (b, (mu, l, cp, _, h)) in bound.into_iter().enumerate() {
                    self.mu_b[b] = mu;
                    self.lambda_b[b] = l;
                    self.cp_b[b] = cp;
                    for (hb, hk) in self.h_b.iter_mut().zip(&h).take(ng) {
                        hb[b] = *hk;
                    }
                }
            }
        }
    }

    /// The face values: μ/ρ_ref, λ/(ρ_ref c_ref) and the gases' diffusivities.
    fn update_faces(&mut self, flow: &Simple) {
        let m = &flow.m;
        let ni = m.n_internal();
        let face = |cells: &[f64], boundary: &[f64]| -> Vec<f64> {
            let mut f = ops::interpolate(m, cells);
            f[ni..].copy_from_slice(boundary);
            f
        };
        let rho = self.rho_ref;
        self.nu_face = face(&self.mu.iter().map(|v| v / rho).collect::<Vec<_>>(), &self.mu_b.iter().map(|v| v / rho).collect::<Vec<_>>());
        let rc = rho * self.c_ref;
        self.alpha_face = face(&self.lambda.iter().map(|v| v / rc).collect::<Vec<_>>(), &self.lambda_b.iter().map(|v| v / rc).collect::<Vec<_>>());
        for k in 0..self.d_cells.len() {
            // on the boundary the owner cell's diffusivity
            self.d_face[k] = ops::interpolate(m, &self.d_cells[k]);
        }
    }

    /// Variable density: the density model's viscosity (μ/ρ_ref) is this model's.
    fn set_density_viscosity(&self, flow: &mut Simple) {
        if !self.viscosity {
            return;
        }
        if let Some(d) = flow.density.as_mut() {
            for (v, mu) in d.mu.iter_mut().zip(&self.mu) {
                *v = mu / self.rho_ref;
            }
            for (v, mu) in d.mu_boundary.iter_mut().zip(&self.mu_b) {
                *v = mu / self.rho_ref;
            }
        }
    }

    /// The (∇u)ᵀ·∇ν force of the varying viscosity.
    fn update_transpose(&mut self, flow: &Simple) {
        let m = &flow.m;
        let ni = m.n_internal();
        let mut field = ScalarField::uniform(m, "nu", 0.0, Bc::ZeroGradient);
        field.cells.iter_mut().zip(&self.mu).for_each(|(v, mu)| *v = mu / self.rho_ref);
        field.boundary.copy_from_slice(&self.nu_face[ni..]);
        let gnu = grad::least_squares(m, &field);
        let gu = crate::periodic::velocity_gradients(m, &flow.u);
        for (i, t) in self.transpose.iter_mut().enumerate() {
            t.par_iter_mut().with_min_len(crate::par::MIN_LEN).enumerate().for_each(|(c, t)| *t = (0..3).map(|j| gu[j][c][i] * gnu[c][j]).sum());
        }
    }

    /// Bring the properties up to date with the temperature and composition: called at the
    /// start of every outer iteration ([`Simple::iterate`]).
    pub(crate) fn update(&mut self, flow: &mut Simple) {
        self.evaluate(flow);
        self.update_faces(flow);
        self.set_density_viscosity(flow);
        if self.viscosity {
            self.update_transpose(flow);
        }
        self.energy(flow);
    }

    /// The momentum equation's face viscosity `nu_f`, built for the constant viscosity `nu`,
    /// with ν replaced face by face by μ(T)/ρ_ref (constant density; variable density takes it
    /// through the density model's viscosity).
    pub(crate) fn momentum_viscosity(&self, nu_f: Vec<f64>, nu: f64, laminar: bool, variable_density: bool) -> Vec<f64> {
        if !self.viscosity || variable_density {
            return nu_f;
        }
        if laminar {
            return self.nu_face.clone();
        }
        nu_f.iter().zip(&self.nu_face).map(|(t, l)| t - nu + l).collect()
    }

    /// Whether the viscosity follows the temperature (or the composition).
    pub(crate) fn varies_viscosity(&self) -> bool {
        self.viscosity
    }

    /// The kinematic viscosity μ/ρ_ref in the cells and on the boundary faces, m²/s (constant
    /// density: what the turbulence models take as the molecular viscosity,
    /// [`crate::local_viscosity`]).
    pub(crate) fn kinematic_viscosity(&self, _m: &crate::FvMesh) -> (Vec<f64>, Vec<f64>) {
        (self.mu.iter().map(|v| v / self.rho_ref).collect(), self.mu_b.iter().map(|v| v / self.rho_ref).collect())
    }

    /// Add the (∇u)ᵀ·∇ν force of velocity component `i` to the momentum matrix `a`.
    pub(crate) fn add_transpose(&self, a: &mut crate::matrix::LduMatrix, i: usize, vol: &[f64]) {
        if !self.viscosity {
            return;
        }
        for (c, s) in a.source.iter_mut().enumerate() {
            *s += vol[c] * self.transpose[i][c];
        }
    }

    /// The viscosity of the momentum flux through wall face `f`: `nuw`, the value for the
    /// constant viscosity `nu`, with ν replaced by the wall's μ(T_w)/ρ_ref.
    pub(crate) fn at_wall(&self, f: usize, nu: f64, nuw: f64) -> f64 {
        if !self.viscosity {
            return nuw;
        }
        nuw - nu + self.nu_face[f]
    }

    /// The laminar diffusivity of scalar `i` on every face, when this model gives it.
    fn laminar_faces(&self, flow: &Simple, i: usize) -> Option<&[f64]> {
        if Some(i) == self.temperature {
            return self.conductivity.then_some(self.alpha_face.as_slice());
        }
        match &self.source {
            Source::Mixture { gases, .. } => gases.iter().position(|&g| g == i).map(|k| self.d_face[k].as_slice()),
            Source::Laws(_) => {
                let _ = flow;
                None
            }
        }
    }

    /// The laminar diffusivity of scalar `i` on boundary face `b`, when this model gives it, and the
    /// viscosity μ/ρ_ref there, m²/s (`nu` when it does not follow the temperature).
    pub(crate) fn at_boundary(&self, flow: &Simple, i: usize, b: usize, nu: f64) -> (Option<f64>, f64) {
        let f = flow.m.n_internal() + b;
        (self.laminar_faces(flow, i).map(|d| d[f]), if self.viscosity { self.nu_face[f] } else { nu })
    }

    /// The same in cell `c`.
    pub(crate) fn in_cell(&self, i: usize, c: usize, nu: f64) -> (Option<f64>, f64) {
        let d = match &self.source {
            _ if Some(i) == self.temperature => self.conductivity.then(|| self.lambda[c] / (self.rho_ref * self.c_ref)),
            Source::Mixture { gases, .. } => gases.iter().position(|&g| g == i).map(|k| self.d_cells[k][c]),
            Source::Laws(_) => None,
        };
        (d, if self.viscosity { self.mu[c] / self.rho_ref } else { nu })
    }

    /// The face diffusivity of scalar `i` with this model's laminar part, as
    /// [`Simple::scalar_face_diffusivity`] builds it for a constant one (None: not this
    /// model's).
    pub(crate) fn face_diffusivity(&self, flow: &Simple, i: usize) -> Option<Vec<f64>> {
        let lam = self.laminar_faces(flow, i)?;
        let m = &flow.m;
        let s = &flow.scalars[i];
        let ni = m.n_internal();
        let mut g = lam.to_vec();
        if let Some(t) = &flow.turbulence {
            let sc = s.spec.turbulent_number;
            let turb = ops::interpolate(m, &t.nut().iter().map(|v| v / sc).collect::<Vec<f64>>());
            g.iter_mut().zip(&turb).for_each(|(g, t)| *g += t);
        }
        for (k, patch) in m.mesh.patches().iter().enumerate() {
            if let Some((h, _)) = s.robin[k] {
                // convection: the wall layer (D_w over the half cell) and the outside (h) in
                // series, as the constant properties have it
                for f in patch.faces() {
                    let dw = flow.boundary_diffusivity(i, f);
                    let dn = flow.face_normal_distance(f);
                    g[f] = dn / (dn / dw.max(1e-300) + 1.0 / h);
                }
            } else if s.flux_in[k].is_some() {
                for f in patch.faces() {
                    g[f] = 1.0;
                }
            } else if flow.kinds[k] == TurbBc::Wall {
                for f in patch.faces() {
                    g[f] = flow.wall_diffusivity(i, f - ni);
                }
            }
        }
        if let Some(vd) = &flow.density {
            for (f, gf) in g.iter_mut().enumerate() {
                if flow.whole_at_boundary(i, f) {
                    continue;
                }
                let r = vd.faces[f];
                *gf = match s.spec.kind {
                    ScalarKind::Temperature => lam[f] + r * (*gf - lam[f]),
                    ScalarKind::Passive => r * *gf,
                };
            }
        }
        Some(g)
    }

    /// The energy equation's sources: the enthalpy's correction for c_p(T) and the enthalpy
    /// the gases carry as they diffuse.
    fn energy(&self, flow: &mut Simple) {
        let Some(ti) = self.temperature else { return };
        let correction = self.specific_heat && !self.reacting;
        let diffusion = matches!(&self.source, Source::Mixture { transport, .. } if transport.enthalpy_flux);
        if !correction && !diffusion {
            return;
        }
        let n = flow.m.n_cells();
        // reactions set the temperature's source afresh every iteration; this model adds to it
        let mut src = match (self.reacting, flow.scalars[ti].linear_source.take()) {
            (true, Some(s)) => s,
            _ => LinearSource { explicit: vec![0.0; n], implicit: vec![0.0; n] },
        };
        let conv = flow.convective_flux().into_owned();
        let flux = match &flow.density {
            Some(d) => d.convective(&flow.flux, &conv),
            None => conv,
        };
        if correction {
            self.enthalpy_correction(flow, ti, &flux, &mut src);
        }
        if diffusion {
            self.diffusion_enthalpy(flow, &mut src);
        }
        flow.scalars[ti].linear_source = Some(src);
    }

    /// Δ = h_s/c_ref − (T − T°) from the temperature and, for a mixture, the mass fractions of
    /// the cells (`old`: 1 the previous time level, 2 the one before; None when there is none).
    fn delta_cells(&self, flow: &Simple, ti: usize, old: usize) -> Option<Vec<f64>> {
        let tf = &flow.scalars[ti].field;
        let t: &Vec<f64> = match old {
            0 => &tf.cells,
            1 => tf.old.as_ref()?,
            _ => tf.old_old.as_ref()?,
        };
        let t0 = cp::T_REFERENCE;
        match &self.source {
            Source::Laws(mat) => Some(t.par_iter().with_min_len(crate::par::MIN_LEN).map(|&t| cp::enthalpy(mat, t) / self.c_ref - (t - t0)).collect()),
            Source::Mixture { mix, gases, .. } => {
                let y: Vec<&Vec<f64>> = gases
                    .iter()
                    .map(|&s| {
                        let f = &flow.scalars[s].field;
                        match old {
                            0 => Some(&f.cells),
                            1 => f.old.as_ref(),
                            _ => f.old_old.as_ref(),
                        }
                    })
                    .collect::<Option<_>>()?;
                Some(
                    (0..t.len())
                        .into_par_iter()
                        .with_min_len(crate::par::MIN_LEN)
                        .map(|c| {
                            let mut rest = 1.0;
                            let mut h = 0.0;
                            for (k, g) in mix.gases[..gases.len()].iter().enumerate() {
                                let yk = y[k][c].clamp(0.0, 1.0);
                                rest -= yk;
                                h += yk * g.enthalpy(t[c]);
                            }
                            h += rest.max(0.0) * mix.gases[gases.len()].enthalpy(t[c]);
                            h / self.c_ref - (t[c] - t0)
                        })
                        .collect(),
                )
            }
        }
    }

    /// Δ on the boundary faces.
    fn delta_boundary(&self, flow: &Simple, ti: usize) -> Vec<f64> {
        let tb = &flow.scalars[ti].field.boundary;
        let t0 = cp::T_REFERENCE;
        match &self.source {
            Source::Laws(mat) => tb.iter().map(|&t| cp::enthalpy(mat, t) / self.c_ref - (t - t0)).collect(),
            Source::Mixture { mix, gases, .. } => (0..tb.len())
                .map(|b| {
                    let mut rest = 1.0;
                    let mut h = 0.0;
                    for (k, &s) in gases.iter().enumerate() {
                        let yk = flow.scalars[s].field.boundary[b].clamp(0.0, 1.0);
                        rest -= yk;
                        h += yk * mix.gases[k].enthalpy(tb[b]);
                    }
                    h += rest.max(0.0) * mix.gases[gases.len()].enthalpy(tb[b]);
                    h / self.c_ref - (tb[b] - t0)
                })
                .collect(),
        }
    }

    /// The specific heat's own share of the energy equation: the transport of
    /// Δ = h_s/c_ref − (T − T°) (time, convection, turbulent diffusion and the density's terms,
    /// as the temperature equation has them) taken to the right-hand side, and its diagonal
    /// times (c_p/c_ref − 1) on both sides.
    fn enthalpy_correction(&self, flow: &Simple, ti: usize, flux: &[f64], src: &mut LinearSource) {
        let m = &flow.m;
        let n = m.n_cells();
        let ni = m.n_internal();
        let s = &flow.scalars[ti];
        let tf = &s.field;
        let cells = self.delta_cells(flow, ti, 0).expect("the current level");
        let field = ScalarField {
            name: "enthalpy correction".into(),
            cells,
            boundary: self.delta_boundary(flow, ti),
            bcs: tf.bcs.clone(),
            old: self.delta_cells(flow, ti, 1),
            old_old: self.delta_cells(flow, ti, 2),
            shut: tf.shut.clone(),
            carried: tf.carried,
        };
        let g = grad::least_squares(m, &field);
        let gl = grad::for_convection(m, &field, &g, Convection::LimitedLinear);
        // turbulent diffusion only (conduction acts on the temperature itself)
        let mut gamma = vec![0.0; m.mesh.n_faces()];
        if let Some(turb) = &flow.turbulence {
            let prt = s.spec.turbulent_number;
            gamma = ops::interpolate(m, &turb.nut().iter().map(|v| v / prt).collect::<Vec<f64>>());
            if let Some(d) = &flow.density {
                gamma.iter_mut().zip(&d.faces).for_each(|(gf, r)| *gf *= r);
            }
            gamma[ni..].iter_mut().for_each(|v| *v = 0.0);
        }
        let mut a = ops::transport_bounded(m, flux, &gamma, &field, &g, &gl, false);
        let scheme = |t: &crate::simple::Transient| if s.first_order_time { TimeScheme::Euler } else { t.scheme };
        let time = flow.transient.as_ref().filter(|_| field.old.is_some()).map(|t| (t.dt, scheme(t)));
        if let Some((dt, sch)) = time {
            let sch = if field.old_old.is_none() { TimeScheme::Euler } else { sch };
            match &flow.motion {
                Some(mm) => a.add(&ops::ddt_moving(m, &field, dt, sch, 1.0, mm.vol_old.as_deref(), mm.vol_old_old.as_deref())),
                None => a.add(&ops::ddt(m, &field, dt, sch, 1.0)),
            }
        }
        if let Some(d) = &flow.density {
            let cont = d.continuity_error(m, flux, time, false);
            d.add_terms(m, &mut a, &field, time, &cont);
        }
        let res = a.residual(m, &field.cells);
        let vol = m.mesh.cell_volumes();
        for c in 0..n {
            src.explicit[c] += res[c] / vol[c];
            let gain = (self.cp[c] / self.c_ref - 1.0).max(0.0) * a.diag[c].max(0.0) / vol[c];
            src.explicit[c] += gain * tf.cells[c];
            src.implicit[c] -= gain;
        }
    }

    /// The enthalpy the gases carry as they diffuse: −∇·(Σ_k (h_k − h_carrier) J_k) over
    /// ρ_ref c_ref, explicit, with the laminar diffusive fluxes of the gases' equations.
    fn diffusion_enthalpy(&self, flow: &Simple, src: &mut LinearSource) {
        let Source::Mixture { gases, .. } = &self.source else { return };
        let m = &flow.m;
        let ni = m.n_internal();
        let nf = m.mesh.n_faces();
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let vol = m.mesh.cell_volumes();
        let mut net = vec![0.0; m.n_cells()];
        for (k, &s) in gases.iter().enumerate() {
            let field = &flow.scalars[s].field;
            // the laminar part of the gas's face diffusivity: ρ D_k/ρ_ref
            let mut lam = self.d_face[k].clone();
            if let Some(d) = &flow.density {
                lam.iter_mut().zip(&d.faces).for_each(|(g, r)| *g *= r);
            }
            // walls carry no gas unless the gas has a value there
            for (p, patch) in m.mesh.patches().iter().enumerate() {
                if flow.kinds[p] == TurbBc::Wall && field.bcs[p] != Bc::Fixed {
                    for f in patch.faces() {
                        lam[f] = 0.0;
                    }
                }
            }
            let g = grad::least_squares(m, field);
            // ρ D_k ∇Y_k·S / ρ_ref: minus the gas's diffusive mass flux out of the owner
            let fl = ops::laplacian_flux(m, &lam, field, Some(&g));
            let hf = {
                let mut h = ops::interpolate(m, &self.h_cells[k]);
                h[ni..].copy_from_slice(&self.h_b[k]);
                h
            };
            for f in 0..nf {
                // the enthalpy flowing out of the owner with the gas: −(h_k − h_c) fl
                let q = hf[f] * fl[f] / self.c_ref;
                net[own[f]] += q;
                if f < ni {
                    net[nb[f]] -= q;
                }
            }
        }
        for (c, q) in net.iter().enumerate() {
            src.explicit[c] += q / vol[c];
        }
    }

    /// The fields this model shows: the viscosity, conductivity, specific heat and Prandtl
    /// number of every cell, and every gas's diffusivity.
    pub fn fields(&self, flow: &Simple) -> Vec<(FieldInfo, Vec<f64>)> {
        let info = |name: String, unit: &str| FieldInfo { name, unit: unit.into(), components: 1 };
        let mut out = vec![(info("Dynamic viscosity".into(), "Pa·s"), self.mu.clone())];
        if self.temperature.is_some() {
            out.push((info("Thermal conductivity".into(), "W/(m·K)"), self.lambda.clone()));
            out.push((info("Specific heat (local)".into(), "J/(kg·K)"), self.cp.clone()));
            out.push((info("Prandtl number".into(), ""), (0..self.mu.len()).map(|c| self.mu[c] * self.cp[c] / self.lambda[c].max(1e-300)).collect()));
        }
        if let Source::Mixture { gases, .. } = &self.source {
            for (k, &s) in gases.iter().enumerate() {
                let label = flow.scalars[s].spec.name.trim_end_matches(" mass fraction").to_string();
                out.push((info(format!("{label} diffusivity"), "m²/s"), self.d_cells[k].clone()));
            }
        }
        out
    }

    /// One line for the run's log.
    pub fn report_line(&self) -> String {
        let span = |v: &[f64]| v.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| (a.min(*x), b.max(*x)));
        let (a, b) = span(&self.mu);
        let mut s = format!("Properties: viscosity {a:.3e}–{b:.3e} Pa·s");
        if self.temperature.is_some() {
            let (c, d) = span(&self.lambda);
            let (e, f) = span(&self.cp);
            s.push_str(&format!(", conductivity {c:.4}–{d:.4} W/(m·K), specific heat {e:.0}–{f:.0} J/(kg·K)"));
        }
        s
    }
}

/// The fields of the property model of `flow`, if it has one.
pub fn fields(flow: &Simple) -> Vec<(FieldInfo, Vec<f64>)> {
    flow.properties.as_deref().map(|p| p.fields(flow)).unwrap_or_default()
}
