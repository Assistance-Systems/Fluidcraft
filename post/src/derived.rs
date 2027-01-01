// SPDX-License-Identifier: AGPL-3.0-or-later
//! Built-in derived fields and the [`Evaluator`] that serves every field by name: the solver's own,
//! the derived fields below, and the case's field functions ([`crate::expr`]).
//!
//! | Field | Unit | What it shows |
//! |---|---|---|
//! | Velocity gradient | 1/s | tensor G[i][j] = ∂u_i/∂x_j; the vortex fields below are made from it |
//! | Vorticity | 1/s | ω = ∇ × u, twice the local spin |
//! | Q-criterion | 1/s² | Q = ½(\|Ω\|² − \|S\|²): positive in vortex cores |
//! | Lambda2 | 1/s² | middle eigenvalue of S² + Ω²: negative in vortex cores |
//! | Helicity | m/s² | u · ω: spin about the flow direction |
//! | Strain rate | 1/s | \|S\| = √(2 S:S) |
//! | Pressure coefficient | | (p − p_ref) / (½ ρ_ref U_ref²) |
//! | Total pressure coefficient | | (p₀ − p_ref) / (½ ρ_ref U_ref²) |
//! | Skin friction coefficient | | τ_w / (½ ρ_ref U_ref²) in the wall cells (a vector) |
//! | Distance from X, Y, Z axis | m | the cell's distance from the axis through the origin |
//! | Step number | | the step the fields are from |
//! | Total pressure | Pa | p + ½ ρ \|u\|² (ρ: the solver's density where it has one, else the reference) |
//! | Cell volume | m³ | |
//! | Cell size | m | side of a cube with the cell's volume (2D meshes: of a square with its area) |
//! | Non-orthogonality, Skewness, Volume change, Aspect ratio | °, – | the mesh's quality per cell ([`fluidcraft_mesh::quality::Metric`]) |
//! | Proudman acoustic power | dB | sound power of the turbulence per volume, re 10⁻¹² W/m³ ([`proudman_power`]) |
//! | Curle surface acoustic power | dB | sound power of a wall per area from the turbulence next to it, re 10⁻¹² W/m² ([`curle_surface_power`]) |
//!
//! S = ½(G + Gᵀ) is the strain-rate tensor and Ω = ½(G − Gᵀ) the rotation tensor; \|A\|² = Σ A_ij².
//! A derived field is offered only when the fields it is made from exist (the vortex fields need
//! "Velocity", the pressure coefficient "Pressure"), and a solver field of the same name wins.
//! Values are computed when first asked for, per zone, and kept by the [`Evaluator`].

use crate::data::{component_of, Field, FieldKind, FieldSet, Values, Zone, ZoneMesh};
use crate::expr::{self, Env, ExprError, Expression};
use crate::grad;
use fluidcraft_case::scene::{Component, FieldFunction, FieldRef};
use fluidcraft_mesh::PatchKind;
use rayon::prelude::*;
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

/// A built-in derived field.
#[derive(Clone, Copy, Debug)]
pub struct Derived {
    pub name: &'static str,
    pub unit: &'static str,
    pub kind: FieldKind,
    /// One plain sentence: what the field shows.
    pub description: &'static str,
    /// The solver fields it is made from; it is offered when all of them exist.
    pub needs: &'static [&'static str],
}

const fn d(name: &'static str, unit: &'static str, kind: FieldKind, description: &'static str, needs: &'static [&'static str]) -> Derived {
    Derived { name, unit, kind, description, needs }
}

const VELOCITY: &[&str] = &["Velocity"];

/// The derived fields, in the order pickers show them.
pub const DERIVED: &[Derived] = &[
    d(
        "Velocity gradient",
        "1/s",
        FieldKind::Tensor,
        "How each velocity component changes along x, y and z (row i, column j: ∂u_i/∂x_j); vorticity, Q-criterion and strain rate are made from it.",
        VELOCITY,
    ),
    d("Vorticity", "1/s", FieldKind::Vector, "How fast and about which axis the fluid spins (twice its spin rate); large in wakes, vortices and boundary layers.", VELOCITY),
    d("Q-criterion", "1/s²", FieldKind::Scalar, "Positive where the fluid spins more than it is stretched: the cores of vortices. Draw an isosurface at a positive value to see them.", VELOCITY),
    d("Lambda2", "1/s²", FieldKind::Scalar, "Negative inside vortex cores (the λ2 criterion); an isosurface at a small negative value shows them, also next to walls where Q is noisy.", VELOCITY),
    d("Helicity", "m/s²", FieldKind::Scalar, "Velocity times vorticity: large where the flow spins about its own direction, as in wing-tip and corkscrew vortices.", VELOCITY),
    d("Strain rate", "1/s", FieldKind::Scalar, "How fast the fluid is stretched and sheared; large in shear layers and next to walls.", VELOCITY),
    d(
        "Pressure coefficient",
        "",
        FieldKind::Scalar,
        "Pressure above the reference pressure (in the density-based solver: the free stream's pressure) divided by the dynamic pressure ½ ρ U² of the reference speed: 1 where an incompressible flow stops against the part, negative where it speeds up.",
        &["Pressure"],
    ),
    d("Total pressure", "Pa", FieldKind::Scalar, "Pressure plus dynamic pressure (p + ½ ρ |u|²): the flow's energy; it drops where energy is lost, as in wakes.", &["Pressure", "Velocity"]),
    d(
        "Total pressure coefficient",
        "",
        FieldKind::Scalar,
        "Total pressure above the reference pressure (in the density-based solver: the free stream's pressure) divided by the dynamic pressure ½ ρ U² of the reference speed: 1 in the undisturbed stream of an incompressible flow, more in a gas (2.44 at Mach 2), and lower where the flow has lost energy (wakes, separation, shocks).",
        &["Pressure", "Velocity"],
    ),
    d(
        "Skin friction coefficient",
        "",
        FieldKind::Vector,
        "The wall shear stress over the dynamic pressure ½ ρ U² of the reference speed, in the cells next to the walls (X, Y and Z components and magnitude): large where the boundary layer is thin and attached, zero or negative in X where the flow separates.",
        &["Wall shear stress"],
    ),
    d("Cell volume", "m³", FieldKind::Scalar, "The volume of each cell of the mesh.", &[]),
    d("Cell size", "m", FieldKind::Scalar, "The side of a cube with the cell's volume (on a 2D mesh one cell thick: of a square with the cell's area).", &[]),
    d(
        "Non-orthogonality",
        "°",
        FieldKind::Scalar,
        "The largest angle between the line joining the cell's centre to a neighbour's and the normal of the face they share: below 70° is good; the mesh check counts the cells above it as bad.",
        &[],
    ),
    d("Skewness", "", FieldKind::Scalar, "How far the centres of the cell's faces lie from the lines joining its centre to its neighbours' (the largest, as a fraction of that line): at most 0.5 is good.", &[]),
    d("Volume change", "", FieldKind::Scalar, "The cell's volume over that of its largest neighbour (at most 1): above 0.01 is good; below it the cell size jumps a hundredfold.", &[]),
    d("Aspect ratio", "", FieldKind::Scalar, "How stretched the cell is: its longest over its shortest distance from its centre to its faces and corners (1.73 for a cube); prism layers reach hundreds to thousands, above 10000 is too much.", &[]),
    d(
        "Proudman acoustic power",
        "dB",
        FieldKind::Scalar,
        "Where the turbulence of a steady RANS run makes broadband noise: sound power per volume, P = α ρ ε M_t⁵ (Proudman 1952, α = 0.1), in dB re 10⁻¹² W/m³. It shows where the noise comes from; it gives no spectrum and no level at a listener.",
        TURBULENCE,
    ),
    d(
        "Curle surface acoustic power",
        "dB",
        FieldKind::Scalar,
        "How much broadband noise a wall gives off from the turbulence next to it (Curle 1955): sound power per wall area in dB re 10⁻¹² W/m². Draw it on the part's surfaces; it shows which walls are loud, not a spectrum.",
        TURBULENCE,
    ),
    d("Distance from X axis", "m", FieldKind::Scalar, "How far each cell is from the line through the origin along X: √(y² + z²). An isosurface at a distance is a cylinder about the X axis.", &[]),
    d("Distance from Y axis", "m", FieldKind::Scalar, "How far each cell is from the line through the origin along Y: √(x² + z²).", &[]),
    d("Distance from Z axis", "m", FieldKind::Scalar, "How far each cell is from the line through the origin along Z: √(x² + y²); the radius of a fan or a rotor about the Z axis.", &[]),
    d("Step number", "", FieldKind::Scalar, "The step (a steady run's iteration) these fields are from, the same in every cell: for field functions that change with the run.", &[]),
    d(
        "Erosion rate",
        "kg/(m² s)",
        FieldKind::Scalar,
        "Mass the wall loses to particle impacts per area and second (the particle model's erosion law), on the wall cells; draw it on the walls. Where it is noisy, track more parcels.",
        &[],
    ),
    d("Wall thinning rate", "mm/year", FieldKind::Scalar, "How fast particle impacts wear the wall away: the erosion rate over the wall's density, in mm per year, on the wall cells.", &[]),
    d("Sauter mean diameter", "m", FieldKind::Scalar, "D32 of the droplets passing through each cell (Σ n d³ / Σ n d², weighted by the time they spend there); empty where no droplet passes.", &[]),
    d("Evaporation rate", "kg/(m³ s)", FieldKind::Scalar, "Vapour the evaporating droplets give off per volume and second in each cell.", &[]),
    d(
        "Particle volume fraction",
        "",
        FieldKind::Scalar,
        "The share of each cell's volume the DEM's spheres take up, each counted whole in the cell of its centre (what the drag's voidage correction uses), at the end of the run; empty where there are none.",
        &[],
    ),
];

/// The derived fields made from a run's particle results, and whether `set` has what each needs.
const PARTICLE_FIELDS: [&str; 5] = ["Erosion rate", "Wall thinning rate", "Sauter mean diameter", "Evaporation rate", "Particle volume fraction"];

fn has_particle_data(set: &FieldSet, name: &str) -> bool {
    let p = set.particles.as_deref();
    match name {
        "Erosion rate" | "Wall thinning rate" => p.is_some_and(|p| p.erosion.is_some()),
        "Sauter mean diameter" | "Evaporation rate" => p.is_some_and(|p| p.droplets.is_some()),
        "Particle volume fraction" => p.is_some_and(|p| p.dem.as_ref().is_some_and(|d| !d.solids.is_empty())),
        _ => true,
    }
}

const TURBULENCE: &[&str] = &["Turbulent kinetic energy", "Turbulent dissipation rate"];

/// α_ε of Proudman's acoustic power with M_t = √(2k)/c₀: 0.1. Direct simulations of decaying
/// isotropic turbulence (Sarkar & Hussaini 1993, "Computation of the sound generated by isotropic
/// turbulence", ICASE Report 93-74) gave Proudman's constant a ≈ 1.6–3.5 with M = u′/c₀,
/// u′ = √(2k/3): α_ε = a / 3^{5/2} ≈ 0.1–0.22, of which 0.1 is the low end. Lilley (1994, "The
/// radiated noise from isotropic turbulence", Theoret. Comput. Fluid Dyn. 6, 281–301,
/// doi:10.1007/BF00311842) revisited Proudman's theory and its constant.
pub const PROUDMAN_ALPHA: f64 = 0.1;
/// C_μ of the turbulence length scale ℓ = C_μ^¾ k^{3/2} / ε.
pub const C_MU: f64 = 0.09;
/// Reference power of the acoustic power levels: 10⁻¹² W (per m³ or m²).
pub const POWER_REF: f64 = 1e-12;

/// Speed of sound of the fluid of a solution, m/s, from its reference density: water at 20 °C in
/// a liquid (above 100 kg/m³), air at 15 °C in a gas.
pub fn sound_speed(reference_density: f64) -> f64 {
    if reference_density > 100.0 {
        fluidcraft_case::acoustics::WATER_SOUND_SPEED
    } else {
        fluidcraft_case::acoustics::AIR_SOUND_SPEED
    }
}

/// Acoustic power per volume of isotropic turbulence, W/m³ (Proudman 1952, Proc. R. Soc. Lond. A
/// 214, 119–132, "The generation of noise by isotropic turbulence"): P = α_ε ρ₀ ε M_t⁵ with the
/// turbulence Mach number M_t = √(2k) / c₀ (Sarkar & Hussaini 1993). 0 where k or ε is not
/// positive.
pub fn proudman_power(k: f64, eps: f64, rho0: f64, c0: f64) -> f64 {
    if !(k > 0.0 && eps > 0.0 && c0 > 0.0) {
        return 0.0;
    }
    let mt = (2.0 * k).sqrt() / c0;
    PROUDMAN_ALPHA * rho0 * eps * mt.powi(5)
}

/// Acoustic power per wall area from the turbulence next to the wall, W/m² (Curle 1955, Proc.
/// R. Soc. Lond. A 231, 505–514): I = A_c ⟨(∂p/∂t)²⟩ / (12 π ρ₀ c₀³) for a wall patch whose
/// pressure is correlated over A_c. Closed with the turbulence next to the wall: the pressure
/// changes at ∂p/∂t ≈ ρ₀ ε (a pressure ρ₀ u² over a time ℓ / u, u³ / ℓ ≈ ε) and A_c = ℓ² with
/// ℓ = C_μ^¾ k^{3/2} / ε. An order-of-magnitude estimate: it ranks the walls, it gives no level
/// at a listener. 0 where k or ε is not positive.
pub fn curle_surface_power(k: f64, eps: f64, rho0: f64, c0: f64) -> f64 {
    if !(k > 0.0 && eps > 0.0 && c0 > 0.0 && rho0 > 0.0) {
        return 0.0;
    }
    let l = C_MU.powf(0.75) * k.powf(1.5) / eps;
    l * l * (rho0 * eps).powi(2) / (12.0 * std::f64::consts::PI * rho0 * c0.powi(3))
}

/// A power as a level in dB re [`POWER_REF`]; NaN (not drawn) where there is none.
pub fn power_level(p: f64) -> f64 {
    if p > 0.0 {
        10.0 * (p / POWER_REF).log10()
    } else {
        f64::NAN
    }
}

/// Plain descriptions of fields solvers give.
const SOLVER_FIELDS: &[(&str, &str)] = &[
    ("Velocity", "How fast and in which direction the fluid moves."),
    ("Pressure", "Pressure above the reference pressure (gauge pressure)."),
    ("Absolute pressure", "The pressure measured from vacuum: the gauge pressure plus the reference pressure. The density-based solver, the pressure-based solver with an ideal gas and cavitation runs give it."),
    (
        "Total pressure",
        "The pressure the gas reaches when it is brought to rest without losses: the absolute pressure times the isentropic total pressure ratio of the cell's Mach number, minus the reference pressure (gauge, like Pressure); it drops across a shock. The density-based solver and the pressure-based solver with an ideal gas give it.",
    ),
    (
        "Absolute total pressure",
        "The total pressure measured from vacuum: the absolute pressure times the isentropic total pressure ratio of the cell's Mach number; it drops across a shock. The density-based solver and the pressure-based solver with an ideal gas give it.",
    ),
    ("Eddy viscosity ratio", "How much the turbulence model thickens the fluid: the eddy viscosity divided by the fluid's own viscosity."),
    ("Water fraction", "How much of each cell is water: 1 water, 0 air, 0.5 on the water surface."),
    ("Liquid fraction", "How much of each cell is molten: 1 liquid, 0 solid, in between in the mushy zone; 0.5 marks the melt front."),
    ("Solid fraction", "How much of each cell is solid: 1 minus the liquid fraction."),
    ("Density", "Mass per volume of the fluid in each cell."),
    (
        "Wall shear stress",
        "The tangential force per wall area the fluid puts on the wall (X, Y and Z components and magnitude, in Pa), on the wall faces and in the cells next to them.",
    ),
    ("Pressure without hydrostatics", "Pressure without the weight of the fluid above (p − ρ g h): the part that drives the flow."),
    ("Dispersed volume fraction", "How much of each cell the bubbles, grains or drops fill: 0 none, up to the packing limit. Its volume integral is the volume they take up."),
    ("Slip velocity", "How fast the dispersed phase moves through the fluid around it: its terminal velocity under gravity and the flow's acceleration, slowed by the crowd."),
    ("Dispersed phase velocity", "The velocity of the bubbles, grains or drops: the mixture's velocity plus their drift."),
    ("Mixture density", "The density of fluid and dispersed phase together, α ρ_d + (1 − α) ρ_c."),
    ("Mixture viscosity", "The viscosity of the mixture, which rises with the dispersed fraction towards the packing limit."),
];

/// Where a field comes from.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Origin {
    /// Computed by the solver.
    Solver,
    /// Built into FluidCraft and computed from the solver's fields when drawn ([`DERIVED`]).
    Derived,
    /// A field function of the case.
    Function,
}

impl Origin {
    pub fn label(self) -> &'static str {
        match self {
            Origin::Solver => "Solver",
            Origin::Derived => "Derived field",
            Origin::Function => "Field function",
        }
    }
}

/// A field a picker can offer.
#[derive(Clone, Debug, PartialEq)]
pub struct FieldInfo {
    pub name: String,
    /// SI unit, "" for ratios and coefficients. A field function's is the one written on it, else
    /// the one that follows from its expression ([`Expression::unit`]); there "" may be not known.
    pub unit: String,
    pub kind: FieldKind,
    pub origin: Origin,
    /// One plain sentence: what the field shows.
    pub description: String,
    /// Why the field cannot be drawn (a mistake in a field function, field functions that use each
    /// other in a loop, a name another field has already); None when it can.
    pub error: Option<String>,
}

impl FieldInfo {
    /// The components a picker offers for it.
    pub fn components(&self) -> &'static [Component] {
        self.kind.picker_components()
    }
}

/// Values of every field of a [`FieldSet`] by name: solver fields, derived fields and the case's
/// field functions, computed per zone when first asked for and kept. It is cheap to make: the field
/// functions are parsed and checked, nothing is computed. Make a new one for a new snapshot.
/// The case's parameters may come with the field functions ([`expr::parameter`]): expressions
/// read them as numbers.
pub struct Evaluator<'a> {
    set: &'a FieldSet,
    functions: Vec<FieldFunction>,
    parameters: Vec<expr::Parameter>,
    /// The case's frames, which expressions name in quotes.
    frames: Vec<fluidcraft_case::setup::Frame>,
    /// Per field function: its parsed expression, or why it cannot be evaluated.
    compiled: Vec<Result<Expression, String>>,
    /// Per field function: what is wrong with the unit written on it ([`expr::unit_note`]).
    unit_notes: Vec<Option<(String, String)>>,
    catalog: Vec<FieldInfo>,
    /// Computed fields by zone and name. The lock is never held while computing: two threads may
    /// compute the same field, one result is kept.
    cache: Mutex<HashMap<(usize, String), Field>>,
}

/// The components of every vector field in each frame, as field functions the pickers list:
/// "Velocity: radial in Propeller", "tangential" and "axial" for a cylindrical frame, "X", "Y"
/// and "Z" for a Cartesian one. The lab frame needs none (the fields' own components).
fn frame_components(catalog: &[FieldInfo], frames: &[fluidcraft_case::setup::Frame]) -> Vec<FieldFunction> {
    use fluidcraft_case::setup::FrameKind;
    let mut out = vec![];
    for fr in frames {
        for info in catalog.iter().filter(|i| i.kind == FieldKind::Vector && i.error.is_none()) {
            let v = expr::reference(&info.name);
            let parts: [(&str, String); 3] = match fr.kind {
                FrameKind::Cylindrical => [
                    ("radial", format!("radial({v}, \"{}\")", fr.name)),
                    ("tangential", format!("tangential({v}, \"{}\")", fr.name)),
                    ("axial", format!("axial({v}, \"{}\")", fr.name)),
                ],
                FrameKind::Cartesian => {
                    [("X", format!("in_frame({v}, \"{}\")[0]", fr.name)), ("Y", format!("in_frame({v}, \"{}\")[1]", fr.name)), ("Z", format!("in_frame({v}, \"{}\")[2]", fr.name))]
                }
            };
            for (what, expression) in parts {
                out.push(FieldFunction { name: format!("{}: {what} in {}", info.name, fr.name), expression, unit: info.unit.clone() });
            }
        }
    }
    out
}

/// Cache keys of values that are not fields themselves; no field name starts with a NUL.
const GRAD: &str = "\0grad ";
const CENTRES: &str = "\0centres";

impl<'a> Evaluator<'a> {
    pub fn new(set: &'a FieldSet, functions: &[FieldFunction]) -> Evaluator<'a> {
        let (functions, parameters) = expr::split_parameters(functions);
        let (mut functions, frames) = expr::split_frames(&functions);
        let mut catalog = base_catalog(set);
        // the components of the vector fields in each frame, offered like field functions
        functions.extend(frame_components(&catalog, &frames));
        let checked = expr::compile_all(&functions, &catalog, &parameters, &frames);
        let mut compiled = Vec::with_capacity(functions.len());
        let mut infos: Vec<FieldInfo> = vec![];
        for (f, expr::Compiled { result: r, unit }) in functions.iter().zip(checked) {
            let clash = if catalog.iter().any(|i| i.name == f.name) {
                Some(format!("a field called \"{}\" exists already; give the field function another name", f.name))
            } else if infos.iter().any(|i| i.name == f.name) {
                Some(format!("another field function is called \"{}\"", f.name))
            } else if f.name.trim().is_empty() {
                Some("the field function has no name".to_string())
            } else {
                None
            };
            let (kind, error) = match (&r, clash) {
                (_, Some(e)) => (FieldKind::Scalar, Some(e)),
                (Ok((_, k)), None) => (*k, None),
                (Err(e), None) => (FieldKind::Scalar, Some(e.to_string())),
            };
            compiled.push(match (r, &error) {
                (Ok((e, _)), None) => Ok(e),
                _ => Err(error.clone().unwrap_or_default()),
            });
            let description = format!("Field function: {}", f.expression.trim());
            infos.push(FieldInfo { name: f.name.clone(), unit, kind, origin: Origin::Function, description, error });
        }
        let base = catalog.len();
        catalog.extend(infos);
        // a unit written on a function that its expression does not give: said where it is listed
        let unit_notes: Vec<Option<(String, String)>> =
            functions.iter().zip(&compiled).map(|(f, c)| expr::unit_note(&f.unit, c.as_ref().ok().and_then(|e| e.unit(&catalog)).as_deref())).collect();
        for (info, note) in catalog[base..].iter_mut().zip(&unit_notes) {
            if let Some((m, _)) = note {
                info.description = format!("{} ({m})", info.description);
            }
        }
        Evaluator { set, functions, parameters, frames, compiled, unit_notes, catalog, cache: Mutex::new(HashMap::new()) }
    }

    /// What is wrong with the unit written on field function `name`, when its expression gives a
    /// unit of another kind or size: what to say, and the unit to write instead
    /// ([`expr::unit_note`]).
    pub fn unit_note(&self, name: &str) -> Option<&(String, String)> {
        let i = self.functions.iter().position(|f| f.name == name)?;
        self.unit_notes[i].as_ref()
    }

    pub fn set(&self) -> &'a FieldSet {
        self.set
    }

    /// Every field that can be drawn: the solver's first, then the derived ones, then the field
    /// functions. Field functions with a mistake are listed with their [`FieldInfo::error`].
    pub fn catalog(&self) -> Vec<FieldInfo> {
        self.catalog.clone()
    }

    /// The catalog entry of `name`.
    pub fn info(&self, name: &str) -> Option<&FieldInfo> {
        self.catalog.iter().find(|i| i.name == name)
    }

    /// Check an expression against the fields of this solution, e.g. while the user types it.
    pub fn check(&self, expression: &str) -> Result<FieldKind, ExprError> {
        expr::check_with_frames(expression, &self.catalog, &self.parameters, &self.frames)
    }

    /// All values of field `name` in `zone`: `kind.components()` per cell.
    pub fn field(&self, zone: usize, name: &str) -> Result<Field, String> {
        let z = self.zone(zone)?;
        let Some(info) = self.info(name) else {
            let names: Vec<&str> = self.catalog.iter().map(|i| i.name.as_str()).collect();
            return Err(match expr::suggest(name, &names) {
                Some(s) => format!("no field \"{name}\" in this solution; did you mean \"{s}\"?"),
                None => format!("no field \"{name}\" in this solution"),
            });
        };
        match info.origin {
            Origin::Solver => z.field(name).cloned().ok_or_else(|| format!("zone \"{}\" has no field \"{name}\"", z.name)),
            Origin::Derived => self.cached(zone, name, || self.derive(zone, name)),
            Origin::Function => {
                let i = self.functions.iter().position(|f| f.name == name).expect("listed functions exist");
                match &self.compiled[i] {
                    Err(e) => Err(format!("field function \"{name}\" cannot be computed: {e}")),
                    Ok(e) => self.cached(zone, name, || {
                        let col = e.eval(&ZoneEnv { ev: self, zone })?;
                        Ok(Field { name: name.to_string(), unit: info.unit.clone(), kind: col.kind(), values: col.into_values(z.n_cells()) })
                    }),
                }
            }
        }
    }

    /// The values of an expression in `zone`, e.g. one the user is trying out before naming it. Its
    /// unit is the one that follows from it ([`Expression::unit`]), else none.
    pub fn evaluate(&self, zone: usize, expression: &str) -> Result<Field, String> {
        let z = self.zone(zone)?;
        let e = Expression::parse(expression).map_err(|e| e.to_string())?.with_parameters(&self.parameters, &|n| self.info(n).is_some()).with_frames(&self.frames);
        e.check(&self.catalog).map_err(|e| e.to_string())?;
        let col = e.eval(&ZoneEnv { ev: self, zone })?;
        let unit = e.unit(&self.catalog).unwrap_or_default();
        Ok(Field { name: expression.trim().to_string(), unit, kind: col.kind(), values: col.into_values(z.n_cells()) })
    }

    /// The gradient of field `name` (a scalar or a vector) in `zone`, kept for reuse.
    pub fn gradient(&self, zone: usize, name: &str) -> Result<Field, String> {
        let key = format!("{GRAD}{name}");
        self.cached(zone, &key, || {
            let f = self.field(zone, name)?;
            let kind = match f.kind {
                FieldKind::Scalar => FieldKind::Vector,
                FieldKind::Vector => FieldKind::Tensor,
                FieldKind::Tensor => return Err(format!("\"{name}\" is a tensor; FluidCraft takes gradients of numbers and vectors")),
            };
            let values = grad::gradient(self.zone(zone)?, &f.values, f.kind.components());
            // a field function without a unit: not known, so neither is that of its gradient
            let unknown = f.unit.is_empty() && self.info(name).is_some_and(|i| i.origin == Origin::Function);
            let unit = if unknown { String::new() } else { expr::per_metre(&f.unit) };
            Ok(Field { name: format!("Gradient of {name}"), unit, kind, values: Arc::new(values) })
        })
    }

    fn zone(&self, zone: usize) -> Result<&'a Zone, String> {
        self.set.zones.get(zone).ok_or_else(|| format!("there is no zone {zone}"))
    }

    fn cached(&self, zone: usize, key: &str, make: impl FnOnce() -> Result<Field, String>) -> Result<Field, String> {
        if let Some(f) = self.lock().get(&(zone, key.to_string())) {
            return Ok(f.clone());
        }
        let f = make()?;
        Ok(self.lock().entry((zone, key.to_string())).or_insert(f).clone())
    }

    fn lock(&self) -> std::sync::MutexGuard<'_, HashMap<(usize, String), Field>> {
        self.cache.lock().unwrap_or_else(|e| e.into_inner())
    }

    /// Cell centres in the global frame, 3 per cell.
    fn centres(&self, zone: usize) -> Result<Field, String> {
        self.cached(zone, CENTRES, || {
            let z = self.zone(zone)?;
            let v: Vec<f64> = (0..z.n_cells()).into_par_iter().with_min_len(4096).flat_map_iter(|c| z.transform.apply(z.mesh.cell_centre(c))).collect();
            Ok(Field::new("Position", "m", FieldKind::Vector, v))
        })
    }

    /// A solver field the derived field `of` is made from.
    fn input(&self, z: &'a Zone, name: &str, kind: FieldKind, of: &str) -> Result<&'a Field, String> {
        match z.field(name) {
            Some(f) if f.kind == kind => Ok(f),
            Some(_) => Err(format!("\"{of}\" needs \"{name}\" as a {}", kind_word(kind))),
            None => Err(format!("\"{of}\" needs \"{name}\", which zone \"{}\" does not have", z.name)),
        }
    }

    /// One value per cell from the velocity gradient: from the kept tensor when it has been
    /// computed, otherwise straight from the velocity without keeping the tensor.
    fn each_velocity_gradient(&self, zone: usize, of: &str, out_n: usize, f: impl Fn(usize, &[f64], &mut [f64]) + Sync) -> Result<Vec<f64>, String> {
        let z = self.zone(zone)?;
        let u = self.input(z, "Velocity", FieldKind::Vector, of)?;
        let kept = self.lock().get(&(zone, format!("{GRAD}Velocity"))).cloned();
        if let Some(g) = kept {
            let mut out = vec![f64::NAN; z.n_cells() * out_n];
            out.par_chunks_mut(out_n).enumerate().with_min_len(1024).for_each(|(c, o)| {
                if z.drawn(c) {
                    f(c, g.cell(c), o)
                }
            });
            return Ok(out);
        }
        Ok(grad::map_gradient(z, &u.values, 3, out_n, f))
    }

    fn derive(&self, zone: usize, name: &str) -> Result<Field, String> {
        let z = self.zone(zone)?;
        let d = DERIVED.iter().find(|d| d.name == name).ok_or_else(|| format!("\"{name}\" is not a derived field"))?;
        let r = self.set.reference;
        let values = match name {
            "Velocity gradient" => {
                self.input(z, "Velocity", FieldKind::Vector, name)?;
                return Ok(Field { name: name.into(), ..self.gradient(zone, "Velocity")? });
            }
            "Vorticity" => self.each_velocity_gradient(zone, name, 3, |_, g, o| o.copy_from_slice(&vorticity(g)))?,
            "Q-criterion" => self.each_velocity_gradient(zone, name, 1, |_, g, o| o[0] = q_criterion(g))?,
            "Lambda2" => self.each_velocity_gradient(zone, name, 1, |_, g, o| o[0] = lambda2(g))?,
            "Strain rate" => self.each_velocity_gradient(zone, name, 1, |_, g, o| o[0] = strain_rate(g))?,
            "Helicity" => {
                let u = &self.input(z, "Velocity", FieldKind::Vector, name)?.values;
                self.each_velocity_gradient(zone, name, 1, |c, g, o| {
                    let w = vorticity(g);
                    o[0] = u[3 * c] * w[0] + u[3 * c + 1] * w[1] + u[3 * c + 2] * w[2];
                })?
            }
            "Pressure coefficient" => {
                let p = self.input(z, "Pressure", FieldKind::Scalar, name)?;
                let q = 0.5 * r.density * r.speed * r.speed;
                if !(q > 0.0 && q.is_finite()) {
                    return Err("the pressure coefficient needs a reference density and speed above zero (Reference values)".into());
                }
                p.values.par_iter().with_min_len(4096).map(|p| (p - r.pressure) / q).collect()
            }
            "Total pressure coefficient" => {
                let q = 0.5 * r.density * r.speed * r.speed;
                if !(q > 0.0 && q.is_finite()) {
                    return Err("the total pressure coefficient needs a reference density and speed above zero (Reference values)".into());
                }
                let total = self.field(zone, "Total pressure")?;
                total.values.par_iter().with_min_len(4096).map(|p| (p - r.pressure) / q).collect()
            }
            "Skin friction coefficient" => {
                let tau = self.input(z, "Wall shear stress", FieldKind::Vector, name)?;
                let q = 0.5 * r.density * r.speed * r.speed;
                if !(q > 0.0 && q.is_finite()) {
                    return Err("the skin friction coefficient needs a reference density and speed above zero (Reference values)".into());
                }
                tau.values.par_iter().with_min_len(4096).map(|t| t / q).collect()
            }
            "Distance from X axis" | "Distance from Y axis" | "Distance from Z axis" => {
                let axis = match name {
                    "Distance from X axis" => 0,
                    "Distance from Y axis" => 1,
                    _ => 2,
                };
                let at = self.centres(zone)?;
                (0..z.n_cells())
                    .into_par_iter()
                    .with_min_len(4096)
                    .map(|c| {
                        let p = at.cell(c);
                        (0..3).filter(|&k| k != axis).map(|k| p[k] * p[k]).sum::<f64>().sqrt()
                    })
                    .collect()
            }
            "Step number" => vec![self.set.step as f64; z.n_cells()],
            "Total pressure" => {
                let p = self.input(z, "Pressure", FieldKind::Scalar, name)?;
                let u = self.input(z, "Velocity", FieldKind::Vector, name)?;
                let rho = z.field("Density").filter(|f| f.kind == FieldKind::Scalar);
                (0..z.n_cells())
                    .into_par_iter()
                    .with_min_len(4096)
                    .map(|c| {
                        let v = u.cell(c);
                        let density = rho.map_or(r.density, |f| f.values[c]);
                        p.values[c] + 0.5 * density * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
                    })
                    .collect()
            }
            "Proudman acoustic power" | "Curle surface acoustic power" => {
                let k = self.input(z, "Turbulent kinetic energy", FieldKind::Scalar, name)?;
                let e = self.input(z, "Turbulent dissipation rate", FieldKind::Scalar, name)?;
                let rho = z.field("Density").filter(|f| f.kind == FieldKind::Scalar);
                let c0 = sound_speed(r.density);
                let power = if name == "Proudman acoustic power" { proudman_power } else { curle_surface_power };
                (0..z.n_cells()).into_par_iter().with_min_len(4096).map(|c| power_level(power(k.values[c], e.values[c], rho.map_or(r.density, |f| f.values[c]), c0))).collect()
            }
            "Cell volume" => match &z.mesh {
                ZoneMesh::Lattice { spacing, .. } => vec![spacing.powi(3); z.n_cells()],
                ZoneMesh::Poly(m) => m.cell_volumes().to_vec(),
            },
            "Non-orthogonality" | "Skewness" | "Volume change" | "Aspect ratio" => {
                let metric = fluidcraft_mesh::quality::Metric::from_name(name).ok_or_else(|| format!("\"{name}\" is not a mesh quality"))?;
                match &z.mesh {
                    // a lattice's cells are cubes of one size
                    ZoneMesh::Lattice { .. } => {
                        let v = match metric {
                            fluidcraft_mesh::quality::Metric::VolumeChange => 1.0,
                            fluidcraft_mesh::quality::Metric::AspectRatio => 3f64.sqrt(),
                            _ => 0.0,
                        };
                        vec![v; z.n_cells()]
                    }
                    ZoneMesh::Poly(m) => fluidcraft_mesh::quality::cell_values(m, metric),
                }
            }
            "Cell size" => match &z.mesh {
                ZoneMesh::Lattice { spacing, .. } => vec![*spacing; z.n_cells()],
                ZoneMesh::Poly(m) => {
                    let ni = m.n_internal_faces();
                    let flat: Vec<std::ops::Range<usize>> = m.patches().iter().filter(|p| p.kind == PatchKind::Empty).map(|p| p.faces()).collect();
                    (0..m.n_cells())
                        .into_par_iter()
                        .with_min_len(4096)
                        .map(|c| {
                            let front = m.cell_faces(c).iter().find(|&&f| f >= ni && flat.iter().any(|r| r.contains(&f)));
                            match front {
                                Some(&f) => {
                                    let s = m.face_areas()[f];
                                    (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt().sqrt()
                                }
                                None => m.cell_volumes()[c].cbrt(),
                            }
                        })
                        .collect()
                }
            },
            _ if PARTICLE_FIELDS.contains(&name) => self.particle_field(zone, z, name)?,
            _ => return Err(format!("\"{name}\" is not computed yet")),
        };
        Ok(Field::new(d.name, d.unit, d.kind, values))
    }
}

impl Evaluator<'_> {
    /// A field from the run's particle results (zone 0, the flow's mesh): erosion per wall face
    /// on the face's cell (the largest of a cell's faces), or a droplet or DEM value per cell;
    /// NaN where there is none.
    fn particle_field(&self, zone: usize, z: &Zone, name: &str) -> Result<Vec<f64>, String> {
        let p = self.set.particles.as_deref().ok_or_else(|| format!("\"{name}\" needs the run's particle results"))?;
        let mut out = vec![f64::NAN; z.n_cells()];
        if zone != 0 {
            return Ok(out);
        }
        let mut put = |c: usize, v: f64| {
            if let Some(o) = out.get_mut(c) {
                *o = if o.is_nan() { v } else { o.max(v) };
            }
        };
        match name {
            "Erosion rate" | "Wall thinning rate" => {
                let ZoneMesh::Poly(m) = &z.mesh else { return Ok(out) };
                for b in p.erosion.iter().flat_map(|e| &e.boundaries) {
                    for f in &b.faces {
                        if let Some(&c) = m.owner().get(f.face as usize) {
                            put(c, if name == "Erosion rate" { f.rate } else { f.thinning });
                        }
                    }
                }
            }
            "Particle volume fraction" => {
                for v in p.dem.iter().flat_map(|d| &d.solids) {
                    put(v.cell as usize, v.value);
                }
            }
            _ => {
                let cells = p.droplets.as_ref().map(|d| if name == "Sauter mean diameter" { &d.sauter } else { &d.vapour });
                for v in cells.into_iter().flatten() {
                    put(v.cell as usize, v.value);
                }
            }
        }
        Ok(out)
    }
}

impl Values for Evaluator<'_> {
    fn scalar(&self, zone: usize, f: &FieldRef) -> Result<Vec<f64>, String> {
        let field = self.field(zone, &f.name)?;
        field.scalar(f.component).ok_or_else(|| format!("\"{}\" is a {}; it has no component \"{}\"", f.name, kind_word(field.kind), f.component.suffix().unwrap_or("magnitude")))
    }

    fn vector(&self, zone: usize, name: &str) -> Result<Vec<[f64; 3]>, String> {
        let field = self.field(zone, name)?;
        if field.kind != FieldKind::Vector {
            return Err(format!("\"{name}\" is a {}, not a vector", kind_word(field.kind)));
        }
        Ok(field.values.as_chunks::<3>().0.to_vec())
    }

    fn unit(&self, name: &str) -> String {
        self.info(name).map(|i| i.unit.clone()).unwrap_or_default()
    }

    fn range(&self, f: &FieldRef) -> Option<(f64, f64)> {
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for (zi, z) in self.set.zones.iter().enumerate() {
            let Ok(field) = self.field(zi, &f.name) else { continue };
            let k = field.kind.components();
            for (c, v) in field.values.chunks_exact(k).enumerate() {
                if let Some(x) = component_of(v, field.kind, f.component) {
                    if z.drawn(c) && x.is_finite() {
                        lo = lo.min(x);
                        hi = hi.max(x);
                    }
                }
            }
        }
        (lo <= hi).then_some((lo, hi))
    }
}

/// What a field function sees of one zone.
struct ZoneEnv<'e, 'a> {
    ev: &'e Evaluator<'a>,
    zone: usize,
}

impl Env for ZoneEnv<'_, '_> {
    fn cells(&self) -> usize {
        self.ev.set.zones[self.zone].n_cells()
    }
    fn field(&self, name: &str) -> Result<Field, String> {
        self.ev.field(self.zone, name)
    }
    fn field_gradient(&self, name: &str) -> Result<Field, String> {
        self.ev.gradient(self.zone, name)
    }
    fn gradient(&self, values: &[f64], n: usize) -> Vec<f64> {
        grad::gradient(&self.ev.set.zones[self.zone], values, n)
    }
    fn centres(&self) -> Result<Field, String> {
        self.ev.centres(self.zone)
    }
    fn time(&self) -> f64 {
        self.ev.set.time
    }
    fn step(&self) -> u64 {
        self.ev.set.step
    }
    fn reference(&self) -> crate::data::Reference {
        self.ev.set.reference
    }
}

/// Solver fields, then the derived fields their inputs allow.
/// The fields there will be, before there is a solution: the solver fields a run will give
/// (name, unit, kind), the derived fields they allow and the field functions checked against
/// them, as [`Evaluator::catalog`] lists them once there is one. Pickers use it while setting up.
pub fn planned_catalog(solver: &[(&str, &str, FieldKind)], functions: &[FieldFunction]) -> Vec<FieldInfo> {
    let fields = solver.iter().map(|(n, u, k)| Field::new(*n, *u, *k, vec![])).collect();
    let zone =
        Zone { name: "planned".into(), mesh: ZoneMesh::Lattice { dims: [0; 3], origin: [0.0; 3], spacing: 1.0 }, transform: Default::default(), mask: Arc::new(vec![]), fields };
    let set = FieldSet { zones: vec![zone], ..Default::default() };
    Evaluator::new(&set, functions).catalog()
}

fn base_catalog(set: &FieldSet) -> Vec<FieldInfo> {
    let solver = set.field_names();
    let describe = |name: &str| {
        SOLVER_FIELDS.iter().find(|(n, _)| *n == name).map(|(_, d)| *d).or_else(|| DERIVED.iter().find(|d| d.name == name).map(|d| d.description)).unwrap_or("From the solver.")
    };
    let mut v: Vec<FieldInfo> = solver
        .iter()
        .map(|(name, unit, kind)| FieldInfo { name: name.clone(), unit: unit.clone(), kind: *kind, origin: Origin::Solver, description: describe(name).to_string(), error: None })
        .collect();
    let has = |name: &str, kind: FieldKind| solver.iter().any(|(n, _, k)| n == name && *k == kind);
    for d in DERIVED {
        let inputs = d.needs.iter().all(|n| has(n, if matches!(*n, "Velocity" | "Wall shear stress") { FieldKind::Vector } else { FieldKind::Scalar }));
        if inputs && !set.zones.is_empty() && !v.iter().any(|i| i.name == d.name) && has_particle_data(set, d.name) {
            v.push(FieldInfo { name: d.name.into(), unit: d.unit.into(), kind: d.kind, origin: Origin::Derived, description: d.description.into(), error: None });
        }
    }
    v
}

fn kind_word(k: FieldKind) -> &'static str {
    match k {
        FieldKind::Scalar => "number",
        FieldKind::Vector => "vector",
        FieldKind::Tensor => "tensor",
    }
}

/// ω = ∇ × u from the velocity gradient G[i][j] = ∂u_i/∂x_j (row-major).
pub fn vorticity(g: &[f64]) -> [f64; 3] {
    [g[7] - g[5], g[2] - g[6], g[3] - g[1]]
}

/// Strain-rate tensor S = ½(G + Gᵀ) and rotation tensor Ω = ½(G − Gᵀ).
pub fn strain_and_rotation(g: &[f64]) -> ([[f64; 3]; 3], [[f64; 3]; 3]) {
    let s = [0, 1, 2].map(|i| [0, 1, 2].map(|j| 0.5 * (g[3 * i + j] + g[3 * j + i])));
    let w = [0, 1, 2].map(|i| [0, 1, 2].map(|j| 0.5 * (g[3 * i + j] - g[3 * j + i])));
    (s, w)
}

fn norm2(a: &[[f64; 3]; 3]) -> f64 {
    a.iter().flatten().map(|x| x * x).sum()
}

/// Q = ½(|Ω|² − |S|²).
pub fn q_criterion(g: &[f64]) -> f64 {
    let (s, w) = strain_and_rotation(g);
    0.5 * (norm2(&w) - norm2(&s))
}

/// The middle eigenvalue of S² + Ω².
pub fn lambda2(g: &[f64]) -> f64 {
    let (s, w) = strain_and_rotation(g);
    let m = [0, 1, 2].map(|i| [0, 1, 2].map(|j| (0..3).map(|k| s[i][k] * s[k][j] + w[i][k] * w[k][j]).sum::<f64>()));
    grad::sym_eigen(m).0[1]
}

/// |S| = √(2 S:S).
pub fn strain_rate(g: &[f64]) -> f64 {
    let (s, _) = strain_and_rotation(g);
    (2.0 * norm2(&s)).sqrt()
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::data::Reference;
    use crate::grad::tests::{block, lattice, sample, zone};
    use fluidcraft_mesh::block::CellShape;

    /// A solution with a velocity and a pressure from functions of the position on `mesh`.
    pub(crate) fn solution(mesh: ZoneMesh, u: &dyn Fn([f64; 3]) -> [f64; 3], p: &dyn Fn([f64; 3]) -> f64) -> FieldSet {
        let mut z = zone(mesh, &|_| false);
        let vel = sample(&z, 3, &|x| u(x).to_vec());
        let pre = sample(&z, 1, &|x| vec![p(x)]);
        z.fields = vec![Field::new("Velocity", "m/s", FieldKind::Vector, vel), Field::new("Pressure", "Pa", FieldKind::Scalar, pre)];
        FieldSet { zones: vec![z], time: 2.5, reference: Reference { density: 1.2, speed: 10.0, pressure: 100.0, ..Default::default() }, ..Default::default() }
    }

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-9 * (1.0 + b.abs())
    }

    /// Every drawn cell of `name` (component `c`) is `want`.
    fn all(ev: &Evaluator, name: &str, c: Component, want: f64) {
        let v = ev.scalar(0, &FieldRef::component(name, c)).unwrap();
        for (i, x) in v.iter().enumerate() {
            assert!(close(*x, want), "{name} {c:?} in cell {i}: {x}, want {want}");
        }
    }

    /// The broadband noise sources from k and ε: Proudman's power and Curle's surface power by
    /// hand, their levels, and the fields offered only with both turbulence fields.
    #[test]
    fn broadband_noise_sources_from_the_turbulence() {
        // k = 1.5 m²/s², ε = 10 m²/s³ in air: M_t = √3 / c₀
        let (k, e, rho, c0) = (1.5, 10.0, 1.2, 340.29);
        let mt = 3f64.sqrt() / c0;
        assert!(close(proudman_power(k, e, rho, c0), 0.1 * 1.2 * 10.0 * mt.powi(5)));
        let l = 0.09f64.powf(0.75) * 1.5f64.powf(1.5) / 10.0;
        assert!(close(curle_surface_power(k, e, rho, c0), l * l * 144.0 / (12.0 * std::f64::consts::PI * 1.2 * c0.powi(3))));
        assert!(close(power_level(1e-10), 20.0));
        assert!(power_level(0.0).is_nan() && proudman_power(0.0, e, rho, c0) == 0.0 && curle_surface_power(k, -1.0, rho, c0) == 0.0);
        // 16 times the k: 4⁵ times the power (M_t⁵ ∝ k^{5/2})
        assert!(close(proudman_power(16.0 * k, e, rho, c0) / proudman_power(k, e, rho, c0), 1024.0));
        assert_eq!(sound_speed(998.0), fluidcraft_case::acoustics::WATER_SOUND_SPEED);
        // as fields of a solution
        let mut set = solution(lattice([3, 3, 3], 0.1), &|_| [1.0, 0.0, 0.0], &|_| 0.0);
        assert!(Evaluator::new(&set, &[]).info("Proudman acoustic power").is_none(), "not without k and ε");
        let n = set.zones[0].n_cells();
        set.zones[0].fields.push(Field::new("Turbulent kinetic energy", "m²/s²", FieldKind::Scalar, vec![k; n]));
        set.zones[0].fields.push(Field::new("Turbulent dissipation rate", "m²/s³", FieldKind::Scalar, vec![e; n]));
        let ev = Evaluator::new(&set, &[]);
        all(&ev, "Proudman acoustic power", Component::Magnitude, power_level(proudman_power(k, e, 1.2, sound_speed(1.2))));
        all(&ev, "Curle surface acoustic power", Component::Magnitude, power_level(curle_surface_power(k, e, 1.2, sound_speed(1.2))));
        assert_eq!(ev.info("Curle surface acoustic power").map(|i| i.unit.as_str()), Some("dB"));
    }

    #[test]
    fn solid_body_rotation_has_twice_its_spin_as_vorticity_and_q_its_square() {
        let w = [0.3, -0.2, 1.1];
        let w2 = w[0] * w[0] + w[1] * w[1] + w[2] * w[2];
        for mesh in [lattice([6, 5, 4], 0.1), block([5, 4, 4], 0.3, CellShape::Hex), block([3, 3, 3], 0.2, CellShape::Tet)] {
            // u = Ω × r + a uniform drift
            let set = solution(mesh, &|r| [w[1] * r[2] - w[2] * r[1] + 1.0, w[2] * r[0] - w[0] * r[2], w[0] * r[1] - w[1] * r[0]], &|_| 0.0);
            let ev = Evaluator::new(&set, &[]);
            for (i, c) in [Component::X, Component::Y, Component::Z].into_iter().enumerate() {
                all(&ev, "Vorticity", c, 2.0 * w[i]);
            }
            all(&ev, "Q-criterion", Component::Magnitude, w2);
            all(&ev, "Lambda2", Component::Magnitude, -w2);
            all(&ev, "Strain rate", Component::Magnitude, 0.0);
            // the drift along x and ω = 2Ω: u · ω = 2 Ωx
            all(&ev, "Helicity", Component::Magnitude, 2.0 * w[0]);
            all(&ev, "Velocity gradient", Component::Xy, -w[2]);
            all(&ev, "Velocity gradient", Component::Trace, 0.0);
        }
    }

    #[test]
    fn simple_shear_spins_as_much_as_it_strains() {
        let g = 4.0;
        for mesh in [lattice([5, 5, 3], 0.2), block([4, 4, 3], 0.3, CellShape::Poly)] {
            let set = solution(mesh, &|r| [g * r[1], 0.0, 0.0], &|_| 0.0);
            let ev = Evaluator::new(&set, &[]);
            all(&ev, "Q-criterion", Component::Magnitude, 0.0);
            all(&ev, "Lambda2", Component::Magnitude, 0.0);
            all(&ev, "Strain rate", Component::Magnitude, g);
            all(&ev, "Vorticity", Component::Z, -g);
            all(&ev, "Helicity", Component::Magnitude, 0.0);
        }
    }

    #[test]
    fn stretching_without_spin_has_negative_q_and_positive_lambda2() {
        let set = solution(lattice([4, 4, 4], 0.25), &|r| [2.0 * r[0], -2.0 * r[1], 0.0], &|_| 0.0);
        let ev = Evaluator::new(&set, &[]);
        all(&ev, "Q-criterion", Component::Magnitude, -4.0);
        all(&ev, "Lambda2", Component::Magnitude, 4.0);
        all(&ev, "Strain rate", Component::Magnitude, 4.0);
        all(&ev, "Vorticity", Component::Magnitude, 0.0);
    }

    #[test]
    fn a_corkscrew_flow_has_helicity() {
        // spin 1.5 about z and a speed of 3 along it: u · ω = 3 · 2 · 1.5
        let set = solution(block([4, 4, 4], 0.25, CellShape::Hex), &|r| [-1.5 * r[1], 1.5 * r[0], 3.0], &|_| 0.0);
        all(&Evaluator::new(&set, &[]), "Helicity", Component::Magnitude, 9.0);
    }

    #[test]
    fn the_vortex_fields_agree_with_or_without_the_kept_tensor() {
        let set = solution(block([4, 4, 4], 0.3, CellShape::Hex), &|r| [r[1] * r[2], r[0] * r[0], -r[1]], &|_| 0.0);
        let fresh = Evaluator::new(&set, &[]);
        let kept = Evaluator::new(&set, &[]);
        kept.field(0, "Velocity gradient").unwrap();
        for name in ["Vorticity", "Q-criterion", "Lambda2", "Helicity", "Strain rate"] {
            assert_eq!(fresh.field(0, name).unwrap().values, kept.field(0, name).unwrap().values, "{name}");
        }
    }

    #[test]
    fn pressure_coefficient_and_total_pressure() {
        let set = solution(lattice([3, 3, 3], 0.5), &|r| [3.0, 4.0 * r[0], 0.0], &|r| 100.0 + 60.0 * r[1]);
        let ev = Evaluator::new(&set, &[]);
        let cp = ev.scalar(0, &FieldRef::new("Pressure coefficient")).unwrap();
        let tp = ev.scalar(0, &FieldRef::new("Total pressure")).unwrap();
        for c in 0..27 {
            let r = set.zones[0].mesh.cell_centre(c);
            // ½ ρ U² = 0.5 · 1.2 · 10² = 60
            assert!(close(cp[c], r[1]));
            assert!(close(tp[c], 100.0 + 60.0 * r[1] + 0.6 * (9.0 + 16.0 * r[0] * r[0])));
        }
        assert_eq!(ev.unit("Pressure coefficient"), "");
        assert_eq!(ev.unit("Total pressure"), "Pa");
        // the solver's own density, where it has one
        let mut set = set.clone();
        set.zones[0].fields.push(Field::new("Density", "kg/m³", FieldKind::Scalar, vec![1000.0; 27]));
        let tp = Evaluator::new(&set, &[]).scalar(0, &FieldRef::new("Total pressure")).unwrap();
        let r = set.zones[0].mesh.cell_centre(0);
        assert!(close(tp[0], 100.0 + 60.0 * r[1] + 500.0 * (9.0 + 16.0 * r[0] * r[0])));
        // no reference speed: no coefficient, and a message that says why
        set.reference.speed = 0.0;
        let e = Evaluator::new(&set, &[]).scalar(0, &FieldRef::new("Pressure coefficient")).unwrap_err();
        assert!(e.contains("reference"), "{e}");
    }

    #[test]
    fn cell_volume_and_size() {
        let set = solution(lattice([2, 3, 4], 0.5), &|_| [0.0; 3], &|_| 0.0);
        let ev = Evaluator::new(&set, &[]);
        all(&ev, "Cell volume", Component::Magnitude, 0.125);
        all(&ev, "Cell size", Component::Magnitude, 0.5);
        assert_eq!(ev.unit("Cell volume"), "m³");
        // a 4 × 2 × 1 block of 0.25 × 0.4 × 0.6 cells
        let mesh = fluidcraft_mesh::block::BlockMesh::new([4, 2, 1], [0.0; 3], [1.0, 0.8, 0.6]).build().unwrap();
        let set = solution(ZoneMesh::Poly(Arc::new(mesh)), &|_| [0.0; 3], &|_| 0.0);
        let ev = Evaluator::new(&set, &[]);
        all(&ev, "Cell volume", Component::Magnitude, 0.06);
        all(&ev, "Cell size", Component::Magnitude, 0.06f64.cbrt());
        // one cell thick: the side of a square with the cell's area
        let mesh = fluidcraft_mesh::block::BlockMesh::new_2d(4, 2, [0.0, 0.0], [1.0, 0.8], 0.01).build().unwrap();
        let set = solution(ZoneMesh::Poly(Arc::new(mesh)), &|_| [0.0; 3], &|_| 0.0);
        all(&Evaluator::new(&set, &[]), "Cell size", Component::Magnitude, 0.1f64.sqrt());
    }

    #[test]
    fn the_mesh_quality_of_each_cell_is_a_field() {
        use fluidcraft_mesh::quality::{cell_values, Metric};
        // a lattice: cubes of one size
        let set = solution(lattice([2, 2, 2], 0.5), &|_| [0.0; 3], &|_| 0.0);
        let ev = Evaluator::new(&set, &[]);
        all(&ev, "Non-orthogonality", Component::Magnitude, 0.0);
        all(&ev, "Volume change", Component::Magnitude, 1.0);
        all(&ev, "Aspect ratio", Component::Magnitude, 3f64.sqrt());
        assert_eq!(ev.unit("Non-orthogonality"), "°");
        // a distorted block: the mesh check's values, cell by cell
        let mesh = Arc::new(fluidcraft_mesh::block::BlockMesh::new([4, 4, 4], [0.0; 3], [1.0; 3]).distort(0.3).build().unwrap());
        let set = solution(ZoneMesh::Poly(mesh.clone()), &|_| [0.0; 3], &|_| 0.0);
        let ev = Evaluator::new(&set, &[]);
        for m in [Metric::NonOrthogonality, Metric::Skewness, Metric::VolumeChange, Metric::AspectRatio] {
            assert_eq!(ev.scalar(0, &FieldRef::new(m.name())).unwrap(), cell_values(&mesh, m), "{}", m.name());
        }
        assert!(ev.scalar(0, &FieldRef::new("Non-orthogonality")).unwrap().iter().any(|&a| a > 1.0));
        // without any solver field (a mesh before its run) they are there too
        let mut bare = set.clone();
        bare.zones[0].fields.clear();
        let names: Vec<String> = Evaluator::new(&bare, &[]).catalog().into_iter().map(|i| i.name).collect();
        assert_eq!(
            names,
            [
                "Cell volume",
                "Cell size",
                "Non-orthogonality",
                "Skewness",
                "Volume change",
                "Aspect ratio",
                "Distance from X axis",
                "Distance from Y axis",
                "Distance from Z axis",
                "Step number"
            ]
        );
    }

    #[test]
    fn erosion_and_droplet_fields_come_from_the_particle_results() {
        use fluidcraft_case::droplets::{CellValue, DropletResults};
        use fluidcraft_case::erosion::{BoundaryErosion, ErosionResults, FaceErosion};
        let mesh = Arc::new(fluidcraft_mesh::block::BlockMesh::new([2, 1, 1], [0.0; 3], [1.0, 0.5, 0.5]).build().unwrap());
        let face = mesh.n_internal_faces() as u32;
        let owner = mesh.owner()[face as usize];
        let mut set = solution(ZoneMesh::Poly(mesh), &|_| [0.0; 3], &|_| 0.0);
        let has = |set: &FieldSet, n: &str| Evaluator::new(set, &[]).catalog().iter().any(|i| i.name == n);
        assert!(!has(&set, "Erosion rate") && !has(&set, "Sauter mean diameter"));
        let erosion = ErosionResults {
            boundaries: vec![BoundaryErosion { boundary: "Wall".into(), faces: vec![FaceErosion { face, impacts: 12, rate: 2e-6, thinning: 8.1 }], ..Default::default() }],
            ..Default::default()
        };
        let droplets = DropletResults { sauter: vec![CellValue { cell: 1, value: 3e-5 }], ..Default::default() };
        set.particles = Some(Arc::new(fluidcraft_case::particles::ParticleResults { erosion: Some(erosion), droplets: Some(droplets), ..Default::default() }));
        let ev = Evaluator::new(&set, &[]);
        let rate = ev.field(0, "Erosion rate").unwrap().values;
        assert_eq!(rate[owner], 2e-6);
        assert!(rate[1 - owner].is_nan());
        assert_eq!(ev.field(0, "Wall thinning rate").unwrap().values[owner], 8.1);
        let d32 = ev.field(0, "Sauter mean diameter").unwrap().values;
        assert!(d32[0].is_nan() && d32[1] == 3e-5);
        // the DEM's spheres per cell
        assert!(!has(&set, "Particle volume fraction"));
        let dem = fluidcraft_case::dem::DemResults { solids: vec![CellValue { cell: 0, value: 0.55 }], ..Default::default() };
        set.particles = Some(Arc::new(fluidcraft_case::particles::ParticleResults { dem: Some(dem), ..Default::default() }));
        let ev = Evaluator::new(&set, &[]);
        assert!(ev.catalog().iter().any(|i| i.name == "Particle volume fraction"));
        let solids = ev.field(0, "Particle volume fraction").unwrap().values;
        assert!(solids[0] == 0.55 && solids[1].is_nan());
    }

    #[test]
    fn distances_step_number_and_coefficients_of_the_total_pressure_and_the_wall_shear() {
        let mut set = solution(lattice([2, 2, 2], 0.5), &|_| [2.0, 0.0, 0.0], &|_| 3.0);
        set.step = 42;
        set.reference = Reference { density: 2.0, speed: 2.0, pressure: 1.0, ..Reference::default() };
        let ev = Evaluator::new(&set, &[]);
        let rx = ev.scalar(0, &FieldRef::new("Distance from X axis")).unwrap();
        let rz = ev.scalar(0, &FieldRef::new("Distance from Z axis")).unwrap();
        // a 2 x 2 x 2 lattice of 0.5 m cells from (-0.3, 0.1, -0.2): cell c is at c % 2, c / 2 % 2, c / 4
        for c in 0..8 {
            let p = [-0.3 + 0.5 * ((c % 2) as f64 + 0.5), 0.1 + 0.5 * (((c / 2) % 2) as f64 + 0.5), -0.2 + 0.5 * ((c / 4) as f64 + 0.5)];
            assert!((rx[c] - (p[1] * p[1] + p[2] * p[2]).sqrt()).abs() < 1e-12, "{c}: {}", rx[c]);
            assert!((rz[c] - (p[0] * p[0] + p[1] * p[1]).sqrt()).abs() < 1e-12, "{c}: {}", rz[c]);
        }
        assert!(ev.scalar(0, &FieldRef::new("Step number")).unwrap().iter().all(|v| *v == 42.0));
        // the dynamic pressure of the total pressure uses the field's own velocity, the coefficient the reference's
        let total = ev.scalar(0, &FieldRef::new("Total pressure")).unwrap();
        let cp0 = ev.scalar(0, &FieldRef::new("Total pressure coefficient")).unwrap();
        let q = 0.5 * 2.0 * 2.0 * 2.0;
        assert!(total.iter().zip(&cp0).all(|(p, c)| ((p - 1.0) / q - c).abs() < 1e-12));
        // the skin friction needs the wall shear; without it the field is not offered
        assert!(ev.info("Skin friction coefficient").is_none());
        let mut with = set.clone();
        let n = with.zones[0].n_cells();
        with.zones[0].fields.push(Field::new("Wall shear stress", "Pa", FieldKind::Vector, (0..n).flat_map(|_| [4.0, 0.0, 2.0]).collect()));
        let ev = Evaluator::new(&with, &[]);
        let cf = ev.scalar(0, &FieldRef { name: "Skin friction coefficient".into(), component: Component::X }).unwrap();
        assert!(cf.iter().all(|v| (v - 1.0).abs() < 1e-12), "{cf:?}");
        assert_eq!(ev.unit("Skin friction coefficient"), "");
    }

    #[test]
    fn the_catalog_lists_solver_fields_first_and_only_derived_fields_it_can_make() {
        let set = solution(lattice([2, 2, 2], 0.5), &|_| [1.0, 0.0, 0.0], &|_| 0.0);
        let f = [FieldFunction { name: "Speed".into(), expression: "mag($Velocity)".into(), unit: "m/s".into() }];
        let ev = Evaluator::new(&set, &f);
        let cat = ev.catalog();
        let names: Vec<&str> = cat.iter().map(|i| i.name.as_str()).collect();
        assert_eq!(&names[..2], &["Velocity", "Pressure"]);
        // every derived field made from the velocity and the pressure; not the acoustic powers,
        // which need the turbulence's k and ε, nor the particle fields, which need particle results
        let makeable = DERIVED.iter().filter(|d| d.needs.iter().all(|n| ["Velocity", "Pressure"].contains(n)) && !PARTICLE_FIELDS.contains(&d.name)).count();
        assert_eq!(names.len(), 2 + makeable + 1);
        assert!(!names.contains(&"Proudman acoustic power"));
        assert_eq!(cat.last().unwrap().origin, Origin::Function);
        assert!(cat.iter().all(|i| !i.description.is_empty() && i.error.is_none()));
        assert_eq!(ev.info("Velocity gradient").unwrap().components().len(), 12);
        assert_eq!(ev.info("Q-criterion").unwrap().origin, Origin::Derived);
        // no velocity: no vortex fields, no total pressure; the pressure coefficient stays
        let mut set = set.clone();
        set.zones[0].fields.retain(|f| f.name == "Pressure");
        let names: Vec<String> = Evaluator::new(&set, &[]).catalog().into_iter().map(|i| i.name).collect();
        assert_eq!(
            names,
            [
                "Pressure",
                "Pressure coefficient",
                "Cell volume",
                "Cell size",
                "Non-orthogonality",
                "Skewness",
                "Volume change",
                "Aspect ratio",
                "Distance from X axis",
                "Distance from Y axis",
                "Distance from Z axis",
                "Step number"
            ]
        );
        let e = Evaluator::new(&set, &[]).field(0, "Vorticity").unwrap_err();
        assert!(e.contains("no field \"Vorticity\""), "{e}");
    }

    #[test]
    fn solver_fields_win_over_derived_ones_and_pass_through() {
        let mut set = solution(lattice([2, 2, 2], 0.5), &|_| [1.0, 0.0, 0.0], &|_| 0.0);
        set.zones[0].fields.push(Field::new("Vorticity", "1/s", FieldKind::Vector, vec![7.0; 24]));
        set.zones[0].fields.push(Field::new("Eddy viscosity ratio", "", FieldKind::Scalar, vec![30.0; 8]));
        let ev = Evaluator::new(&set, &[]);
        let cat = ev.catalog();
        assert_eq!(cat.iter().filter(|i| i.name == "Vorticity").count(), 1);
        assert_eq!(ev.info("Vorticity").unwrap().origin, Origin::Solver);
        all(&ev, "Vorticity", Component::X, 7.0);
        let nut = ev.info("Eddy viscosity ratio").unwrap();
        assert_eq!(nut.origin, Origin::Solver);
        assert!(nut.description.contains("turbulence"));
        all(&ev, "Eddy viscosity ratio", Component::Magnitude, 30.0);
    }

    #[test]
    fn values_errors_say_what_is_wrong() {
        let set = solution(lattice([2, 2, 2], 0.5), &|_| [1.0, 0.0, 0.0], &|_| 0.0);
        let ev = Evaluator::new(&set, &[]);
        let e = ev.scalar(0, &FieldRef::new("Vorticty")).unwrap_err();
        assert!(e.contains("did you mean \"Vorticity\""), "{e}");
        let e = ev.scalar(0, &FieldRef::component("Q-criterion", Component::X)).unwrap_err();
        assert!(e.contains("number") && e.contains("\"x\""), "{e}");
        assert!(ev.vector(0, "Q-criterion").unwrap_err().contains("not a vector"));
        assert_eq!(ev.vector(0, "Vorticity").unwrap().len(), 8);
        assert!(ev.scalar(3, &FieldRef::new("Pressure")).unwrap_err().contains("zone 3"));
        assert_eq!(ev.unit("Vorticity"), "1/s");
        assert_eq!(ev.unit("Velocity"), "m/s");
        assert_eq!(ev.unit("nothing"), "");
    }

    #[test]
    fn ranges_skip_cells_that_are_not_drawn() {
        // cell centres at x = 0.25, 0.75, 1.25 and 1.75; the last one is solid
        let mesh = ZoneMesh::Lattice { dims: [4, 1, 1], origin: [0.0; 3], spacing: 0.5 };
        let mut set = solution(mesh, &|r| [0.0, r[0] * r[0], 0.0], &|r| r[0]);
        set.zones[0].mask = Arc::new(vec![CellType::Active, CellType::Active, CellType::Active, CellType::Solid]);
        let ev = Evaluator::new(&set, &[]);
        assert_eq!(ev.range(&FieldRef::new("Pressure")), Some((0.25, 1.25)));
        // ∂v/∂x of v = x²: forward at the edge (1), central inside (1.5), backward next to the solid cell (2)
        let (lo, hi) = ev.range(&FieldRef::component("Velocity gradient", Component::Yx)).unwrap();
        assert!(close(lo, 1.0) && close(hi, 2.0), "{lo} {hi}");
        assert!(ev.scalar(0, &FieldRef::new("Q-criterion")).unwrap()[3].is_nan());
        assert_eq!(ev.range(&FieldRef::new("nothing")), None);
    }

    #[test]
    fn one_evaluator_serves_many_threads_at_once() {
        fn shared<T: Send + Sync>(_: &T) {}
        // big enough for the expressions to be evaluated in parallel too
        let set = solution(block([26, 26, 25], 0.3, CellShape::Hex), &|r| [r[1] * r[2], -r[0], r[0] * r[1]], &|r| r[0] * r[0]);
        let f = [FieldFunction { name: "Spin".into(), expression: "mag($Vorticity) * ${Q-criterion}".into(), unit: String::new() }];
        let ev = Evaluator::new(&set, &f);
        shared(&ev);
        let names = ["Spin", "Q-criterion", "Vorticity", "Velocity gradient", "Lambda2", "Total pressure"];
        // the threads ask for the same fields while each is computed (in parallel itself)
        let got: Vec<Field> = (0..4 * names.len()).into_par_iter().map(|k| ev.field(0, names[k % names.len()]).unwrap()).collect();
        let alone = Evaluator::new(&set, &f);
        for (k, g) in got.iter().enumerate() {
            assert_eq!(g.values, alone.field(0, names[k % names.len()]).unwrap().values, "{}", names[k % names.len()]);
        }
    }

    #[test]
    fn expressions_can_be_tried_without_naming_them() {
        let set = solution(lattice([3, 3, 3], 0.5), &|r| [r[1], 0.0, 0.0], &|r| 100.0 + 60.0 * r[1]);
        let ev = Evaluator::new(&set, &[]);
        let f = ev.evaluate(0, " $Pressure - p_ref ").unwrap();
        assert_eq!((f.name.as_str(), f.unit.as_str(), f.kind), ("$Pressure - p_ref", "Pa", FieldKind::Scalar));
        for c in 0..27 {
            assert!(close(f.values[c], 60.0 * set.zones[0].mesh.cell_centre(c)[1]));
        }
        assert_eq!(ev.evaluate(0, "${Velocity gradient}[0]").unwrap().kind, FieldKind::Vector);
        assert_eq!(ev.evaluate(0, "$Pressure / 1000").unwrap().unit, "");
        let e = ev.evaluate(0, "$Presure").unwrap_err();
        assert!(e.contains("did you mean \"Pressure\""), "{e}");
        assert!(ev.evaluate(0, "1 +").is_err());
        assert!(ev.evaluate(1, "1").unwrap_err().contains("zone 1"));
    }

    use fluidcraft_case::field::CellType;

    #[test]
    fn the_planned_catalog_lists_what_a_run_will_give() {
        let functions = [FieldFunction::new("Speed", "mag($Velocity)"), FieldFunction::new("Broken", "$Velocity +")];
        let c = planned_catalog(&[("Velocity", "m/s", FieldKind::Vector), ("Pressure", "Pa", FieldKind::Scalar)], &functions);
        let find = |n: &str| c.iter().find(|i| i.name == n).unwrap_or_else(|| panic!("no {n} in {c:?}"));
        assert_eq!(find("Velocity").origin, Origin::Solver);
        assert_eq!(find("Q-criterion").origin, Origin::Derived);
        assert_eq!((find("Speed").origin, find("Speed").kind, find("Speed").error.is_none()), (Origin::Function, FieldKind::Scalar, true));
        assert!(find("Broken").error.is_some());
        // without velocity there are no velocity-gradient fields
        let c = planned_catalog(&[("Pressure", "Pa", FieldKind::Scalar)], &[]);
        assert!(c.iter().all(|i| i.name != "Q-criterion"), "{c:?}");
    }

    /// The total pressure a solver of a compressible gas gives is the isentropic one, in gauge
    /// form; the derived one of the other solvers is p + ½ ρ |u|². Each says which it is.
    #[test]
    fn a_solvers_total_pressure_describes_the_gas_and_the_derived_one_the_flow() {
        let total = |c: &[FieldInfo]| c.iter().find(|i| i.name == "Total pressure").map(|i| (i.origin, i.description.clone())).expect("a total pressure");
        let gas = planned_catalog(&[("Total pressure", "Pa", FieldKind::Scalar), ("Absolute total pressure", "Pa", FieldKind::Scalar)], &[]);
        let (origin, text) = total(&gas);
        assert_eq!(origin, Origin::Solver);
        assert!(text.contains("isentropic") && text.contains("minus the reference pressure"), "{text}");
        let flow = planned_catalog(&[("Pressure", "Pa", FieldKind::Scalar), ("Velocity", "m/s", FieldKind::Vector)], &[]);
        let (origin, text) = total(&flow);
        assert_eq!(origin, Origin::Derived);
        assert!(text.contains("dynamic pressure") && !text.contains("isentropic"), "{text}");
    }
}
