// SPDX-License-Identifier: AGPL-3.0-or-later
//! The rules. Each checks one thing against a published guideline and, where it can, offers a
//! fix that is a command. Thresholds are the guidelines' own, rounded; where guidelines differ
//! (ship, vehicle and building practice), the rule takes the milder value and says so.

use crate::{Category, Facts, FvSource, RuleInfo, SolidFacts, SolverKind, Trend};
use fluidcraft_case::regime::{gas_mach, recommend_turbulence, Regime, INCOMPRESSIBLE_BELOW_MACH, LAMINAR_BELOW_RE, SHOCKS_FROM_MACH, TURBULENT_BELOW_SHARE};
use fluidcraft_case::rotation::WallMotion;
use fluidcraft_case::setup::{Time, Turbulence, WallTreatment};
use fluidcraft_case::units::{written, In};
use fluidcraft_case::{room, Issue, NodePath, Severity};
use serde_json::json;

const ERCOFTAC: &str = "ERCOFTAC Best Practice Guidelines for industrial CFD (Casey & Wintergerste, 2000)";
const SRS_PRACTICE: &str = "Menter (2015), Best practice: scale-resolving simulations in ANSYS CFD, version 2.0 (time step and Courant number in the LES region)";

pub const CATALOG: &[RuleInfo] = &[
    RuleInfo {
        id: "bp.physics.unvalidated_models",
        category: Category::Physics,
        title: "Models that are not validated yet",
        why: "A model counts as validated only when its results have been matched to a published reference within a stated tolerance. Several models run and pass their own tests, but VALIDATION.md still lists them as not validated yet (porous zones and nets, conjugate heat transfer, Lagrangian particles, far-field noise, propeller disks and fans, cavitation). The case uses at least one: its results are worth comparing with a reference or a measurement before you rely on them.",
        source: "FluidCraft VALIDATION.md, section \"New physics models: cases set up, not run yet\"",
    },
    RuleInfo {
        id: "bp.physics.compressibility",
        category: Category::Physics,
        title: "Fast enough for the gas to compress",
        why: "The lattice Boltzmann solver and the pressure-based finite-volume solver with a constant density keep the density constant. That holds while the Mach number (the speed over the speed of sound, 340 m/s in air at 15 °C) stays below about 0.3. Above it the density changes by about M²/2 along the flow, and pressures and forces are off by a similar share. On the pressure-based solver, Density: ideal gas lets the gas compress (with the heat of the pressure work and of friction) up to about Mach 0.8; the density-based solver lets an ideal gas compress at any speed.",
        source: "Anderson, Fundamentals of Aerodynamics (compressible flow: when a flow is compressible; subsonic compressible flow over airfoils)",
    },
    RuleInfo {
        id: "bp.physics.shock_waves",
        category: Category::Physics,
        title: "Fast enough for shock waves",
        why: "From a free-stream Mach number of about 0.7, depending on the shape, the flow reaches the speed of sound somewhere on most bodies and shock waves can form. They add drag and can make the flow separate. A solver that keeps the density constant has no shock waves, so its result at this speed is not the real flow; the pressure-based solver's ideal gas has no shock capturing either (it holds to about Mach 0.8 where the flow stays free of shock waves), and the density-based solver captures them. The lattice Boltzmann method runs its lattice at Mach 0.09 whatever the speed.",
        source: "Anderson, Fundamentals of Aerodynamics (critical Mach number; normal and oblique shock waves); Krüger et al. (2017), The Lattice Boltzmann Method (lattice Mach number)",
    },
    RuleInfo {
        id: "bp.physics.density_based_at_low_mach",
        category: Category::Physics,
        title: "Density-based solver in slow flow",
        why: "A density-based solver carries the pressure waves along with the flow. Far below the speed of sound they are many times faster than the flow, so a steady run needs many more iterations, and without low-Mach preconditioning (FluidCraft has none yet) its upwind fluxes smear the pressure by far more than the flow changes it. Below about Mach 0.3 the density hardly changes, and a pressure-based solver gives the flow faster and more accurately.",
        source: "Guillard & Viozat (1999), Computers & Fluids 28 (upwind schemes in the low Mach number limit); Turkel (1999), Annu. Rev. Fluid Mech. 31 (preconditioning)",
    },
    RuleInfo {
        id: "bp.physics.laminar_at_high_re",
        category: Category::Physics,
        title: "Laminar model where the boundary layers are turbulent",
        why: "Where most of the boundary layer has turned turbulent (transition near Re_x 6·10⁵ at 1 % free-stream turbulence), a laminar run misses the turbulent friction and separates too early.",
        source: "Abu-Ghannam & Shaw (1980), J. Mech. Eng. Sci. 22 (start of transition); Schlichting & Gersten, Boundary-Layer Theory",
    },
    RuleInfo {
        id: "bp.physics.constant_viscosity_compressible",
        category: Category::Physics,
        title: "Constant viscosity in hot compressible flow",
        why: "Fast gas brought to rest at a wall heats up towards its total temperature, T₀ = T (1 + (γ − 1)/2 M²): 1.8 times the free stream's at Mach 2, 3.45 times at Mach 3.5. A gas's viscosity rises with temperature, air's about 2.3 times from 15 °C to 1000 K, and the conductivity with it. With a viscosity that stays at its free-stream value the boundary layer comes out too thin, and on an insulated flat plate the friction too low by 13 % at Mach 2 and by a quarter at Mach 3.5 (from the compressible similarity solution), the wall heat flux with it. Sutherland's law is the usual law for air in compressible flow.",
        source: "White, Viscous Fluid Flow, 3rd ed. (Sutherland's law for gases, ch. 1; compressible laminar boundary layers, ch. 7)",
    },
    RuleInfo {
        id: "bp.physics.laminar_gas_flux",
        category: Category::Physics,
        title: "Flux that smears the thermal boundary layer",
        why: "A wall that is cooler or warmer than the gas under laminar compressible flow has a thin thermal boundary layer, across which the density changes steeply. To the flux that is a contact surface. HLLE adds dissipation across it wherever the gas is slower than sound, and Rusanov more still: the thermal layer smears and the heat flux into the wall comes out too high, by 14 % at the stagnation point of a cylinder of 5.5 cm radius at Mach 3.5 in FluidCraft's validation and by about 40 % on one ten times as large, where HLLC, the default, came within 1 % of the similarity solution on the small one. HLLC keeps contact surfaces sharp and switches to HLLE only in the cells of strong shocks.",
        source: "Toro, Spruce & Speares (1994), Shock Waves 4 (HLLC restores the contact wave that HLL smears); FluidCraft validation ns-stagnation-heat-cylinder",
    },
    RuleInfo {
        id: "bp.physics.turbulence_at_low_re",
        category: Category::Physics,
        title: "Turbulence model in laminar flow",
        why: "Below a Reynolds number of about 1000 the flow around a body is laminar; a turbulence model adds eddy viscosity that is not there.",
        source: "Schlichting & Gersten, Boundary-Layer Theory",
    },
    RuleInfo {
        id: "bp.physics.passage_regime",
        category: Category::Physics,
        title: "Laminar or turbulent flow in a passage",
        why: "The flow in a pipe or duct is laminar below a Reynolds number (mean speed times hydraulic diameter over the kinematic viscosity) of about 2300, and turbulent from about 4000. A laminar run of a turbulent flow loses far too little pressure: at Re 10⁵ in a smooth pipe the friction factor is 0.018, where the laminar 64/Re gives 0.0006. A turbulence model in a laminar flow adds friction and mixing that are not there. Between the two the flow switches back and forth.",
        source: "Incropera & DeWitt, Fundamentals of Heat and Mass Transfer, ch. 8; Moody (1944), Trans. ASME 66",
    },
    RuleInfo {
        id: "bp.physics.transitional",
        category: Category::Physics,
        title: "Much of the boundary layer is likely laminar",
        why: "When the boundary layers stay laminar over more than about 5 % of the body, a fully turbulent model over-predicts friction drag and, on blunt bodies, moves separation; a transition model predicts where they turn turbulent.",
        source: "Abu-Ghannam & Shaw (1980), J. Mech. Eng. Sci. 22; Menter et al. (2015), Flow Turb. Combust. 95 (γ transition model)",
    },
    RuleInfo {
        id: "bp.physics.transition_unneeded",
        category: Category::Physics,
        title: "Transition model where the flow is turbulent at once",
        why: "When the boundary layers turn turbulent within the first few per cent of the body, the transition model gives the fully turbulent answer at extra cost and needs y+ ≈ 1 everywhere.",
        source: "Menter et al. (2015), Flow Turb. Combust. 95; FluidCraft validation/fv-transition-plate",
    },
    RuleInfo {
        id: "bp.physics.separation_model",
        category: Category::Physics,
        title: "Turbulence model for separating flow",
        why: "Spalart–Allmaras was made for attached flow over wings and k-ε predicts separation too late in adverse pressure gradients; k-ω SST is the usual choice where flow leaves a body.",
        source: "Menter (1994), AIAA J. 32(8); NASA Turbulence Modeling Resource (model notes)",
    },
    RuleInfo {
        id: "bp.physics.wall_functions",
        category: Category::Physics,
        title: "Wall functions where the flow may separate",
        why: "Wall functions assume an attached boundary layer in equilibrium; around separation and reattachment they lose accuracy, while all-y+ on a mesh with y+ ≈ 1 resolves it.",
        source: ERCOFTAC,
    },
    RuleInfo {
        id: "bp.physics.unsteady_flow",
        category: Category::Physics,
        title: "Steady run of a flow that does not settle",
        why: "When a steady run's forces keep oscillating, the flow itself is unsteady (vortex shedding); a steady solver cannot converge and its answer is one arbitrary moment.",
        source: ERCOFTAC,
    },
    RuleInfo {
        id: "bp.les.courant",
        category: Category::Time,
        title: "Courant number of an LES or DES",
        why: "The resolved eddies travel with the flow. With a Courant number above about 1 they cross more than a cell in a time step, and the implicit time scheme damps them and shifts their phase. Large-eddy simulation is run at about ½ where the eddies are resolved, detached-eddy simulation at about 1 at most in its LES region, the scale-adaptive simulation (SST-SAS) at about 1 where it resolves eddies: with larger steps SAS damps them and falls back to unsteady RANS.",
        source: SRS_PRACTICE,
    },
    RuleInfo {
        id: "bp.les.wall_resolution",
        category: Category::Mesh,
        title: "Wall resolution of a large-eddy simulation",
        why: "A wall-resolved LES resolves the streaks and vortices next to the wall: the first cell at y+ of about 1, cells about 50 to 150 wall units long along the flow and 15 to 40 across it. With coarser cells by the wall those eddies are left to the wall law (a wall-modelled LES), and so are the friction and where a smooth surface lets the flow separate.",
        source: "Piomelli & Chasnov (1996), Large-eddy simulations: theory and applications, in Turbulence and Transition Modelling (Kluwer); Choi & Moin (2012), Phys. Fluids 24, 011702",
    },
    RuleInfo {
        id: "bp.les.reynolds",
        category: Category::Physics,
        title: "Large-eddy simulation at a high Reynolds number",
        why: "The cells a wall-resolved LES needs grow about as the Reynolds number to the power 13/7 (Choi & Moin 2012), and the time steps with them: at a few million on the body length, resolving every boundary layer is out of reach of a workstation. Detached-eddy simulation keeps RANS in the attached boundary layers and resolves the separated flow, at a small part of the cost.",
        source: "Choi & Moin (2012), Phys. Fluids 24, 011702; Spalart (2009), Annu. Rev. Fluid Mech. 41",
    },
    RuleInfo {
        id: "bp.des.grid_induced_separation",
        category: Category::Physics,
        title: "Original DES in attached boundary layers",
        why: "The original DES switches to LES wherever the cells along the wall are smaller than about the boundary layer's thickness. There the RANS model's stresses fall away before resolved eddies replace them (modelled-stress depletion), and the boundary layer can separate where it should not (grid-induced separation). Delayed DES shields attached boundary layers from the switch; improved delayed DES does too and can act as a wall-modelled LES.",
        source: "Menter & Kuntz (2004), in The Aerodynamics of Heavy Vehicles, Springer LNACM 19; Spalart et al. (2006), Theor. Comput. Fluid Dyn. 20; Shur et al. (2008), Int. J. Heat Fluid Flow 29",
    },
    RuleInfo {
        id: "bp.des.grey_area",
        category: Category::Mesh,
        title: "Grey area where a DES turns to LES",
        why: "Where a boundary layer separates, its shear layer passes from RANS to LES. The resolved eddies need some distance to form, and until they do neither model carries the turbulence (the grey area): the shear layer grows late and reattaches late. Fine cells with sides of about equal length in the separated region shorten it. DES is most reliable where the flow separates at sharp edges, less so from smooth surfaces.",
        source: "Spalart (2009), Annu. Rev. Fluid Mech. 41; Spalart (2001), Young-person's guide to detached-eddy simulation grids, NASA CR-2001-211032",
    },
    RuleInfo {
        id: "bp.sas.instability",
        category: Category::Physics,
        title: "Where SST-SAS resolves eddies",
        why: "The scale-adaptive simulation lowers the eddy viscosity of k-ω SST where its von Kármán length scale senses resolved eddies, and the flow has to make those eddies by itself. A strong instability, as in the wake of a bluff body, a cavity, a jet in crossflow or strongly swirling flow, breaks up into eddies within a few time steps, and SAS resolves them as an LES would. In attached boundary layers and flow with a weak instability (a gently separating diffuser, a channel) nothing breaks up and SAS stays unsteady RANS: it gives k-ω SST's answer, never a mix of the two (it has no grey area as DES has), but at the cost of a transient run. A time step or cells too coarse for the eddies also bring it back to RANS rather than spoiling the result.",
        source: "Menter & Egorov (2010), The scale-adaptive simulation method for unsteady turbulent flow predictions. Part 1: theory and model description, Flow Turbul. Combust. 85(1), 113–138; Egorov, Menter, Lechner & Cokljat (2010), Part 2: application to complex flows, Flow Turbul. Combust. 85(1), 139–165; Menter (2015), Best practice: scale-resolving simulations in ANSYS CFD, version 2.0",
    },
    RuleInfo {
        id: "bp.les.statistics_time",
        category: Category::Time,
        title: "Averaging time of the time statistics",
        why: "Means and fluctuations of turbulent flow converge slowly: the statistical error of a mean falls only as one over the square root of the averaging time. Averaging starts once the start-up has left the domain (about two flow-through times) and runs for at least about 5 to 10 flow-through times, or many vortex-shedding cycles; RMS values and spectra need more.",
        source: "Menter (2015), Best practice: scale-resolving simulations in ANSYS CFD, version 2.0; Mockett, Knacke & Thiele (2010), Detection of initial transient and estimation of statistical error in time-resolved turbulent flow data, ETMM8",
    },
    RuleInfo {
        id: "bp.physics.non_newtonian_reynolds",
        category: Category::Physics,
        title: "Reference viscosity of a non-Newtonian fluid",
        why: "A non-Newtonian fluid has no one viscosity, so its Reynolds number takes the viscosity it has at the flow's own shear rate. Metzner & Reed's, from the law at the nominal wall shear rate 8V/D, puts the end of laminar pipe flow near 2100, as for a Newtonian fluid; FluidCraft judges laminar or turbulent flow by it. The turbulence model itself takes the law's viscosity cell by cell, but the start values of a run and the viscosity ratio of an inlet's turbulence with no shear rate to go by take the material's one reference viscosity, so with a turbulence model that value should be the one the fluid has in this flow.",
        source: "Metzner & Reed (1955), AIChE J. 1, 434–440; Dodge & Metzner (1959), AIChE J. 5, 189–204; Chhabra & Richardson (2008), Non-Newtonian Flow and Applied Rheology, 2nd ed., ch. 3",
    },
    RuleInfo {
        id: "bp.physics.non_newtonian_wall_functions",
        category: Category::Physics,
        title: "Wall functions with a non-Newtonian fluid",
        why: "Wall functions put the log law of Newtonian fluids at the first cell. Near the wall of a shear-thinning fluid the viscous layer is thicker and the log law shifted, by an amount that depends on the power-law index, and drag-reducing fluids shift it further, so the friction a Newtonian wall function gives is off. Resolving the wall layer (y+ ≈ 1) lets the viscosity follow the shear rate down to the wall.",
        source: "Dodge & Metzner (1959), AIChE J. 5, 189–204; Pinho (2003), J. Non-Newtonian Fluid Mech. 114, 149–184",
    },
    RuleInfo {
        id: "bp.physics.yield_stress_regularisation",
        category: Category::Physics,
        title: "Regularised yield stress",
        why: "Below its yield stress a Bingham, Herschel–Bulkley or Casson fluid does not deform. The solver makes it very viscous there instead (Papanastasiou's regularisation), so unyielded regions creep slowly rather than stand still or move as rigid plugs. Velocities and pressure drops approach the true ones as the regularisation exponent grows, but the shape of the unyielded regions does so slowly: read them from the stress (below the yield stress) rather than from the velocity. A weak regularisation lets the fluid flow where it should not.",
        source: "Papanastasiou (1987), J. Rheol. 31, 385–404; Frigaard & Nouar (2005), J. Non-Newtonian Fluid Mech. 127, 1–26",
    },
    RuleInfo {
        id: "bp.physics.viscosity_bounds",
        category: Category::Physics,
        title: "Viscosity held at its bounds",
        why: "The lowest and highest viscosity keep a law such as the power law finite at rest and at very high shear. Where the viscosity sits at a bound the bound, not the law, sets the flow: over a few cells that does no harm, over a large part of the fluid the result hangs on a number chosen for the solver's sake.",
        source: "Bird, Armstrong & Hassager (1987), Dynamics of Polymeric Liquids, vol. 1, 2nd ed., ch. 4 (the power law's failure at low and high shear rates); Chhabra & Richardson (2008), Non-Newtonian Flow and Applied Rheology, 2nd ed., ch. 1",
    },
    RuleInfo {
        id: "bp.physics.rotating_zone_shape",
        category: Category::Physics,
        title: "Rotating zone that is not round about its axis",
        why: "A frozen rotor solves the flow in the rotating zone as seen from the rotor and the rest as seen from the stator. On a surface of revolution about the axis (a cylinder, a disk, a cone) the frame's own velocity Ω × r runs along the surface, so the zone would not move if it turned and the fluid crosses its surface alike in both frames. Any other surface would sweep through the stator as the rotor turned, which a frozen rotor cannot represent (FluidCraft then has to correct the frame's flux at the surface). Keep the zone round about the axis, around the whole rotor, in the gap between rotor and stator where the flow varies least around the circumference: a surface that cuts blades leaves the cut parts in the wrong frame.",
        source: "Luo, Issa & Gosman (1994), IChemE Symp. Ser. 136, 549–556 (multiple frames of reference); Brucato et al. (1998), Chem. Eng. Sci. 53(21), 3653–3684; ANSYS Fluent Theory Guide (flows with moving reference frames)",
    },
    RuleInfo {
        id: "bp.boundary.rotor_walls_still",
        category: Category::Boundaries,
        title: "Rotating zone with nothing turning in it",
        why: "A rotating zone (frozen rotor) stands for a rotor: its blades and hub turn with the zone, and their motion drives the flow. With every wall at rest the zone only describes the same flow from a turning frame, so it moves no fluid. Walls at rest inside a zone are right only where they are round about the axis (a casing, a shroud); the run warns about others when it starts.",
        source: "Luo, Issa & Gosman (1994), IChemE Symp. Ser. 136, 549–556 (multiple frames of reference); ANSYS Fluent User's Guide (walls moving relative to the adjacent cell zone)",
    },
    RuleInfo {
        id: "bp.physics.frozen_rotor_unsteady",
        category: Category::Physics,
        title: "Frozen rotor where rotor and stator interact",
        why: "A frozen rotor holds the blades in one position relative to the stator (baffles, volute, guide vanes) and gives the flow for that position: close to the time average where the flow at the zone's surface varies little around the circumference, and in a run through time still no blades passing. Where rotor and stator interact strongly (small clearances, forces that swing) the answer depends on the rotor's position; a sliding mesh, whose rotor turns past the stator every time step, follows the interaction.",
        source: "Brucato, Ciofalo, Grisafi & Micale (1998), Chem. Eng. Sci. 53(21), 3653–3684 (impeller boundary conditions, inner–outer and sliding-grid models compared); Gülich (2014), Centrifugal Pumps, 3rd ed., Springer (numerical flow calculations: frozen rotor and transient rotor–stator calculations); ANSYS Fluent Theory Guide (flows using sliding and dynamic meshes)",
    },
    RuleInfo {
        id: "bp.physics.mixing_plane_interaction",
        category: Category::Physics,
        title: "Mixing plane where the rotor–stator interaction matters",
        why: "A mixing plane averages the flow round the circumference at the interface between two blade rows and hands each row the other's averaged profiles: the steady way to run a stage whose rows turn at different speeds or have different pitches, and it gives the stage's circumferentially averaged performance. The averaging removes the unsteadiness that the variation from passage to passage would cause (wakes, shocks, separated flow), so the rows do not interact through time: pressure pulsations, unsteady blade forces and blade-passing tones are not in the result, and a steady run whose reports keep swinging is meeting unsteadiness it cannot represent. Where the interaction is the question, a sliding mesh turns the rotor past the stator in a run through time.",
        source: "Denton (1992), ASME J. Turbomach. 114(1), 18–26 (the mixing plane between blade rows); Ansys Fluent Theory Guide, Release 2024 R2, section 2.3.2.3 (the mixing plane concept: the mixing removes the unsteadiness of circumferential variations such as wakes, shock waves and separated flow)",
    },
    RuleInfo {
        id: "bp.mesh.mixing_plane_position",
        category: Category::Mesh,
        title: "Mixing plane not midway between the rows",
        why: "A mixing plane makes the flow uniform round the circumference where it lies. Next to the upstream row's trailing edges the wakes have not begun to mix; next to the downstream row's leading edges that row's pressure field still varies round the circumference. A uniform profile imposed there is far from the flow it replaces and distorts the flow of the row beside it. About midway across the gap between the rows both have decayed the most.",
        source: "ANSYS CFX-Solver Modeling Guide, Release 2024 R2, section 5.6.3 (domain interfaces placed midway between the rotor and the stator in turbomachinery cases); Ansys Fluent Theory Guide, Release 2024 R2, section 2.3.2.3 (what the mixing removes); FluidCraft (25 % to 75 % of the gap)",
    },
    RuleInfo {
        id: "bp.mesh.mixing_plane_bands",
        category: Category::Mesh,
        title: "Too few bands across a mixing plane",
        why: "Each band of a mixing plane passes one averaged value across the passage (hub to tip on an axial machine, along the axis on a radial one). With few bands the hub and tip flows (end-wall boundary layers, tip leakage) are averaged with the mid-span flow and the next row sees a flatter inflow than the real one. Fluent's mixing-plane interface asks for up to 40 equal bands and removes those with too few faces; FluidCraft makes about one band per face across the passage, merges bands until each has faces on both sides, and asks for at least 10.",
        source: "Ansys Fluent User's Guide, Release 2024 R2, section 14.3.1.3 (mixing-plane interface: up to 40 equal-width bands, bands with zero or very few faces removed); FluidCraft (at least 10 bands)",
    },
    RuleInfo {
        id: "bp.run.mixing_plane_imbalance",
        category: Category::Convergence,
        title: "Mass flow out of balance across a mixing plane",
        why: "FluidCraft passes each band's mass flow across a mixing plane exactly at every iteration, as a mass-flow inlet does, so at the end of the run the two sides differ only by how much the flow still changed in the last iteration, or where the flow turned back through the plane and those bands passed nothing on. More than 0.5 % means the run has not settled at the plane: the stage's flow, pressure rise and losses are not yet those of the converged solution. Where the flow turns back, area averaging is steadier until it goes one way.",
        source: "ANSYS Fluent 12.0 Theory Guide (2009), section 2.3.2 (a pressure outlet paired with a mass-flow inlet conserves mass across the mixing plane; under-relaxation of the profiles); Ansys Fluent Theory Guide, Release 2024 R2, section 2.3.2.4 (start with area averaging where the flow turns back); FluidCraft (0.5 % at most)",
    },
    RuleInfo {
        id: "bp.physics.rotation_axis",
        category: Category::Physics,
        title: "Rotation axis not of unit length",
        why: "FluidCraft takes the axis's direction only: the rate is the rpm, right-handed about the axis (thumb along the axis, fingers the way the rotor turns). In some programs the vector's length is the angular speed, so an axis of another length is worth a look; as a unit vector it reads one way only. A zone without an axis of its own turns about its cylinder's axis, and a box or sphere needs one (the set-up check asks for it).",
        source: "Batchelor (1967), An Introduction to Fluid Dynamics, Cambridge University Press (motion relative to rotating axes: the angular velocity vector)",
    },
    RuleInfo {
        id: "bp.physics.rotation_solver",
        category: Category::Physics,
        title: "Rotating parts on a solver that does not turn them",
        why: "Only FluidCraft's pressure-based finite-volume solver has rotating zones, in single-phase runs and with a free surface. The lattice Boltzmann method turns a wall about an axis of its own, such as a wheel, and the density-based solver slides walls and turns none. A rotor in a zone stands still in both and drives no flow.",
        source: "FluidCraft (set-up check)",
    },
    RuleInfo {
        id: "bp.disk.advance_ratio",
        category: Category::Physics,
        title: "Propeller working beyond its open-water curve",
        why: "A propeller disk on its open-water curve reads KT and KQ at the advance ratio J = V_A/(nD). Beyond the curve's rows they are held at the end values, so the thrust and torque no longer follow the flow. At the free-stream speed U, J₀ = U/(nD); a hull's wake only lowers it (J = (1 − w) J₀, the wake fraction w about 0.2 to 0.4 behind single-screw ships), so a J₀ below the curve is beyond it for sure, and one above it is worth checking after the run.",
        source: "ITTC 7.5-03-03-01 (2024), Practical guidelines for ship self-propulsion CFD; Carlton (2019), Marine Propellers and Propulsion, 4th ed. (open-water characteristics; the wake field)",
    },
    RuleInfo {
        id: "bp.disk.momentum_theory",
        category: Category::Physics,
        title: "Braking disk loaded beyond momentum theory",
        why: "A disk that takes momentum out of the flow (a turbine, a screen) slows it to (1 − 2a) U far behind it, with C_T = 4a(1 − a). C_T = 1 at a = ½ is the most momentum theory allows: beyond it the far wake would flow backwards. Real disks reach C_T up to about 2 in the turbulent wake state, where the flow behind them is unsteady and mixes strongly, which a steady actuator disk does not capture.",
        source: "Glauert (1926), A general theory of the autogyro, ARC R&M 1111 (turbulent wake state); Burton, Jenkins, Sharpe & Bossanyi (2011), Wind Energy Handbook, 2nd ed., ch. 3 (the actuator disc concept; the turbulent wake state)",
    },
    RuleInfo {
        id: "bp.disk.cells",
        category: Category::Mesh,
        title: "Cells in a propeller disk or fan",
        why: "A disk's force acts on the cells inside it. With fewer than 10 cells along its radius the load across the radius and the slipstream's contraction are smeared, and with fewer than 3 through its thickness its pressure jump sits in one or two cell layers, where the velocities wiggle next to it. A refinement zone around the disk gives it its own cells. The cells of a lattice share the disk's volume, so there its thickness is of no consequence; they follow from the part and the refinement boxes around it.",
        source: "ITTC 7.5-03-03-01 (2024), Practical guidelines for ship self-propulsion CFD, §2.1.2 (at least 10 cells along the propeller's radius, 10 through its axial extent)",
    },
    RuleInfo {
        id: "bp.mesh.sliding_interface",
        category: Category::Mesh,
        title: "Sliding mesh without a seam about the axis",
        why: "A sliding mesh turns the rotor's cells with the rotor every time step, and they slide past the stator's along the surface between them. That surface must be a mesh interface (the rotor meshed apart, a cell zone of its own) and must not move normal to itself as the rotor turns: a surface of revolution about the axis (a cylinder in the gap between the blade tips and the stator, the discs or cones that close it), so the two sides keep touching and every face stays covered. FluidCraft's block and automated meshes are made in one piece, with no such seam: import a mesh made elsewhere, or use the frozen rotor. When the run starts, the solver checks that every sliding interface is a surface of revolution about the axis and that the rotor's cells meet the rest only there.",
        source: "Rai (1986), J. Comput. Phys. 62(2), 472–503 (conservative sliding zonal boundaries); ANSYS Fluent 12.0 User's Guide (2009), section 11.2.1 (sliding meshes: requirements and constraints)",
    },
    RuleInfo {
        id: "bp.time.sliding_step",
        category: Category::Time,
        title: "Degrees a sliding rotor turns per time step",
        why: "A sliding mesh moves the rotor by Ω Δt every time step. The ITTC's guidelines ask that a propeller advance 0.5° to 2° per time step: with larger steps the blades jump past the stator's cells, and their wakes and pressure pulses at the blade-passing frequency are smeared or lost; smaller steps cost more steps per revolution for little gain, unless something else in the flow needs them. FluidCraft's automatic time step turns the fastest sliding rotor 1° per step (Δt = 1/(6 rpm)); an LES or DES takes the smaller of it and its Courant step.",
        source: "ITTC Recommended Procedures and Guidelines 7.5-03-03-01 (2014), Practical Guidelines for Ship Self-Propulsion CFD (the propeller advances 0.5° to 2° per time step)",
    },
    RuleInfo {
        id: "bp.run.sliding_revolutions",
        category: Category::Time,
        title: "Revolutions before a sliding mesh repeats itself",
        why: "A sliding mesh starts from its initial condition and takes several revolutions before the flow repeats from one revolution to the next (the periodic state): laminar flow in stirred tanks started from rest took about 15 revolutions at Re = 40 and 35 at Re = 1200. Torque, forces and time statistics taken before then still carry the start-up. Compare what the run watches (the torque, a force, the velocity at a point) over two periods in a row: it is periodic when it changes by less than a few per cent. FluidCraft asks for at least 5 revolutions, its own lower bound for a run started from a frozen rotor, and starts automatic time statistics no earlier.",
        source: "Bakker, LaRoche, Wang & Calabrese (1997), Chem. Eng. Res. Des. 75(A1), 42–44 (sliding mesh simulation of laminar flow in stirred reactors); ANSYS Fluent 12.0 User's Guide (2009), section 11.2.3 (solution strategies for sliding meshes: a change under 5 % from one period to the next)",
    },
    RuleInfo {
        id: "bp.physics.sliding_start",
        category: Category::Physics,
        title: "Start a sliding mesh from a frozen rotor",
        why: "A frozen rotor gives in one steady run a flow close to the rotor–stator flow, and its flow field is the usual initial condition of a sliding mesh: the run through time then starts from a developed flow instead of from rest, and reaches its periodic state in fewer revolutions. In FluidCraft: run the case with the zone a frozen rotor and the physics steady, then set the zone to sliding mesh and the physics to transient, and continue from that run's restart file (run.resume); the rotor starts where it was meshed, the cells' fields are read and the time stepping starts afresh.",
        source: "ANSYS Fluent 12.0 Theory Guide (2009), section 2.3.1 (the multiple reference frame model: its flow field as the initial condition of a transient sliding mesh calculation); Bakker, LaRoche, Wang & Calabrese (1997), Chem. Eng. Res. Des. 75(A1), 42–44",
    },
    RuleInfo {
        id: "bp.physics.frozen_rotor_free_surface",
        category: Category::Physics,
        title: "Frozen rotor across a free surface",
        why: "A frozen rotor solves the flow in its zone as steady in the rotor's frame: the blades stand in one position, and the fraction of liquid in the zone is carried with the flow relative to the rotor. A free surface in the zone is then held steady in that frame. That is right for a surface round about the axis, which is steady in both frames: a closed tank turning as a whole (the paraboloid of solid-body rotation), or the central vortex of an unbaffled stirred tank, which has been computed with the volume of fluid and a multiple reference frame. A surface the blades disturb as they pass, the waves of a propeller near the surface or the surface of a baffled tank, is frozen to the rotor instead. Keep the zone below the surface, only just enclosing the rotor, or turn the rotor through time with a sliding mesh.",
        source: "Luo, Issa & Gosman (1994), IChemE Symposium Series 136, 549–556 (multiple frames of reference: the flow steady in the impeller's frame); Glover & Fitzpatrick (2007), Chem. Eng. J. 127(1–3), 11–22 (the vortex of an unbaffled stirred tank with the volume of fluid and a multiple reference frame); ANSYS Fluent 12.0 Theory Guide (2009), section 2.3.1",
    },
    RuleInfo {
        id: "bp.physics.sliding_free_surface",
        category: Category::Physics,
        title: "Free surface through a sliding interface",
        why: "A sliding mesh glues the rotor's cells to the stator's along the interface anew every time step: the faces between them are new pieces each step, cut to fit, and the cells beside the interface meet through slivers. FluidCraft carries the fraction of liquid through them conservatively (what leaves one cell through a piece enters the other in full) and keeps it bounded, but the compressive scheme that keeps the surface sharp builds its face values along the line between the two cells' centres, which runs at odd angles through the slivers, so a surface that runs through the interface is smeared there. The vortex a rotor makes can also reach its interface as the rotor speeds up. Mesh the rotor's zone to only just enclose the rotor, and keep its interface clear of the surface.",
        source: "Rai (1986), J. Comput. Phys. 62(2), 472–503 (conservative sliding zonal boundaries); Ubbink & Issa (1999), J. Comput. Phys. 153(1), 26–50 (compressive interface capturing on arbitrary meshes)",
    },
    RuleInfo {
        id: "bp.time.sliding_courant",
        category: Category::Time,
        title: "Courant number at a sliding interface",
        why: "Next to a sliding interface the cells turn with the rotor, and the fluids cross the interface's pieces relative to them. With a Courant number above 1 there (relative to the moving faces) the liquid crosses more than a cell in a time step through pieces that change every step: the explicit transport of the fraction sub-cycles to stay bounded, but the surface is smeared and the momentum it carries lags. Keep it below 1 at the interface, as everywhere in an explicit fraction transport, and turn the rotor 0.5° to 2° per step; FluidCraft's automatic time step takes the smaller of the free surface's Courant step and the step that turns the rotor 1°.",
        source: "Courant, Friedrichs & Lewy (1928), Math. Ann. 100, 32–74; Ubbink & Issa (1999), J. Comput. Phys. 153(1), 26–50 (the interface Courant number); ITTC Recommended Procedures and Guidelines 7.5-03-03-01 (2014), Practical Guidelines for Ship Self-Propulsion CFD (0.5° to 2° per time step)",
    },
    RuleInfo {
        id: "bp.blade.cells",
        category: Category::Mesh,
        title: "Cells along a blade-element disk's radius",
        why: "A disk on its blade elements loads each annulus by its blade sections, about one annulus per cell. The load changes fastest towards the tip, where Prandtl's tip loss takes it from nearly full to zero over about the outer fifth of the radius (three blades at a tip speed ratio of 7). With fewer than 20 cells along the radius that fall sits in three or four cells, and the tip's share of the thrust and torque comes out coarse.",
        source: "Glauert (1935), Airplane propellers, in Durand (ed.), Aerodynamic Theory, vol. IV, div. L (Prandtl's tip-loss factor); Mikkelsen (2003), Actuator disc methods applied to wind turbines, PhD thesis, DTU",
    },
    RuleInfo {
        id: "bp.blade.polar_default",
        category: Category::Physics,
        title: "Blade sections without polars",
        why: "A blade without polars takes thin-aerofoil theory: C_L = 2π α (α in radians) with a fixed drag coefficient of 0.01. It knows no camber, no stall and no Reynolds-number effect, so the rotor's thrust and torque are a first estimate. Measured or computed polars at the rotor's Reynolds number make them trustworthy.",
        source: "Abbott & von Doenhoff (1959), Theory of Wing Sections, Dover (thin-aerofoil theory; section drag of smooth aerofoils)",
    },
    RuleInfo {
        id: "bp.blade.polar_range",
        category: Category::Physics,
        title: "Angle of attack beyond the polars",
        why: "A rotor's sections read C_L and C_D from their polars at the angle of attack the flow gives them. Beyond the table's rows the coefficients are held at its end values, which is no stall model: the run's thrust and torque no longer follow the flow there. Polars extended past stall (measured, or extrapolated as Viterna & Corrigan proposed) or a check of the pitch, the rotation rate and its sense fixes it.",
        source: "Viterna & Corrigan (1982), Fixed pitch rotor performance of large horizontal axis wind turbines, NASA CP-2230 (post-stall extrapolation of polars); Hansen (2015), Aerodynamics of Wind Turbines, 3rd ed., ch. 6",
    },
    RuleInfo {
        id: "bp.line.cells",
        category: Category::Mesh,
        title: "Cells along an actuator line rotor's radius",
        why: "An actuator line spreads each blade's force over a few cells and resolves the tip vortices it sheds. Troldborg resolved the rotor's radius with 30 cells; with fewer than 15 (30 across the rotor) the blades' loading and the wake's tip vortices are smeared over a few cells each.",
        source: "Troldborg (2008), Actuator line modeling of wind turbine wakes, PhD thesis, DTU, §2.4 (30 grid points per rotor radius)",
    },
    RuleInfo {
        id: "bp.line.time_step",
        category: Category::Time,
        title: "Actuator line tips jumping cells",
        why: "An actuator line turns with the rotor every time step. When its tips move more than one cell per step, the force skips the cells in between and the wake is shed in pieces; the tips move λ times faster than the flow, so a time step from the flow's Courant number is too long. One cell per step at the tip speed Ω R is the limit; FluidCraft takes it when the time step is left to it.",
        source: "Troldborg (2008), Actuator line modeling of wind turbine wakes, PhD thesis, DTU, §3.3 (the tip should not move more than one grid spacing per time step)",
    },
    RuleInfo {
        id: "bp.line.width",
        category: Category::Mesh,
        title: "Actuator line Gaussian width against the cells",
        why: "Each point's force is spread with a Gaussian of width ε. Narrower than about 2 cells and the loading along the blade oscillates (Troldborg found it at 1.5 cells, and settled on 2); much wider than the mesh needs and it smooths the loading and thickens the wake. For the blade alone the best ε is 0.14 to 0.25 of its chord, which few meshes resolve, and Jha et al. vary ε along the span with the chord.",
        source: "Troldborg (2008), Actuator line modeling of wind turbine wakes, PhD thesis, DTU, §3.2; Martínez-Tossas, Churchfield & Meneveau (2017), Wind Energy 20(6), 1083–1096; Jha, Churchfield, Moriarty & Schmitz (2014), Journal of Solar Energy Engineering 136(3), 031003",
    },
    RuleInfo {
        id: "bp.line.points",
        category: Category::Mesh,
        title: "Points along an actuator line",
        why: "An actuator line computes its force at points along each blade. Points farther apart than the Gaussian is wide leave the force rippling along the line, by about 2 exp(−π² ε²/Δr²) (17 % at twice ε). Fewer than about 25 points leave the tip loss's fall over the outer fifth of the blade to four or five of them.",
        source: "Sørensen & Shen (2002), Numerical modeling of wind turbine wakes, Journal of Fluids Engineering 124(2), 393–399 (the actuator line); Troldborg (2008), PhD thesis, DTU (30 grid points per rotor radius)",
    },
    RuleInfo {
        id: "bp.reports.split_parts",
        category: Category::Mesh,
        title: "A part that is one surface",
        why: "An STL file holds triangles and no names, so the part is one surface and a force report on it gives the load on all of it. To see where the drag comes from (wheels, mirrors, the body) the part has to be cut into surfaces. Separate pieces, such as houses in one file or the wheels of a car, only have to be taken apart; else cutting where neighbouring triangles bend sharply follows the edges a designer drew. Each piece can then be renamed and reported on.",
        source: "Siemens STAR-CCM+ user guide (Surfaces: Split by Angle, Split Non-Contiguous), the usual way to get loads per component of an imported surface mesh; ERCOFTAC BPG (post-processing of integral quantities)",
    },
    RuleInfo {
        id: "bp.reports.per_surface",
        category: Category::Convergence,
        title: "Load on the whole body only",
        why: "A force report on a body of several surfaces gives the sum. The breakdown per surface shows which surface carries the load, which the total hides: two cars with the same drag can lose it in different places.",
        source: "ERCOFTAC BPG (post-processing of integral quantities); Hucho, Aerodynamics of Road Vehicles (drag contributions of components)",
    },
    RuleInfo {
        id: "bp.physics.roughness_solver",
        category: Category::Physics,
        title: "Rough walls on a solver that has none",
        why: "FluidCraft's pressure-based finite-volume solver (one fluid, RANS or DES) takes a wall's roughness: its turbulence models shift their law of the wall by it. The walls of the lattice Boltzmann method do so where they take the friction of the law of the wall, by themselves from a Reynolds number of 500 000 on. Elsewhere there, and in the density-based solver, the free-surface solver and the two-fluid (Eulerian) solver, rough walls are as smooth, so their friction comes out too low. Under a steady wind the lattice method takes no friction off a rough ground at all, so that the wind keeps its profile. Where gusts come in with the wind, they bring down what the ground takes, and it takes the friction of the land.",
        source: "FluidCraft (set-up check)",
    },
    RuleInfo {
        id: "bp.physics.gusts_solver",
        category: Category::Physics,
        title: "Gusts on a solver that models them",
        why: "A wind over land is turbulent. The lattice Boltzmann solver follows the gusts one by one as they are carried through the domain, so it needs them at the inlet. The finite-volume solver has all of them in its turbulence model: the wind profile gives it the turbulent energy and the dissipation of the land upstream, and gusts at the inlet would count them twice.",
        source: "Richards & Hoxey (1993), Appropriate boundary conditions for computational wind engineering models using the k-ε turbulence model, J. Wind Eng. Ind. Aerodyn. 46–47, 145–153; FluidCraft (set-up check)",
    },
    RuleInfo {
        id: "bp.physics.roughness_low_y_plus",
        category: Category::Physics,
        title: "Rough walls with a fine mesh at the wall (low y+)",
        why: "FluidCraft gives rough walls the rough law of the wall at any y+, written with a virtual wall origin below the real one, so a mesh made for y+ ≈ 1 works for them: k-ω SST and k-ω take the shifted origin as Knopp et al. do, Spalart–Allmaras as Aupoix & Spalart do, realizable k-ε in its two-layer zone. Where the grains reach out of the viscous sublayer (k_s+ above about 5) such fine cells resolve nothing the law does not give. A transition model has no roughness-induced transition: rough walls get the turbulent rough law while the model decides elsewhere where the boundary layer turns turbulent.",
        source: "Knopp, Eisfeld & Calvo (2009), A new extension for k-ω turbulence models to account for wall roughness, Int. J. Heat Fluid Flow 30(1), 54–65; Aupoix & Spalart (2003), Extensions of the Spalart–Allmaras turbulence model to account for wall roughness, Int. J. Heat Fluid Flow 24(4), 454–462; Wilcox (2006), Turbulence Modeling for CFD, 3rd ed., DCW Industries (surface roughness)",
    },
    RuleInfo {
        id: "bp.physics.hull_roughness",
        category: Category::Physics,
        title: "Hull roughness and the ITTC roughness allowance",
        why: "Model ships in towing tanks are smooth; a full-size hull is not, and the ITTC 1978 method adds its paint to the friction afterwards as the roughness allowance ΔC_F = 0.044 [(AHR/L)^(1/3) − 10 Re^(−1/3)] + 0.000125, with the average hull roughness AHR = 150 μm for a new ship. A CFD hull either is smooth and gets ΔC_F added, or carries its roughness as an equivalent sand-grain height (about 30 μm for fresh antifouling paint) and gets nothing added: adding both counts the roughness twice. At model scale the same paint hides in the viscous sublayer and changes nothing.",
        source: "ITTC Recommended Procedure 7.5-02-03-01.4, 1978 ITTC Performance Prediction Method (Townsin's roughness allowance, 17th ITTC 1984); Townsin, Byrne, Svensen & Milne (1981), Trans. SNAME 89, 295–318; Schultz (2007), Effects of coating roughness and biofouling on ship resistance and powering, Biofouling 23(5), 331–341",
    },
    RuleInfo {
        id: "bp.physics.curvature_correction",
        category: Category::Physics,
        title: "Curvature correction for flow that turns",
        why: "Eddy-viscosity models such as k-ω SST and Spalart–Allmaras take the turbulence's production from the strain rate alone, so they miss what rotation and curved streamlines do to the eddies: where the flow's angular momentum grows away from the centre of its turn (along the convex wall of a bend, on the suction side of a rotating channel, in a gap whose outer wall turns) the eddies are damped; where it falls away from the centre (along a concave wall, on a rotating channel's pressure side, around a rotor in a casing at rest) they are stirred up. In rotating machinery, swirling flow, cyclones and strongly curved ducts the plain models then get the turbulence wrong, and with it the losses, the decay of the swirl and where the flow separates. The curvature correction multiplies the production by a factor between 0 and 1.25 from the rotation of the flow and the turning of its strain along the streamlines; it costs little and leaves a straight shear flow as it was.",
        source: "Spalart & Shur (1997), On the sensitization of turbulence models to rotation and curvature, Aerosp. Sci. Technol. 1(5), 297–302; Shur, Strelets, Travin & Spalart (2000), Turbulence modeling in rotating and curved channels: assessing the Spalart–Shur correction, AIAA J. 38(5), 784–792; Smirnov & Menter (2009), Sensitization of the SST turbulence model to rotation and curvature by applying the Spalart–Shur correction term, J. Turbomach. 131(4), 041010",
    },
    RuleInfo {
        id: "bp.physics.ke_stagnation",
        category: Category::Physics,
        title: "k-ε production where the flow runs into a body",
        why: "The standard and RNG k-ε models take the production of turbulence from the strain rate alone, ν_t S². Where the flow runs into a body the strain is large and the flow hardly rotates, and there the models make far too much turbulence (the stagnation-point anomaly): it is carried along the body, thickens its boundary layers, weakens or removes the separation at its front edges and smears its wake. Kato and Launder's production, ν_t S Ω, puts the vorticity in place of one strain rate: it is the same in a shear layer and almost nothing where the flow stagnates. Realizable k-ε bounds its production by its own variable C_μ and needs no such fix.",
        source: "Kato & Launder (1993), The modelling of turbulent flow around stationary and vibrating square cylinders, Proc. 9th Symposium on Turbulent Shear Flows, Kyoto, 10.4; Durbin (1996), On the k-ε stagnation point anomaly, Int. J. Heat Fluid Flow 17(1), 89–90",
    },
    RuleInfo {
        id: "bp.physics.qcr_corners",
        category: Category::Physics,
        title: "Corners along the flow with a linear eddy-viscosity model",
        why: "In a straight duct whose section has corners, the turbulence drives a secondary flow in the planes across it: pairs of vortices that carry fluid along the bisectors into the corners and back out along the walls (Prandtl's secondary flow of the second kind). It comes from differences between the turbulent normal stresses across the flow, which a linear (Boussinesq) eddy-viscosity model makes equal, so Spalart–Allmaras and k-ω SST give none: the friction comes out too uneven along the walls, and the separation where corners meet an adverse pressure gradient (wing–body junctions, inlets, diffusers) is missed or misplaced. The quadratic constitutive relation (QCR) adds a term quadratic in the velocity gradient to the stresses and gives the secondary flow, at little cost.",
        source: "Bradshaw (1987), Turbulent secondary flows, Annu. Rev. Fluid Mech. 19, 53–74; Gavrilakis (1992), Numerical simulation of low-Reynolds-number turbulent flow through a straight square duct, J. Fluid Mech. 244, 101–129; Spalart (2000), Strategies for turbulence modelling and simulations, Int. J. Heat Fluid Flow 21(3), 252–263",
    },
    RuleInfo {
        id: "bp.physics.rsm_wall_y_plus",
        category: Category::Physics,
        title: "Reynolds stress model on a coarse wall",
        why: "The SSG/LRR-ω Reynolds stress model is formulated and calibrated with the viscous sublayer resolved: its stresses vanish at the wall and its ω takes the wall value of Menter's k-ω models at a first cell of y+ about 1, as on the grids its authors verified it on. With the first cells beyond the sublayer the model has no calibrated wall function; FluidCraft then blends its wall cells towards the log law, a plain approximation whose skin friction and near-wall stresses are not validated. The EARSM carries the all-y+ treatment of the k-ω models and gives the anisotropic stresses at any y+.",
        source: "Eisfeld, Rumsey & Togiti (2016), Verification and validation of a second-moment-closure model, AIAA J. 54(5), 1524–1541; Cécora, Radespiel, Eisfeld & Probst (2015), Differential Reynolds-stress modeling for aeronautics, AIAA J. 53(3), 739–755; Hellsten (2005), New advanced k-ω turbulence model for high-lift aerodynamics, AIAA J. 43(9), 1857–1869",
    },
    RuleInfo {
        id: "bp.physics.earsm_corners",
        category: Category::Physics,
        title: "Corners along the flow with a k-ε or k-ω model",
        why: "In a straight duct whose section has corners, the turbulence drives a secondary flow in the planes across it: vortices that carry fluid along the bisectors into the corners and back out along the walls (Prandtl's secondary flow of the second kind), from the differences between the turbulent normal stresses. A linear eddy-viscosity model makes those stresses equal, so the k-ε models and Wilcox's k-ω give no secondary flow, and they take no quadratic constitutive relation. An explicit algebraic Reynolds stress model takes the stresses from the strain and the rotation of the flow and gives the corner vortices at the cost of a two-equation model.",
        source: "Bradshaw (1987), Turbulent secondary flows, Annu. Rev. Fluid Mech. 19, 53–74; Gavrilakis (1992), Numerical simulation of low-Reynolds-number turbulent flow through a straight square duct, J. Fluid Mech. 244, 101–129; Wallin & Johansson (2000), An explicit algebraic Reynolds stress model for incompressible and compressible turbulent flows, J. Fluid Mech. 403, 89–132; Hellsten (2005), AIAA J. 43(9), 1857–1869",
    },
    RuleInfo {
        id: "bp.boundary.transition_inlet_decay",
        category: Category::Boundaries,
        title: "Free-stream turbulence that decays before it reaches the body",
        why: "The γ-Reθ transition model takes the onset of transition from the free-stream turbulence intensity at the body, through its onset correlation. Between the inlet and the body nothing produces turbulence, and k-ω SST lets it decay: k falls as (1 + β ω t)^(−β*/β) after a time t, the faster the lower the inlet's eddy-viscosity ratio. Over a few body lengths at a ratio of 10, half of a 1 % intensity can be gone, and the model then puts transition far downstream of where the inlet's intensity would. The inlet's eddy-viscosity ratio sets the decay: Langtry & Menter set theirs so that the intensity along the plate matched the measured one, and Spalart & Rumsey give the decay in closed form.",
        source: "Langtry & Menter (2009), Correlation-based transition modeling for unstructured parallelized computational fluid dynamics codes, AIAA J. 47(12), 2894–2906; Spalart & Rumsey (2007), Effective inflow conditions for turbulence models in aerodynamic calculations, AIAA J. 45(10), 2544–2553",
    },
    RuleInfo {
        id: "bp.physics.transition_moving_frame",
        category: Category::Physics,
        title: "γ-Reθ transition model in a moving frame",
        why: "The γ-Reθ model's correlations take the local flow speed: the turbulence intensity 100 √(2k/3)/U and the pressure-gradient parameter of its onset correlation, and the time scale of its R̃e_θt equation. That makes the model depend on the frame it is solved in (it is not Galilean invariant): in a rotating zone, whose velocities are the absolute ones, or around a moving body, the speed it sees is not the speed of the flow relative to the walls, and the predicted onset moves. Menter et al. built the one-equation γ model from Galilean-invariant quantities to remove this.",
        source: "Menter, Smirnov, Liu & Avancha (2015), A one-equation local correlation-based transition model, Flow Turbul. Combust. 95, 583–619; Langtry & Menter (2009), AIAA J. 47(12), 2894–2906",
    },
    RuleInfo {
        id: "bp.physics.ebke_rough_wall",
        category: Category::Physics,
        title: "Elliptic-blending k-ε model next to rough walls",
        why: "The elliptic-blending k-ε model is resolved to the wall with the conditions of a smooth one: k = 0, v²/k = 0 and the blending coefficient 0 on the wall, ε from the wall cell's k. FluidCraft gives a rough wall the shear of the rough law of the wall whatever the model, but the model's turbulence next to the wall stays that of a smooth wall, too weak for a rough one, and the friction and heat transfer downstream follow it. k-ω SST and the realizable k-ε model hold their near-wall values at a virtual origin below the rough wall, as the rough-wall extensions of the k-ω and Spalart–Allmaras models do.",
        source: "Billard & Laurence (2012), A robust k–ε–v²/k elliptic blending turbulence model applied to near-wall, separated and buoyant flows, Int. J. Heat Fluid Flow 33, 45–58; Knopp, Eisfeld & Calvo (2009), A new extension for k–ω turbulence models to account for wall roughness, Int. J. Heat Fluid Flow 30, 54–65; Aupoix & Spalart (2003), Extensions of the Spalart–Allmaras turbulence model to account for wall roughness, Int. J. Heat Fluid Flow 24, 454–462",
    },
    RuleInfo {
        id: "bp.boundary.ebke_free_stream",
        category: Category::Boundaries,
        title: "Elliptic-blending k-ε model in a quiet free stream",
        why: "A model resolved to the wall decides by itself where a boundary layer's turbulence starts to grow from the free stream's: with very little free-stream turbulence the boundary layer can stay laminar far downstream and then turn turbulent where the model's equations let the turbulence grow, not where the real flow does (Rumsey's apparent transition). The elliptic-blending k-ε model behaves so: on the NASA flat plate at Re = 5·10⁶ per metre it stays laminar over the whole plate with an inlet eddy-viscosity ratio of 0.009, TMR's free stream for the k-ω models, and turns turbulent near the leading edge with 1 % intensity at a ratio of 10. A ratio of 10 at the inlet gives a fully turbulent boundary layer, as the model's calibration assumes.",
        source: "Rumsey (2007), Apparent transition behavior of widely-used turbulence models, Int. J. Heat Fluid Flow 28(6), 1460–1471; Spalart & Rumsey (2007), Effective inflow conditions for turbulence models in aerodynamic calculations, AIAA J. 45(10), 2544–2553; Billard & Laurence (2012), Int. J. Heat Fluid Flow 33, 45–58",
    },
    RuleInfo {
        id: "bp.domain.size",
        category: Category::Domain,
        title: "Domain size around the body",
        why: "Boundaries too close to the body push on the flow: the inlet and sides change the pressure around it, and an outlet inside the wake reflects it. For flow along +X: at least 2 body lengths towards −X, 5 towards +X and 1.5 towards ±Y and ±Z.",
        source: "ITTC 7.5-03-02-03 (1–2 L before a ship, 3–5 L behind it); COST 732 (5 H before a building, 15 H behind it)",
    },
    RuleInfo {
        id: "bp.domain.blockage",
        category: Category::Domain,
        title: "Room around a blunt body",
        why: "The air slows down before a blunt body and makes way for it. An inlet and sides close to the body hold the air at full speed there, which raises the drag: by 37 % for a cube on the ground with the inlet and the sides 2 of its lengths away, by 6 % at 5 and by 3 % at 8.",
        source: "FluidCraft's runs of a cube and a disc in 13 rooms (k-ω SST); Maskell, ARC R&M 3400 (1965)",
    },
    RuleInfo {
        id: "bp.domain.sea_size",
        category: Category::Domain,
        title: "Size of the sea around a drop",
        why: "The sea needs room for the dive, the forward run and the first waves; about 100–150 m for a lifeboat, more with waves, so waves do not reflect from the sides.",
        source: "FluidCraft lifeboat practice (100–150 m sea); ITTC 7.5-03-02-03",
    },
    RuleInfo {
        id: "bp.mesh.free_surface_band",
        category: Category::Mesh,
        title: "Refinement band at the free surface",
        why: "The free surface is captured only where cells are fine; a band too thin or too coarse smears the splash and the waves the drop makes.",
        source: "FluidCraft lifeboat practice (graded free-surface band); ITTC 7.5-03-02-03 (free-surface refinement)",
    },
    RuleInfo {
        id: "bp.mesh.hull_cells",
        category: Category::Mesh,
        title: "Cells on the hull",
        why: "Slamming pressures and the hull's boundary layer need fine cells around the hull; coarse ones under-predict the peak pressures.",
        source: "FluidCraft lifeboat practice (fine overset zone around the hull); ITTC 7.5-03-02-03",
    },
    RuleInfo {
        id: "bp.boundary.inlet_turbulence",
        category: Category::Boundaries,
        title: "Inlet turbulence level",
        why: "Free streams of wind tunnels and open air have 0.1–5 % turbulence; very high intensity or eddy-viscosity ratio thickens boundary layers and moves transition and separation.",
        source: "Spalart & Rumsey (2007), Effective inflow conditions for turbulence models in aerodynamic calculations, AIAA J. 45(10)",
    },
    RuleInfo {
        id: "bp.boundary.reflecting_sides",
        category: Category::Boundaries,
        title: "Far sides that reflect shocks",
        why: "Walls and symmetry planes on a domain's far sides reflect pressure waves and shocks: in supersonic flow the bow shock bounces back onto the body or its wake, and in transonic flow they hold the flow in like a closed wind tunnel, which moves the shocks and can choke it. A free-stream (far-field) boundary lets the waves leave.",
        source: "Blazek (2015), Computational Fluid Dynamics: Principles and Applications, 3rd ed. (far-field boundary conditions)",
    },
    RuleInfo {
        id: "bp.boundary.wind_profile",
        category: Category::Boundaries,
        title: "Wind profile for a body on the ground",
        why: "Wind over sea or land is slower near the surface and more turbulent than a wind-tunnel stream; a uniform inflow overestimates the wind low down and the loads and plume paths it drives. Best practice for buildings and platforms is a log-law profile with consistent k and ε or ω.",
        source: "Richards & Hoxey (1993), Appropriate boundary conditions for computational wind engineering models using the k-ε turbulence model, J. Wind Eng. Ind. Aerodyn. 46–47; COST Action 732 (Franke et al., 2007)",
    },
    RuleInfo {
        id: "bp.boundary.ground_roughness",
        category: Category::Boundaries,
        title: "Ground of another roughness than the wind",
        why: "A wind profile at the inlet holds downstream only over ground of the roughness it was made for: over smoother ground the wind near the ground speeds up and its turbulence fades, over rougher ground the opposite, so the body meets another wind than the inlet's (the empty domain is not horizontally homogeneous). Give the ground the profile's roughness length z₀. FluidCraft's rough law of the wall takes z₀ itself, or a sand-grain height k_s ≈ 32.6 z₀; the k_s = 9.793 z₀/C_s of Blocken et al. is for the wall functions of other programs, which also need the first cell centre above k_s.",
        source: "Richards & Hoxey (1993), J. Wind Eng. Ind. Aerodyn. 46–47, 145–153; Blocken, Stathopoulos & Carmeliet (2007), CFD simulation of the atmospheric boundary layer: wall function problems, Atmos. Environ. 41(2), 238–252; COST Action 732 (Franke et al., 2007)",
    },
    RuleInfo {
        id: "bp.mesh.lattice_resolution",
        category: Category::Mesh,
        title: "Cells across the body (lattice Boltzmann)",
        why: "Drag converges with cells across the body. At Re 100 a sphere is 5.8 % off at 12 cells and 2.9 % at 20, and 32 or more give numbers to use there. Those are laminar numbers: a higher Reynolds number needs more cells for the same accuracy, and where the grid cannot resolve it at all the lattice switches a turbulence model on and forces are indicative only (bp.mesh.lattice_under_resolved).",
        source: "FluidCraft VALIDATION.md (sphere at Re 100, DFG cylinders); Krüger et al., The Lattice Boltzmann Method (2017)",
    },
    RuleInfo {
        id: "bp.mesh.lattice_under_resolved",
        category: Category::Mesh,
        title: "Reynolds number the lattice grid cannot resolve",
        why: "FluidCraft runs the lattice Boltzmann solver without a turbulence model only while its relaxation time stays at or above 0.51, which caps the Reynolds number a grid can resolve at about 15 times its cells across the body. Above the cap it switches a Smagorinsky large-eddy model on to keep the run stable, and the result shows the flow but its forces are not numbers to use. In FluidCraft's validation a sphere at Re 1000 on 16 cells per diameter gave a drag coefficient of about 0.75 against about 0.44 from the standard correlation (70 % high), and a square cylinder at Re 22 000 on 10 cells per side gave a mean drag 8.5 % low and a shedding frequency 25 % high (11 % low and 20 % high with the cumulant collision). From a Reynolds number of 500 000 the walls take the friction of the law of the wall instead of holding the air (Wall treatment in the physics can say otherwise): between walls and in pipes that friction is right within 10 %, and a car-like body on 32 cells had a drag coefficient of 0.27 against 0.30 measured, but a lift coefficient of 0.20 against 0.35, and errors in the parts of that drag that cancel. VALIDATION.md says to treat high-Re numbers as qualitative: the forces on a body are a first estimate.",
        source: "FluidCraft VALIDATION.md (Known limitations; section 6, square cylinder at Re 22 000) and validation/ (lbm-wall-law, lbm-ahmed); Schiller & Naumann (1933), the standard sphere drag correlation (0.44 at Re 1000)",
    },
    RuleInfo {
        id: "bp.mesh.block_for_body",
        category: Category::Mesh,
        title: "Mesh without the part",
        why: "A block mesh is the box round the part, cut into blocks. The part itself is not cut out of it: the flow goes straight through where it stands, and its drag, its lift and the pressure on it are zero. Such a mesh is for a duct, a tank or an empty tunnel, and to try a setup in seconds.",
        source: "How FluidCraft makes its block mesh (fluidcraft::model::poly_mesh)",
    },
    RuleInfo {
        id: "bp.mesh.thin_part",
        category: Category::Mesh,
        title: "Few cells across a thin part",
        why: "The automatic cell sizes follow the parts' length. On a part that is thin for it, such as a long wing, few cells then lie across, and the mesh hardly has the nose the flow turns round: the lift comes out too small and the drag too large, however well the run settles. FluidCraft halves the surface cells on such parts until two or three lie across their mean thickness, but not past the number a cube as long as the parts would get, and a size you set stays yours. A sign or a tube that stands across the flow is not warned of: its drag comes from the pressure on its front and the wake behind it, and hardly changes with the cells across its thickness.",
        source: "FluidCraft: a NACA 0012 wing 6 m long and 1 m wide at 8.2° against NACA Report 460 (Jacobs, Ward & Pinkerton, 1933). With one cell across it had 43 % of the measured lift and six times the drag; with two, and finer ones at its nose, 96 % and 1.7 times. A tube 1 m long and 48 mm thick across a wind of 10 m/s: a drag coefficient of 0.86 with one cell across its mean thickness, and 0.82 with two",
    },
    RuleInfo {
        id: "bp.mesh.invalid_geometry",
        category: Category::Mesh,
        title: "Invalid cell or face geometry",
        why: "Finite-volume fluxes need closed cells with positive volume and face normals pointing outwards from the owner towards the neighbour or boundary. A reversed face can reverse the sign of a flux coefficient.",
        source: "FluidCraft finite-volume mesh checks (fluidcraft_mesh::quality::audit)",
    },
    RuleInfo {
        id: "bp.mesh.volume_change",
        category: Category::Mesh,
        title: "Large volume jump across a face",
        why: "At a volume ratio of 0.01 or less, one cell is at least 100 times as large as its neighbour. Such a jump can impair interpolation and slow convergence even when both cells have positive volume.",
        source: "FluidCraft Check mesh, Volume change (fluidcraft_mesh::quality::MIN_VOLUME_CHANGE)",
    },
    RuleInfo {
        id: "bp.mesh.layer_transition",
        category: Category::Mesh,
        title: "Thin last prism layer next to the core mesh",
        why: "Where the last prism is less than one fifth as thick as the next cell, the wall-normal resolution changes abruptly. Keep the wall spacing required by the flow model while grading the outer cells.",
        source: "FluidCraft Check mesh, Last layer to the cell above (fluidcraft_api::automesh::layer_rows)",
    },
    RuleInfo {
        id: "bp.mesh.pressure_solver",
        category: Category::Mesh,
        title: "Pressure solver against the mesh size",
        why: "A DIC (incomplete Cholesky) solve needs more iterations the more cells the mesh has, so from about a hundred thousand cells it makes the pressure equation the slowest part of each iteration (measured: 4 times AMG's time per iteration on a 65 000-cell 2D mesh); algebraic multigrid needs about the same few iterations however fine the mesh. On a very small mesh (a few thousand cells) the multigrid's setup costs about what it saves, so forcing it there gains nothing. Automatic takes DIC below 4 000 cells and AMG above.",
        source: "Briggs, Henson & McCormick (2000), A Multigrid Tutorial, 2nd ed., SIAM",
    },
    RuleInfo {
        id: "bp.mesh.two_d_chord",
        category: Category::Mesh,
        title: "A 2D mesh whose body cannot be found",
        why: "The coefficients of a 2D case divide by the body's chord times the mesh's thickness, so that the lift and drag coefficients are those of the section for any thickness. FluidCraft finds the body as the walls shorter than half the domain along X: a channel's walls are as long as the domain and an airfoil's or a cylinder's are not. When every wall is as long as the domain, or the mesh was imported before each surface's reach was kept, there is no chord, and the coefficients divide by 1 m² and 1 m. A case without coefficient reports, or whose reports set their own reference values, needs no chord.",
        source: "FluidCraft: 2D reference values (mesh.import, mesh.airfoil); NASA Turbulence Modeling Resource, 2D NACA 0012 (coefficients per unit span on the chord)",
    },
    RuleInfo {
        id: "bp.physics.two_d_scale_resolving",
        category: Category::Physics,
        title: "Large-eddy simulation in 2D",
        why: "Turbulence is three-dimensional: vortices stretch along the third direction, which is how the energy goes down to the small scales. In a 2D case there is one cell along Z, so a large-eddy or detached-eddy simulation has nothing to resolve in that direction and the energy piles up in the large vortices (the 2D cascade runs the other way). The result is a laminar-looking flow, not LES.",
        source: "Pope (2000), Turbulent Flows, ch. 6 (vortex stretching) and ch. 9 (large-eddy simulation); Menter (2015), Best practice: scale-resolving simulations in ANSYS CFD",
    },
    RuleInfo {
        id: "bp.physics.two_d_unsteady",
        category: Category::Physics,
        title: "A 2D wake that sheds in time",
        why: "Past about Reynolds number 190 the wake of a cylinder breaks the 2D symmetry and turns three-dimensional (mode A instability). A 2D run keeps the vortices parallel, so it over-predicts the swing of drag and lift. A section at a small angle of attack with attached flow has no such wake, and the 2D case is the usual way to check it against a reference.",
        source: "Williamson (1996), Vortex dynamics in the cylinder wake, Annu. Rev. Fluid Mech. 28; Barkley & Henderson (1996), three-dimensional Floquet stability analysis of the wake of a circular cylinder, J. Fluid Mech. 322",
    },
    RuleInfo {
        id: "bp.mesh.wall_y_plus",
        category: Category::Mesh,
        title: "Wall y+ against the wall treatment",
        why: "Each wall treatment is accurate for first cells in its own y+ range: about 1 for low y+ and the transition model, 30–300 for wall functions; the buffer layer between (y+ 5–30) is where most go wrong.",
        source: "ERCOFTAC BPG; NASA TMR flat plate; FluidCraft VALIDATION.md (flat plate at y+ 0.25–100)",
    },
    RuleInfo {
        id: "bp.mesh.prism_layers",
        category: Category::Mesh,
        title: "Prism layers at the walls for a RANS model",
        why: "Without prism layers the first cells at a wall are the surface cells, hundreds or thousands of y+ thick, far above the log layer every wall treatment is made for, so skin friction, separation and drag come out wrong. On the KCS hull a sea mesh without layers put the first cells at y+ of about 2000 and gave half the ITTC-57 friction, C_T 33 % low.",
        source: "ITTC 7.5-03-02-03 Practical Guidelines for Ship CFD Applications; ERCOFTAC BPG; FluidCraft KCS Case 2.1 run (2026-12-07)",
    },
    RuleInfo {
        id: "bp.mesh.planned_y_plus",
        category: Category::Mesh,
        title: "First prism layer sized for the model and the problem",
        why: "Before the run: a first layer you size yourself should give the y+ the model is made for. The transition models, the elliptic-blending k-ε model and the low-y+ treatment resolve the viscous sublayer (y+ about 1, at most 2); wall functions need the log layer (y+ 30–300), narrowed to 30–100 for a hull in a free surface; all y+ works anywhere but is least accurate in the buffer layer (y+ 5–30).",
        source: "ITTC 7.5-03-02-03 Practical Guidelines for Ship CFD Applications; ERCOFTAC BPG; NASA TMR flat plate",
    },
    RuleInfo {
        id: "bp.mesh.roughness_first_cell",
        category: Category::Mesh,
        title: "Cells next to a rough wall thinner than its roughness",
        why: "The equivalent sand-grain height describes a rough wall by the flow above the grains. Cells whose centre lies below k_s sit among the grains, where no law of the wall describes the flow. Rough wall functions of the usual form break down there and need the first cell centre above k_s; FluidCraft's rough law moves the wall's origin down instead, so friction and loads stay right, but the flow in those cells is the model's. A roughness length z₀ holds at every height: it is the wind profile itself.",
        source: "Blocken, Stathopoulos & Carmeliet (2007), CFD simulation of the atmospheric boundary layer: wall function problems, Atmos. Environ. 41(2), 238–252; Knopp, Eisfeld & Calvo (2009), Int. J. Heat Fluid Flow 30(1), 54–65",
    },
    RuleInfo {
        id: "bp.time.step",
        category: Category::Time,
        title: "Time step of a transient run",
        why: "A time step above about 1 % of the time the flow takes to pass the body smears the flow in time; the automatic step keeps the Courant number at or below 1.",
        source: "ITTC 7.5-03-02-03 (Δt ≤ 0.005–0.01 L/U)",
    },
    RuleInfo {
        id: "bp.time.courant",
        category: Category::Time,
        title: "Courant number of your time step",
        why: "The Courant number U Δt / Δx says how many cells the flow crosses in one time step. Above about 1 (with one or two inner iterations a step) information jumps more than a cell per step: explicit parts such as the transport of the volume fraction at a free surface turn unstable and implicit ones inaccurate, which is a common cause of divergence. The explicit interface transport of a free surface needs 0.5 at most, and 0.25 to 0.5 for a sharp interface. The estimate uses the fastest speed of the setup and the smallest cell the planned mesh gives; the automatic time step keeps the Courant number at its limit.",
        source: "Courant, Friedrichs & Lewy (1928), Math. Ann. 100, 32–74; Ferziger & Perić (2002), Computational Methods for Fluid Dynamics, 3rd ed., §6.3 and §12; Ubbink & Issa (1999), J. Comput. Phys. 153, 26–50; ITTC 7.5-03-02-03 (Δt ≤ 0.005–0.01 L/U); STAR-CCM+ and Ansys Fluent user guides (VOF Courant number at most 0.5)",
    },
    RuleInfo {
        id: "bp.time.courant_limit",
        category: Category::Time,
        title: "Courant limit of adaptive time steps",
        why: "Adaptive time steps grow until the largest Courant number of the cells reaches the limit you set. Above about 1 with one or two inner iterations a step the flow crosses more than a cell per step, which makes explicit parts unstable and implicit ones inaccurate and is a common cause of divergence. More inner iterations a step tolerate a larger limit.",
        source: "Courant, Friedrichs & Lewy (1928), Math. Ann. 100, 32–74; Ferziger & Perić (2002), Computational Methods for Fluid Dynamics, 3rd ed., §6.3 and §12; STAR-CCM+ and Ansys Fluent user guides (adaptive time step: target Courant number)",
    },
    RuleInfo {
        id: "bp.run.courant",
        category: Category::Time,
        title: "Courant number the run reached",
        why: "A run whose Courant number went above its limit let the flow cross more than a cell in a step somewhere, usually in a few small or stretched cells or a fast jet. There the explicit parts (the volume fraction's transport at a free surface) turn unstable and the implicit ones inaccurate; a run that diverged with a high Courant number most likely diverged because of it. A shorter time step or a lower Courant limit, and better cells at the place it names, are the cures.",
        source: "Courant, Friedrichs & Lewy (1928), Math. Ann. 100, 32–74; Ubbink & Issa (1999), J. Comput. Phys. 153, 26–50; Ferziger & Perić (2002), Computational Methods for Fluid Dynamics, 3rd ed.; STAR-CCM+ and Ansys Fluent user guides (VOF Courant number at most 0.5)",
    },
    RuleInfo {
        id: "bp.time.run_length",
        category: Category::Time,
        title: "Run length of a transient run",
        why: "The start-up transient needs about two flow-throughs to wash out; averages over a shorter run still carry it.",
        source: "ERCOFTAC BPG; FluidCraft VALIDATION.md §7 (start-up transient)",
    },
    RuleInfo {
        id: "bp.convergence.criterion",
        category: Category::Convergence,
        title: "Convergence criterion on a report",
        why: "Residuals alone do not say that the result has settled; best practice is to watch the quantities you report and stop when they no longer change.",
        source: ERCOFTAC,
    },
    RuleInfo {
        id: "bp.convergence.residuals",
        category: Category::Convergence,
        title: "Residual drop of a steady run",
        why: "A steady run is converged when its residuals have fallen by at least three orders of magnitude and the reported values no longer change.",
        source: ERCOFTAC,
    },
    RuleInfo {
        id: "bp.convergence.settled",
        category: Category::Convergence,
        title: "Reports settled at the end of the run",
        why: "A force or a temperature still moving at the end of the run is not the answer yet: a steady run should end flat (within about 1 %), a transient run's mean should no longer drift. A force or moment whose own mean is about zero (the lift of a symmetric body, which only fluctuates around nothing) is judged by how much it moves against the case's largest force, not against its own mean, which no run can settle. In a run in time the largest force and the drag often have their mean long before a smaller force across the flow has: that is told, and holds the answer back only where a stopping criterion watches that force. A temperature is judged by how far it has gone from the one the flow starts at: 3 K is less than 1 % of 328 K, and a tenth of what a chip at that temperature has warmed up by.",
        source: ERCOFTAC,
    },
    RuleInfo {
        id: "bp.convergence.energy",
        category: Category::Convergence,
        title: "More energy in a steady flow than what drives it",
        why: "Friction only takes energy from a steady flow on its way, and nothing in it adds any. Cells that hold far more than what comes in are too coarse or too thin for the flow there. Where the whole flow leaves with more than it came in with, the pressure has pushed it along inside, which it can do where cells of two sizes meet in a passage. Either way the solution is wrong, however low its residuals are and however still its reports stand.",
        source: "The maximum principle of the total pressure of a steady flow (Gilbarg and Weinberger 1974, Russ. Math. Surv. 29, 109–123)",
    },
    RuleInfo {
        id: "bp.convergence.run_outdated",
        category: Category::Convergence,
        title: "Run of an earlier setup",
        why: "The checks of a run (residuals, settled forces, wall y+) are of the setup it was made from. When the physics, mesh, solver, reports or the flow change afterwards, the run no longer speaks for the case: its checks are not shown and the case is not valid until it is run again. Changing only the stopping criteria does not count, since a run goes on with new ones.",
        source: "FluidCraft's validity ladder (docs/ai-agents.md): a result is checked against the setup that made it",
    },
    RuleInfo {
        id: "bp.time.autosave",
        category: Category::Time,
        title: "Restart files for long runs",
        why: "A long run without restart files starts again from the beginning when the machine restarts, the power goes or the solver stops; saving the whole state now and then costs seconds and loses at most the time since the last save.",
        source: "Common practice in production CFD: STAR-CCM+ (Auto Save) and Fluent (autosave of data files) offer the same; HPC centres ask for checkpoints at least every hour or two of a job",
    },
    RuleInfo {
        id: "bp.convergence.inner_iterations",
        category: Category::Convergence,
        title: "Time steps that end unconverged",
        why: "Each time step of an implicit run in time is iterated until its residuals are low enough; a step that always runs out of inner iterations carries its error into the next one, usually because the time step is too large for the flow.",
        source: ERCOFTAC,
    },
    RuleInfo {
        id: "bp.convergence.run_failed",
        category: Category::Convergence,
        title: "The last run failed",
        why: "A run that stopped with an error has no result to trust.",
        source: ERCOFTAC,
    },
    RuleInfo {
        id: "bp.waves.breaking",
        category: Category::Physics,
        title: "Wave near or above the breaking limit",
        why: "No regular wave is higher than about 0.14 λ in deep water or 0.83 d in shallow water; near that limit the crest is sharp, Stokes theory fails and the mesh must be very fine at the crest.",
        source: "J. D. Fenton (1990), Nonlinear wave theories, The Sea 9 (breaking limit after Williams 1981); Michell (1893)",
    },
    RuleInfo {
        id: "bp.waves.theory",
        category: Category::Physics,
        title: "Wave theory for the wave's steepness and depth",
        why: "Linear theory is only right for small waves, and Stokes theory fails in shallow water (Ursell number above about 25); the wrong theory makes a wave with the wrong crest, speed and length, which the tank then corrects in its first wave lengths.",
        source: "B. Le Méhauté (1976), An introduction to hydrodynamics and water waves (validity chart); J. D. Fenton (1985, 1990); FluidCraft compares each theory with the exact stream-function wave",
    },
    RuleInfo {
        id: "bp.waves.cells_per_length",
        category: Category::Mesh,
        title: "Cells per wave length",
        why: "A VOF wave loses height on its way through the domain when it has few cells per wave length; about 80 keeps the loss to a few per cent over several wave lengths.",
        source: "FluidCraft VALIDATION.md (vof-wave-tank: wave height against cells per wave length and height); common ship-CFD practice of 80–100 cells per wave length",
    },
    RuleInfo {
        id: "bp.waves.cells_per_height",
        category: Category::Mesh,
        title: "Cells per wave height",
        why: "The surface is smeared over one to two cells; with fewer than about 10 cells over the wave height the crest and trough are blunted and the wave decays.",
        source: "FluidCraft VALIDATION.md (vof-wave-tank); common ship-CFD practice of 10–20 cells per wave height",
    },
    RuleInfo {
        id: "bp.waves.absorption",
        category: Category::Boundaries,
        title: "Wave absorption at the open ends",
        why: "A boundary reflects waves unless a zone in front of it absorbs them; a forcing zone of two wave lengths reflects less than about 1 % of the wave height, one wave length a few per cent, half a wave length much more.",
        source: "R. Perić & M. Abdel-Maksoud (2016), Reliable damping of free-surface waves in numerical simulations, Ship Technology Research 63(1); FluidCraft VALIDATION.md (vof-wave-tank)",
    },
    RuleInfo {
        id: "bp.waves.time_step",
        category: Category::Time,
        title: "Time steps per wave period",
        why: "A wave needs about 100 time steps per period or more; fewer smear its phase and height.",
        source: "ITTC 7.5-03-02-03 (time step for periodic flows); FluidCraft VALIDATION.md (vof-wave-tank)",
    },
    RuleInfo {
        id: "bp.cavitation.regime",
        category: Category::Physics,
        title: "Cavitation number against the body's suction peak",
        why: "A liquid boils where its pressure falls to the vapour pressure: where the pressure coefficient C_p falls below −σ, with the cavitation number σ = (p_ref − p_v)/(½ρU²). The lowest C_p is about −0.75 on a hemispherical head form and grows quickly with a foil's angle of attack. Far above a body's −C_p it shows no cavity, only in vortex cores and at sharp edges; far below it (σ under about 0.1) the cavity can grow longer than the body (supercavitation) and needs room behind it.",
        source: "Brennen (1995), Cavitation and Bubble Dynamics (cavitation number, inception); Rouse & McNown (1948), Studies in Engineering Bulletin 32, State University of Iowa (head forms); Franc & Michel (2004), Fundamentals of Cavitation (supercavitation)",
    },
    RuleInfo {
        id: "bp.cavitation.reference_pressure",
        category: Category::Physics,
        title: "Absolute pressure of a cavitating flow",
        why: "Cavitation follows the absolute pressure, not pressure differences alone: the reference pressure sets how far the liquid is from boiling, and it is the standard atmosphere until changed. A body under water sees the atmosphere plus ρ g h of its depth (about 10 kPa per metre), a cavitation tunnel the pressure it runs at; model tests lower it to match the full-scale cavitation number.",
        source: "Franc & Michel (2004), Fundamentals of Cavitation (cavitation number); Carlton (2019), Marine Propellers and Propulsion, 4th ed. (cavitation number at the shaft's immersion)",
    },
    RuleInfo {
        id: "bp.cavitation.hydrostatics",
        category: Category::Physics,
        title: "Hydrostatic pressure over a cavitating body",
        why: "Without gravity the liquid has the reference pressure at every depth. Over a body h high the pressure really changes by ρ g h, which shifts the cavitation number by 2 g h / U² between its top and its bottom: nothing for a small fast foil, decisive for a large slow body such as a propeller near the surface, which cavitates at the top of its disc first.",
        source: "Carlton (2019), Marine Propellers and Propulsion, 4th ed. (cavitation number with depth); Brennen (1995), Cavitation and Bubble Dynamics",
    },
    RuleInfo {
        id: "bp.cavitation.mesh",
        category: Category::Mesh,
        title: "Cells where the cavity forms",
        why: "A cavity starts at the lowest pressure, the suction peak behind a foil's leading edge or a head form's shoulder, and a sheet cavity is far thinner than it is long. Cells coarser than its thickness smear it and its closure, where the re-entrant jet forms that breaks it into shed clouds; refine where the cavity is expected, and behind it where the clouds travel.",
        source: "Franc (2001), Partial cavity instabilities and re-entrant jet, CAV2001 (4th Int. Symp. on Cavitation), lecture 002; Callenaere, Franc, Michel & Riondet (2001), J. Fluid Mech. 444",
    },
    RuleInfo {
        id: "bp.cavitation.empirical_constants",
        category: Category::Physics,
        title: "Constants of an empirical cavitation model",
        why: "The Merkle and Kunz models scale evaporation and condensation by constants fitted to experiments, and the literature quotes them in different units and density conventions; the cavity's length follows them directly. Calibrate them on a measured case close to yours (a hemispherical head form, a foil) before trusting cavity sizes, or use the Schnerr–Sauer model, whose one constant, the bubble density, is physical.",
        source: "Merkle, Feng & Buelow (1998), CAV1998 (3rd Int. Symp. on Cavitation); Kunz et al. (2000), Computers & Fluids 29; Schnerr & Sauer (2001), ICMF 2001",
    },
    RuleInfo {
        id: "bp.cavitation.time_scales",
        category: Category::Time,
        title: "What the time step of a cavitating run resolves",
        why: "Sheet cavities break off as clouds at a Strouhal number f L/U of about 0.25–0.4 on the cavity's length; like any periodic flow that needs about 100 time steps per cycle, which the automatic step from the Courant number gives. Bubble collapse is far faster (Rayleigh's time 0.915 R √(ρ/Δp), about 0.1 ms for a 1 mm bubble under 1 bar), and so is sound in the liquid, which this model treats as incompressible: collapse pressure peaks and erosion loads are outside it.",
        source: "Franc (2001), CAV2001 lecture 002 (Strouhal number 0.25–0.4); Rayleigh (1917), Phil. Mag. 34 (collapse time); ITTC 7.5-03-02-03 (time step for periodic flows); Brennen (1995), Cavitation and Bubble Dynamics",
    },
    RuleInfo {
        id: "bp.multiphase.interface_resolution",
        category: Category::Mesh,
        title: "Cells across a layer of one fluid between others",
        why: "A volume-of-fluid interface is captured over about two cells even by compressive schemes such as CICSAM and HRIC, so a layer only a few cells thick is mostly interface: its fluid smears into its neighbours, and the layer's thickness, its weight and the shear across it come out wrong. Give a layer five cells or more across, and more where its interfaces move.",
        source: "Hirt & Nichols (1981), J. Comput. Phys. 39 (volume of fluid); Ubbink & Issa (1999), J. Comput. Phys. 153 (CICSAM keeps an interface within about two cells); Ferziger, Perić & Street (2020), Computational Methods for Fluid Dynamics, 4th ed., ch. 13 (interface capturing needs fine cells at the interface)",
    },
    RuleInfo {
        id: "bp.multiphase.density_ratio",
        category: Category::Physics,
        title: "Large density ratio between fluids",
        why: "Where a fluid a thousand times heavier than its neighbour (mercury against air: 11 000) moves, small errors in carrying the mixture's mass give large errors in its momentum. The solver carries mass and momentum with the same face fluxes of the fractions, which keeps such ratios stable as long as the interface moves less than about a quarter of a cell per time step; keep the automatic time step.",
        source: "Rudman (1998), Int. J. Numer. Meth. Fluids 28 (volume tracking for large density ratios, consistent mass and momentum fluxes); Ubbink & Issa (1999), J. Comput. Phys. 153 (interface Courant number)",
    },
    RuleInfo {
        id: "bp.multiphase.reduced_gravity",
        category: Category::Time,
        title: "Slow interfaces between fluids of close densities",
        why: "Between two fluids of close densities (oil on water: 15 %) gravity acts only through the density difference, the reduced gravity g' = g Δρ/ρ. Waves on that interface and a heavier fluid spreading under a lighter one move about √(g/g') times slower than at a free surface, so the run has to be that much longer before the interface settles or the front arrives.",
        source: "Turner (1973), Buoyancy Effects in Fluids, Cambridge University Press (reduced gravity, interfacial waves); Benjamin (1968), J. Fluid Mech. 31 (gravity currents: front speed of order √(g' h)); Simpson (1997), Gravity Currents, 2nd ed., Cambridge University Press",
    },
    RuleInfo {
        id: "bp.free_surface.zone_crossing",
        category: Category::Physics,
        title: "A physics zone through the free surface",
        why: "In a free-surface run a physics zone acts on the fluids its cells hold. A porous zone or a net holds each fluid back by its own share of the cell, with that fluid's density and viscosity, as a net through the surface of the sea does. A propeller disk pushes only on the water, so where the surface cuts through it, it gives the thrust of the part under water only; a real propeller this close to the surface also draws air down to its blades (ventilation) and loses more, which the disk does not model. A fan pushes on the fluid that filled most of it at the start.",
        source: "Kozłowska, Steen & Koushan (2009), Classification of different type of propeller ventilation and ventilation inception mechanism, First International Symposium on Marine Propulsors (SMP'09), Trondheim; Carlton (2019), Marine Propellers and Propulsion, 4th ed. (ventilation near the free surface); FluidCraft (the zones' forces in free-surface runs, fv/src/vof/zones.rs)",
    },
    RuleInfo {
        id: "bp.surface_tension.needed",
        category: Category::Physics,
        title: "Surface tension where it shapes the flow",
        why: "Surface tension is as strong as inertia where the Weber number ρ U² L/σ is about 1, and as strong as gravity where the Bond number Δρ g L²/σ is: drops, bubbles, menisci and thin jets of millimetres (the capillary length of water against air, √(σ/(Δρ g)), is 2.7 mm). Where both are below about 10 at the size of the part, a run without surface tension misses what holds the surface together: drops that stay round, a meniscus at a wall, the pressure σκ inside a bubble.",
        source: "Clift, Grace & Weber (1978), Bubbles, Drops, and Particles, Academic Press, ch. 1–2 (the Eötvös and Weber numbers of bubbles and drops); de Gennes, Brochard-Wyart & Quéré (2004), Capillarity and Wetting Phenomena, Springer, ch. 1–2 (the capillary length, menisci)",
    },
    RuleInfo {
        id: "bp.surface_tension.negligible",
        category: Category::Physics,
        title: "Surface tension where it hardly matters",
        why: "Where the Weber and Bond numbers at the size of the part are both above about 1000 (a ship's hull, a dam break of metres), surface tension changes the flow only at sizes far below the cells, while its capillary time-step limit √(ρ Δx³/(2π σ)) can still force short time steps on fine cells. Such runs usually leave it out.",
        source: "Clift, Grace & Weber (1978), Bubbles, Drops, and Particles, Academic Press, ch. 1–2; Brackbill, Kothe & Zemach (1992), J. Comput. Phys. 100 (the capillary time-step constraint)",
    },
    RuleInfo {
        id: "bp.surface_tension.cells",
        category: Category::Mesh,
        title: "Cells across the radius of what surface tension shapes",
        why: "The continuum surface force takes the curvature of the surface from how the volume fraction changes from cell to cell, smoothed over a few cells. With fewer than about 10 cells across the radius of a drop, a bubble or a meniscus (whose size is the capillary length) the curvature, and with it the pressure jump σκ and the force, comes out off by several per cent and the spurious currents grow; 10 to 20 cells across the radius is the usual resolution.",
        source: "Williams, Kothe & Puckett (1998), Accuracy and convergence of continuum surface tension models, in Shyy & Narayanan (eds.), Fluid Dynamics at Interfaces, Cambridge University Press; Francois et al. (2006), J. Comput. Phys. 213 (balanced force: the remaining error is the curvature's); FluidCraft validation vof-laplace-droplet (fv/tests/vof_surface_tension.rs)",
    },
    RuleInfo {
        id: "bp.surface_tension.time_step",
        category: Category::Time,
        title: "Time step against the capillary limit",
        why: "Surface tension is applied explicitly, so the time step has to resolve the fastest capillary waves the mesh carries: Δt < √(ρ_avg Δx³/(2π σ)), with ρ_avg the mean of the two densities and Δx the smallest cells at the surface. Above it the shortest waves grow from step to step and the surface breaks up into noise. The limit shrinks as Δx^1.5, so it often sets the time step of fine meshes; the automatic time step keeps below it.",
        source: "Brackbill, Kothe & Zemach (1992), J. Comput. Phys. 100; Denner & van Wachem (2015), J. Comput. Phys. 285 (time-step restrictions from capillary waves)",
    },
    RuleInfo {
        id: "bp.lee.coefficient",
        category: Category::Physics,
        title: "Lee coefficient too small for the mesh",
        why: "The Lee model's coefficient is a numerical relaxation rate, not a property: the surface stays at the saturation temperature only if a surface cell turns heat into vapour (or liquid) faster than heat crosses the cell, r ρ L Δx²/(k T_sat) of about 10 or more (ρ the density of the phase that gives, k the larger conductivity). Below that the surface drifts off saturation, heat passes it into the liquid (or vapour) beyond, which evaporates (condenses) there, and the result changes with the mesh. FluidCraft's automatic coefficients keep this margin on the smallest cell; published studies used 0.1 to 10⁷ 1/s and report the sensitivity to it.",
        source: "Lee (1980), A pressure iteration scheme for two-phase flow modeling, in Veziroglu (ed.), Multiphase Transport, Hemisphere, 407–431; Kharangate & Mudawar (2017), Review of computational studies on boiling and condensation, Int. J. Heat Mass Transfer 108, 1164–1196 (§4.2.3: the coefficient's range and sensitivity); FluidCraft validation vof-stefan-evaporation (fv/tests/vof_heat.rs: the error falls with the mesh only when the coefficient grows as 1/Δx²)",
    },
    RuleInfo {
        id: "bp.lee.wall_boiling",
        category: Category::Physics,
        title: "A wall hot enough for nucleate boiling, which is not modelled",
        why: "Water at 1 atm boils in bubbles on a wall from about 5 K above saturation (about 10⁴ W/m²) up to the critical heat flux near 30 K, and in transition boiling up to the Leidenfrost point near 120 K. The bubbles nucleate at cavities of the wall, far smaller than the cells, and carry heat away many times faster than conduction. FluidCraft has no wall-boiling model (RPI heat partitioning or a nucleate-boiling correlation): such a wall heats the liquid by conduction and the Lee model evaporates it where it is superheated, so its heat transfer comes out far too low where liquid touches it. A vapour film over the wall (film boiling) is resolved.",
        source: "Nukiyama (1934), The maximum and minimum values of the heat Q transmitted from metal to boiling water under atmospheric pressure, J. Jpn. Soc. Mech. Eng. 37, 367–374; Incropera, DeWitt, Bergman & Lavine (2007), Fundamentals of Heat and Mass Transfer, 6th ed., Wiley, §10.3 (the boiling curve, Fig. 10.4); Rohsenow (1952), A method of correlating heat transfer data for surface boiling of liquids, Trans. ASME 74, 969–976; Kurul & Podowski (1990), Multidimensional effects in forced convection subcooled boiling, Proc. 9th Int. Heat Transfer Conf., 21–26",
    },
    RuleInfo {
        id: "bp.lee.time_step",
        category: Category::Time,
        title: "Time step against a growing vapour or condensate film",
        why: "A vapour film one cell thick on a hot wall conducts q = k ΔT/Δx and grows by q/(ρ L) per second, so it takes ρ L Δx²/(k ΔT) to grow by a cell (a condensate film on a cold wall the same, with the liquid's properties). A time step set by hand longer than that lets the film, and the surface's speed, jump by more than a cell per step at the start, when the film is thinnest and grows fastest. The automatic time step follows the surface's speed through the free-surface Courant number.",
        source: "Alexiades & Solomon (1993), Mathematical Modeling of Melting and Freezing Processes, Hemisphere, ch. 2 (the one-phase Stefan problem); Welch & Wilson (2000), A volume of fluid based method for fluid flows with phase change, J. Comput. Phys. 160, 662–682; Courant, Friedrichs & Lewy (1928), Math. Ann. 100, 32–74",
    },
    RuleInfo {
        id: "bp.heat.boussinesq",
        category: Category::Physics,
        title: "Temperature differences too large for the Boussinesq approximation",
        why: "Buoyancy here treats the density as constant except in the gravity term; that holds while β ΔT stays below about 0.1 (about 30 K in air at room temperature). Beyond it the density changes in the flow too and the buoyancy and heat transfer drift off.",
        source: "Gray & Giorgini (1976), The validity of the Boussinesq approximation for liquids and gases, Int. J. Heat Mass Transfer 19; Ferziger & Perić, Computational Methods for Fluid Dynamics (§10.3)",
    },
    RuleInfo {
        id: "bp.heat.buoyancy_off",
        category: Category::Physics,
        title: "Buoyancy left out where it matters",
        why: "With gravity, heat and a Richardson number Ri = g β ΔT L / U² above about 0.1, buoyancy changes the flow (mixed convection; natural convection above about 10). Without it warm air does not rise and plumes go where the forced flow alone takes them.",
        source: "Incropera & DeWitt, Fundamentals of Heat and Mass Transfer, §9.9 (mixed convection, Gr/Re²)",
    },
    RuleInfo {
        id: "bp.heat.natural_convection_regime",
        category: Category::Physics,
        title: "Turbulence model against the Rayleigh number",
        why: "Natural convection stays laminar up to a Rayleigh number of about 10⁹ on a vertical surface and turns turbulent above it; a laminar run of turbulent natural convection under-predicts the heat transfer, and a turbulence model in laminar convection adds mixing that is not there.",
        source: "Incropera & DeWitt, §9.6 (vertical plate, transition at Ra ≈ 10⁹); de Vahl Davis (1983), Int. J. Numer. Meth. Fluids 3 (laminar cavity to Ra 10⁶)",
    },
    RuleInfo {
        id: "bp.heat.wall_functions",
        category: Category::Mesh,
        title: "Heat transfer at walls with wall functions",
        why: "Wall heat transfer depends on the thin conductive sublayer; with the first cell in the log layer it comes from a thermal wall law (Kader 1981) that assumes an attached boundary layer in equilibrium. For heat transfer numbers to use, resolve the wall (y+ ≈ 1, all y+ or low y+).",
        source: "ERCOFTAC BPG (Casey & Wintergerste 2000); Kader (1981), Int. J. Heat Mass Transfer 24 (thermal wall law)",
    },
    RuleInfo {
        id: "bp.heat.scalar_source",
        category: Category::Boundaries,
        title: "A scalar with nothing that brings it in",
        why: "A passive scalar that no inlet, wall or starting value brings in stays zero everywhere; give the boundary where it enters (an exhaust, a leak) a value.",
        source: "FluidCraft (set-up check)",
    },
    RuleInfo {
        id: "bp.heat.open_sides",
        category: Category::Physics,
        title: "Outlets that let fluid back in where nothing blows",
        why: "What comes back in through an outlet does so at the outlet's own pressure: it gets its speed for nothing. Where only warmth moves the fluid, a stream through the box then grows by itself and takes the heat away. A plate of 10 W that is at 57 °C in still air came out at 24 to 52 °C, by the size of the box. Fluid that comes in from rest (a total pressure of 0 Pa) and a top that only lets it out gave 56 to 57 °C in all of them.",
        source: "FluidCraft (a plate in still air, in rooms of five sizes)",
    },
    RuleInfo {
        id: "bp.heat.nothing_warmer",
        category: Category::Physics,
        title: "Heat with nothing that is warmer or colder",
        why: "With the same temperature at the start, at every inlet and wall and in every solid, and nothing that makes heat, the temperature stays as it starts everywhere. The run then takes the time of one more equation and answers nothing about heat.",
        source: "FluidCraft (set-up check)",
    },
    RuleInfo {
        id: "bp.radiation.needed",
        category: Category::Physics,
        title: "Radiation left out where it carries much of the heat",
        why: "Radiation between surfaces grows with the fourth power of the absolute temperature: its heat transfer coefficient ε σ (T₁ + T₂)(T₁² + T₂²) is about 6 W/(m²·K) between black surfaces at room temperature, as large as natural convection in air, and over 100 W/(m²·K) at 1000 K. In a gas with hot or cold walls, a run without it under-predicts the heat they give or take and puts the temperatures in the wrong place. The rule compares it with a convection coefficient from textbook correlations (natural convection by Churchill and Chu, forced flow over a flat plate).",
        source: "Incropera & DeWitt, Fundamentals of Heat and Mass Transfer (the radiation heat transfer coefficient; free convection on a vertical plate, Churchill & Chu 1975; the flat plate in parallel flow); Modest (2013), Radiative Heat Transfer, 3rd ed., ch. 1 (the importance of thermal radiation)",
    },
    RuleInfo {
        id: "bp.radiation.ignored_by_lbm",
        category: Category::Physics,
        title: "Radiation on the lattice Boltzmann method",
        why: "The lattice carries heat with the air and through it, and takes what walls give or hold. It has no radiation between surfaces, or in a gas, so a hot surface warms the air beside it but not the walls across the room. The finite-volume method has it.",
        source: "FluidCraft (set-up check)",
    },
    RuleInfo {
        id: "bp.radiation.negligible",
        category: Category::Physics,
        title: "Radiation on where it changes little",
        why: "Radiation costs a solve of its own every few iterations, and with surface-to-surface a view-factor calculation at the start. Where convection is much stronger, as in fast forced flow, or the temperature differences are small, radiation between the walls through a clear gas changes the heat transfer by a few percent at most.",
        source: "Incropera & DeWitt, Fundamentals of Heat and Mass Transfer (the radiation heat transfer coefficient against forced and free convection)",
    },
    RuleInfo {
        id: "bp.radiation.p1_optically_thin",
        category: Category::Physics,
        title: "P-1 in an optically thin gas",
        why: "P-1 replaces the directions of radiation by a diffusion of the incident radiation, which is accurate where the gas is optically thick, (κ + σ_s) L above about 1, so that radiation is nearly the same in every direction. In thinner gas radiation travels from wall to wall in straight lines: P-1 spreads it out like heat, smooths shadows away, and its wall heat fluxes are off by tens of percent near hot surfaces. Discrete ordinates hold at any optical thickness.",
        source: "Modest (2013), Radiative Heat Transfer, 3rd ed. (the method of spherical harmonics: accuracy of the P1 approximation); Siegel & Howell, Thermal Radiation Heat Transfer (the differential approximation)",
    },
    RuleInfo {
        id: "bp.radiation.ray_effect",
        category: Category::Mesh,
        title: "Few directions in a clear gas: the ray effect",
        why: "Discrete ordinates send radiation along a fixed set of directions, 24 at order 4 in 3D. In a clear gas, radiation from a hot surface reaches only the places those directions lead to, and the wall heat flux and incident radiation show streaks and steps between them: the ray effect. Order 6 (48 directions) or 8 (80) narrows the gaps, at a cost in proportion to the directions.",
        source: "Chai, Lee & Patankar (1993), Ray effect and false scattering in the discrete ordinates method, Numerical Heat Transfer B 24; Modest (2013), Radiative Heat Transfer, 3rd ed. (the discrete ordinates method)",
    },
    RuleInfo {
        id: "bp.radiation.false_scattering",
        category: Category::Mesh,
        title: "Coarse cells smear radiation: false scattering",
        why: "On coarse cells the upwind step of discrete ordinates smears every beam sideways, as if the gas scattered it: false scattering. It blurs shadows and evens out wall heat fluxes, and it falls as the cells get smaller. It partly hides the ray effect, so judge the two together: refine the mesh before raising the order.",
        source: "Chai, Lee & Patankar (1993), Ray effect and false scattering in the discrete ordinates method, Numerical Heat Transfer B 24",
    },
    RuleInfo {
        id: "bp.radiation.emissivity_missing",
        category: Category::Boundaries,
        title: "Hot wall without an emissivity",
        why: "A wall without an emissivity is black (1), the most a surface can radiate. Most non-metals (paint, brick, oxidised surfaces, glass) come close, 0.8 to 0.95, but bare metals are far lower: polished aluminium about 0.05, polished stainless steel about 0.2. For a hot metal wall, a black one overstates its radiation several times over.",
        source: "Incropera & DeWitt, Fundamentals of Heat and Mass Transfer (emissivities of selected surfaces, appendix A); Modest (2013), Radiative Heat Transfer, 3rd ed. (radiative properties of real surfaces)",
    },
    RuleInfo {
        id: "bp.boundaries.periodic_flow_without_drive",
        category: Category::Boundaries,
        title: "Nothing drives the flow through a periodic pair",
        why: "In a region closed by periodic pairs and walls, with no inlet or outlet, only a pressure drop along the period keeps the fluid moving against the friction of the walls: the pressure of a streamwise-periodic flow is a mean gradient along the period plus a part that repeats, and the mean gradient follows from the flow rate. Without a drive the fluid slows down to rest. Hold a bulk velocity or a mass flow (the drop then follows), or give the drop.",
        source: "Patankar, Liu & Sparrow (1977), Fully developed flow and heat transfer in ducts having streamwise-periodic variations of cross-sectional area, J. Heat Transfer 99(2)",
    },
    RuleInfo {
        id: "bp.physics.periodic_solver",
        category: Category::Physics,
        title: "Periodic pairs or interfaces on a solver that does not join them",
        why: "Periodic pairs and mesh interfaces are joined by the pressure-based finite-volume solver for single-phase flow of constant density. The lattice Boltzmann method keeps the sides of its tunnel as they are, and the density-based and free-surface solvers do not start with them: the run either leaves the pairs and interfaces out or stops.",
        source: "FluidCraft (set-up check)",
    },
    RuleInfo {
        id: "bp.domain.sector_angle",
        category: Category::Domain,
        title: "Sector angle that does not go into the full turn",
        why: "A rotational periodic pair models one of N equal sectors of a ring (blade passages, burner sectors), so its angle is 360°/N. An angle that does not go a whole number of times into 360° makes a ring that does not close: usually a slip in the angle or the wrong surfaces.",
        source: "FluidCraft (set-up check)",
    },
    RuleInfo {
        id: "bp.porous.solver",
        category: Category::Physics,
        title: "A porous zone or net the solver does not include",
        why: "Porous zones and nets are momentum sources of the pressure-based finite-volume solver, in single-phase runs and in free-surface (VOF) runs, where each fluid in a cell takes its own share. The lattice Boltzmann tunnel has porous zones, but not nets, and the density-based solver has neither, so in their runs such a zone has no effect.",
        source: "FluidCraft (the pressure-based finite-volume solver builds the zones, fv/src/solver.rs and, for free-surface runs, fv/src/vof/zones.rs, and the lattice's are in src/zones.rs)",
    },
    RuleInfo {
        id: "bp.porous.cells_across",
        category: Category::Mesh,
        title: "Too few cells across a porous zone or net layer",
        why: "A porous zone's or a net's force acts on the cells inside it. With fewer than about three cells across the zone along the flow, or across a net layer, the force lands on a jagged band of cells, and the collocated pressure–velocity coupling makes the velocities wiggle where the resistance jumps at the zone's edges.",
        source: "FluidCraft numerics (the net layer spreads the screen force over its cells, fv/src/porous.rs); a discontinuous force on a collocated grid: Mencinger & Žun (2007), J. Comput. Phys., doi:10.1016/j.jcp.2006.06.021",
    },
    RuleInfo {
        id: "bp.porous.cell_loss",
        category: Category::Mesh,
        title: "A porous zone that takes much of the pressure drop in each cell",
        why: "Where the resistance jumps at a porous zone's faces, the collocated pressure–velocity coupling cannot follow the kink in the pressure: the velocities in the cells at the faces wiggle and the zone's pressure drop comes out low by about one cell's share. The error is small while each cell along the flow takes less than about two dynamic pressures and shrinks as the cells get finer: through a packed bed in a channel the reported pressure drop is 6 % low with 20 cells along the bed (16 dynamic pressures per cell) and 1 % low with 80.",
        source: "FluidCraft numerics, measured in validation/fv-packed-bed-ergun (fv/tests/porous.rs); a discontinuous force on a collocated grid: Mencinger & Žun (2007), J. Comput. Phys., doi:10.1016/j.jcp.2006.06.021",
    },
    RuleInfo {
        id: "bp.porous.screen_range",
        category: Category::Physics,
        title: "Net outside the screen model's range",
        why: "The screen models were fitted to towing tests of aquaculture netting with solidities of about 0.15 to 0.32, and recent tests find that they over-predict the drag of denser nets. Løland's coefficients have no Reynolds-number dependence, while a twine's drag rises steeply below a twine Reynolds number of about 200; the Reynolds-dependent model takes the twine drag from a fit that covers 20 to 2·10⁴.",
        source: "Løland (1991), Current forces on and flow through fish farms, Dr.ing. thesis, NTH Trondheim; Kristiansen & Faltinsen (2012), J. Fluids Struct. 34, 218–235; Hydrodynamic loads on net panels with different solidities (SINTEF Ocean and NTNU, 2021), J. Offshore Mech. Arct. Eng. 143(5), doi:10.1115/1.4049723",
    },
    RuleInfo {
        id: "bp.porous.units",
        category: Category::Physics,
        title: "Porous resistances that look like the wrong units",
        why: "FluidCraft takes the viscous resistance as 1/K in 1/m² and the inertial resistance as C2 in 1/m (the Fluent form). STAR-CCM+ gives the same law with dimensional coefficients, P_v = μ/K in kg/(m³·s) and P_i = ½ ρ C2 in kg/m⁴; typed in place of 1/K and C2 they make the zone far too permeable or far too resistive.",
        source: "Ansys Fluent Theory Guide (porous media conditions: viscous and inertial resistance); Simcenter STAR-CCM+ documentation (porous inertial and viscous resistance)",
    },
    RuleInfo {
        id: "bp.porous.steady_convergence",
        category: Category::Convergence,
        title: "A very resistive porous zone in a steady run",
        why: "Where a porous zone takes a large pressure drop (many dynamic pressures), the flow has to find its way through and around it while the pressure across it builds up from the initial field. A solver that keeps the resistance as an explicit source loses diagonal dominance and converges slowly; FluidCraft keeps it implicit, so the run stays stable, but check that the zone's pressure drop has settled, and start from a run with a lower resistance if it has not.",
        source: "Ansys Fluent User's Guide (solution strategies for porous media: the resistance as a momentum source, a good initial guess of the pressure drop)",
    },
    RuleInfo {
        id: "bp.vegetation.solver",
        category: Category::Physics,
        title: "Trees the solver leaves out",
        why: "Trees, hedges and other vegetation act on the wind through sources in the momentum, turbulence and energy equations of the pressure-based finite-volume solver, in single-phase runs and in free-surface runs, and through a force in the lattice Boltzmann tunnel. The density-based solver does not have them, so in its runs the wind blows through the zone as if nothing stood there.",
        source: "FluidCraft (the pressure-based finite-volume solver builds the zones, fv/src/vegetation.rs, the lattice's are in src/zones.rs; the density-based solver does not read them)",
    },
    RuleInfo {
        id: "bp.vegetation.room",
        category: Category::Domain,
        title: "Trees close to the inlet, a side or the top",
        why: "Most of the wind that meets a tree or a shelter belt turns aside and passes it. An inlet close in front holds the wind straight, and sides or a top close by squeeze it, so more of it blows through the leaves than would in the open. A shelter belt in front of a house took 21 % more force with two heights to the inlet, the sides and the top, 12 % with three, 7 % with four and 4 % with five, and the house behind it felt 36, 17, 9 and 5 % more drag. A wind tunnel sizes itself for the parts in it, not for the trees around them: there it was 40 %. The advice asks for four times the plants' size (their height, or their width across the wind when that is less), and its fix gives five.",
        source: "COST Action 732 (Franke et al., 2007): five heights before, beside and above a building; FluidCraft numerics, measured on a shelter belt and a tree (docs/models/vegetation.md)",
    },
    RuleInfo {
        id: "bp.vegetation.cells_across",
        category: Category::Mesh,
        title: "Too few cells across a crown",
        why: "The mesh does not follow the crowns: each cell takes the leaves of the part it covers, so a tree keeps its leaf area on any mesh. The wind that turns past the crown and closes behind it still needs cells to do it in. With four cells across a round crown its drag lies within a few per cent of a much finer mesh's for an open crown, and within about a tenth for a dense one; with two cells it can miss by a quarter.",
        source: "FluidCraft numerics, measured on a cylinder of leaves in a uniform wind (docs/models/vegetation.md)",
    },
    RuleInfo {
        id: "bp.vegetation.turbulence",
        category: Category::Physics,
        title: "Trees with a turbulence model that takes only their drag",
        why: "The wakes of leaves and branches turn the work of the wind into turbulence, and the large eddies break up on them. That turbulence mixes the wind back into the lee of a tree and carries fumes out of a street. The k-ε and k-ω models have terms for it. Spalart–Allmaras carries no turbulence energy to add it to, and the Reynolds stress and elliptic-blending models would need terms of their own, so with them the plants only hold the wind back. A large-eddy or detached-eddy simulation makes the crowns' eddies itself.",
        source: "Green (1992), PHOENICS J. Comput. Fluid Dyn. Appl. 5, 294–312; Katul, Mahrt, Poggi & Sanz (2004), One- and two-equation models for canopy turbulence, Boundary-Layer Meteorol. 113, 81–109",
    },
    RuleInfo {
        id: "bp.vegetation.leaf_area",
        category: Category::Physics,
        title: "More leaves than trees carry",
        why: "The leaf area index, the one-sided area of the leaves over each square metre of ground, is about 2 to 10 in forests and crops. The leaf area density is that index over the height of the crown, so a density that fits a small street tree, about 1 m²/m³, gives a tall one several times too many leaves, and the wind goes round it as round a wall.",
        source: "Katul, Mahrt, Poggi & Sanz (2004), Boundary-Layer Meteorol. 113, 81–109 (eight canopies with leaf area indices of 2 to 10); Majumdar et al. (2024), The drag length is key to quantifying tree canopy drag, arXiv:2411.01570",
    },
    RuleInfo {
        id: "bp.vegetation.drag",
        category: Category::Physics,
        title: "A drag coefficient of the leaves given with the ½",
        why: "Studies of plants in the wind write the drag per volume as ρ C_d a u², without the ½ of other drag coefficients, and find C_d from 0.1 to 0.3. A coefficient taken from a text that writes ½ ρ C_d a u² is twice as large and doubles the drag here.",
        source: "Majumdar et al. (2024), The drag length is key to quantifying tree canopy drag, arXiv:2411.01570 (Table A.2: 0.13 to 0.2 in forests)",
    },
    RuleInfo {
        id: "bp.vegetation.cooling",
        category: Category::Physics,
        title: "Trees that cool more than the sun heats",
        why: "Leaves cool the air by turning water into vapour, with heat from the sun and from the air. On a clear summer day the sun gives about 1000 W to each square metre of ground at noon, so a crown that takes more than that from the air over each square metre has a cooling set too high. The setting is per cubic metre of the zone: simulations of street trees take 250 to 350 W/m³ over crowns a few metres high.",
        source: "Gromke et al. (2015), CFD analysis of transpirational cooling by vegetation, Build. Environ. 83, 11–26",
    },
    RuleInfo {
        id: "bp.convergence.wind_start",
        category: Category::Convergence,
        title: "A run under a wind that starts the same at every height",
        why: "The wind over land is slow near the ground. A run that starts with one speed everywhere has too much of it there, and only the friction of the ground takes it out, a little in each iteration: 300 m into open land the wind at a person's height was a third too strong after 60 iterations and 9 % after 150, and it took some 400 to come down to the inlet's. A run that starts from the wind of the inlet has it from the first iteration.",
        source: "FluidCraft numerics, measured on 300 m of open land (docs/models/wind-comfort.md); Blocken, Stathopoulos & Carmeliet (2007), Atmos. Environ. 41(2), 238–252 (the wind of the inlet must reach the buildings unchanged)",
    },
    RuleInfo {
        id: "bp.wind_comfort.room",
        category: Category::Domain,
        title: "Room round the buildings",
        why: "An inlet, sides or a top close to the buildings squeeze the wind past them, and it blows harder in the streets than it would in the open. The guidelines ask for five heights of the tallest building in front, to the sides and above, ten to fifteen behind, and buildings that fill at most 3 % of the tunnel's cross-section.",
        source: "Tominaga et al. (2008), AIJ guidelines for practical applications of CFD to pedestrian wind environment around buildings, J. Wind Eng. Ind. Aerodyn. 96, 1749–1761; COST Action 732 (Franke et al., 2007)",
    },
    RuleInfo {
        id: "bp.wind_comfort.cells",
        category: Category::Mesh,
        title: "Cells where people walk",
        why: "The wind changes fast close to the ground. In the first cell it is the law of the wall that says how strong it is, not the flow round the buildings, so the height the wind is judged at (1.5 to 1.75 m) should be in the third cell above the ground or higher.",
        source: "Tominaga et al. (2008), J. Wind Eng. Ind. Aerodyn. 96, 1749–1761 (evaluation height in the third grid cell or higher)",
    },
    RuleInfo {
        id: "bp.wind_comfort.lattice",
        category: Category::Physics,
        title: "Wind comfort in a wind without gusts",
        why: "Over land the ground slows the wind down, and gusts bring faster air to the ground just as quickly: the two keep each other in balance, and the gusts fill the wake behind a building. The finite volumes have the gusts in their turbulence model. The lattice Boltzmann solver follows them one by one, so they have to come in with the wind. Without them the ground takes no friction off the wind on the lattice, since the wind would only get weaker on its way to the buildings: near the ground it blows too hard in the open, and the calm behind a building reaches too far.",
        source: "Tominaga et al. (2008), AIJ guidelines for practical applications of CFD to pedestrian wind environment around buildings, J. Wind Eng. Ind. Aerodyn. 96, 1749–1761 (large eddy simulation, turbulence at the inflow); FluidCraft (src/gusts.rs)",
    },
    RuleInfo {
        id: "bp.phase_change.time_step",
        category: Category::Time,
        title: "Time step against the melt front's speed",
        why: "The enthalpy–porosity method moves the melt front from cell to cell as their liquid fraction changes. When the front crosses more than about one cell in a time step, whole cells switch between solid and liquid within the step, the iterations that balance the latent heat need many passes, and the melt's flow, which the mushy-zone drag only lets go as a cell melts, lags behind. Neumann's solution of the one-dimensional problem gives the front's speed: at small Stefan numbers Ste = c ΔT / L it crosses a cell of size Δx in about Δx² / (α Ste), and a wall heat flux q melts a cell in about ρ L Δx / q. The melt's own flow, about √(g β ΔT H) fast, should also cross no more than a cell per step.",
        source: "Carslaw & Jaeger (1959), Conduction of Heat in Solids, 2nd ed., Oxford, §11.2 (Neumann's solution); Voller & Cross (1981), Accurate solutions of moving boundary problems using the enthalpy method, Int. J. Heat Mass Transfer 24, 545–556; Bejan (2013), Convection Heat Transfer, 4th ed., Wiley, ch. 4 (velocity scale of natural convection)",
    },
    RuleInfo {
        id: "bp.phase_change.mesh",
        category: Category::Mesh,
        title: "Cells across the melt front and the melt's boundary layer",
        why: "On a fixed mesh the melt front is smeared over about one cell, so the mesh decides how well its position is known: FluidCraft asks for at least 20 cells across the region (the front to within about 5 %). Where natural convection drives the melting, the wall's heat reaches the front through a thermal boundary layer about H (Ra · min(Pr, 1))^−¼ thick; with fewer than about three cells across it the heat flux, and the melting rate with it, comes out wrong. Liquid metals (Pr ≪ 1) melting from a side wall form several convection rolls whose number changes as the mesh is refined, and grid studies have needed hundreds of cells across the cavity.",
        source: "Bejan (2013), Convection Heat Transfer, 4th ed., Wiley, ch. 4 (boundary-layer thickness by scale analysis); Hannoun, Alexiades & Mai (2003), Resolving the controversy over tin and gallium melting in a rectangular cavity heated from the side, Numer. Heat Transfer B 44, 253–276",
    },
    RuleInfo {
        id: "bp.phase_change.mushy_constant",
        category: Category::Physics,
        title: "Mushy-zone constant outside the usual range",
        why: "The mushy-zone constant A_mush sets the Carman–Kozeny drag A_mush (1−β)²/(β³+ε) that stops the flow as the material solidifies. Most published values lie between 10⁴ and 10⁸ kg/(m³·s); Brent, Voller & Reid used 1.6 × 10⁶ for gallium, FluidCraft's automatic value. Below that range the solid creeps and the mushy zone flows almost freely; above it the flow stops where only a little of the material has solidified. The front's shape and the melting rate depend on it, so check it against an experiment; for an alloy the Carman–Kozeny form gives about 180 μ / d², d the dendrite arm spacing.",
        source: "Brent, Voller & Reid (1988), Enthalpy-porosity technique for modeling convection-diffusion phase change: application to the melting of a pure metal, Numer. Heat Transfer 13, 297–318; Voller & Prakash (1987), Int. J. Heat Mass Transfer 30, 1709–1719; Shmueli, Ziskind & Letan (2010), Melting in a vertical cylindrical tube: numerical investigation and comparison with experiments, Int. J. Heat Mass Transfer 53, 4082–4091; Carman (1937), Trans. Inst. Chem. Eng. 15, 150–166",
    },
    RuleInfo {
        id: "bp.phase_change.buoyancy",
        category: Category::Physics,
        title: "Buoyancy off where a heated or cooled wall drives the melting",
        why: "When a wall heats a material from the side or from below, the melt rises along it and carries the heat to the top of the front: the front tilts, melting fastest where the warm melt arrives, and convection soon carries most of the heat. Without buoyancy the run only conducts the heat, and the front stays straight and slow.",
        source: "Gau & Viskanta (1986), Melting and solidification of a pure metal on a vertical wall, J. Heat Transfer 108, 174–181; Brent, Voller & Reid (1988), Numer. Heat Transfer 13, 297–318",
    },
    RuleInfo {
        id: "bp.phase_change.pure_substance",
        category: Category::Physics,
        title: "A pure substance's melting range",
        why: "A pure substance (water, gallium, tin) melts at one temperature, but the enthalpy–porosity method needs a range over which the liquid fraction rises from 0 to 1. FluidCraft melts it over 0.01 K above the melting point, so the front is about one cell thick; published runs use a small numerical range of this kind. An alloy or a mixture melts over its own range, between its solidus and liquidus.",
        source: "Voller & Prakash (1987), A fixed grid numerical modelling methodology for convection-diffusion mushy region phase-change problems, Int. J. Heat Mass Transfer 30, 1709–1719; Hannoun, Alexiades & Mai (2003), Numer. Heat Transfer B 44, 253–276 (a small numerical melting range for tin and gallium)",
    },
    RuleInfo {
        id: "bp.phase_change.turbulence",
        category: Category::Physics,
        title: "A turbulence model in a melting run",
        why: "FluidCraft's mushy-zone drag stops the flow in the solid and switches its turbulent heat flux off there, but the turbulence equations get no sink of their own (Fluent adds the drag to them too), so the turbulent viscosity in and near the mushy zone may be too high. Melting and solidification in cavities and heat stores is usually laminar.",
        source: "Ansys Fluent Theory Guide (solidification and melting: the momentum and turbulence sinks of the mushy zone); Bertrand et al. (1999), Melting driven by natural convection. A comparison exercise: first results, Int. J. Thermal Sci. 38, 5–26",
    },
    RuleInfo {
        id: "bp.cht.biot",
        category: Category::Physics,
        title: "A solid that stays at one temperature (small Biot number)",
        why: "With a Biot number Bi = h L / k below about 0.1 the solid's own conduction hardly resists the heat, so it stays within a few per cent of one temperature and cools or heats as one lump, exp(−t/τ) with τ = ρ c_p L / h. Its conduction mesh then adds cells and little else; it is worth keeping for the temperature pattern inside or a heat source that is not uniform.",
        source: "Incropera & DeWitt, Fundamentals of Heat and Mass Transfer, §5.1–5.2 (lumped capacitance, Bi < 0.1)",
    },
    RuleInfo {
        id: "bp.cht.fins_across",
        category: Category::Physics,
        title: "Fins across the stream",
        why: "Fins give off their heat to the air that moves along them. Where they stand across the stream, the first one takes it, and the rest stand in its wake with air between them that hardly moves. A part comes out of CAD turned any way, and the stream of a new case goes along X.",
        source: "FluidCraft: an aluminium heat sink 140 mm long and 100 mm wide with 12 fins 35 mm high, giving off 20 W in air at 2 m/s, was 17.7 K warmer than the air with its fins across the stream, and 10.5 K with them along it",
    },
    RuleInfo {
        id: "bp.cht.interface_wall_law",
        category: Category::Mesh,
        title: "Heat through a fluid–solid interface from a wall law",
        why: "The heat that crosses a fluid–solid interface is set by the thin conductive sublayer of the fluid. With the first cell in the log layer it comes from a thermal wall law (Kader 1981) that assumes an attached boundary layer in equilibrium, and the solid's temperature follows that law's error; with y+ ≈ 1 the fluid resolves it.",
        source: "Kader (1981), Int. J. Heat Mass Transfer 24, 1541–1544; ERCOFTAC BPG (Casey & Wintergerste 2000), §4.3 (near-wall resolution for heat transfer)",
    },
    RuleInfo {
        id: "bp.cht.time_scales",
        category: Category::Time,
        title: "A transient run shorter than the solid's heating time",
        why: "A solid heats through by conduction in about L²/α (a Fourier number α t / L² of 1) and takes ρ c_p L / h to follow its surroundings, often minutes to hours, while the flow settles in seconds. A transient run much shorter than that ends with the solid still close to its starting temperature; for the settled state run steady, where the solid needs no time steps.",
        source: "Incropera & DeWitt, §5.5 (Fourier number); Verstraete & Scholl (2016), Int. J. Heat Mass Transfer 101, 852–869 (time scales of coupled fluid and solid)",
    },
    RuleInfo {
        id: "bp.cht.temperature_report",
        category: Category::Convergence,
        title: "A solid that makes heat, and no report of its temperature",
        why: "How hot a solid that makes heat gets is most often what its run is for. A report follows it from the first iteration: its plot shows whether it has settled, a stopping criterion can wait for it, and it stands first in what the run found. Without one it is only in the run's log and in the pictures.",
        source: ERCOFTAC,
    },
    RuleInfo {
        id: "bp.cht.radiation_left_out",
        category: Category::Physics,
        title: "A hot part whose radiation is not in the run",
        why: "A part gives off its heat to the gas round it, and by radiation to whatever it sees. At room temperature a black surface radiates about 6 W/(m²·K), as much as still air takes; at 400 °C it is five times that. FluidCraft's solids give their heat to the gas only, so a hot part comes out too hot, most of all in slow air. How much depends on its surface: paint, most plastics, oxidised steel and anodised aluminium radiate 80 to 95 % of what a black surface does, polished metal 3 to 20 %. Surfaces that see each other, such as those between fins, keep most of it.",
        source: "Incropera & DeWitt, Fundamentals of Heat and Mass Transfer, §1.2.3 (radiation beside convection) and Table A.11 (emissivities)",
    },
    RuleInfo {
        id: "bp.cht.material_values",
        category: Category::Physics,
        title: "Solid properties outside the range of real solids",
        why: "Solids have densities of about 10 (foams) to 23 000 kg/m³, specific heats of about 100 to 5000 J/(kg·K) and conductivities of about 0.01 (aerogels, insulation) to 2500 W/(m·K) (diamond). A value outside these is most likely in another unit: g/cm³, kJ/(kg·K) or W/(mm·K).",
        source: "Incropera & DeWitt, Appendix A (Tables A.1–A.3, thermophysical properties of solids)",
    },
    RuleInfo {
        id: "bp.cht.perfect_contact",
        category: Category::Physics,
        title: "Parts that touch without a contact resistance",
        why: "Two parts that are pressed together touch only at the tips of their roughness, with air, paste or glue in between, and heat needs a step in the temperature to cross: most measured joints have a thermal resistance of 5e-6 to 5e-4 m²·K/W, 0.5 to 50 K at 10 W/cm². Solids that touch pass heat as if they were one piece until they are given a contact, which is right for parts that are soldered, welded or cast together and too cool for the rest.",
        source: "Çengel, Heat Transfer: A Practical Approach, §3-2 (the range of measured contact resistances); Incropera & DeWitt, Fundamentals of Heat and Mass Transfer, §3.1.4",
    },
    RuleInfo {
        id: "bp.particles.volume_fraction",
        category: Category::Physics,
        title: "Particle loading against the coupling",
        why: "Particles taking up less than about a millionth of the volume barely change the flow: one-way coupling, the flow moves them and that is all. From about 1e-6 to 1e-3 their drag changes the flow and its turbulence, so the flow has to feel them (two-way coupling). Above about 1e-3 the flow is dense: particles also collide with each other (four-way coupling), which the parcel tracking leaves out.",
        source: "Elghobashi (1994), On predicting particle-laden turbulent flows, Appl. Sci. Res. 52, 309–329",
    },
    RuleInfo {
        id: "bp.particles.time_step",
        category: Category::Time,
        title: "Time step against the particles' relaxation time (two-way coupling)",
        why: "With two-way coupling the drag the particles take from the flow goes back into it once per time step, a step behind. While the step is shorter than the particles' relaxation time that lag is small; much longer steps let the exchange overshoot and the flow and the particles can oscillate against each other. The particles' own motion is integrated exactly over any step.",
        source: "Crowe, Sharma & Stock (1977), The particle-source-in cell (PSI-CELL) model for gas-droplet flows, J. Fluids Eng. 99, 325–332; Crowe, Schwarzkopf, Sommerfeld & Tsuji (2012), Multiphase Flows with Droplets and Particles, 2nd ed., CRC Press",
    },
    RuleInfo {
        id: "bp.particles.few_parcels",
        category: Category::Physics,
        title: "Enough parcels for the fates",
        why: "A share of the particles counted from N parcels (escaped at the outlet, stuck on a wall) is uncertain by about √(p (1 − p) / N): ±5 % at 100 parcels for a share near one half. The random walk adds scatter of its own, so turbulent dispersion needs many more parcels than a laminar flow.",
        source: "Binomial standard error of a share counted from N independent parcels; Gosman & Ioannides (1983), Aspects of computer simulation of liquid-fuelled combustors, J. Energy 7(6), 482–490 (stochastic tracking)",
    },
    RuleInfo {
        id: "bp.particles.stokes_drag",
        category: Category::Physics,
        title: "Stokes drag beyond creeping flow",
        why: "Stokes' drag law C_D = 24/Re holds for particle Reynolds numbers well below 1. Faster or larger particles feel more drag: at Re 10 Stokes' law gives a little over half of it, and settling speeds and stopping distances come out too large. Schiller–Naumann follows the standard drag curve within about 5 % up to Re 800.",
        source: "Clift, Grace & Weber (1978), Bubbles, Drops, and Particles, Academic Press (drag of rigid spheres); Schiller & Naumann (1933), Z. Ver. Dtsch. Ing. 77, 318–320",
    },
    RuleInfo {
        id: "bp.dem.time_step",
        category: Category::Time,
        title: "DEM step against the Rayleigh time",
        why: "A collision of two particles has to be followed over many DEM steps. The Rayleigh time, the time a surface wave takes to cross a particle, π r √(ρ/G) / (0.1631 ν + 0.8766), bounds how fast a contact force can change; DEM practice takes about a fifth of it, less in dense packings where each particle has many contacts. A step of half the Rayleigh time or more follows a contact in a few steps only: forces and rebound speeds are wrong and the integration can blow up.",
        source: "Li, Xu & Thornton (2005), A comparison of discrete element simulations and experiments for 'sandpiles' composed of spherical particles, Powder Technol. 160, 219–228; O'Sullivan & Bray (2004), Selecting a suitable time step for discrete element simulations that use the central difference time integration scheme, Eng. Comput. 21, 278–303",
    },
    RuleInfo {
        id: "bp.dem.substeps",
        category: Category::Time,
        title: "Stiff particles: many DEM steps per flow step",
        why: "The DEM step follows from the particles' stiffness: the Rayleigh time scales as √(ρ/G), so as 1/√E. Real Young's moduli (tens to hundreds of GPa) give steps of nanoseconds to microseconds for millimetre particles, and one step of the flow takes tens of thousands of them. Softening the particles by a few orders of magnitude is the usual way out: contacts last longer and overlap more, but as long as the overlaps stay small (a few % of the radius) the bulk motion changes little. Rebound and wall forces of single impacts do change, so do not soften when those are the result.",
        source: "Lommen, Schott & Lodewijks (2014), DEM speedup: Stiffness effects on behavior of bulk material, Particuology 12, 107–112; Tsuji, Kawaguchi & Tanaka (1993), Discrete particle simulation of two-dimensional fluidized bed, Powder Technol. 77, 79–87",
    },
    RuleInfo {
        id: "bp.dem.rolling",
        category: Category::Physics,
        title: "Rolling resistance for beds and heaps",
        why: "Sliding friction at the contacts does not stop a sphere that rolls, so heaps of perfect spheres slump to far lower angles of repose than real grains, and beds and silo fills flow too easily. Real grains resist rolling through their shape and roughness; a rolling-resistance torque against the rolling, of the rolling friction coefficient times the effective radius times the normal force (model A of Ai et al.), stands in for them. The coefficient is calibrated, usually against a measured angle of repose; a few hundredths is a usual start.",
        source: "Ai, Chen, Rotter & Ooi (2011), Assessment of rolling resistance models in discrete element simulations, Powder Technol. 206, 269–282; Zhou, Wright, Yang, Xu & Yu (1999), Rolling friction in the dynamic simulation of sandpile formation, Physica A 269, 536–553; Wensrich & Katterfeld (2012), Rolling friction as a technique for modelling particle shape in DEM, Powder Technol. 217, 409–417",
    },
    RuleInfo {
        id: "bp.dem.coupling",
        category: Category::Physics,
        title: "A packed bed in a flow needs two-way coupling",
        why: "Through a packed or fluidised bed the drag between fluid and particles is what makes the pressure drop and what holds the bed up. With one-way coupling the particles feel the flow but the flow never feels them, so it passes through the bed as through empty space and the pressure drop is missing. CFD–DEM of beds couples both ways: the drag on the particles goes back into the flow as a source of momentum.",
        source: "Tsuji, Kawaguchi & Tanaka (1993), Powder Technol. 77, 79–87; Zhu, Zhou, Yang & Yu (2007), Discrete particle simulation of particulate systems: Theoretical developments, Chem. Eng. Sci. 62, 3378–3396; Crowe, Sharma & Stock (1977), The particle-source-in cell (PSI-CELL) model for gas-droplet flows, J. Fluids Eng. 99, 325–332",
    },
    RuleInfo {
        id: "bp.dem.voidage",
        category: Category::Physics,
        title: "Drag in a packed bed without the voidage correction",
        why: "A particle among others feels many times the drag of a lone one at the same slip velocity, as its neighbours crowd the flow round it. Di Felice's correction multiplies the lone particle's drag by the voidage to the power −χ, with χ from about 3.1 to 3.7 by the particle Reynolds number: at a voidage of 0.4 that is 16 to 30 times the drag. Without it a bed fluidises at far too high a gas velocity and the pressure drop across it is far too low.",
        source: "Di Felice (1994), The voidage function for fluid-particle interaction systems, Int. J. Multiphase Flow 20, 153–159; Zhu, Zhou, Yang & Yu (2007), Chem. Eng. Sci. 62, 3378–3396",
    },
    RuleInfo {
        id: "bp.dem.overlap",
        category: Category::Physics,
        title: "Overlaps beyond small-contact theory",
        why: "Soft-sphere DEM lets touching particles overlap and takes the contact force from the overlap. Hertz's theory behind it holds for contacts small against the particle (the contact radius a few tenths of the radius at most, so overlaps of a few % of the radius). Larger overlaps mean particles too soft for their speeds and loads, or too long a step: packings come out too dense, and contact times and forces drift from the real material's.",
        source: "Johnson (1985), Contact Mechanics, Cambridge University Press, §4.2 (Hertz theory); Cundall & Strack (1979), A discrete numerical model for granular assemblies, Géotechnique 29, 47–65; Lommen, Schott & Lodewijks (2014), Particuology 12, 107–112",
    },
    RuleInfo {
        id: "bp.dem.wall_passes",
        category: Category::Time,
        title: "Particles that reached a wall with their centre",
        why: "A sphere's centre gets to a wall only when, within one DEM step, it travels past most of its radius into the wall before the contact force can stop it: the step is too long for the impact speed and the stiffness. That contact is lost or followed with the wrong force, and the sphere can leave the domain through the wall. A shorter DEM step (a smaller share of the Rayleigh time) resolves it.",
        source: "Cundall & Strack (1979), Géotechnique 29, 47–65 (time step of the explicit scheme); O'Sullivan & Bray (2004), Eng. Comput. 21, 278–303",
    },
    RuleInfo {
        id: "bp.dem.cell_size",
        category: Category::Mesh,
        title: "Cells against the particle size in CFD–DEM",
        why: "Unresolved CFD–DEM takes each cell's voidage from the particles whose centres are in it, and the drag follows the voidage steeply. Cells only one or two particle diameters wide hold a handful of particles, so their voidage jumps as particles cross cell faces and the drag and the flow become noisy. Cells of about three or more particle diameters (still small enough to resolve the flow) suit this coupling; finer meshes need the particle volume spread over the neighbouring cells.",
        source: "Peng, Doroodchi, Luo & Moghtaderi (2014), Influence of void fraction calculation on fidelity of CFD-DEM simulation of gas-solid bubbling fluidized beds, AIChE J. 60, 2000–2018; Zhu, Zhou, Yang & Yu (2007), Chem. Eng. Sci. 62, 3378–3396",
    },
    RuleInfo {
        id: "bp.erosion.impacts_per_face",
        category: Category::Physics,
        title: "Enough particle impacts per wall face for an erosion map",
        why: "A face's erosion rate is the sum over the parcels that hit it. With a handful of hits it is mostly chance: the map looks spotty and its peak, the number that matters for wall life, can be off by a large factor. Erosion studies track enough particles for tens to hundreds of impacts on the faces that matter and check that the peak no longer changes with more.",
        source: "Parsi, Najmi, Najafifard, Hassani, McLaury & Shirazi (2014), A comprehensive review of solid particle erosion modeling for oil and gas wells and pipelines applications, J. Nat. Gas Sci. Eng. 21, 850–873; DNV-RP-O501 (2011), Managing sand production and erosion, Section 7",
    },
    RuleInfo {
        id: "bp.erosion.near_wall_cells",
        category: Category::Mesh,
        title: "Near-wall cells against the particle size (erosion)",
        why: "A parcel is a point: it reaches the wall with the velocity of the cell next to it. When that cell is smaller than the particle, the particle in reality feels the flow over its whole size and hits half a diameter earlier, so impact speeds and angles from cells smaller than the particles are less reliable. For erosion, near-wall cells about a particle diameter high or more are the usual choice.",
        source: "Parsi et al. (2014), J. Nat. Gas Sci. Eng. 21, 850–873 (CFD-based erosion modelling: near-wall mesh)",
    },
    RuleInfo {
        id: "bp.erosion.dispersion",
        category: Category::Physics,
        title: "Turbulent dispersion for erosion",
        why: "Small particles follow the mean flow round a bend and rarely reach the wall unless turbulence throws them at it. Without the random walk the impacts of small particles, and the erosion they cause in elbows and tees, are much underestimated.",
        source: "Chen, McLaury & Shirazi (2004), Application and experimental validation of a computational fluid dynamics (CFD)-based erosion prediction model in elbows and plugged tees, Computers & Fluids 33, 1251–1272",
    },
    RuleInfo {
        id: "bp.erosion.loading",
        category: Category::Physics,
        title: "Erosion in a dense particle flow",
        why: "At high particle loading the particles near the wall shield it from the ones that follow and collide with each other, so the erosion per kg of particles falls. The parcel tracking leaves that out, so its erosion is too high in dense flows; one-way coupling is fine at low loading.",
        source: "Parsi et al. (2014), J. Nat. Gas Sci. Eng. 21, 850–873 (particle concentration and shielding)",
    },
    RuleInfo {
        id: "bp.droplets.breakup",
        category: Category::Physics,
        title: "Droplet breakup at large Weber numbers",
        why: "A droplet whose Weber number ρ_g U² d / σ, the gas's push over the surface tension's hold, exceeds about 12 is torn apart (bag breakup from 12, stripping and catastrophic breakup at higher numbers). Below it breakup can stay off; above it the droplets would stay too large and too slow without it.",
        source: "Pilch & Erdman (1987), Use of breakup time data and velocity history data to predict the maximum size of stable fragments for acceleration-induced breakup of a liquid drop, Int. J. Multiphase Flow 13, 741–757",
    },
    RuleInfo {
        id: "bp.droplets.breakup_time_step",
        category: Category::Time,
        title: "Time step against the droplets' breakup time",
        why: "A droplet breaks up within a few times d/U √(ρ_l/ρ_g) (Pilch and Erdman's total breakup time). The parcels themselves are stepped finely, but with two-way coupling the flow feels what they did once per time step: a step longer than the breakup time lets the flow miss the change of drag that breakup brings.",
        source: "Pilch & Erdman (1987), Int. J. Multiphase Flow 13, 741–757; Crowe, Sharma & Stock (1977), J. Fluids Eng. 99, 325–332",
    },
    RuleInfo {
        id: "bp.droplets.exchange_time_step",
        category: Category::Time,
        title: "Time step against the droplets' heating and evaporation times",
        why: "Evaporating droplets take heat from the gas and give it vapour; the flow gets both once per time step. A step much longer than the time the droplets take to heat up, or to evaporate (their d² law lifetime), lets the exchange run a step behind the droplets and overshoot.",
        source: "Sazhin (2006), Advanced models of fuel droplet heating and evaporation, Prog. Energy Combust. Sci. 32, 162–214; Crowe, Sharma & Stock (1977), J. Fluids Eng. 99, 325–332",
    },
    RuleInfo {
        id: "bp.evaporation.gas",
        category: Category::Physics,
        title: "The gas the droplets evaporate into",
        why: "How fast droplets evaporate depends on the gas temperature and humidity around them. With the energy equation off they come from the evaporation settings; left automatic, that is dry air at 20 °C, which is right only by chance.",
        source: "Abramzon & Sirignano (1989), Droplet vaporization model for spray combustion calculations, Int. J. Heat Mass Transfer 32, 1605–1618",
    },
    RuleInfo {
        id: "bp.film.solver",
        category: Category::Physics,
        title: "A liquid film on a solver that does not carry it",
        why: "FluidCraft solves liquid films on walls with the pressure-based finite-volume solver. The lattice Boltzmann method and the density-based solver leave the film out: no film forms, and droplets sent to it are counted but their liquid is lost.",
        source: "FluidCraft (set-up check)",
    },
    RuleInfo {
        id: "bp.film.hot_wall",
        category: Category::Physics,
        title: "A film wall above the liquid's boiling point",
        why: "On a wall above the boiling point the liquid boils, and beyond the Leidenfrost point droplets bounce off a cushion of vapour instead of wetting the wall: the cold-wall impingement regimes no longer hold. FluidCraft's film evaporates only with its evaporation on, and then by the analogy of heat and mass transfer, which has no boiling: on such a wall it holds liquid that would not be there, or evaporates it at the wrong rate.",
        source: "Bai, Rusche & Gosman (2002), Modeling of gasoline spray impingement, Atomization and Sprays 12, 1–27; Incropera, DeWitt, Bergman & Lavine (2007), Fundamentals of Heat and Mass Transfer, 6th ed., §10.3 (the boiling curve)",
    },
    RuleInfo {
        id: "bp.film.splash",
        category: Category::Physics,
        title: "Droplets fast enough to splash or rebound, with the impingement regimes off",
        why: "A droplet that hits a wetted wall sticks, rebounds, spreads or splashes by its Weber number across the wall: above about 1320 La^−0.183 part of its liquid leaves again as smaller droplets, and from a Weber number of 2 to 20 it bounces off. Without the regimes every droplet joins the film whole, so the film gets too much liquid and the splashed droplets are missing from the flow. The injection speed is an upper estimate of the speed at the wall.",
        source: "Bai & Gosman (1995), Development of methodology for spray impingement simulation, SAE Technical Paper 950283",
    },
    RuleInfo {
        id: "bp.film.thickness",
        category: Category::Mesh,
        title: "A film thick against the cells next to its wall",
        why: "The film is thin: lubrication theory holds while it is thin against the lengths it changes over, and it is solved as a layer on the wall, not in the cells. The gas's cells next to the wall do not give way to it, so where the film fills a good share of them the gas flows through liquid it does not know about. FluidCraft asks for a film below about a tenth of those cells.",
        source: "Oron, Davis & Bankoff (1997), Long-scale evolution of thin liquid films, Rev. Mod. Phys. 69, 931–980; the Eulerian wall film of the ANSYS Fluent Theory Guide (a film on the wall's boundary); the 10 % margin is FluidCraft's",
    },
    RuleInfo {
        id: "bp.film.waves",
        category: Category::Physics,
        title: "A film fast enough for waves or turbulence",
        why: "A falling film is smooth and laminar up to a film Reynolds number 4Γ/μ of about 30, carries waves on its surface up to about 1800 and is turbulent above. The model's semi-parabolic profile is the smooth laminar film's: waves change its mean thickness and what it exchanges somewhat, and a turbulent film's friction is another.",
        source: "Incropera, DeWitt, Bergman & Lavine (2007), Fundamentals of Heat and Mass Transfer, 6th ed., §10.7–10.8 (film condensation on a vertical plate: the film Reynolds number regimes)",
    },
    RuleInfo {
        id: "bp.film.icing_no_water",
        category: Category::Physics,
        title: "Icing with no water reaching the film",
        why: "Ice is the water that reaches a surface and freezes there: the heat balance of an icing surface decides what share of the water arriving freezes, never more than arrives. A film that gets no droplets, no liquid at its edges and has none at the start grows no ice however cold the air, so the run shows none where the real surface, in a cloud or in spray, would ice.",
        source: "Messinger (1953), Equilibrium temperature of an unheated icing surface as a function of air speed, J. Aeronaut. Sci. 20, 29–42",
    },
    RuleInfo {
        id: "bp.film.ice_thickness",
        category: Category::Mesh,
        title: "Ice thick against the cells next to its wall",
        why: "The ice is solved as a layer of the wall, like the film: it does not change the mesh, and the gas's cells next to the wall do not give way to it. Thick ice changes the shape the gas flows round, which is why icing codes grow the ice in time steps and work out the flow around the iced shape after each one. FluidCraft asks for ice below about a tenth of the cells next to the wall; beyond it, grow the ice in steps with the iced shape in the geometry.",
        source: "Wright (2008), User's Manual for LEWICE Version 3.2, NASA/CR-2008-214255 (ice grown in time steps, the flow recomputed on the iced shape); the 10 % margin is FluidCraft's",
    },
    RuleInfo {
        id: "bp.acoustics.solver",
        category: Category::Physics,
        title: "Far-field noise on the lattice Boltzmann method",
        why: "FluidCraft records the flow on acoustic source surfaces in finite-volume runs only; a lattice Boltzmann run leaves the far-field noise without a record to compute it from.",
        source: "FluidCraft (set-up check)",
    },
    RuleInfo {
        id: "bp.acoustics.transient",
        category: Category::Physics,
        title: "Far-field noise from a steady run",
        why: "An acoustic analogy hears how the flow on its source surfaces changes in time: the loading and thickness noise of the Ffowcs Williams–Hawkings equation are time derivatives of the surface pressure and flow. A steady run has none, so nothing is recorded; for broadband estimates from a steady RANS run use the Proudman and Curle source fields instead.",
        source: "Ffowcs Williams & Hawkings (1969), Phil. Trans. R. Soc. A 264; Brentner & Farassat (2003), Prog. Aerosp. Sci. 39",
    },
    RuleInfo {
        id: "bp.acoustics.max_frequency",
        category: Category::Time,
        title: "Highest frequency of interest",
        why: "The time step, the recording interval, the cells round the sources and the panels of a permeable surface all follow from the highest frequency the noise is wanted at; without it they cannot be checked.",
        source: "FluidCraft (set-up check)",
    },
    RuleInfo {
        id: "bp.acoustics.time_step",
        category: Category::Time,
        title: "Time step for the highest frequency of interest",
        why: "A second-order scheme carries a wave with little error over about 20 points a period (and a wavelength): coarser, the wave is damped and its phase drifts. A time step above a twentieth of the period of the highest frequency of interest leaves that frequency under-resolved.",
        source: "Tam & Webb (1993), J. Comput. Phys. 107, 262–281 (dispersion of difference schemes); Colonius & Lele (2004), Prog. Aerosp. Sci. 40, 345–416",
    },
    RuleInfo {
        id: "bp.acoustics.sampling",
        category: Category::Time,
        title: "Recording interval for the highest frequency of interest",
        why: "A record sampled every Δt holds frequencies up to 1/(2Δt) (Nyquist); FW-H's time derivatives and its interpolation to reception times stay within about 1 % from 8 samples a period. Recording less often loses the highest frequencies or makes them wrong.",
        source: "Shannon (1949), Proc. IRE 37, 10–21 (sampling theorem); Casalino (2003), J. Sound Vib. 261, 583–612 (advanced-time FW-H)",
    },
    RuleInfo {
        id: "bp.acoustics.cells_per_wavelength",
        category: Category::Mesh,
        title: "Cells per wavelength at a permeable surface",
        why: "Sound reaches a permeable source surface through the mesh: a second-order scheme needs about 20 cells a wavelength to carry it without damping it, so the cells round the surface set the highest frequency it hears, f = c / (20 Δx).",
        source: "Tam & Webb (1993), J. Comput. Phys. 107; Colonius & Lele (2004), Prog. Aerosp. Sci. 40; Tam (2012), Computational Aeroacoustics: A Wave Number Approach, Cambridge University Press",
    },
    RuleInfo {
        id: "bp.acoustics.record_length",
        category: Category::Time,
        title: "Record long enough for the spectrum",
        why: "A spectrum averaged over n half-overlapping blocks of a record T long has lines Δf ≈ (n + 1)/(2T) apart and a random error of about 1/√n. A record that holds fewer than 10 lines below the highest frequency of interest cannot show its spectrum, and fewer than 4 blocks leave the levels uncertain by more than ±2 dB.",
        source: "Bendat & Piersol (2010), Random Data: Analysis and Measurement Procedures, 4th ed., Wiley, §8.5 (resolution and random error of averaged spectra); Welch (1967), IEEE Trans. Audio Electroacoust. 15",
    },
    RuleInfo {
        id: "bp.acoustics.compactness",
        category: Category::Physics,
        title: "Body compact for Curle's analogy",
        why: "Curle's analogy sends the body's total force out from one point, which holds while the body is much smaller than the wavelength (k L ≪ 1). From a tenth of a wavelength on (k L ≈ 0.6) the sound from different parts of the body arrives out of step and the compact dipole misses it; FW-H on the walls does not.",
        source: "Curle (1955), Proc. R. Soc. Lond. A 231, 505–514; Howe (2003), Theory of Vortex Sound, Cambridge University Press (compact bodies)",
    },
    RuleInfo {
        id: "bp.species.boussinesq_limit",
        category: Category::Physics,
        title: "Gases too light or heavy for the Boussinesq approximation",
        why: "Boussinesq buoyancy keeps the density constant except in the gravity term. That holds while the density differs by less than about 10 % from the surroundings'. A released gas near its source differs far more (helium has a seventh of air's density, CO2 one and a half times it): the momentum, the mixing and the spreading of the cloud need the density itself. Variable density (an ideal-gas mixture at low Mach number) has no such limit.",
        source: "Gray & Giorgini (1976), The validity of the Boussinesq approximation for liquids and gases, Int. J. Heat Mass Transfer 19; Ferziger & Perić, Computational Methods for Fluid Dynamics (the Boussinesq approximation)",
    },
    RuleInfo {
        id: "bp.species.buoyancy_off",
        category: Category::Physics,
        title: "Light or heavy gas with constant density",
        why: "With constant density a gas mixes like dye: a light gas does not rise and a heavy one does not slump and spread along the ground, which is what decides where the cloud goes. With gravity on, Boussinesq density (small differences) or variable density gives the gases their weight.",
        source: "Britter & McQuaid (1988), Workbook on the dispersion of dense gases, HSE Contract Research Report 17/1988",
    },
    RuleInfo {
        id: "bp.species.gravity_off",
        category: Category::Physics,
        title: "Density from the gases, but no gravity",
        why: "The density model gives light and heavy gases their own density, but without gravity they have no weight: nothing rises or sinks, and the run is a mixing run without buoyancy.",
        source: "FluidCraft (set-up check)",
    },
    RuleInfo {
        id: "bp.species.schmidt",
        category: Category::Physics,
        title: "Turbulent Schmidt number",
        why: "The gases' turbulent diffusivity is ν_t / Sc_t. Values from 0.2 to 1.3 are in use, and the best one depends on the flow (lower where large eddies dominate the mixing, around buildings and in jets); 0.7 is the common default. Outside that range the spreading of a plume is likely off by a large factor.",
        source: "Tominaga & Stathopoulos (2007), Turbulent Schmidt numbers for CFD analysis with various types of flowfield, Atmos. Environ. 41",
    },
    RuleInfo {
        id: "bp.species.release_resolution",
        category: Category::Mesh,
        title: "Cells across a release zone",
        why: "A release zone spreads its mass over the cells whose centres are in it. With fewer than about four cells across, the source's size and position follow the mesh more than the zone, and the gradients next to it, which set the early mixing, are smeared. A refinement zone around the release gives it its own cells.",
        source: "COST Action 732, Best practice guideline for CFD of flows in the urban environment (Franke et al., 2007), on resolving the regions of interest; ERCOFTAC Best Practice Guidelines (Casey & Wintergerste, 2000)",
    },
    RuleInfo {
        id: "bp.species.puff_steady",
        category: Category::Time,
        title: "A puff in a steady run",
        why: "A release that stops (a puff, an instantaneous release) makes a cloud that moves, spreads and dilutes in time; its peak concentrations and its reach are transient. A steady run has no time: it releases all the time and gives the cloud of a continuous release instead.",
        source: "Britter & McQuaid (1988), Workbook on the dispersion of dense gases, HSE Contract Research Report 17/1988 (continuous and instantaneous releases)",
    },
    RuleInfo {
        id: "bp.species.heavy_gas_ground",
        category: Category::Mesh,
        title: "Heavy gas along the ground",
        why: "A gas heavier than air slumps and spreads along the ground as a layer often only a metre or two deep (the Thorney Island trials: clouds of a few metres over hundreds of metres), with little mixing through its top. The mesh needs several cells across that depth near the ground, or the layer mixes into the air above it too fast.",
        source: "Britter & McQuaid (1988), Workbook on the dispersion of dense gases, HSE Contract Research Report 17/1988; McQuaid & Roebuck (1985), Large scale field trials on dense vapour dispersion, CEC Report EUR 10029",
    },
    RuleInfo {
        id: "bp.species.lattice_inertia",
        category: Category::Physics,
        title: "A gas far lighter than the air, on the lattice Boltzmann method",
        why: "The lattice's own fluid has one density. A gas in it gets the whole lift or weight that its own density gives, and with the density of an ideal gas it is as quick as it is light, too: the same push gives gas of half the density twice the speed. That goes down to a quarter of the surroundings' density, because the step in time cannot follow a lighter gas. Pure helium (0.14 of the density of air) and hydrogen (0.07) are lighter, and start a little too slowly close to where they come out. After a few openings' lengths they have so much air in them that this no longer counts. The finite-volume method with the density of an ideal gas has all of it.",
        source: "Thring & Newby (1953), Symp. (Int.) Combust. 4 (a jet of another density as one of the surroundings')",
    },
    RuleInfo {
        id: "bp.fire.resolution",
        category: Category::Mesh,
        title: "Cells across a fire's characteristic diameter D*",
        why: "A fire plume is resolved by its characteristic diameter D* = (Q / (ρ∞ c_p T∞ √g))^(2/5), not by the burner's size: with D*/δx from 4 to 16 the fire models' plume temperatures and velocities agreed with the fire tests they were checked against. Coarser cells smear the plume, entrain too much air and give too cool and too wide a plume; finer cells cost run time for little change in the plume.",
        source: "U.S. NRC and EPRI, Verification and Validation of Selected Fire Models for Nuclear Power Plant Applications, NUREG-1824 / EPRI 1011999 (2007), vol. 7 (plume resolution D*/δx of 4 to 16); McGrattan et al., Fire Dynamics Simulator User's Guide, NIST SP 1019 (mesh resolution with D*/δx)",
    },
    RuleInfo {
        id: "bp.fire.heat",
        category: Category::Physics,
        title: "A fire needs heat and an ideal-gas density",
        why: "A fire heats gas by hundreds of degrees: its smoke is two or three times lighter than the air around it. The energy equation carries the heat, and the density must follow the temperature (an ideal gas at low Mach number): the Boussinesq approximation holds only for density changes of about 10 %, and constant density gives the smoke no buoyancy at all.",
        source: "Rehm & Baum (1978), The equations of motion for thermally driven, buoyant flows, J. Res. Natl. Bur. Stand. 83(3), 297–308; Gray & Giorgini (1976), Int. J. Heat Mass Transfer 19 (the validity of the Boussinesq approximation)",
    },
    RuleInfo {
        id: "bp.fire.gravity",
        category: Category::Physics,
        title: "A fire without gravity",
        why: "Fire plumes and smoke layers are driven by buoyancy: hot gas rises because gravity pulls the colder, denser air down around it. Without gravity the heat only spreads with the flow, no plume forms and no smoke layer fills the room from the ceiling down.",
        source: "Heskestad, Fire plumes, flame height, and air entrainment, SFPE Handbook of Fire Protection Engineering (5th ed., Springer, 2016); Rehm & Baum (1978), J. Res. Natl. Bur. Stand. 83(3)",
    },
    RuleInfo {
        id: "bp.fire.radiation",
        category: Category::Physics,
        title: "Radiation of a large fire",
        why: "Flames give off 20 to 40 % of their heat as thermal radiation, and hot smoke radiates with T⁴. From a few hundred kilowatts on that is a large heat flow: it heats walls, floor and objects far from the flames and takes heat out of the smoke layer. Without a radiation model that carries it through the gas (P-1 or discrete ordinates), the fire's radiant part leaves the run, and the hot layer keeps heat it would radiate away. So it is on the lattice Boltzmann method, which has no radiation: the finite-volume method has it.",
        source: "Drysdale, An Introduction to Fire Dynamics (3rd ed., Wiley, 2011), ch. 2 (radiation) and ch. 9 (the hot layer's radiation leading to flashover); Tewarson, Generation of heat and chemical compounds in fires, SFPE Handbook of Fire Protection Engineering (radiative fractions of flames)",
    },
    RuleInfo {
        id: "bp.fire.transient",
        category: Category::Time,
        title: "A growing fire in a steady run",
        why: "Design fires grow (a t-squared fire reaches 1 MW in 75 to 600 s), and a room fills with smoke from the ceiling down over minutes: the smoke layer, the visibility and the dose are all functions of time. A steady run has no time: it burns the fire at its peak for good and shows the end state of an endless fire.",
        source: "NFPA 92, Standard for Smoke Control Systems (2021), design fires (t-squared growth); Karlsson & Quintiere, Enclosure Fire Dynamics (CRC Press, 2000), smoke filling",
    },
    RuleInfo {
        id: "bp.fire.opening_pressure",
        category: Category::Boundaries,
        title: "An opening held off the surroundings' pressure",
        why: "The flow through a door or window of a fire room is driven by the hot gas's own buoyancy: smoke leaves at the top, air comes in at the bottom, with the neutral plane between. An opening to still air outside is at the surroundings' (hydrostatic) pressure; held at another pressure, it blows or sucks through the opening and moves the neutral plane and the smoke layer. Openings belong far enough outside the room that their fixed pressure does not pull on the flow at the door.",
        source: "Steckler, Quintiere & Rinkinen (1982), Flow induced by fire in a compartment, NBSIR 82-2520 (doorway flows and the neutral plane); McGrattan et al., Fire Dynamics Simulator User's Guide, NIST SP 1019 (open boundaries at ambient pressure, the domain extended beyond doors and windows)",
    },
    RuleInfo {
        id: "bp.fire.room",
        category: Category::Boundaries,
        title: "The domain ends among the flames",
        why: "A fire gives its heat to the gas in the volume of its flames, and that volume ends where the domain does. A domain that is lower than the flames gets the whole of the heat in less gas, which gets too hot and too light, and the plume that should draw in fresh air over the flames is not there at all. An automatic domain is made for the wind round a part and goes one and a half to two of its sizes above it, while the flames over a bin of 1 m that burns with 1 MW are 2.7 m high. Two to three times the height of the flames lets the plume start inside the domain.",
        source: "Heskestad, Fire plumes, flame height, and air entrainment, SFPE Handbook of Fire Protection Engineering (5th ed., Springer, 2016): the mean height of the flames, L = 0.235 Q^(2/5) − 1.02 D (Q in kW); McGrattan et al., Fire Dynamics Simulator User's Guide, NIST SP 1019 (how far the domain goes beyond the fire)",
    },
    RuleInfo {
        id: "bp.fire.still_air",
        category: Category::Boundaries,
        title: "A fire in still air, in a domain made for a wind",
        why: "A wind tunnel has sides without friction that let nothing through, and a run that counts how many times the wind has gone through it. Without a wind a fire makes its own flow: its plume draws in many times the gas that the fire makes, from all around, and sends it out over it. Between closed sides the smoke gathers instead, and the fire gets it back. Sides that are open to the surroundings' pressure let the plume take what air it needs. How long to run follows from the plume: it has settled once its gas has gone the height of the domain a few times, and a mean needs ten times more or so.",
        source: "Heskestad, Fire plumes, flame height, and air entrainment, SFPE Handbook of Fire Protection Engineering (5th ed., Springer, 2016); McCaffrey (1979), Purely Buoyant Diffusion Flames: Some Experimental Results, NBSIR 79-1910 (how fast a plume rises); McGrattan et al., Fire Dynamics Simulator User's Guide, NIST SP 1019 (open boundaries)",
    },
    RuleInfo {
        id: "bp.reactions.edm_needs_turbulence",
        category: Category::Physics,
        title: "Eddy dissipation in a flow without turbulent mixing",
        why: "Eddy dissipation takes a flame's rate from the turbulent eddies that mix fuel, air and hot products: A ρ ε/k times the scarcest of them, with k/ε the lifetime of the large eddies. It assumes the chemistry is fast and the mixing slow. In a laminar flame there are no such eddies, and without k and ε the model has no rate at all: molecular diffusion and the kinetics set how fast a laminar flame burns, which is the finite rate's business.",
        source: "Magnussen & Hjertager (1977), On mathematical modeling of turbulent combustion with special emphasis on soot formation and combustion, 16th Symposium (International) on Combustion, The Combustion Institute, 719–729; Poinsot & Veynante, Theoretical and Numerical Combustion (2nd ed., Edwards, 2005), ch. 5 and 6 (eddy-break-up and mixing-controlled models of turbulent flames)",
    },
    RuleInfo {
        id: "bp.reactions.edm_ignition",
        category: Category::Physics,
        title: "Eddy dissipation alone and flames that kinetics control",
        why: "Eddy dissipation assumes the chemistry is infinitely fast: wherever fuel, oxidiser and hot products mix, they burn, cold or hot. So it cannot light a flame, cannot put one out where the strain is too high, and cannot lift a flame off its burner: all of those are set by the kinetics (a Damköhler number of order one). Taking the slower of the finite (Arrhenius) rate and eddy dissipation keeps cold mixtures from burning and lets the kinetics speak where they are slow.",
        source: "Magnussen & Hjertager (1977), 16th Symposium (International) on Combustion, 719–729 (fast chemistry assumed); Poinsot & Veynante, Theoretical and Numerical Combustion (2nd ed., Edwards, 2005), ch. 6 (infinitely fast chemistry cannot describe ignition, extinction or lifted flames); Warnatz, Maas & Dibble, Combustion (4th ed., Springer, 2006), turbulent nonpremixed flames",
    },
    RuleInfo {
        id: "bp.reactions.finite_rate_turbulent",
        category: Category::Physics,
        title: "The finite rate alone in a RANS run",
        why: "The Arrhenius rate grows exponentially with temperature, so the mean rate of a fluctuating turbulent flame is not the rate at its mean temperature and composition: hot pockets burn far faster than the mean says. A RANS run only knows the means, and its cells are much thicker than the flame front. The finite rate alone is for flames the mesh resolves (laminar flames, or direct simulation); a RANS run needs a turbulent combustion model, such as the slower of the finite rate and eddy dissipation.",
        source: "Poinsot & Veynante, Theoretical and Numerical Combustion (2nd ed., Edwards, 2005), ch. 4 (the mean reaction rate cannot be written from the mean temperature and mass fractions) and ch. 5–6; Warnatz, Maas & Dibble, Combustion (4th ed., Springer, 2006), turbulent reactive flows",
    },
    RuleInfo {
        id: "bp.reactions.flame_resolution",
        category: Category::Mesh,
        title: "Cells across a laminar flame front",
        why: "A laminar premixed hydrocarbon–air flame at atmospheric pressure is about 0.5 mm thick (its thermal thickness, (T_b − T_u)/max |dT/dx|; hydrogen–air about 0.3 mm), and its reaction zone is thinner still. A finite-rate run resolves it with about ten cells across the front; with coarser cells the flame comes out too thick and its speed depends on the mesh rather than on the chemistry and diffusion.",
        source: "Poinsot & Veynante, Theoretical and Numerical Combustion (2nd ed., Edwards, 2005), ch. 2 (flame thicknesses and the resolution a simulation of a flame front needs); Turns, An Introduction to Combustion (3rd ed., McGraw-Hill, 2012), ch. 8 (laminar premixed flames: speed and thickness)",
    },
    RuleInfo {
        id: "bp.reactions.radiation",
        category: Category::Physics,
        title: "Radiation of a large flame",
        why: "Flames give off part of their heat as thermal radiation from hot CO2, H2O and soot: a few per cent for a small, clean laboratory jet flame, 10 to 40 % for flames a metre or more across, the sootier the more. Without a radiation model that carries it through the gas (P-1 or discrete ordinates), that heat stays in the flame: the flame and its products run too hot, and walls and objects nearby miss the heat they would receive.",
        source: "Turns, An Introduction to Combustion (3rd ed., McGraw-Hill, 2012), ch. 13 (radiation from turbulent nonpremixed jet flames, radiant fractions); Tewarson, Generation of heat and chemical compounds in fires, SFPE Handbook of Fire Protection Engineering (radiative fractions of flames)",
    },
    RuleInfo {
        id: "bp.reactions.ignored_by_lbm",
        category: Category::Physics,
        title: "Reactions on the lattice Boltzmann method",
        why: "FluidCraft's lattice Boltzmann method carries gases and heat, but nothing reacts in it: it ignores reactions. The finite-volume method has them, and the heat they release.",
        source: "FluidCraft (set-up check)",
    },
    RuleInfo {
        id: "bp.ventilation.ignored_by_lbm",
        category: Category::Physics,
        title: "Ventilation results on the lattice Boltzmann method",
        why: "FluidCraft's lattice Boltzmann method computes the flow alone: no age of air, comfort or humidity. The finite-volume method works them out.",
        source: "FluidCraft (set-up check)",
    },
    RuleInfo {
        id: "bp.ventilation.buoyancy",
        category: Category::Physics,
        title: "Room air without buoyancy",
        why: "The air of a room is moved as much by its temperature differences as by the supply: plumes rise from people, equipment and heaters, cold air falls from windows, and a supply jet cooler or warmer than the room drops or rises (its Archimedes number). Displacement ventilation works by buoyancy alone. Without it the age of air, the draught and the comfort come from a flow the room does not have.",
        source: "Etheridge & Sandberg (1996), Building Ventilation: Theory and Measurement, Wiley; Awbi (2003), Ventilation of Buildings, 2nd ed., Spon Press (non-isothermal jets, displacement ventilation); Sørensen & Nielsen (2003), Quality control of computational fluid dynamics in indoor environments, Indoor Air 13(1)",
    },
    RuleInfo {
        id: "bp.comfort.validity",
        category: Category::Physics,
        title: "Occupants or room outside the range of PMV",
        why: "PMV and PPD come from Fanger's heat balance of people near thermal neutrality, fitted to votes of people at light activity in ordinary indoor conditions. ISO 7730 recommends them only for 0.8 to 4 met, 0 to 2 clo, air at 10 to 30 °C, a mean radiant temperature of 10 to 40 °C, air speeds up to 1 m/s, water vapour pressures up to 2700 Pa and PMV between −2 and +2. Outside, the numbers are an extrapolation.",
        source: "ISO 7730:2005, Ergonomics of the thermal environment, section 4 (predicted mean vote: range of application); Fanger (1970), Thermal Comfort, Danish Technical Press",
    },
    RuleInfo {
        id: "bp.ventilation.occupied_zone",
        category: Category::Physics,
        title: "Comfort judged over the whole room",
        why: "Comfort, air change effectiveness and contaminant removal are judged where people are. Averages over the whole room take in the supply jets, the air under the ceiling and the boundary layers on the walls, where nobody sits. The standards' occupied zone reaches 1.8 m above the floor (1.1 m for seated people) and keeps 0.5 m from walls and 1 m from windows and doors (EN 16798-3; ASHRAE 55 similar).",
        source: "EN 16798-3:2017, Ventilation for non-residential buildings (occupied zone; formerly EN 13779:2007); ANSI/ASHRAE Standard 55, Thermal Environmental Conditions for Human Occupancy (occupied zone); ASHRAE Standard 129-1997, Measuring Air-Change Effectiveness",
    },
    RuleInfo {
        id: "bp.ventilation.heated_walls",
        category: Category::Mesh,
        title: "Walls that heat or cool the room on a coarse wall mesh",
        why: "A window, a radiator or a chilled ceiling passes its heat to the room through a slow boundary layer driven by buoyancy. Wall laws are made for forced turbulent boundary layers (Kader's for temperature) and misjudge these, so the heat passed, the cold down-draught from a window and the air temperature near the occupants follow the mesh more than the physics. Guidelines for indoor CFD resolve these walls with a low-Reynolds-number treatment, the first cell at y+ of about 1.",
        source: "Sørensen & Nielsen (2003), Quality control of computational fluid dynamics in indoor environments, Indoor Air 13(1); Chen & Srebric (2002), A procedure for verification, validation, and reporting of indoor environment CFD analyses, HVAC&R Research 8(2); Kader (1981), Temperature and concentration profiles in fully turbulent boundary layers, Int. J. Heat Mass Transfer 24",
    },
    RuleInfo {
        id: "bp.ventilation.age_developing",
        category: Category::Time,
        title: "Age of air still building up",
        why: "A transient run's age of air starts from zero and rises towards its level as the room's first air is flushed out: in a fully mixed room as 1 − e^(−t/τn), so it takes three nominal time constants τn = V/Q to reach 95 %. While the mean age is still above a third of the time run, the age, the air change effectiveness and the air exchange efficiency are too low. A steady run (or a longer transient one) gives the age the flow sets.",
        source: "Sandberg (1981), What is ventilation efficiency?, Building and Environment 16(2) 123–135; Etheridge & Sandberg (1996), Building Ventilation: Theory and Measurement, Wiley (tracer step-up and the local mean age)",
    },
    RuleInfo {
        id: "bp.broadband.ignored_by_lbm",
        category: Category::Physics,
        title: "Broadband noise sources on the lattice Boltzmann method",
        why: "The broadband noise sources are worked out from the turbulent kinetic energy, its dissipation rate and the wall shear stress of a RANS turbulence model. FluidCraft's lattice Boltzmann method has no RANS model: the finite-volume method gives them.",
        source: "FluidCraft (set-up check); ANSYS FLUENT 12.0 Theory Guide (2009), §14.1.3 Broadband Noise Source Models (the models take what typical RANS models provide)",
    },
    RuleInfo {
        id: "bp.broadband.ranking",
        category: Category::Physics,
        title: "Broadband noise sources rank noise regions, they are not sound levels",
        why: "Proudman's acoustic power and the boundary-layer surface power estimate how much sound each piece of turbulence and each wall radiates from the steady turbulence alone, through formulas that assume isotropic turbulence without mean flow, a small Mach number and a high Reynolds number, and (on walls) constants for the wall pressure and its correlation area. They show which regions and walls make the most noise, to compare and improve designs; they do not predict the sound at a receiver, and their absolute levels carry the uncertainty of the formulas. The sound at a listener needs the far-field noise (FW-H) of a transient run.",
        source: "ANSYS FLUENT 12.0 Theory Guide (2009), §14.1.3 (the source models quantify the local contribution to the total acoustic power and do not predict the sound at receivers) and §14.2.2 (assumptions of Proudman's formula); Proudman (1952), The generation of noise by isotropic turbulence, Proc. R. Soc. Lond. A 214; Curle (1955), The influence of solid boundaries upon aerodynamic sound, Proc. R. Soc. Lond. A 231",
    },
    RuleInfo {
        id: "bp.broadband.converged",
        category: Category::Convergence,
        title: "Broadband noise sources from an unconverged or transient run",
        why: "The noise estimates are made from the turbulent kinetic energy and dissipation rate of a steady RANS solution. Proudman's power goes with ε k^(5/2), so small changes of the turbulence still settling move it a lot: a run whose residuals have fallen less than about three orders, that failed, or that follows the flow through time gives a noise map of a flow that is not the answer.",
        source: "ANSYS FLUENT 12.0 Theory Guide (2009), §14.1.3 (the broadband noise source models take what typical RANS models provide and need no transient solution); Casey & Wintergerste (2000), ERCOFTAC Special Interest Group on Quality and Trust in Industrial CFD: Best Practice Guidelines (convergence: residuals down three orders or more and monitored quantities settled)",
    },
    RuleInfo {
        id: "bp.broadband.epsilon_model",
        category: Category::Physics,
        title: "The turbulence model's ε sets the broadband noise level",
        why: "Proudman's acoustic power is α_ε ρ₀ ε M_t⁵, so it goes with ε k^(5/2), and the constant α_ε = 0.1 was calibrated against the true dissipation rate of direct numerical simulations of isotropic turbulence. RANS models predict k and ε differently, most of all near walls and in shear layers and stagnation regions: a k-ω model's ε is β* k ω, a two-layer k-ε model's comes from its near-wall length scale. The same flow run with another model, wall treatment or mesh gives other levels, so compare designs with the same set-up and read the ranking, not the decibels.",
        source: "Sarkar & Hussaini (1993), Computation of the sound generated by isotropic turbulence, ICASE Report 93-74 (NASA CR-191543) (α_ε from DNS); Wilcox (2006), Turbulence Modeling for CFD, 3rd ed., DCW Industries (ε = β* k ω); ANSYS FLUENT 12.0 Theory Guide (2009), §14.2.2",
    },
    RuleInfo {
        id: "bp.solar.ignored_by_lbm",
        category: Category::Physics,
        title: "Solar load on the lattice Boltzmann method",
        why: "The solar load puts the sunshine the walls absorb into the energy equation as a heat source next to each wall. FluidCraft applies it in the finite-volume method; the lattice Boltzmann method leaves it out.",
        source: "FluidCraft (set-up check); ANSYS FLUENT 12.0 User's Guide (2009), §13.3.9 Solar Load Model (the solar heat fluxes are coupled to the calculation through a source term in the energy equation)",
    },
    RuleInfo {
        id: "bp.solar.needs_energy",
        category: Category::Physics,
        title: "Solar load without the energy equation",
        why: "The sun's heat reaches the fluid as a source in the energy equation, in the cells next to the walls that absorb it. With the energy equation off the run can still show where the sun falls and what each wall absorbs, but nothing warms: no air temperature, no buoyant plumes, no comfort or cooling load.",
        source: "ANSYS FLUENT 12.0 User's Guide (2009), §13.3.9 Solar Load Model (the solar heat fluxes are coupled to the calculation through a source term in the energy equation)",
    },
    RuleInfo {
        id: "bp.solar.sun_below_horizon",
        category: Category::Boundaries,
        title: "The sun is below the horizon at the time set",
        why: "With the sun below the horizon no direct sunshine reaches the model, and the clear-sky model gives no diffuse light either, so a steady run has no solar load at all. It is usually a slip of the clock time, the time zone (hours ahead of UTC) or the longitude's sign (east positive, west negative).",
        source: "Michalsky (1988), The Astronomical Almanac's algorithm for approximate solar position (1950–2050), Solar Energy 40(3) 227–235; NOAA Global Monitoring Laboratory, General Solar Position Calculations (sunrise and sunset at a zenith of 90.833°); ASHRAE Handbook—Fundamentals (2021), ch. 14 (the clear-sky model)",
    },
    RuleInfo {
        id: "bp.solar.north",
        category: Category::Boundaries,
        title: "The model's north for a sun from the calendar",
        why: "The solar calculator gives the sun's compass direction; laying it on the model takes the model's north and up. Buildings are drawn to their site, not to the compass, so a wrong north turns the sun onto the wrong façades: a south façade's noon sun lands on the east one. +Y is north unless you set it.",
        source: "ANSYS FLUENT 12.0 User's Guide (2009), §13.3.9 Solar Load Model (the North and East directions of the mesh); Duffie & Beckman (2013), Solar Engineering of Thermal Processes, 4th ed., Wiley, §1.6 (the surface azimuth angle sets the sun on a surface)",
    },
    RuleInfo {
        id: "bp.solar.absorptivity",
        category: Category::Boundaries,
        title: "Walls that absorb all the sun",
        why: "A wall without a solar absorptivity absorbs all the sunshine that reaches it, like a black body. Real surfaces absorb from under 0.1 (polished aluminium) to nearly 1 (black paint): white paint about 0.26, concrete 0.6, red brick 0.63. Left black, the solar heat on light-coloured walls is two to four times too high.",
        source: "Incropera, DeWitt, Bergman & Lavine (2007), Fundamentals of Heat and Mass Transfer, 6th ed., Wiley, Table A.12 (solar radiative properties for selected materials)",
    },
    RuleInfo {
        id: "bp.mixture.stokes_number",
        category: Category::Physics,
        title: "Particles or bubbles that follow the flow (Stokes number)",
        why: "The mixture model takes the slip of the dispersed phase at each place and moment as the balance of drag, buoyancy and the mixture's acceleration that the particles or bubbles have already reached. That holds while they adjust to a change of the flow in a time much shorter than the flow takes to change: a Stokes number well below 1. Larger or heavier particles (sand blown by the wind, rain drops, spray) lag the flow, overshoot its bends and cross its streamlines, which the local balance does not describe: track them as Lagrangian particles.",
        source: "Manninen, Taivassalo & Kallio (1996), On the mixture model for multiphase flow, VTT Publications 288 (the local equilibrium of the slip); Crowe, Schwarzkopf, Sommerfeld & Tsuji (2012), Multiphase Flows with Droplets and Particles, 2nd ed., CRC Press (relaxation time and Stokes number)",
    },
    RuleInfo {
        id: "bp.mixture.fraction_range",
        category: Category::Physics,
        title: "Volume fractions beyond dispersed flow",
        why: "The mixture model is for a dispersed phase: separate bubbles, grains or drops in a continuous fluid. Bubbles crowd into slugs and churn above a gas fraction of about 0.3, and grains touch each other from about 0.6, where a bed carries its weight through contacts the model leaves out (it only holds the bed at the packing limit). Equal spheres pack at random up to about 0.64, so a packing limit above that lets the dispersed phase crowd closer than grains can.",
        source: "Mishima & Ishii (1984), Flow regime transition criteria for upward two-phase flow in vertical tubes, Int. J. Heat Mass Transfer 27(5), 723–737; Ishii & Zuber (1979), Drag coefficient and relative velocity in bubbly, droplet or particulate flows, AIChE J. 25(5), 843–855; Scott & Kilgour (1969), The density of random close packing of spheres, J. Phys. D 2, 863–866",
    },
    RuleInfo {
        id: "bp.mixture.distorted_bubbles",
        category: Category::Physics,
        title: "Drag of bubbles and drops that are not round",
        why: "Schiller–Naumann is the drag of a rigid sphere. Bubbles and drops with an Eötvös number above about 1 (air bubbles in water larger than about 2.7 mm) flatten, wobble and rise in zigzags or spirals; their drag grows with their size, so that air bubbles of 2 to 15 mm rise at about 0.23 m/s in water whatever their size. Rigid-sphere drag lets a 5 mm air bubble rise at about 0.39 m/s instead, and the plume, its holdup and the circulation it drives come out wrong.",
        source: "Ishii & Zuber (1979), Drag coefficient and relative velocity in bubbly, droplet or particulate flows, AIChE J. 25(5), 843–855; Clift, Grace & Weber (1978), Bubbles, Drops, and Particles, Academic Press (shape regimes)",
    },
    RuleInfo {
        id: "bp.mixture.degassing",
        category: Category::Boundaries,
        title: "A way out for rising bubbles",
        why: "Bubbles that keep coming in through an aerator or an inlet rise and must leave at the top: through the water surface of a tank, which the mixture model treats as a degassing boundary (bubbles leave, the liquid does not and slides along it), or through an outlet. Without one they gather under the top up to the packing limit, the gas fills the vessel from above and the circulation the plume drives is lost. A degassing top, a gas outlet and an ordinary outlet give the same bubble column.",
        source: "Schlegel, Hänsch, Krull, Meller & Kota (2025), Comparison of upper boundary treatments for bubble column simulations with the two-fluid model, Exp. Comput. Multiphase Flow 7(2), 227–244",
    },
    RuleInfo {
        id: "bp.mixture.transient_plume",
        category: Category::Time,
        title: "Bubble plumes in a steady run",
        why: "A bubble plume does not stand still: it sways and wanders from side to side, and the eddies beside it come and go. A steady run then does not settle, or settles on one frozen plume that is neither the plume nor its average. Run it transient and average over a long time: stable statistics of a bubble column take many of its circulation times.",
        source: "Becker, Sokolichin & Eigenberger (1994), Gas–liquid flow in bubble columns and loop reactors: Part II. Comparison of detailed experiments and flow simulations, Chem. Eng. Sci. 49(24B), 5747–5762; Schlegel, Hänsch, Krull, Meller & Kota (2025), Exp. Comput. Multiphase Flow 7(2), 227–244 (long averaging times)",
    },
    RuleInfo {
        id: "bp.mixture.gravity_off",
        category: Category::Physics,
        title: "A dispersed phase without gravity",
        why: "The slip of the dispersed phase comes from the difference of its density and the mixture's under gravity less the mixture's acceleration. Without gravity, bubbles do not rise and grains do not settle: only swirl and the flow's own acceleration move them through the fluid.",
        source: "Manninen, Taivassalo & Kallio (1996), On the mixture model for multiphase flow, VTT Publications 288 (the algebraic slip velocity)",
    },
    RuleInfo {
        id: "bp.mixture.solver",
        category: Category::Physics,
        title: "The mixture model on a solver that does not carry it",
        why: "FluidCraft solves the mixture model with the pressure-based finite-volume solver. The lattice Boltzmann method and the density-based solver compute one fluid alone: the dispersed phase, its injections and its boundaries are left out.",
        source: "FluidCraft (set-up check)",
    },
    RuleInfo {
        id: "bp.eulerian.solver",
        category: Category::Physics,
        title: "The Eulerian multiphase model on a solver that does not carry it",
        why: "FluidCraft solves the Eulerian (two-fluid) model with the pressure-based finite-volume solver, in time. The lattice Boltzmann method and the density-based solver compute one fluid alone: the dispersed phase, its forces and its boundary conditions are left out.",
        source: "FluidCraft (set-up check)",
    },
    RuleInfo {
        id: "bp.eulerian.deformed_drag",
        category: Category::Physics,
        title: "Drag of bubbles and drops that are not round (Eulerian)",
        why: "Schiller–Naumann is the drag of a rigid sphere. Bubbles and drops with an Eötvös number above about 1 (air bubbles in water larger than about 2.7 mm) flatten, wobble and rise in zigzags; their drag grows with their size, so air bubbles of 2 to 10 mm rise at about 0.2 to 0.25 m/s in tap water whatever their size. Rigid-sphere drag lets them rise far too fast, and the gas hold-up of a column comes out too low. Tomiyama's drag follows the measured rise of single bubbles from spheres to spherical caps.",
        source: "Tomiyama, Kataoka, Zun & Sakaguchi (1998), Drag coefficients of single bubbles under normal and micro gravity conditions, JSME Int. J. Ser. B 41(2), 472–479; Clift, Grace & Weber (1978), Bubbles, Drops, and Particles, Academic Press (shape regimes)",
    },
    RuleInfo {
        id: "bp.eulerian.lift_reversal",
        category: Category::Physics,
        title: "The bubble size at which the lift turns over",
        why: "In a sheared liquid the lift drives bubbles across the flow: in a pipe with upflow it pushes small bubbles towards the wall (a wall peak of gas) and bubbles larger than about 5.8 mm (air in water) towards the middle (a core peak), in downflow the other way round. Tomiyama's coefficient follows the measured sign change through the bubbles' Eötvös number. Near that size where the gas gathers depends on the diameter more than on anything else, and one bubble size cannot show both; a constant coefficient of the wrong sign for the size sends the bubbles the wrong way.",
        source: "Tomiyama, Tamai, Zun & Hosokawa (2002), Transverse migration of single bubbles in simple shear flows, Chem. Eng. Sci. 57(11), 1849–1858",
    },
    RuleInfo {
        id: "bp.eulerian.turbulent_dispersion",
        category: Category::Physics,
        title: "Turbulent dispersion of the dispersed phase",
        why: "The averaged two-fluid equations carry the bubbles' or grains' spreading by the eddies of the continuous phase as a force: the drag averaged over the turbulent fluctuations of the volume fraction (the Favre-averaged drag), which drives them from where they crowd to where they are fewer. Without it a turbulent bubble plume stays as narrow as its sparger and the gas gathers in streaks; with it the plume widens as measured.",
        source: "Burns, Frank, Hamill & Shi (2004), The Favre averaged drag model for turbulent dispersion in Eulerian multi-phase flows, 5th Int. Conf. on Multiphase Flow (ICMF 2004), Yokohama, paper 392",
    },
    RuleInfo {
        id: "bp.eulerian.wall_lubrication",
        category: Category::Physics,
        title: "Bubbles that the lift drives to the walls",
        why: "The liquid flowing between a bubble and a wall it sticks to pushes the bubble away within a few bubble diameters. Small bubbles in upflow, which the lift drives towards the walls, gather at a peak a short distance from the wall; without the wall lubrication force they pile up in the cells next to it.",
        source: "Antal, Lahey & Flaherty (1991), Analysis of phase distribution in fully developed laminar bubbly two-phase flow, Int. J. Multiphase Flow 17(5), 635–652",
    },
    RuleInfo {
        id: "bp.eulerian.virtual_mass",
        category: Category::Physics,
        title: "Virtual mass of bubbles",
        why: "A bubble that speeds up relative to the liquid has to drag along about half its own volume of liquid (C_vm = 0.5 for a sphere). For gas bubbles, a thousand times lighter than water, that liquid is nearly all of their inertia: without it their acceleration is set by their own tiny mass, they react to the flow at once, and the coupling between the phases becomes stiff.",
        source: "Auton, Hunt & Prud'homme (1988), The force exerted on a body in inviscid unsteady non-uniform rotational flow, J. Fluid Mech. 197, 241–257; Drew & Passman (1999), Theory of Multicomponent Fluids, Springer",
    },
    RuleInfo {
        id: "bp.eulerian.bubble_induced_turbulence",
        category: Category::Physics,
        title: "Turbulence that rising bubbles add to the liquid",
        why: "Rising bubbles stir the liquid in their wakes beyond the turbulence its shear makes. Sato's model adds an eddy viscosity C ρ_c α_d d |u_d − u_c| (C = 0.6) to the turbulence model's; without it the liquid's eddy viscosity in a bubble column is too low, its circulation too strong and its velocity profiles too steep.",
        source: "Sato & Sekoguchi (1975), Liquid velocity distribution in two-phase bubble flow, Int. J. Multiphase Flow 2(1), 79–95",
    },
    RuleInfo {
        id: "bp.eulerian.fraction_range",
        category: Category::Physics,
        title: "Volume fractions beyond dispersed flow (Eulerian)",
        why: "The model of one size of separate bubbles holds in bubbly flow, up to a gas fraction of about 0.3; above it bubbles merge into slugs and churn. Grains touch each other from about 0.6, where a bed carries its weight through contacts the model leaves out (it only holds the fraction below the packing limit). Equal spheres pack at random up to about 0.64.",
        source: "Mishima & Ishii (1984), Flow regime transition criteria for upward two-phase flow in vertical tubes, Int. J. Heat Mass Transfer 27(5), 723–737; Scott & Kilgour (1969), The density of random close packing of spheres, J. Phys. D 2, 863–866",
    },
    RuleInfo {
        id: "bp.eulerian.bubbles_and_cells",
        category: Category::Mesh,
        title: "Bubbles larger than the cells",
        why: "The two-fluid equations are averages over a volume that holds many bubbles or grains: the volume fraction, the drag and the other forces are those of a crowd. In cells smaller than a bubble the averages lose their meaning, the results change with the mesh, and a bubble's own shape is not resolved either. Cells should be a few diameters across; to resolve large bubbles, use the volume of fluid.",
        source: "Ishii & Hibiki (2011), Thermo-Fluid Dynamics of Two-Phase Flow, 2nd ed., Springer, ch. 4 (averaging volumes); Drew & Passman (1999), Theory of Multicomponent Fluids, Springer",
    },
    RuleInfo {
        id: "bp.eulerian.mixture_would_do",
        category: Category::Physics,
        title: "Particles that follow the flow at once",
        why: "With a Stokes number well below 1 the particles' slip settles at once to the balance of drag and buoyancy; the mixture model takes that balance as given and solves one momentum equation instead of two. The two-fluid model gives the same at a higher cost; it is needed where the dispersed phase's own inertia, lift or wall forces matter (bubbles, heavier particles).",
        source: "Manninen, Taivassalo & Kallio (1996), On the mixture model for multiphase flow, VTT Publications 288; Crowe, Schwarzkopf, Sommerfeld & Tsuji (2012), Multiphase Flows with Droplets and Particles, 2nd ed., CRC Press (relaxation time and Stokes number)",
    },
    RuleInfo {
        id: "bp.eulerian.crossing_trajectories",
        category: Category::Physics,
        title: "Heavy particles that cross each other's paths",
        why: "Particles or drops with a Stokes number well above 1 keep their own way through a gas: two streams of them pass through each other, and particles bounce off walls. The two-fluid model gives each cell one velocity of the dispersed phase, so crossing streams merge and wall rebounds are lost; Lagrangian tracking follows each parcel.",
        source: "Crowe, Schwarzkopf, Sommerfeld & Tsuji (2012), Multiphase Flows with Droplets and Particles, 2nd ed., CRC Press, ch. 1 and 9 (Eulerian and Lagrangian descriptions of the dispersed phase)",
    },
    RuleInfo {
        id: "bp.eulerian.single_size_bubbles",
        category: Category::Physics,
        title: "One bubble size in a crowded bubbly flow (Eulerian)",
        why: "Bubble sizes in a bubbly flow are not constant: bubbles coalesce when turbulence presses them together and break up in strong eddies, so the size distribution changes along a pipe or up a column, and the drag, lift and the gas fraction profile follow the size. Measured air–water pipe flows show the size distribution shifting with distance from the inlet. At gas fractions of a tenth or more collisions are frequent and one fixed diameter is a poor stand-in; the population balance (size classes with break-up and coalescence) lets the Sauter mean diameter follow the flow. The threshold is a rule of thumb of FluidCraft's, not a published limit.",
        source: "Lucas, Krepper & Prasser (2005), Development of co-current air-water flow in a vertical pipe, Int. J. Multiphase Flow 31, 1304–1328 (gas fraction and bubble size along a pipe); Prasser et al. (2007), Evolution of the structure of a gas–liquid two-phase flow in a large vertical pipe, Nucl. Eng. Des. 237(15–17), 1848–1861; Krepper, Lucas, Frank, Prasser & Zwart (2008), The inhomogeneous MUSIG model for the simulation of polydispersed flows, Nucl. Eng. Des. 238, 1690–1702; Ishii & Hibiki (2011), Thermo-Fluid Dynamics of Two-Phase Flow, 2nd ed., Springer, ch. 5 (interfacial area transport)",
    },
    RuleInfo {
        id: "bp.eulerian.gas_expansion",
        category: Category::Physics,
        title: "Gas that expands as it rises (Eulerian)",
        why: "A gas bubble's volume follows the pressure around it: at constant temperature p V is constant, so a bubble released at 10 m of water (twice atmospheric pressure) doubles its volume on the way to the surface, and its rise speed and the gas fraction change with it. When the hydrostatic pressure over the domain is a tenth or more of the reference pressure, a model of bubbles of constant density misses the growth that deep releases and tall columns show.",
        source: "Ideal gas law (Boyle's law); Milgram (1983), Mean flow in round bubble plumes, J. Fluid Mech. 133, 345–376 (plumes in which expansion of the gas matters); Clift, Grace & Weber (1978), Bubbles, Drops, and Particles, Academic Press",
    },
    RuleInfo {
        id: "bp.eulerian.coarse_classes",
        category: Category::Physics,
        title: "Size classes too far apart (population balance)",
        why: "The fixed-pivot discretisation keeps the number and the volume of bubbles exactly, but a bubble that breaks or coalesces to a size between two classes is shared between them, which smears the size distribution towards larger and smaller classes; the coarser the classes, the more. Kumar and Ramkrishna's tests used classes whose volumes grow by a factor of 2. When the volume ratio between neighbouring classes exceeds about 4 (a few classes over a wide range) the predicted Sauter mean diameter depends more on the grid of classes than on the break-up and coalescence kernels. The threshold is a rule of thumb of FluidCraft's.",
        source: "Kumar & Ramkrishna (1996), On the solution of population balance equations by discretization – I. A fixed pivot technique, Chem. Eng. Sci. 51(8), 1311–1332",
    },
    RuleInfo {
        id: "bp.verification.grid_study",
        category: Category::Verification,
        title: "Numerical uncertainty from three meshes",
        why: "One mesh gives one answer. Three meshes that differ only in how fine they are show how far the answer still moves as the cells shrink, and that is the numerical uncertainty, which numbers to hand over should carry. Runs of a case at Draft, Standard and Final are three such meshes; FluidCraft works the uncertainty out from them by itself (the Grid Convergence Index).",
        source: "ITTC 7.5-03-01-01, Uncertainty analysis in CFD verification and validation; Celik et al. (2008), J. Fluids Eng. 130; Eça & Hoekstra (2014), J. Comput. Phys. 262",
    },
    RuleInfo {
        id: "bp.fsi.added_mass_explicit",
        category: Category::Physics,
        title: "Explicit FSI coupling of a light structure",
        why: "A structure that moves fluid must push that fluid along: it acts as extra (added) mass. When the added mass is comparable to the structure's own, as for light structures in water, exchanging loads and motion once per time step (explicit coupling) is unstable whatever the time step, and smaller steps make it worse. The coupling must iterate every step (implicit).",
        source: "Causin, Gerbeau & Nobile (2005), Comput. Methods Appl. Mech. Engrg. 194:4506–4527; Förster, Wall & Ramm (2007), Comput. Methods Appl. Mech. Engrg. 196:1278–1293",
    },
    RuleInfo {
        id: "bp.fsi.steps_per_period",
        category: Category::Time,
        title: "Time steps per period of the structure",
        why: "The time integration of a vibrating structure lengthens its period by about (ω Δt)²/12 and the flow must follow its motion too; 20 steps per natural period keep that below 1 %, 50 below 0.2 %. Fewer steps blur the vibration's frequency and amplitude, and with them flutter or lock-in.",
        source: "Hughes, The Finite Element Method (1987), ch. 9 (period error of the trapezoidal rule); Bathe, Finite Element Procedures (2014), ch. 9 (accuracy of direct integration)",
    },
    RuleInfo {
        id: "bp.fsi.morphing_limit",
        category: Category::Mesh,
        title: "Mesh morphing near its limit",
        why: "Morphing keeps the mesh's cells and their connections and only moves its points. As the structure moves further, cells near it are squeezed or sheared and the flow there loses accuracy, and a fold stops the run; FluidCraft warns when a cell has lost more than 70 % of its volume. Large motions need an overset mesh or remeshing.",
        source: "de Boer, van der Schoot & Bijl (2007), Computers & Structures 85:784–795 (mesh quality under radial basis function deformation)",
    },
    RuleInfo {
        id: "bp.fsi.coupling_unconverged",
        category: Category::Convergence,
        title: "FSI coupling stopped before it converged",
        why: "A time step that ends at the coupling iteration limit leaves loads and motion out of balance: the structure gains or loses energy that is not physical, which can grow from step to step. A quasi-Newton method (IQN-ILS) converges in a few iterations where relaxation needs many.",
        source: "Küttler & Wall (2008), Comput. Mech. 43:61–72; Degroote, Bathe & Vierendeels (2009), Computers & Structures 87:793–801",
    },
    RuleInfo {
        id: "bp.fsi.low_density_ratio",
        category: Category::Physics,
        title: "Light structure coupled without a quasi-Newton method",
        why: "When the fluid a structure moves weighs as much as the structure (a low density ratio: thin flaps in water, blood vessels), the loads depend strongly on the structure's motion and the coupling iterations of a fixed or Aitken relaxation converge slowly or diverge, however small the time step. A quasi-Newton method (IQN-ILS) learns how the loads respond to the motion and converges in a few iterations.",
        source: "Causin, Gerbeau & Nobile (2005), Comput. Methods Appl. Mech. Engrg. 194:4506–4527; Degroote, Bathe & Vierendeels (2009), Computers & Structures 87:793–801",
    },
    RuleInfo {
        id: "bp.fsi.solid_incompressible",
        category: Category::Physics,
        title: "Nearly incompressible solid with displacement-based elements",
        why: "Elements whose only unknowns are displacements resist the near-zero volume change of a nearly incompressible material (Poisson's ratio close to 0.5) with spurious stiffness: volumetric locking. The quadratic hexahedra lock far less than trilinear ones, but a Poisson's ratio of 0.48 or more still stiffens the solid noticeably; mixed displacement–pressure elements remove it.",
        source: "Zienkiewicz, Taylor & Fox (2014), The Finite Element Method for Solid and Structural Mechanics, 7th ed., Butterworth-Heinemann (incompressible materials and mixed formulations); Bathe (2014), Finite Element Procedures, 2nd ed. (incompressible media, displacement/pressure elements)",
    },
    RuleInfo {
        id: "bp.mooring.solver",
        category: Category::Physics,
        title: "Mooring lines on a solver that does not move bodies",
        why: "Mooring lines act on a body through its motion: they pull it back as it drifts. FluidCraft moves bodies, and with them their lines, in free-surface runs on the finite-volume solver; the lattice Boltzmann solver keeps every body still and leaves the lines out.",
        source: "FluidCraft (bodies move with the free-surface finite-volume solver only)",
    },
    RuleInfo {
        id: "bp.mooring.time_step",
        category: Category::Time,
        title: "Time steps per period of the body on its mooring",
        why: "A moored body swings on its lines with a period of about 2π √(m/k), its mass m on the lines' stiffness k. The time integration lengthens a period by about (ω Δt)²/12: 20 steps per period keep that under 1 %, fewer blur the motion and with it the line tensions.",
        source: "Hughes, The Finite Element Method (1987), ch. 9 (period error of the trapezoidal rule); Faltinsen (1990), Sea Loads on Ships and Offshore Structures, ch. 8 (mooring stiffness and natural periods)",
    },
    RuleInfo {
        id: "bp.mooring.mbl",
        category: Category::Physics,
        title: "Line tension against its breaking load",
        why: "DNV's position mooring standard asks that the line tension times a partial safety factor stay below the line's characteristic strength, 0.95 times its minimum breaking strength. For a quasi-static analysis the factor is 1.70 where a failure has no unacceptable consequences (consequence class 1) and 2.50 where it may cost lives, cause a collision or sink the unit (class 2); a dynamic analysis splits the tension into mean and dynamic parts with 1.10 and 1.50 (class 1) or 1.40 and 2.10 (class 2). A short CFD run's largest tension is not yet the extreme value of a design storm.",
        source: "DNV-OS-E301 Position Mooring (2013), Ch. 2 Sec. 2, ULS partial safety factors, as reproduced in Bergdahl & Kofoed (2015), Simplified Design Procedures for Moorings of Wave-Energy Converters, DCE Technical Report No. 172, Aalborg University, table 2-1 and eq. 2-2",
    },
    RuleInfo {
        id: "bp.mooring.snap",
        category: Category::Physics,
        title: "Mooring lines that go slack or are pulled straight",
        why: "A line that goes slack and then takes up its load again snaps taut: the shock gives tension peaks far above the quasi-static tension and shortens the line's fatigue life. Light pretension, a light body and steep waves make it likely. A catenary pulled straight has lost the give of its hanging part and is one step from it.",
        source: "Hsu, Thiagarajan, Hall, Macnicoll & Akers (2014), Snap loads on mooring lines of a floating offshore wind turbine structure, OMAE2014-23587; Hall & Goupee (2015), Ocean Engineering 104:590–603",
    },
    RuleInfo {
        id: "bp.mooring.quasi_static",
        category: Category::Physics,
        title: "Quasi-static lines on a fairlead that moves fast",
        why: "A quasi-static line takes the shape and tension of a line at rest at every instant: the shape its weight gives it. When its fairlead accelerates at a tenth of gravity or more, as in waves, the line's own inertia and the water's drag on it change that shape; quasi-static lines then give the mean and slowly varying tension well but underestimate the peaks, which a dynamic (lumped-mass) line model gives.",
        source: "Hall & Goupee (2015), Validation of a lumped-mass mooring line model with DeepCwind semisubmersible model test data, Ocean Engineering 104:590–603; Masciola, Jonkman & Robertson (2014), Extending the capabilities of the Mooring Analysis Program: a survey of dynamic mooring line theories for integration into FAST, OMAE 2014 (NREL/CP-5000-61159)",
    },
    RuleInfo {
        id: "bp.mooring.dynamic_segments",
        category: Category::Physics,
        title: "Segments of a dynamic mooring line",
        why: "A lumped-mass line follows its shape and the waves along it only as well as its segments resolve them: too few and the line is too stiff in bending-like motion and misses the tension peaks, and the answer changes as segments are added. The published lumped-mass model of the OC4 DeepCwind semi-submersible's chains uses 20 segments per line, chosen from a convergence study of the fairlead loads; check yours the same way, by doubling the segments and watching the fairlead tension.",
        source: "Wendt, Andersen, Robertson & Jonkman (2016), Verification and Validation of the New Dynamic Mooring Modules Available in FAST v8, ISOPE 2016, NREL/CP-5000-65822, table 3; Hall & Goupee (2015), Ocean Engineering 104:590–603",
    },
    RuleInfo {
        id: "bp.mooring.dynamic_drag",
        category: Category::Physics,
        title: "A dynamic mooring line without drag",
        why: "The water's drag on a mooring line, Morison's drag on the velocity of the line against the water, is the main damping of the line's motion in waves. Left out, the line rings: its tension peaks come out too high and the body it holds moves too freely. Studless chain takes a drag coefficient of 2.4 across the line and 1.15 along it on its nominal diameter.",
        source: "Hall & Goupee (2015), Validation of a lumped-mass mooring line model with DeepCwind semisubmersible model test data, Ocean Engineering 104:590–603; DNV-OS-E301 Position Mooring (drag coefficients of studless chain on the nominal diameter; clause to be confirmed against the standard); Faltinsen (1990), Sea Loads on Ships and Offshore Structures, ch. 3 (Morison's equation)",
    },
    RuleInfo {
        id: "bp.mooring.dynamic_wavelength",
        category: Category::Mesh,
        title: "Segments against the waves along a dynamic line",
        why: "A transverse wave on a line under tension T of mass μ per length travels at √(T/μ), so at the waves' period T_w it is T_w √(T/μ) long. A model that resolves a travelling wave needs about ten elements to the wavelength (a rule of thumb of structural dynamics); coarser, the wave is slowed and distorted and the tension it carries at the fairlead is wrong.",
        source: "Irvine (1981), Cable Structures, MIT Press (transverse waves on a taut cable); Cook, Malkus, Plesha & Witt (2002), Concepts and Applications of Finite Element Analysis, 4th ed., Wiley (element size against the wavelength in structural dynamics)",
    },
    RuleInfo {
        id: "bp.mooring.dynamic_mbl",
        category: Category::Physics,
        title: "Dynamic line tension against its breaking load",
        why: "DNV's position mooring standard splits the tension of a dynamic analysis into its mean and dynamic parts with their own partial safety factors, 1.10 and 1.50 in consequence class 1 (failure without unacceptable consequences) and 1.40 and 2.10 in class 2, and asks that the sum stay below the line's characteristic strength, 0.95 times its minimum breaking strength. A short CFD run's largest tension is not yet the extreme value of a design storm.",
        source: "DNV-OS-E301 Position Mooring (2013), Ch. 2 Sec. 2, ULS partial safety factors, as reproduced in Bergdahl & Kofoed (2015), Simplified Design Procedures for Moorings of Wave-Energy Converters, DCE Technical Report No. 172, Aalborg University, table 2-1 and eq. 2-2",
    },
    RuleInfo {
        id: "bp.properties.constant_over_range",
        category: Category::Physics,
        title: "Constant properties over a large temperature range",
        why: "A liquid's viscosity falls steeply as it warms (water's by about two thirds from 20 to 80 °C) and a gas's viscosity and conductivity rise with its temperature (air's by about a quarter from 15 to 115 °C). Kept at one value, the friction and the heat transfer come out off: Sieder & Tate's factor (μ_b/μ_w)^0.14 moves the heat transfer of water heated from 20 to 80 °C by about 15 %, and in laminar flow the friction falls to about half its constant-property value ((μ_w/μ_b)^0.58). A change of more than about 10 % over the case's temperatures is worth the property's law of the temperature; from about 20 % it is needed. The fix takes the fluid's reference correlation (air: Lemmon & Jacobsen 2004; water: IAPWS) or its Sutherland's law.",
        source: "Sieder & Tate (1936), Heat transfer and pressure drop of liquids in tubes, Ind. Eng. Chem. 28(12), 1429–1435; Petukhov (1970), Heat transfer and friction in turbulent pipe flow with variable physical properties, Adv. Heat Transfer 6, 503–564; Kays, Crawford & Weigand (2005), Convective Heat and Mass Transfer, 4th ed., McGraw-Hill (temperature-dependent fluid properties: the property-ratio method); IAPWS R12-08 (2008); Lemmon & Jacobsen (2004), Int. J. Thermophys. 25, 21–69",
    },
    RuleInfo {
        id: "bp.properties.law_range",
        category: Category::Physics,
        title: "A property law used beyond its temperatures",
        why: "A polynomial or a table holds its end values beyond the temperatures it was given for, and a published correlation holds over the range its authors fitted it to: outside it a fitted polynomial can turn away from the data, and a held end value no longer follows the temperature. Extend the law, or check that the temperatures beyond it stay in a small part of the flow.",
        source: "The ranges the correlations were fitted over: Lemmon & Jacobsen (2004), Int. J. Thermophys. 25, 21–69 (air); IAPWS R12-08 (2008) and R15-11 (2011) (water); Kell (1975), J. Chem. Eng. Data 20, 97–105 (water's density); McBride, Gordon & Reno (1993), NASA TM-4513 (NASA polynomials); Neufeld, Janzen & Aziz (1972), J. Chem. Phys. 57, 1100–1102 (collision integrals for 0.3 ≤ T* ≤ 100)",
    },
    RuleInfo {
        id: "bp.species.single_lewis_hydrogen",
        category: Category::Physics,
        title: "One Lewis or Schmidt number for every gas, with hydrogen",
        why: "Hydrogen is light and small: in air it diffuses about three times faster than heat (Lewis number about 0.3) and about five times faster than momentum (Schmidt number about 0.2), while most other gases diffuse about as fast as heat. One Lewis or Schmidt number for every gas slows hydrogen down to the others': a lean hydrogen flame, whose speed and stability depend on the hydrogen outrunning the heat (it burns in cells, and faster than a unity-Lewis-number model gives), and the cloud of a leak both come out wrong. Mixture-averaged diffusion gives each gas its own diffusivity.",
        source: "Poinsot & Veynante (2005), Theoretical and Numerical Combustion, 2nd ed., R.T. Edwards, ch. 1 (the species' Lewis numbers in flames: H₂ about 0.3); Law (2006), Combustion Physics, Cambridge University Press (diffusional-thermal effects of the Lewis number); Bird, Stewart & Lightfoot (2002), Transport Phenomena, 2nd ed., Wiley, eq. 17.3-12 (binary diffusivities)",
    },
    RuleInfo {
        id: "bp.reactions.constant_transport",
        category: Category::Physics,
        title: "A laminar flame with the transport of the cold gas",
        why: "A laminar flame's speed is set by how fast heat and the gases diffuse ahead of it into the fresh mixture: S_L goes with the square root of the thermal diffusivity times the reaction rate. A gas's conductivity and diffusivities grow with its temperature (the diffusivities about as T^1.7), several times over across a flame. Kept at their cold values they make the flame burn too slowly: FluidCraft's one-step methane flame runs at about half the speed it has with mixture-averaged transport, which gives every gas its properties at the local temperature and composition.",
        source: "Poinsot & Veynante (2005), Theoretical and Numerical Combustion, 2nd ed., R.T. Edwards, ch. 2 (laminar premixed flames: the scaling of the flame speed with the diffusivity); Kee, Coltrin & Glarborg (2003), Chemically Reacting Flow, Wiley, ch. 12 (mixture-averaged transport); FluidCraft fv/tests/combustion.rs (premixed_flame_with_mixture_transport_burns_faster)",
    },
    RuleInfo {
        id: "bp.vof_scale.courant",
        category: Category::Time,
        title: "A scale-resolving run under a free surface with a large Courant number",
        why: "LES, DES and SAS carry their resolved eddies through time, so the time step has to resolve their motion: a Courant number of about 1 or less in the cells where the eddies live (LES: about 0.5), more than that smears the eddies and the hybrid models' switch between RANS and LES. A free surface asks for less still, because the surface moves with the flow and its volume fraction is advanced explicitly; the free-surface solver's own limit is 0.5 for the flow and 0.25 at the surface.",
        source: "Menter (2012), Best practice: scale-resolving simulations in ANSYS CFD, ANSYS Germany GmbH, version 1.0 (Courant number about 1 in the LES region of a DES, less for LES); Strelets (2001), Detached eddy simulation of massively separated flows, AIAA 2001-0879; Ubbink (1997), Numerical prediction of two fluid systems with sharp interfaces, PhD thesis, Imperial College (the Courant limit of the interface scheme)",
    },
    RuleInfo {
        id: "bp.vof_damping.stratified",
        category: Category::Physics,
        title: "A k-ω model under a free surface with a flow along it, without interface damping",
        why: "At a sharp interface the velocity changes over a cell or two. A k-ω model sees only that shear, produces turbulent kinetic energy from it and builds an eddy viscosity in the interface cells, while a real interface between two fluids of very different density suppresses the turbulence across it: the heavier fluid cannot be stirred into the lighter one by eddies smaller than the surface's own restoring force allows. The result is a thickened interface layer, too much drag on the surface and waves that die out, worst in stratified (layered) flows such as air over water in a channel, a calm surface under wind or a stratified pipe flow. Damping of turbulence at the interface adds a source to ω in the interface cells that holds the eddy viscosity down there; the best strength depends on the mesh, so check the surface's velocity profile against a measurement if you have one.",
        source: "Egorov (2004), Contribution to the validation of CFD for two-phase flows (the damping source); Frederix, Mathur, Dovizio, Geurts & Komen (2018), Reynolds-averaged modeling of turbulence damping near a large-scale interface in two-phase flow, Nucl. Eng. Des. 333, 122–130; Fan & Anglart (2019), Progress in phenomenological modeling of turbulence damping around a two-phase interface, Fluids 4(3), 136",
    },
    RuleInfo {
        id: "bp.vof_viscous_damping.wave",
        category: Category::Physics,
        title: "Waves with a low wave Reynolds number, without the full viscous stress at the interface",
        why: "A small gravity wave on a viscous liquid loses its amplitude at the rate 2νk² (k the wavenumber, ν the liquid's kinematic viscosity), and almost all of it is work of the viscous stress at the interface: the wave Reynolds number ω/(νk²) is the ratio of the wave's frequency to that rate (over 4π, so 1000 is a loss of 1.3 % of the amplitude in each period). The momentum equation of a free-surface run takes the viscous force as the Laplacian ∇·(μ∇u), which is the whole force inside each fluid but at the interface, where μ jumps, leaves out the transposed part ∇·(μ(∇u)ᵀ): half of the normal viscous stress and the rest of the tangential stress. Without it a wave on a viscous liquid decays at about half its rate (the standing wave of validation case vof-standing-wave-viscous-decay: 36 % too slowly at 32 cells per wavelength; 2 % with it). Water waves at the scale of ships and sea have wave Reynolds numbers of 10⁵ and more and need none of this; oils, glycerol, melts and ripples of a few centimetres do. The full viscous stress is explicit, costs three velocity gradients per iteration, and runs on the CPU only.",
        source: "Lamb (1932), Hydrodynamics, 6th ed., Cambridge University Press, arts. 348–349 (damping of waves by viscosity, the rate 2νk², the normal stress at the free surface); Landau & Lifshitz (1987), Fluid Mechanics, 2nd ed., Pergamon, §15 (the stress tensor) and §25 (damping of gravity waves, γ = 2νk²); Batchelor (1967), An Introduction to Fluid Dynamics, Cambridge University Press, §3.3 (the stress in a Newtonian fluid); Prosperetti (1976), Phys. Fluids 19, 195 and (1981) 24, 1217 (the viscous wave as an initial-value problem); FluidCraft fv/tests/vof_standing_wave_decay.rs",
    },
];

/// Every rule's findings.
pub fn all(f: &Facts) -> Vec<Issue> {
    let mut v = vec![];
    compressibility(f, &mut v);
    physics(f, &mut v);
    crate::passage::rules(f, &mut v);
    rheology(f, &mut v);
    crate::rotation::rules(f, &mut v);
    crate::roughness::rules(f, &mut v);
    crate::load_parts::rules(f, &mut v);
    crate::curvature::rules(f, &mut v);
    crate::mixing::rules(f, &mut v);
    crate::turbulence_options::rules(f, &mut v);
    crate::free_surface_scale::rules(f, &mut v);
    crate::viscous_stress::rules(f, &mut v);
    crate::gas::rules(f, &mut v);
    crate::reynolds_stress::rules(f, &mut v);
    crate::wall_layers::rules(f, &mut v);
    crate::transition::rules(f, &mut v);
    crate::elliptic_blending::rules(f, &mut v);
    domain(f, &mut v);
    reflecting_sides(f, &mut v);
    sea(f, &mut v);
    waves(f, &mut v);
    cavitation(f, &mut v);
    multiphase(f, &mut v);
    crate::vof::rules(f, &mut v);
    crate::evaporation::rules(f, &mut v);
    heat(f, &mut v);
    radiation(f, &mut v);
    crate::properties::rules(f, &mut v);
    periodic(f, &mut v);
    crate::porous::rules(f, &mut v);
    crate::vegetation::rules(f, &mut v);
    crate::wind_site::rules(f, &mut v);
    crate::phase_change::rules(f, &mut v);
    cht(f, &mut v);
    particles(f, &mut v);
    species(f, &mut v);
    crate::fire::rules(f, &mut v);
    crate::combustion::rules(f, &mut v);
    crate::spray::rules(f, &mut v);
    crate::dem::rules(f, &mut v);
    crate::mixture::rules(f, &mut v);
    crate::eulerian::rules(f, &mut v);
    crate::eulerian_size::rules(f, &mut v);
    crate::film::rules(f, &mut v);
    inlet(f, &mut v);
    crate::mesh_quality::rules(f, &mut v);
    mesh(f, &mut v);
    time(f, &mut v);
    scale_resolving(f, &mut v);
    autosave(f, &mut v);
    convergence(f, &mut v);
    run_outdated(f, &mut v);
    verification(f, &mut v);
    fsi(f, &mut v);
    crate::solid::rules(f, &mut v);
    acoustics(f, &mut v);
    crate::disk::disks(f, &mut v);
    crate::blade::rules(f, &mut v);
    // after the heat rules, whose buoyancy advice it does not repeat
    crate::ventilation::rules(f, &mut v);
    crate::broadband::rules(f, &mut v);
    crate::pressure_solver::rules(f, &mut v);
    crate::two_d::rules(f, &mut v);
    crate::lattice_les::rules(f, &mut v);
    crate::courant::rules(f, &mut v);
    crate::solar::rules(f, &mut v);
    crate::mooring::rules(f, &mut v);
    crate::mooring_dynamic::rules(f, &mut v);
    crate::unvalidated::rules(f, &mut v);
    v
}

/// Far-field noise: a transient finite-volume run whose time step, recording, cells and length
/// resolve the highest frequency of interest; Curle only for a compact body.
fn acoustics(f: &Facts, v: &mut Vec<Issue>) {
    let Some(a) = &f.acoustics else { return };
    let node = NodePath::from("acoustics");
    if f.solver == SolverKind::Lbm {
        v.push(
            Issue::warning(node, "far-field noise is recorded by finite-volume runs only: this lattice Boltzmann run leaves it without a record").rule("bp.acoustics.solver").fix(
                "Use the finite-volume method, transient",
                "solver.set",
                json!({"method": {"method": "fv_rans", "time": "transient"}}),
            ),
        );
        return;
    }
    if !a.transient {
        v.push(
            Issue::warning(physics_node(&a.physics), "far-field noise needs a transient run: a steady one records nothing to hear")
                .rule("bp.acoustics.transient")
                .fix("Make the run transient", "physics.set", json!({"name": a.physics, "time": "transient"})),
        );
        return;
    }
    let Some(fmax) = a.max_frequency.filter(|f| f.is_finite() && *f > 0.0) else {
        v.push(
            Issue::info(node, "no highest frequency of interest is set: set it (acoustics.set, max_frequency) so the time step, the recording interval and the cells are checked against it")
                .rule("bp.acoustics.max_frequency"),
        );
        return;
    };
    if let Some(dt) = a.dt.filter(|d| *d > 0.0) {
        let resolved = 1.0 / (20.0 * dt);
        if resolved < fmax {
            let want = 1.0 / (20.0 * fmax);
            v.push(
                Issue::warning(
                    physics_node(&a.physics),
                    format!("the time step ({}) resolves sound up to about {resolved:.0} Hz (20 steps a period), below the highest frequency of interest ({fmax:.0} Hz): make it {} or less", seconds(dt), seconds(want)),
                )
                .rule("bp.acoustics.time_step")
                .fix(format!("Set the time step to {}", seconds(want)), "value.set", json!({"node": format!("physics/{}", a.physics), "field": "time_step", "value": want})),
            );
        }
        let ts = dt * a.sample_every.max(1) as f64;
        if 1.0 / (8.0 * ts) < fmax {
            let every = ((1.0 / (8.0 * fmax * dt)).floor() as u32).max(1);
            v.push(
                Issue::warning(
                    node.clone(),
                    format!(
                        "recording every {} time step{} ({}) holds fewer than 8 samples a period of {fmax:.0} Hz (Nyquist: {:.0} Hz): record every {every} step{} or more often",
                        a.sample_every,
                        if a.sample_every == 1 { "" } else { "s" },
                        seconds(ts),
                        0.5 / ts,
                        if every == 1 { "" } else { "s" }
                    ),
                )
                .rule("bp.acoustics.sampling")
                .fix(format!("Record every {every} step{}", if every == 1 { "" } else { "s" }), "value.set", json!({"node": "acoustics", "field": "sample_every", "value": every})),
            );
        }
        if let Some(t) = a.run_time {
            let record = t - a.start - a.skip;
            if record <= 0.0 {
                v.push(
                    Issue::warning(node.clone(), format!("the run stops at {} of simulated time, before the record starts or the spectra start using it ({}): run longer", seconds(t), seconds(a.start + a.skip)))
                        .rule("bp.acoustics.record_length"),
                );
            } else {
                let n = a.blocks.max(1) as f64;
                let df = (n + 1.0) / (2.0 * record);
                if df > fmax / 10.0 {
                    v.push(
                        Issue::warning(
                            node.clone(),
                            format!(
                                "a record of {} in {} blocks gives spectral lines {df:.0} Hz apart, fewer than 10 below the highest frequency of interest ({fmax:.0} Hz): run to {} or longer",
                                seconds(record),
                                a.blocks,
                                seconds(a.start + a.skip + 10.0 * (n + 1.0) / (2.0 * fmax))
                            ),
                        )
                        .rule("bp.acoustics.record_length"),
                    );
                } else if a.blocks < 4 {
                    v.push(
                        Issue::info(node.clone(), format!("{} block{} leave the spectrum's levels uncertain by about ±{:.0} dB (random error 1/√n): average over 4 or more", a.blocks, if a.blocks == 1 { "" } else { "s" }, 10.0 * (1.0 + 1.0 / n.sqrt()).log10()))
                            .rule("bp.acoustics.record_length"),
                    );
                }
            }
        }
    }
    for (name, permeable, max, _) in &a.cells {
        if *permeable && *max > 0.0 {
            let f_mesh = a.c0 / (20.0 * max);
            if f_mesh < fmax {
                v.push(
                    Issue::warning(
                        NodePath::new(&["acoustics", "sources", name]),
                        format!(
                            "the cells at \"{name}\" (up to {} across) carry sound up to about {f_mesh:.0} Hz (20 cells a wavelength), below the highest frequency of interest ({fmax:.0} Hz): refine the mesh there to {} or finer",
                            metres(*max),
                            metres(a.c0 / (20.0 * fmax))
                        ),
                    )
                    .rule("bp.acoustics.cells_per_wavelength"),
                );
            }
        }
    }
    if a.curle {
        if let Some(l) = a.body.filter(|l| *l > 0.0) {
            let kl = 2.0 * std::f64::consts::PI * fmax * l / a.c0;
            if kl > 0.6 {
                v.push(
                    Issue::warning(
                        node.clone(),
                        format!("the body ({}) is not compact at {fmax:.0} Hz (k L = {kl:.1}, more than 0.6): Curle's dipole misses how its sound adds up; use FW-H on the walls", metres(l)),
                    )
                    .rule("bp.acoustics.compactness"),
                );
            }
        }
    }
}

fn seconds(t: f64) -> String {
    if t >= 0.1 {
        format!("{t:.3} s")
    } else {
        format!("{} s", crate::courant::short(t))
    }
}

fn metres(x: f64) -> String {
    if x >= 0.1 {
        format!("{x:.2}", x = In(x, "m"))
    } else {
        format!("{:.1}", In(x * 1000.0, "mm"))
    }
}

fn physics_node(name: &str) -> NodePath {
    NodePath::new(&["physics", name])
}

pub(crate) fn set_turbulence(name: &str, t: Turbulence) -> serde_json::Value {
    json!({"name": name, "turbulence": t.id()})
}

/// Lattice Mach number of every lattice Boltzmann run: u_lat √3 with u_lat = 0.05
/// (`fluidcraft::tunnel::U_LAT`, which this crate cannot name; api/tests/advice.rs checks the
/// text against it).
const LATTICE_MACH: f64 = 0.0866;

/// The Mach number of a gas flow. With a constant density: from 0.3 the density changes the
/// solver leaves out, from 0.7 the shock waves it cannot show (two rules, so that accepting one
/// does not accept the other). On the density-based solver, which lets the gas compress: below
/// 0.3, a flow the pressure-based solver does better.
fn compressibility(f: &Facts, v: &mut Vec<Issue>) {
    let Some(s) = &f.stream else { return };
    // the pressure-based solver with an ideal gas lets the gas compress: `crate::gas` says where that ends
    if f.gas.is_some() && s.mach.is_none() {
        return;
    }
    if let Some(m) = s.mach {
        if s.speed != 0.0 && m < INCOMPRESSIBLE_BELOW_MACH {
            v.push(
                Issue::warning(
                    physics_node(&s.physics),
                    format!("the flow is at Mach {m:.2} ({:.0}): far below the speed of sound a density-based solver converges slowly and smears the pressure", In(s.speed.abs(), "m/s")),
                )
                .rule("bp.physics.density_based_at_low_mach")
                .hint("Below Mach 0.3 (about 100 m/s in air) the density hardly changes: pick a finite-volume RANS solver, which is pressure based, and make the free stream a velocity inlet."),
            );
        }
        return;
    }
    let Some(m) = gas_mach(s.speed, s.density) else { return };
    if m < INCOMPRESSIBLE_BELOW_MACH {
        return;
    }
    let gas = if s.fluid.eq_ignore_ascii_case("air") { "in air at 15 °C".to_string() } else { format!("in \"{}\", taken as air at 15 °C", s.fluid) };
    let at = format!("the flow is at Mach {m:.2} ({:.0} {gas})", In(s.speed.abs(), "m/s"));
    let this = if f.solver == SolverKind::Lbm { "the lattice Boltzmann solver" } else { "the pressure-based solver" };
    // below Mach 0.7 the result is a first look; from it, it is not the real flow
    let (rule, mut text, hint) = if m < SHOCKS_FROM_MACH {
        (
            "bp.physics.compressibility",
            format!("{at}: {this} keeps the density constant, so density changes of about {:.0} % are left out", 50.0 * m * m),
            if f.solver == SolverKind::Fv {
                "This solver is incompressible. Let the gas compress (the fix sets Density: ideal gas, which brings the energy equation and runs flow up to about Mach 0.8), or read forces and pressures as a first look, or run below Mach 0.3 (about 100 m/s in air), where the result holds."
            } else {
                "This solver is incompressible. At this speed, read forces and pressures as a first look, or run below Mach 0.3 (about 100 m/s in air), where the result holds."
            },
        )
    } else {
        (
            "bp.physics.shock_waves",
            format!("{at}: shock waves can form from about Mach {SHOCKS_FROM_MACH}, and {this} keeps the density constant, so it cannot show them"),
            "The result is not the real flow at this speed: do not use its forces or pressures. For shock waves pick the solver \"Finite volume, density based\" (the fix does): it runs flow of an ideal gas, inviscid, laminar or turbulent (k-ω SST, wall-resolved), and refuses conducting solids, periodic pairs, mesh interfaces and particles. Below Mach 0.3 (about 100 m/s in air) the incompressible result holds.",
        )
    };
    if f.solver == SolverKind::Lbm {
        text += &format!("; the lattice runs at Mach {LATTICE_MACH:.2} whatever the speed, so the result is the incompressible flow");
    }
    let i = Issue::warning(physics_node(&s.physics), text).rule(rule).hint(hint);
    v.push(match rule {
        "bp.physics.shock_waves" => i.fix("Use the density-based solver", "solver.set", json!({"method": {"method": "fv_density", "flux": "hllc"}})),
        _ if f.solver == SolverKind::Fv => i.fix("Let the gas compress (ideal gas)", "physics.set", json!({"name": s.physics, "equation_of_state": {"type": "ideal_gas"}})),
        _ => i,
    });
}

/// The density-based solver: the case's free stream has a Mach number of its own.
pub(crate) fn density_based(f: &Facts) -> bool {
    f.stream.as_ref().is_some_and(|s| s.mach.is_some())
}

/// Laminar compressible flow with a viscosity that does not follow the temperature: from about
/// Mach 0.8 the gas by the walls gets hot enough to change it by a tenth or more.
fn constant_viscosity(f: &Facts, v: &mut Vec<Issue>) {
    let (Some(s), Some(p)) = (&f.stream, &f.physics) else { return };
    let (Some(m), Some(material)) = (s.mach, &s.constant_viscosity) else { return };
    if !matches!(p.turbulence, Turbulence::Laminar | Turbulence::KOmegaSst) {
        return;
    }
    // the free stream's temperature, else 15 °C, and air's Sutherland constant
    let t = match s.free_stream {
        Some(fluidcraft_case::setup::BoundaryKind::FreeStream { temperature, .. }) if temperature > 0.0 => temperature,
        _ => 288.15,
    };
    let t0 = t * (1.0 + 0.2 * m * m);
    let air = fluidcraft_case::gas::Viscosity::AIR;
    let ratio = air.at(t0) / air.at(t);
    if ratio < 1.1 {
        return;
    }
    v.push(
        Issue::warning(
            NodePath::new(&["materials", &material.name]),
            format!(
                "the viscosity of \"{}\" is the same at every temperature, but at Mach {m:.1} the gas by the walls heats up towards {:.0}, where air is {ratio:.1} times as viscous as at {:.0}: friction and wall heat flux come out too low",
                material.name,
                In(t0, "K"),
                In(t, "K")
            ),
        )
        .rule("bp.physics.constant_viscosity_compressible")
        .fix("Use Sutherland's law for air", "material.set", json!({ "material": material })),
    );
}

/// Laminar compressible flow with HLLE or Rusanov: the thermal layer smears and the wall heat
/// flux comes out too high.
fn laminar_gas_flux(f: &Facts, v: &mut Vec<Issue>) {
    let Some(flux) = f.stream.as_ref().and_then(|s| s.laminar_flux.as_ref()) else { return };
    v.push(
        Issue::warning(
            "solvers/solver",
            format!("the {flux} flux smears the thermal boundary layer in laminar flow, which puts the wall heat flux too high: by 14 % with HLLE at the stagnation point of a cylinder at Mach 3.5, where HLLC came within 1 %"),
        )
        .rule("bp.physics.laminar_gas_flux")
        .fix("Use HLLC", "solver.set", json!({"method": {"method": "fv_density", "flux": "hllc"}})),
    );
}

fn physics(f: &Facts, v: &mut Vec<Issue>) {
    constant_viscosity(f, v);
    laminar_gas_flux(f, v);
    let (Some(p), Some(flow)) = (&f.physics, &f.flow) else { return };
    // the lattice Boltzmann solver has no turbulence model to pick
    if f.solver != SolverKind::Fv || p.free_surface {
        return;
    }
    let node = physics_node(&p.name);
    let re = flow.re();
    let tu = f.inlet.as_ref().map_or(0.01, |i| i.intensity);
    let rough = f.roughness.as_ref().is_some_and(|r| r.walls.iter().any(|w| w.physics == p.name));
    let rec = recommend_turbulence(re, tu, rough);
    let to = |t: Turbulence| set_turbulence(&p.name, t);
    match rec.regime {
        Regime::Laminar if p.turbulence.is_rans() => v.push(
            Issue::warning(node.clone(), format!("{} adds eddy viscosity that is not there: {}", p.turbulence.label(), rec.reason))
                .rule("bp.physics.turbulence_at_low_re")
                .fix("Use laminar", "physics.set", to(Turbulence::Laminar)),
        ),
        Regime::Turbulent | Regime::Transitional if p.turbulence == Turbulence::Laminar && rec.laminar_share < 0.5 => {
            let i = Issue::warning(
                node.clone(),
                format!(
                    "the physics is laminar, but the boundary layers turn turbulent after the first {:.0} % of the body (transition near Re_x {} at {:.1} % free-stream turbulence)",
                    100.0 * rec.laminar_share,
                    sci(rec.transition_re_x),
                    100.0 * tu
                ),
            )
            .rule("bp.physics.laminar_at_high_re");
            // the density-based solver has k-ω SST only, with no wall functions: it needs a mesh that resolves the wall layer
            v.push(if density_based(f) {
                i.fix("Use k-ω SST", "physics.set", to(Turbulence::KOmegaSst))
                    .hint("the density-based solver runs k-ω SST with the first cell of the wall mesh at y+ of about 1 (prism layers or a graded wall mesh), with no wall functions and no transition model: the boundary layer is turbulent from the leading edge. Or read friction and wall heat flux where the layer is still laminar (by the nose and the leading edges) from the laminar run")
            } else {
                i.fix(format!("Use {}", rec.model.label()), "physics.set", to(rec.model))
            });
        }
        // (the density-based solver has no transition model to offer, and on rough walls none is recommended)
        Regime::Transitional if !density_based(f) && rec.model.resolves_transition() && p.turbulence.is_rans() && !p.turbulence.resolves_transition() => {
            // fully turbulent where a fifth or more of the boundary layer is laminar: a warning
            let text = format!("the flow is transitional and {} is fully turbulent: {}", p.turbulence.label(), rec.reason);
            let i = if rec.laminar_share > 0.2 { Issue::warning(node.clone(), text) } else { Issue::info(node.clone(), text) };
            v.push(i.rule("bp.physics.transitional").fix(format!("Use {}", rec.model.label()), "physics.set", to(rec.model)));
        }
        _ => {}
    }
    if matches!(p.turbulence, Turbulence::SpalartAllmaras | Turbulence::RealizableKEpsilon | Turbulence::StandardKEpsilon | Turbulence::RngKEpsilon) && re >= LAMINAR_BELOW_RE {
        v.push(
            Issue::info(node.clone(), format!("{} is less reliable where the flow separates from the body; k-ω SST is the usual choice for that", p.turbulence.label()))
                .rule("bp.physics.separation_model")
                .fix("Use k-ω SST", "physics.set", set_turbulence(&p.name, Turbulence::KOmegaSst)),
        );
    }
    if p.turbulence.is_rans() && p.wall_treatment == WallTreatment::WallFunctions {
        v.push(
            Issue::info(node.clone(), "wall functions assume attached flow; where it separates, all y+ on a mesh with y+ ≈ 1 is more accurate")
                .rule("bp.physics.wall_functions")
                .fix("Use all y+", "physics.set", json!({"name": p.name, "wall_treatment": WallTreatment::AllYPlus.id()})),
        );
    }
    if let (Some(r), true) = (&f.run, p.turbulence.resolves_transition()) {
        if let Some(share) = r.laminar_share.filter(|s| r.finished && *s < TURBULENT_BELOW_SHARE) {
            v.push(
                Issue::info(node.clone(), format!("the transition model found laminar boundary layers on only {:.0} % of the wall: they turn turbulent almost at once, so k-ω SST gives the same result faster", 100.0 * share))
                    .rule("bp.physics.transition_unneeded")
                    .fix("Use k-ω SST", "physics.set", to(Turbulence::KOmegaSst)),
            );
        }
    }
    if let Some(r) = &f.run {
        if r.steady && r.finished && p.time == Time::Steady {
            if let Some(s) = r.settled.iter().find(|s| s.swings() && !hardly_counts(f, s) && !beside_the_answer(f, r, s)) {
                v.push(
                    Issue::warning(node, format!("{} keeps swinging by {} at the end of the steady run: the flow is probably unsteady (vortex shedding)", s.report, swings_by(s)))
                        .rule("bp.physics.unsteady_flow")
                        .fix("Make the run transient", "physics.set", json!({"name": p.name, "time": "transient"}))
                        .hint("then average the forces over several swings"),
                );
            }
        }
    }
}

/// A run's reference viscosity may be this far (either way) from the one a
/// non-Newtonian fluid has in the flow before it is worth changing.
const REFERENCE_VISCOSITY_FACTOR: f64 = 2.0;
/// A regularisation exponent m below this many times 1/γ̇_y lets a yield-stress fluid creep at
/// more than half a per cent of its yield shear rate at half its yield stress.
const WEAK_REGULARISATION: f64 = 100.0;
/// Share of the cells at a viscosity bound, or below the yield stress, worth a word.
const AT_BOUNDS_SHARE: f64 = 0.1;
const UNYIELDED_SHARE: f64 = 0.01;

/// A non-Newtonian fluid: the reference viscosity of the start values, wall functions, a
/// regularised yield stress and the viscosity bounds.
fn rheology(f: &Facts, v: &mut Vec<Issue>) {
    let Some(r) = &f.rheology else { return };
    let Some(nn) = r.material.non_newtonian else { return };
    let name = &r.material.name;
    let mat = NodePath::new(&["materials", name]);
    let rans = f.solver == SolverKind::Fv && f.physics.as_ref().is_some_and(|p| p.turbulence.is_rans() && !p.free_surface);
    // the reference viscosity, which the start values and the advisor's Reynolds number take, against the flow's own
    if let (true, Some((mu, re))) = (rans, r.metzner_reed()) {
        let ratio = r.material.viscosity / mu;
        if !(1.0 / REFERENCE_VISCOSITY_FACTOR..=REFERENCE_VISCOSITY_FACTOR).contains(&ratio) {
            let mu3 = format!("{mu:.3e}").parse::<f64>().unwrap_or(mu);
            let g = 8.0 * r.speed / r.length.unwrap_or(1.0);
            v.push(
                Issue::warning(
                    mat.clone(),
                    format!(
                        "the run starts from the reference viscosity of \"{name}\", {} Pa·s, but at this flow's shear rate (about {} 1/s) the fluid has {} Pa·s (Metzner–Reed Reynolds number {})",
                        sci(r.material.viscosity),
                        sci(g),
                        sci(mu),
                        sci(re)
                    ),
                )
                .rule("bp.physics.non_newtonian_reynolds")
                .fix(format!("Set the reference viscosity to {} Pa·s", sci(mu3)), "material.set", json!({ "material": fluidcraft_case::setup::Material { viscosity: mu3, ..r.material.clone() } })),
            );
        }
    }
    // wall functions are Newtonian
    if let (true, Some(p)) = (rans, &f.physics) {
        let node = physics_node(&p.name);
        let coarse = f.run.as_ref().and_then(|x| x.wall_y_plus.as_ref()).is_some_and(|y| y.median > 5.0);
        if p.wall_treatment == WallTreatment::WallFunctions || (p.wall_treatment == WallTreatment::AllYPlus && coarse) {
            let how = if p.wall_treatment == WallTreatment::WallFunctions { "wall functions" } else { "all y+ on a mesh this coarse at the wall (median y+ above 5)" };
            v.push(
                Issue::warning(
                    node,
                    format!("\"{name}\" is non-Newtonian, and {how} put the log law of Newtonian fluids at the first cell: friction and the flow near the walls are off"),
                )
                .rule("bp.physics.non_newtonian_wall_functions")
                .fix("Use low y+", "physics.set", json!({"name": p.name, "wall_treatment": WallTreatment::LowYPlus.id()}))
                .hint("then refine the mesh at the walls to y+ ≈ 1 (prism layers)"),
            );
        }
    }
    // a regularised yield stress
    if let (Some(tau_y), Some(gy)) = (nn.law.yield_stress(), nn.law.yield_shear_rate()) {
        let m = nn.regularisation();
        if nn.regularisation.is_some() && m * gy < WEAK_REGULARISATION {
            let auto = fluidcraft_case::rheology::NonNewtonian { regularisation: None, ..nn };
            v.push(
                Issue::warning(
                    mat.clone(),
                    format!(
                        "the regularisation of \"{name}\" (m = {} s) is weak: at half its yield stress ({}) the fluid still flows at about {} 1/s, {:.1} % of the shear rate at which it yields",
                        sci(m),
                        written(0.5 * tau_y, "Pa", sci),
                        sci(0.5 / m),
                        100.0 * 0.5 / (m * gy)
                    ),
                )
                .rule("bp.physics.yield_stress_regularisation")
                .fix("Use the automatic regularisation", "material.non_newtonian", json!({"material": name, "non_newtonian": auto})),
            );
        }
        if let Some(share) = f.run.as_ref().filter(|x| x.finished).and_then(|x| x.unyielded_share).filter(|s| *s >= UNYIELDED_SHARE) {
            v.push(
                Issue::info(
                    mat.clone(),
                    format!(
                        "{:.0} % of the cells stay below the yield stress of \"{name}\": there the regularised fluid creeps instead of standing still or moving as a plug. Read those regions from the stress (the viscosity × shear rate below {}), and check that the results hold with a larger regularisation",
                        100.0 * share,
                        written(tau_y, "Pa", sci)
                    ),
                )
                .rule("bp.physics.yield_stress_regularisation"),
            );
        }
    }
    // the viscosity at its bounds
    if let Some((lo, hi)) = f.run.as_ref().filter(|x| x.finished).and_then(|x| x.viscosity_at_bounds) {
        let (blo, bhi) = nn.bounds();
        for (share, which, value) in [(lo, "lowest", blo), (hi, "highest", bhi)] {
            if share >= AT_BOUNDS_SHARE {
                v.push(
                    Issue::warning(mat.clone(), format!("the viscosity of \"{name}\" sits at its {which} bound ({} Pa·s) in {:.0} % of the cells: there the bound, not the law, sets the flow", sci(value), 100.0 * share))
                        .rule("bp.physics.viscosity_bounds")
                        .hint("Check the bounds on the material: widen them where the law holds beyond them. A fluid at rest in a large dead zone sits at the highest bound, as expected."),
                );
            }
        }
    }
}

/// The least free length towards −X, +X, −Y, +Y, −Z and +Z, in body lengths, for flow along +X.
const AT_LEAST: [f64; 6] = [2.0, 5.0, 1.5, 1.5, 1.5, 1.5];

/// A domain of these free lengths (body lengths, in the order of [`AT_LEAST`]) for `region.set`.
fn domain_json(sides: [f64; 6]) -> serde_json::Value {
    serde_json::to_value(fluidcraft_case::setup::Domain::part_lengths(sides)).unwrap_or_default()
}

fn domain(f: &Facts, v: &mut Vec<Issue>) {
    // buildings need room by how tall they are, not by how far the town reaches: `wind_site` has that. In still air there is no
    // wake to give room and nothing to block, and a fire has a rule of its own for its flames
    if f.wind_study() || f.still_air {
        return;
    }
    if let (Some(d), Some(flow)) = (&f.domain, &f.flow) {
        let node = NodePath::new(&["regions", &d.region]);
        let have = [d.x_min, d.x_max, d.y_min, d.y_max, d.z_min, d.z_max];
        // nothing towards −Z: the body stands on the floor (a platform on the sea, a building on
        // the ground), so the floor is a wall of the flow, not a boundary too close to it
        let grounded = d.z_min == 0.0;
        let short: Vec<String> = (0..6)
            .filter(|&i| !(grounded && i == 4) && have[i] < AT_LEAST[i] - 1e-9)
            .map(|i| format!("{} {:.1} (at least {})", fluidcraft_case::setup::AXIS_SIDES[i], have[i], AT_LEAST[i]))
            .collect();
        if !short.is_empty() {
            let mut fixed: [f64; 6] = std::array::from_fn(|i| have[i].max(AT_LEAST[i]));
            if grounded {
                fixed[4] = 0.0;
            }
            v.push(
                Issue::warning(node.clone(), format!("the domain is small around the body, in body lengths: {}", short.join(", ")))
                    .rule("bp.domain.size")
                    .fix("Enlarge the domain", "region.set", json!({"name": d.region, "domain": domain_json(fixed)})),
            );
        }
        if d.cross_section > 0.0 && d.body > 0.0 {
            let share = room::too_high(flow.frontal_area, grounded, d.x_min * d.body + 0.5 * d.size[0], d.cross_section);
            if share > ROOM_NOTED {
                let text = room_text(share, format!("{:.1} body lengths", d.x_min), flow.frontal_area / d.cross_section);
                let i = if share > ROOM_WARNS { Issue::warning(node, text) } else { Issue::info(node, text) };
                let fixed = room::in_tenths(room::needed(d.size.map(|s| s / d.body), have));
                v.push(i.rule("bp.domain.blockage").fix("Give the body the room it needs", "region.set", json!({"name": d.region, "domain": domain_json(fixed)})));
            }
        }
    }
    // the lattice's own tunnel; a domain you set is checked above. It is narrow because its cells are all of
    // one size unless you ask for finer ones round the body, so this is a tip and no warning
    if let (Some(l), Some(flow), None) = (&f.lattice, &f.flow, &f.domain) {
        if l.cross_section > 0.0 {
            let share = room::too_high(flow.frontal_area, l.on_ground, l.upstream * flow.frontal + 0.5 * flow.length, l.cross_section);
            if share > ROOM_NOTED {
                v.push(
                    Issue::info(NodePath::new(&["meshes", &l.mesh]), room_text(share, format!("{:.1} frontal sizes", l.upstream), flow.frontal_area / l.cross_section))
                        .rule("bp.domain.blockage")
                        .hint("a larger domain in the region's panel brings it down; with finer cells round the body only (local refinement) that costs few cells"),
                );
            }
        }
    }
}

/// Walls and symmetry planes on the far sides of a compressible flow from Mach 0.7, where
/// shocks form: they reflect them, where a free stream lets them leave.
fn reflecting_sides(f: &Facts, v: &mut Vec<Issue>) {
    let Some(s) = &f.stream else { return };
    let Some(m) = s.mach.filter(|m| *m >= SHOCKS_FROM_MACH) else { return };
    for (region, name) in &s.reflecting_sides {
        let what = if m >= 1.0 {
            "the bow shock bounces off it and can come back onto the body or its wake"
        } else {
            "it holds the flow in like a closed wind tunnel, which moves the shocks on the body and can choke the flow"
        };
        let i = Issue::warning(NodePath::new(&["regions", region, name]), format!("the flow is at Mach {m:.2} and boundary \"{name}\" on the side of the domain reflects waves: {what}"))
            .rule("bp.boundary.reflecting_sides");
        v.push(match &s.free_stream {
            Some(k) => i.fix("Make it a free stream", "boundary.set", json!({"region": region, "name": name, "kind": k})),
            None => i.hint("make it a free stream (far field), which lets the waves leave"),
        });
    }
}

fn waves(f: &Facts, v: &mut Vec<Issue>) {
    use fluidcraft_waves::{breaking_height, recommend, Theory, WaveSpec};
    let Some(w) = &f.waves else { return };
    let node = NodePath::new(&["physics", &w.physics, "waves"]);
    let depth = w.depth.unwrap_or(1e4);
    let (height, period) = match &w.wave {
        WaveSpec::Regular { height, period, .. } => (*height, *period),
        WaveSpec::Irregular(s) => (s.spectrum.hs(), 2.0 * std::f64::consts::PI / s.spectrum.peak()),
    };
    if !(height > 0.0 && period > 0.0 && w.g > 0.0) {
        return;
    }
    let lambda = 2.0 * std::f64::consts::PI / fluidcraft_waves::linear_wave_number(2.0 * std::f64::consts::PI / period, depth, 0.0, w.g);
    let hb = breaking_height(lambda, depth);
    if let WaveSpec::Regular { theory, current, .. } = &w.wave {
        if height >= 0.9 * hb {
            v.push(
                Issue::warning(
                    node.clone(),
                    format!("the wave is {:.0} % of the highest possible wave ({:.2}) for this period and depth; it may break", 100.0 * height / hb, In(hb, "m")),
                )
                .rule("bp.waves.breaking"),
            );
        } else if let (Some(th), Ok(r)) = (theory, recommend(height, period, depth, *current, 0.02, w.g)) {
            let err = r.errors.iter().find(|(t, _)| t == th).and_then(|(_, e)| *e);
            let bad = err.is_none_or(|e| e > 0.05);
            if bad && *th != Theory::StreamFunction {
                let off = err.map_or("gives no solution".to_string(), |e| format!("is {:.0} % off the exact wave", 100.0 * e));
                v.push(
                    Issue::warning(node.clone(), format!("{} {off} here; {} fits ({})", th.label(), r.theory.label(), r.reason))
                        .rule("bp.waves.theory")
                        .fix(format!("Use {}", r.theory.label()), "waves.theory", json!({"physics": w.physics, "theory": r.theory})),
                );
            }
        }
    }
    // Shortest waves that matter: the wave itself, or the peak of a sea state.
    if let Some((along, up)) = w.cell {
        let per_length = lambda / along;
        if per_length < 60.0 {
            v.push(
                Issue::warning(
                    node.clone(),
                    format!(
                        "{per_length:.0} cells per wave length ({:.2} cells, λ = {lambda:.1}); about 80 keeps the wave from losing height",
                        In(along, "m"),
                        lambda = In(lambda, "m")
                    ),
                )
                .rule("bp.waves.cells_per_length"),
            );
        }
        let per_height = height / up;
        if per_height < 8.0 {
            v.push(
                Issue::warning(
                    node.clone(),
                    format!("{per_height:.0} cells over the wave height ({:.3} cells, H = {height:.2}); about 10–20 keep the crest sharp", In(up, "m"), height = In(height, "m")),
                )
                .rule("bp.waves.cells_per_height"),
            );
        }
    }
    for z in &w.zones {
        let zn = NodePath::new(&["regions", &z.region, &z.boundary]);
        let want = if z.inlet { 1.0 } else { 1.5 };
        match z.length {
            None if !z.inlet => v.push(
                Issue::warning(zn, format!("boundary \"{}\" reflects the waves: add an absorbing zone of two wave lengths ({:.1})", z.boundary, In(2.0 * lambda, "m")))
                    .rule("bp.waves.absorption")
                    .fix("Add an absorbing zone", "boundary.set", json!({"region": z.region, "name": z.boundary, "damping": true})),
            ),
            None => v.push(
                Issue::info(
                    zn,
                    format!(
                        "the wave inlet \"{}\" has no forcing zone; one of a wave length ({lambda:.1}) absorbs waves coming back from the domain",
                        z.boundary,
                        lambda = In(lambda, "m")
                    ),
                )
                .rule("bp.waves.absorption")
                .fix("Add a forcing zone", "boundary.set", json!({"region": z.region, "name": z.boundary, "damping": true})),
            ),
            Some(l) if l < want * lambda => v.push(
                Issue::warning(zn, format!("the zone at \"{}\" is {:.1} wave lengths; {want} or more keeps reflection to a few per cent", z.boundary, l / lambda))
                    .rule("bp.waves.absorption")
                    .fix("Use the automatic length", "value.reset", json!({"node": format!("regions/{}/{}/damping", z.region, z.boundary), "field": "length"})),
            ),
            _ => {}
        }
    }
    if let Some(dt) = f.time.user_dt {
        let n = period / dt;
        if n < 80.0 {
            v.push(
                Issue::warning(NodePath::new(&["physics", &w.physics]), format!("{n:.0} time steps per wave period; about 100 or more keep the wave's phase and height"))
                    .rule("bp.waves.time_step"),
            );
        }
    }
}

/// Cavitation: the cavitation number's regime, the absolute pressure and the depth, the cells
/// at the cavity, the empirical models' constants and what the time step resolves.
fn cavitation(f: &Facts, v: &mut Vec<Issue>) {
    const G: f64 = 9.80665;
    let Some(c) = &f.cavitation else { return };
    if f.solver != SolverKind::Fv {
        return;
    }
    let node = NodePath::new(&["physics", &c.physics, "cavitation"]);
    let s = &c.settings;
    let sigma = c.sigma();
    match sigma {
        Some(sigma) if sigma > 5.0 => v.push(
            Issue::info(node.clone(), format!("the cavitation number is {}: the liquid boils only where C_p falls below −{}, far below most bodies' suction peaks (−0.75 on a hemispherical head form); expect little or no cavity outside vortex cores and sharp edges", short(sigma), short(sigma)))
                .rule("bp.cavitation.regime"),
        ),
        Some(sigma) if sigma > 0.0 && sigma < 0.1 => v.push(
            Issue::info(node.clone(), format!("the cavitation number is {}: below about 0.1 the cavity can grow longer than the body (supercavitation); give the domain room behind the body for the whole cavity", short(sigma)))
                .rule("bp.cavitation.regime"),
        ),
        _ => {}
    }
    if s.reference_pressure == fluidcraft_case::setup::Cavitation::ATMOSPHERE {
        v.push(
            Issue::info(node.clone(), "the reference pressure is still the standard atmosphere, 101 325 Pa: cavitation follows the absolute pressure, so set the pressure at the body (at z = 0): the atmosphere plus ρ g h of its depth under water, or the tunnel's pressure")
                .rule("bp.cavitation.reference_pressure"),
        );
    }
    let u = s.reference_speed.value;
    if let (None, Some(h), Some(sigma)) = (c.g, c.height, sigma) {
        let shift = 2.0 * G * h / (u * u);
        if sigma > 0.0 && shift > 0.1 * sigma {
            let text = format!(
                "gravity is off, but over the body's {} height the pressure changes by ρ g h = {}, which moves the cavitation number by {} ({:.0} % of σ = {}) between its top and its bottom",
                written(h, "m", short),
                written(c.density * G * h, "Pa", sci),
                short(shift),
                100.0 * shift / sigma,
                short(sigma)
            );
            let i = if shift > 0.25 * sigma { Issue::warning(node.clone(), text) } else { Issue::info(node.clone(), text) };
            v.push(i.rule("bp.cavitation.hydrostatics").fix("Switch gravity on", "physics.set", json!({"name": c.physics, "gravity": [0.0, 0.0, -G]})));
        }
    }
    if let (Some(0), Some(m)) = (c.mesh_zones, &f.fv_mesh) {
        v.push(
            Issue::info(NodePath::new(&["meshes", &m.mesh]), "the automated mesh has no refinement zone for the cavity: add one where it is expected, from the body's suction peak to about a body length behind it, with cells fine enough for the cavity's thickness")
                .rule("bp.cavitation.mesh"),
        );
    }
    if s.model.needs_time_scale() {
        let mut schnerr = s.clone();
        schnerr.model = fluidcraft_case::setup::CavitationModel::default();
        let label = s.model.label();
        let text = format!("the {label} model's constants are empirical and set the cavity's length: calibrate them on a measured case like this one, or use Schnerr–Sauer");
        let fix = json!({"physics": c.physics, "cavitation": schnerr});
        v.push(Issue::info(node.clone(), text).rule("bp.cavitation.empirical_constants").fix("Use Schnerr–Sauer", "cavitation.set", fix));
    }
    v.push(
        Issue::info(physics_node(&c.physics), "the time step follows the flow and the cavity's shedding; bubble collapse and sound in the liquid are much faster and outside this model, so collapse pressure peaks and erosion loads are not predicted")
            .rule("bp.cavitation.time_scales"),
    );
}

/// More fluids: cells across each start layer, the largest density ratio, and the slow
/// interfaces between fluids of close densities.
fn multiphase(f: &Facts, v: &mut Vec<Issue>) {
    let Some(m) = &f.multiphase else { return };
    if f.solver != SolverKind::Fv {
        return;
    }
    let node = NodePath::new(&["physics", &m.physics, "multiphase"]);
    for (fluid, t) in &m.starts {
        match m.cell {
            Some(h) if h > 0.0 && *t < 5.0 * h => {
                let text = format!(
                    "{fluid} starts {} thick, {} cells of {}: an interface takes about two cells, so it smears into its neighbours; refine to {} or finer across it",
                    written(*t, "m", short),
                    short(t / h),
                    written(h, "m", short),
                    written(t / 5.0, "m", short)
                );
                v.push(Issue::warning(node.clone(), text).rule("bp.multiphase.interface_resolution"));
            }
            None => {
                let text = format!(
                    "{fluid} starts {} thick: make the cells across it {} or finer, five or more across the layer, as an interface takes about two cells",
                    written(*t, "m", short),
                    written(t / 5.0, "m", short)
                );
                v.push(Issue::info(node.clone(), text).rule("bp.multiphase.interface_resolution"));
            }
            _ => {}
        }
    }
    let mut by_density = m.fluids.clone();
    by_density.sort_by(|a, b| b.1.total_cmp(&a.1));
    if let (Some(heavy), Some(light)) = (by_density.first(), by_density.last()) {
        if light.1 > 0.0 && heavy.1 / light.1 > 1000.0 {
            let text = format!(
                "{} is {} times as dense as {}: keep the automatic time step, which holds the interfaces to a quarter of a cell per step, as large density ratios need",
                heavy.0,
                short(heavy.1 / light.1),
                light.0
            );
            v.push(Issue::info(node.clone(), text).rule("bp.multiphase.density_ratio"));
        }
    }
    if let Some(g) = m.g.filter(|g| *g > 0.0) {
        for w in by_density.windows(2) {
            let ((a, ra), (b, rb)) = (&w[0], &w[1]);
            let contrast = (ra - rb) / ra;
            if contrast > 0.0 && contrast < 0.25 {
                let gr = g * contrast;
                let text = format!(
                    "{b} on {a}: their densities differ by {:.0} %, so the interface between them moves under the reduced gravity g' = {} m/s², about {} times slower than a free surface; run that much longer for it to settle",
                    100.0 * contrast,
                    short(gr),
                    short((g / gr).sqrt())
                );
                v.push(Issue::info(node.clone(), text).rule("bp.multiphase.reduced_gravity"));
            }
        }
    }
}

/// A room that raises a blunt body's drag by more than this share is told of, and by more than
/// [`ROOM_WARNS`] warned about. The room an automatic domain has raises it by at most 6 %.
const ROOM_NOTED: f64 = 0.08;
const ROOM_WARNS: f64 = 0.15;

/// What a room does that raises a blunt body's drag by `share`: the inlet is `before` the body, which
/// fills `filled` of the flow's way.
fn room_text(share: f64, before: String, filled: f64) -> String {
    format!(
        "the domain is small around the body: the inlet is {before} before it, and it fills {:.1} % of the flow's way. The drag of a blunt body comes out about {:.0} % too high, that of a streamlined one much less",
        100.0 * filled,
        100.0 * share
    )
}

pub(crate) fn blockage_text(b: f64) -> String {
    format!("the body blocks {:.1} % of the domain's cross-section (best practice: at most 3 %), which speeds the flow up around it", 100.0 * b)
}

fn sea(f: &Facts, v: &mut Vec<Issue>) {
    let Some(s) = &f.sea else { return };
    let m = &s.mesh;
    let node = NodePath::new(&["regions", &s.region, "sea_mesh"]);
    let auto = m.auto_values();
    let reset = |field: &str| json!({"node": node.to_string(), "field": field});
    let length = &m.domain_length;
    if length.locked && length.value < 0.8 * auto[0].value {
        v.push(
            Issue::warning(node.clone(), format!("the sea is {:.0} long; for this drop {:.0} keeps the waves clear of the sides", In(length.value, "m"), In(auto[0].value, "m")))
                .rule("bp.domain.sea_size")
                .fix("Use the automatic sea length", "value.reset", reset("domain_length")),
        );
    }
    let band = &m.band;
    if band.locked && band.value < 0.5 * auto[4].value {
        v.push(
            Issue::warning(
                node.clone(),
                format!("the free-surface band is ±{:.2}; ±{:.2} keeps splash and the bow wave in fine cells", In(band.value, "m"), In(auto[4].value, "m")),
            )
            .rule("bp.mesh.free_surface_band")
            .fix("Use the automatic band", "value.reset", reset("band")),
        );
    }
    let cell = &m.band_cell;
    if cell.locked && cell.value > 2.0 * auto[5].value {
        v.push(
            Issue::warning(
                node.clone(),
                format!(
                    "cells in the free-surface band are {:.3}, {:.1}× the {:.3} best practice for this hull and level",
                    In(cell.value, "m"),
                    cell.value / auto[5].value,
                    In(auto[5].value, "m")
                ),
            )
            .rule("bp.mesh.free_surface_band")
            .fix("Use the automatic band cells", "value.reset", reset("band_cell")),
        );
    }
    let hull = &m.hull_cell;
    if hull.locked && hull.value > 2.0 * auto[7].value {
        v.push(
            Issue::warning(
                node.clone(),
                format!(
                    "cells around the hull are {:.3}, {:.1}× the {:.3} best practice for slamming pressures",
                    In(hull.value, "m"),
                    hull.value / auto[7].value,
                    In(auto[7].value, "m")
                ),
            )
            .rule("bp.mesh.hull_cells")
            .fix("Use the automatic hull cells", "value.reset", reset("hull_cell")),
        );
    }
}

/// Particle loading, the time step of two-way coupling, parcel counts and the drag law. With
/// the DEM the particles collide and each parcel is one particle: the dense-flow warning and
/// the parcel counts do not apply.
fn particles(f: &Facts, v: &mut Vec<Issue>) {
    use fluidcraft_case::particles::{Coupling, DragLaw};
    let Some(p) = &f.particles else { return };
    let dem = p.model.dem.is_some();
    // dry DEM: no fluid forces, so the coupling, its time step and the drag law do not matter
    let dry = p.model.dem.as_ref().is_some_and(|d| d.dry);
    let node = NodePath::new(&["physics", &p.physics, "particles"]);
    let set = |change: &dyn Fn(&mut fluidcraft_case::particles::ParticleModel)| {
        let mut m = p.model.clone();
        change(&mut m);
        json!({"physics": p.physics, "particles": m})
    };
    if let Some(phi) = p.volume_fraction.filter(|x| x.is_finite()) {
        let one_way = p.model.coupling == Coupling::OneWay;
        if phi > 1e-3 && !dem {
            v.push(
                Issue::warning(
                    node.clone(),
                    format!("the particles take up about {} of the volume: above about 1e-3 they collide with each other (dense flow), which the tracking leaves out", sci(phi)),
                )
                .rule("bp.particles.volume_fraction"),
            );
        } else if phi > 1e-6 && one_way && !dry {
            v.push(
                Issue::warning(
                    node.clone(),
                    format!("the particles take up about {} of the volume: above about 1e-6 their drag changes the flow, which one-way coupling leaves out", sci(phi)),
                )
                .rule("bp.particles.volume_fraction")
                .fix("Couple both ways", "particles.set", set(&|m| m.coupling = Coupling::TwoWay)),
            );
        }
    }
    if let (Some(dt), Coupling::TwoWay, false) = (p.time_step, p.model.coupling, dry) {
        if let Some(i) = p.injectors.iter().filter(|i| i.relaxation_time > 0.0).min_by(|a, b| a.relaxation_time.total_cmp(&b.relaxation_time)) {
            if dt > i.relaxation_time {
                v.push(
                    Issue::warning(
                        node.clone(),
                        format!(
                            "the time step ({} s) is longer than the relaxation time of injector \"{}\"'s particles ({} s): the two-way exchange lags a step and can oscillate; take a step below it",
                            short(dt),
                            i.name,
                            sci(i.relaxation_time)
                        ),
                    )
                    .rule("bp.particles.time_step"),
                );
            }
        }
    }
    let walk = p.model.dispersion && p.turbulent;
    let enough = if walk { 1000 } else { 100 };
    for i in p.injectors.iter().filter(|i| i.parcels < enough && !dem) {
        let err = (0.25 / f64::from(i.parcels.max(1))).sqrt();
        let why = if walk { " with the random walk" } else { "" };
        v.push(
            Issue::info(
                NodePath::new(&["injectors", &i.name]),
                format!(
                    "injector \"{}\" has {} parcels{why}: the shares of its particles at each boundary are uncertain by up to ±{:.0} %; take {enough} or more for numbers to use",
                    i.name,
                    i.parcels,
                    100.0 * err
                ),
            )
            .rule("bp.particles.few_parcels"),
        );
    }
    if p.model.drag == DragLaw::Stokes && !dry {
        if let Some(i) = p.injectors.iter().filter(|i| i.reynolds > 1.0).max_by(|a, b| a.reynolds.total_cmp(&b.reynolds)) {
            v.push(
                Issue::warning(
                    node.clone(),
                    format!("Stokes drag holds for particle Reynolds numbers well below 1, but injector \"{}\"'s particles reach about {}", i.name, short(i.reynolds)),
                )
                .rule("bp.particles.stokes_drag")
                .fix("Use Schiller–Naumann drag", "particles.set", set(&|m| m.drag = DragLaw::SchillerNaumann)),
            );
        }
    }
}

fn heat(f: &Facts, v: &mut Vec<Issue>) {
    let Some(h) = &f.heat else { return };
    let enode = NodePath::new(&["physics", &h.physics, "energy"]);
    for s in &h.scalars_without_source {
        v.push(
            Issue::info(enode.clone(), format!("scalar \"{s}\" starts at zero and no boundary brings it in, so it stays zero: give the inlet or wall where it enters a value"))
                .rule("bp.heat.scalar_source"),
        );
    }
    let Some(e) = &h.energy else { return };
    if h.even {
        let start = In(e.initial_temperature, "K");
        v.push(
            Issue::warning(
                enode,
                format!("the heat of the flow is solved, but nothing in the case is warmer or colder than the rest: all of it stays at the {start} it starts with. Give an inlet, a wall or a solid a temperature of its own, or a solid the heat it makes"),
            )
            .rule("bp.heat.nothing_warmer")
            .fix("Switch heat off", "energy.set", json!({"physics": h.physics, "energy": null})),
        );
        return;
    }
    if let Some((region, outlets)) = &h.let_in_for_nothing {
        let named: Vec<String> = outlets.iter().map(|o| format!("\"{o}\"")).collect();
        let (named, lets) = match &named[..] {
            [a @ .., z] if !a.is_empty() => (format!("{} and {z}", a.join(", ")), "let"),
            one => (one.concat(), "lets"),
        };
        v.push(
            Issue::warning(
                NodePath::new(&["regions", region]),
                format!("nothing blows here, and {named} {lets} fluid back in for nothing: a stream of its own grows in such a run and takes the heat away, so what is warm comes out too cool. Let fluid come in from rest, and out through the top alone"),
            )
            .rule("bp.heat.open_sides")
            .fix("Open the sides to fluid at rest", "case.still_air", json!({ "region": region })),
        );
    }
    let given = h.t_range.map_or(0.0, |(lo, hi)| (hi - lo).max((hi - e.reference()).abs()).max((e.reference() - lo).abs()));
    // (how warm a solid gets that makes heat is an estimate)
    let made = h.made_warmer.filter(|m| *m > given);
    let dt = made.unwrap_or(given);
    if dt <= 0.0 {
        return;
    }
    let beta = h.beta.unwrap_or(0.0);
    if e.buoyancy && beta * given > 0.1 {
        v.push(
            Issue::warning(
                enode.clone(),
                format!(
                    "β ΔT is {:.2} (ΔT = {:.0} K from the reference temperature): above about 0.1 the Boussinesq buoyancy loses accuracy; the result is a first estimate",
                    beta * given,
                    given
                ),
            )
            .rule("bp.heat.boussinesq"),
        );
    }
    // (buoyancy that is switched on brings gravity with it, so a flow without that is told the same)
    if let (g, Some(alpha)) = (h.g.unwrap_or(fluidcraft_case::setup::STANDARD_GRAVITY[2].abs()), h.alpha) {
        if h.speed > 0.0 && !e.buoyancy {
            let ri = fluidcraft_case::thermal::richardson(g, beta, dt, h.length, h.speed);
            if ri > 0.1 {
                let mut on = e.clone();
                on.buoyancy = true;
                let moves = match made {
                    Some(dt) => format!("what is about {dt:.0} K warmer rises through it by itself"),
                    None => format!("temperatures {dt:.0} K apart set the fluid in motion by themselves"),
                };
                let text = format!(
                    "the flow is slow, {}, and {moves}: the run leaves that out, as buoyancy is switched off (Richardson number {}: it matters from about 0.1, and from 1 it counts as much as the flow)",
                    written(h.speed, "m/s", crate::courant::short),
                    short(ri),
                );
                let i = if ri > 1.0 { Issue::warning(enode.clone(), text) } else { Issue::info(enode.clone(), text) };
                v.push(i.rule("bp.heat.buoyancy_off").fix("Switch buoyancy on", "energy.set", json!({"physics": h.physics, "energy": on})));
            }
        }
        // natural convection (no forced flow, or buoyancy dominates): laminar or turbulent? (the lattice has its own model of
        // the eddies it cannot see, by itself)
        let ri = if h.speed > 0.0 { fluidcraft_case::thermal::richardson(g, beta, dt, h.length, h.speed) } else { f64::INFINITY };
        if e.buoyancy && ri > 10.0 && f.solver != SolverKind::Lbm {
            let ra = fluidcraft_case::thermal::rayleigh(g, beta, dt, h.length, h.nu, alpha);
            let turb = f.physics.as_ref().map(|p| p.turbulence);
            let pnode = NodePath::new(&["physics", &h.physics]);
            if ra > 1e9 && turb == Some(Turbulence::Laminar) {
                v.push(
                    Issue::warning(pnode.clone(), format!("natural convection at Ra = {}: above about 10⁹ it is turbulent, and a laminar run under-predicts the heat transfer", sci(ra)))
                        .rule("bp.heat.natural_convection_regime")
                        .fix("Use k-ω SST", "physics.set", set_turbulence(&h.physics, Turbulence::KOmegaSst)),
                );
            } else if ra < 1e8 && turb.is_some_and(|t| t.is_rans()) {
                v.push(
                    Issue::info(pnode, format!("natural convection at Ra = {}: below about 10⁸ it stays laminar, and a turbulence model adds mixing that is not there", sci(ra)))
                        .rule("bp.heat.natural_convection_regime")
                        .fix("Run laminar", "physics.set", set_turbulence(&h.physics, Turbulence::Laminar)),
                );
            }
        }
    }
    let wall_functions = f.physics.as_ref().is_some_and(|p| p.turbulence.is_rans() && p.wall_treatment == WallTreatment::WallFunctions);
    if wall_functions && f.solver != SolverKind::Lbm {
        if let Some((r, b)) = h.heated_walls.first() {
            v.push(
                Issue::info(
                    NodePath::new(&["regions", r, b]),
                    format!("boundary \"{b}\" heats or cools the fluid, but the walls use wall functions: the heat transfer comes from a wall law; resolve the wall (all y+ with y+ ≈ 1) for numbers to use"),
                )
                .rule("bp.heat.wall_functions")
                .fix("Use all y+", "physics.set", json!({"name": h.physics, "wall_treatment": WallTreatment::AllYPlus.id()})),
            );
        }
    }
}

/// Thermal radiation: needed or not (radiation against convection between the hottest and
/// coldest surfaces), the model against the optical thickness, the discrete ordinates' ray
/// effect and false scattering, and hot walls without an emissivity.
fn radiation(f: &Facts, v: &mut Vec<Issue>) {
    use fluidcraft_case::radiation::{h_forced, h_natural, h_radiation, Radiation, RadiationModel, SurfaceRadiation};
    let (Some(r), Some(h)) = (&f.radiation, &f.heat) else { return };
    let enode = NodePath::new(&["physics", &r.physics, "energy"]);
    if f.solver == SolverKind::Lbm {
        if r.radiation.is_some() {
            v.push(
                Issue::warning(enode, "the lattice Boltzmann method ignores the radiation: it carries heat with the air and through it only")
                    .rule("bp.radiation.ignored_by_lbm")
                    .fix("Use the finite-volume method", "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}})),
            );
        }
        return;
    }
    if !r.available || !r.gas {
        return;
    }
    let set = |rad: Option<&Radiation>| json!({"physics": r.physics, "radiation": rad});
    // radiation against convection between the hottest and the coldest temperature
    let share = h.t_range.filter(|(lo, hi)| hi - lo > 1.0 && *lo > 0.0).and_then(|(lo, hi)| {
        let k = r.conductivity?;
        let alpha = h.alpha?;
        let (dt, l) = (hi - lo, h.length.max(1e-6));
        let pr = h.nu / alpha;
        let natural = match (h.g, h.beta) {
            (Some(g), Some(b)) if b > 0.0 => Some(h_natural(g * b * dt * l.powi(3) / (h.nu * alpha), pr, k, l)),
            _ => None,
        };
        let forced = (h.speed > 0.0).then(|| h_forced(h.speed * l / h.nu, pr, k, l));
        let hc = match (natural, forced) {
            (None, None) => k / l,
            (a, b) => a.unwrap_or(0.0).max(b.unwrap_or(0.0)),
        };
        // the hottest wall's emissivity, black when it gives none
        let hottest = r.walls.iter().filter(|w| w.temperature.is_some()).max_by(|a, b| a.temperature.partial_cmp(&b.temperature).unwrap_or(std::cmp::Ordering::Equal));
        let e = hottest.and_then(|w| w.emissivity).unwrap_or(SurfaceRadiation::EMISSIVITY);
        let hr = h_radiation(e, hi, lo);
        Some((hr / (hr + hc), hr, hc, dt))
    });
    let Some(rad) = &r.radiation else {
        if let Some((share, hr, hc, dt)) = share {
            if share >= 0.15 {
                let text = format!(
                    "radiation would carry about {:.0} % of the heat between the hottest and coldest surfaces (ΔT = {dt:.0} K: radiation about {hr:.1} W/(m²·K) between black surfaces, convection about {hc:.1} W/(m²·K)), but it is off",
                    100.0 * share
                );
                let i = if share >= 0.33 { Issue::warning(enode.clone(), text) } else { Issue::info(enode.clone(), text) };
                let on = Radiation::new(RadiationModel::DiscreteOrdinates);
                let hint = "switch radiation on: discrete ordinates through a clear gas suit most cases; give the walls their emissivity";
                v.push(i.rule("bp.radiation.needed").hint(hint).fix("Switch radiation on (discrete ordinates)", "radiation.set", set(Some(&on))));
            }
        }
        return;
    };
    let clear = rad.model == RadiationModel::SurfaceToSurface || rad.extinction() == 0.0;
    if let Some((share, _, _, _)) = share {
        if clear && share < 0.05 {
            v.push(
                Issue::info(enode.clone(), format!("radiation carries about {:.1} % of the heat here, against convection: it costs run time for little change", 100.0 * share))
                    .rule("bp.radiation.negligible")
                    .fix("Switch radiation off", "radiation.set", set(None)),
            );
        }
    }
    // optical thickness: from the domain's size when known; an extinction this low is thin in
    // any domain smaller than 10 m
    let beta = rad.extinction();
    let tau = r.beam_length.map(|l| beta * l);
    let thin = match tau {
        Some(t) => t < 1.0,
        None => beta > 0.0 && beta * 10.0 < 1.0,
    };
    if rad.model == RadiationModel::P1 && thin {
        let how = match (tau, r.beam_length) {
            (Some(t), Some(l)) => format!("the gas's optical thickness is {} ((κ + σ_s) = {} 1/m over a mean beam length of {})", short(t), short(beta), written(l, "m", short)),
            _ => format!("with (κ + σ_s) = {} 1/m the gas is optically thin in any domain smaller than {:.0}", short(beta), In(1.0 / beta, "m")),
        };
        let mut dom = rad.clone();
        dom.model = RadiationModel::DiscreteOrdinates;
        v.push(
            Issue::warning(enode.clone(), format!("P-1 is accurate in optically thick gas, but {how}: it spreads radiation like heat, and the wall heat fluxes come out wrong"))
                .rule("bp.radiation.p1_optically_thin")
                .fix("Use discrete ordinates", "radiation.set", set(Some(&dom))),
        );
    }
    if rad.model == RadiationModel::DiscreteOrdinates {
        let hot_wall = r.walls.iter().any(|w| w.temperature.is_some());
        if rad.order <= 4 && (thin || beta == 0.0) && hot_wall {
            let mut finer = rad.clone();
            finer.order = 6;
            v.push(
                Issue::info(enode.clone(), "discrete ordinates of order 4 in a clear gas: radiation from the hot walls travels along 24 directions only, and wall heat fluxes show streaks between them (the ray effect); order 6 or 8 for heat flux numbers")
                    .rule("bp.radiation.ray_effect")
                    .fix("Use order 6", "radiation.set", set(Some(&finer))),
            );
        }
        if let Some(n) = r.cells_across.filter(|n| *n < 20.0) {
            v.push(
                Issue::info(enode.clone(), format!("about {n:.0} cells across the domain: discrete ordinates smear radiation sideways on cells this coarse (false scattering), blurring shadows and evening out wall heat fluxes; refine the mesh"))
                    .rule("bp.radiation.false_scattering"),
            );
        }
    }
    // hot walls that radiate as black surfaces without saying so
    let lo = h.t_range.map(|(lo, _)| lo);
    for w in r.walls.iter().filter(|w| w.emissivity.is_none()) {
        let hot = match (w.temperature, lo) {
            (Some(t), Some(lo)) => t >= lo + 30.0,
            (None, _) => true,
            (Some(_), None) => false,
        };
        if hot {
            let at = w.temperature.map_or("heated".to_string(), |t| format!("at {:.0}", In(t, "K")));
            v.push(
                Issue::info(
                    NodePath::new(&["regions", &w.region, &w.boundary]),
                    format!("wall \"{}\" ({at}) has no emissivity, so it radiates as a black surface (1): bare metals radiate far less (polished 0.05 to 0.2), most non-metals 0.8 to 0.95", w.boundary),
                )
                .rule("bp.radiation.emissivity_missing")
                .hint("give the wall its emissivity under radiation"),
            );
        }
    }
}

/// Periodic pairs and mesh interfaces: a solver that does not join them, a periodic flow
/// nothing drives, a sector angle that does not go into 360°.
fn periodic(f: &Facts, v: &mut Vec<Issue>) {
    use fluidcraft_case::periodic::{FlowDrive, PeriodicPair, PeriodicTransform};
    let Some(j) = &f.joins else { return };
    let node = NodePath::new(&["regions", &j.region]);
    if let Some(solver) = &j.unjoined_by {
        let what = match (j.pairs.is_empty(), j.interfaces.is_empty()) {
            (false, false) => "periodic pairs and mesh interfaces",
            (false, true) => "periodic pairs",
            _ => "mesh interfaces",
        };
        let i = Issue::warning(node.clone(), format!("region \"{}\" has {what}, which the {solver} does not join: the run leaves them out or stops. The pressure-based finite-volume solver joins them", j.region))
            .rule("bp.physics.periodic_solver");
        v.push(match f.solver {
            SolverKind::Lbm => i.fix("Use the finite-volume method", "solver.set", json!({"method": {"method": "fv_rans", "time": "steady"}})),
            SolverKind::Fv => i,
        });
    }
    let undriven = !j.driven_otherwise && j.pairs.iter().all(|p| p.drive.is_none());
    if let Some(p) = j.pairs.iter().find(|p| !p.is_rotational()).filter(|_| undriven) {
        let held = PeriodicPair { drive: Some(FlowDrive::BulkVelocity { velocity: j.speed }), ..p.clone() };
        v.push(
            Issue::warning(
                node.child("periodic").child(&p.name),
                format!("nothing drives the flow through periodic pair \"{}\": the region has no inlet or outlet and no pair holds a flow, so the fluid slows down to rest", p.name),
            )
            .rule("bp.boundaries.periodic_flow_without_drive")
            .fix(format!("Hold a bulk velocity of {}", written(j.speed, "m/s", short)), "periodic.set", json!({"region": j.region, "pair": held})),
        );
    }
    for p in &j.pairs {
        let PeriodicTransform::Rotation { angle: Some(a), .. } = p.transform else { continue };
        let n = 360.0 / a.abs();
        if a != 0.0 && a.is_finite() && (n - n.round()).abs() > 1e-3 * n {
            v.push(
                Issue::warning(node.child("periodic").child(&p.name), format!("the angle of periodic pair \"{}\", {a}°, goes {n:.3} times into 360°: the sectors do not close into a ring", p.name))
                    .rule("bp.domain.sector_angle"),
            );
        }
    }
}

/// Conducting solids (conjugate heat transfer): the Biot number, the wall law at interfaces,
/// the solid's time against a transient run's, and properties in the wrong unit.
fn cht(f: &Facts, v: &mut Vec<Issue>) {
    if f.solids.is_empty() || f.solver != SolverKind::Fv {
        return;
    }
    for s in &f.solids {
        let node = NodePath::new(&["solids", &s.name]);
        // properties a real solid cannot have: most likely another unit
        let mut odd = vec![];
        if !(10.0..=23000.0).contains(&s.density) {
            odd.push(format!("density {} kg/m³", short(s.density)));
        }
        if !(100.0..=5000.0).contains(&s.specific_heat) {
            odd.push(format!("specific heat {} J/(kg·K)", short(s.specific_heat)));
        }
        if !(0.01..=2500.0).contains(&s.conductivity) {
            odd.push(format!("conductivity {} W/(m·K)", short(s.conductivity)));
        }
        if !odd.is_empty() {
            v.push(
                Issue::warning(node.clone(), format!("solid \"{}\" has {}, outside the range of real solids: check the unit (kg/m³, J/(kg·K), W/(m·K))", s.name, odd.join(", ")))
                    .rule("bp.cht.material_values"),
            );
        }
        if s.unwatched {
            let report = json!({"name": format!("Highest temperature of {}", s.name), "type": "volume", "statistic": "maximum", "field": "Temperature", "parts": [s.name]});
            v.push(Issue::info(node.clone(), format!("solid \"{}\" makes heat, and no report says how hot it gets", s.name)).rule("bp.cht.temperature_report").fix(
                "Report its highest temperature",
                "report.add",
                json!({ "report": report }),
            ));
        }
        if let Some(a) = &s.across {
            let about = ["X", "Y", "Z"][a.axis.min(2)];
            let i = Issue::warning(
                node.clone(),
                format!(
                    "the fins of solid \"{}\" stand across the stream, about {:.0} one behind another, so little of it gets in between them: turned 90° about {about} they let it through, and the heat gets away more easily",
                    s.name, a.in_a_row
                ),
            )
            .rule("bp.cht.fins_across");
            v.push(match &a.turned {
                Some(placement) => i.fix(format!("Turn it 90° about {about}"), "part.set", json!({ "name": a.part, "placement": placement })),
                None => i,
            });
        }
        if let Some((severity, text)) = radiation_left_out(f, s) {
            v.push(Issue::new(severity, node.clone(), text).rule("bp.cht.radiation_left_out"));
        }
        // a part that stays at one temperature
        if let (false, Some(l), Some(h)) = (s.thin_wall, s.length, s.h) {
            let bi = h * l / s.conductivity.max(1e-300);
            if bi < 0.1 && s.coupled {
                let tau = s.density * s.specific_heat * l / h.max(1e-300);
                v.push(
                    Issue::info(
                        node.clone(),
                        format!(
                            "solid \"{}\" has a Biot number of about {} (h ≈ {} W/(m²·K) from the flow, L = V/A ≈ {}): it stays within a few per cent of one temperature and follows its surroundings in about {}; its conduction mesh is worth keeping only for the temperature pattern inside it",
                            s.name,
                            short(bi),
                            short(h),
                            written(l * 1e3, "mm", short),
                            duration(tau)
                        ),
                    )
                    .rule("bp.cht.biot"),
                );
            }
        }
    }
    // parts that touch and pass heat as if they were one piece
    if let Some(first) = f.touching.first() {
        let pair = |[a, b]: &[String; 2]| format!("\"{a}\" and \"{b}\"");
        let named: Vec<String> = f.touching.iter().take(3).map(pair).collect();
        let more = match f.touching.len().saturating_sub(named.len()) {
            0 => String::new(),
            n => format!(" (and {n} more pair{})", if n == 1 { "" } else { "s" }),
        };
        let i = Issue::info(
            NodePath::new(&["solids", &first[0]]),
            format!("solids {}{more} have no contact of their own: where they touch, heat crosses as if they were one piece, with no step in the temperature. That is right for parts that are soldered, welded or cast together; pressed or glued parts are hotter behind the joint", named.join(", ")),
        )
        .rule("bp.cht.perfect_contact")
        .hint("Give the two a contact (solid.contact, or Contact with other solids in the solid's panel): a resistance, 5e-6 to 5e-4 m²·K/W for most joints, or a layer of paste or glue by its thickness and conductivity.");
        v.push(match &f.touching[..] {
            [one] => i.fix("They are one piece", "solid.contact", json!({"solids": one, "contact": {"type": "perfect"}})),
            _ => i,
        });
    }
    let coupled: Vec<&SolidFacts> = f.solids.iter().filter(|s| s.coupled).collect();
    let Some(p) = &f.physics else { return };
    // the interface heat from the thermal wall law
    if let Some(first) = coupled.first() {
        let node = NodePath::new(&["solids", &first.name]);
        let names = coupled.iter().map(|s| format!("\"{}\"", s.name)).collect::<Vec<_>>().join(", ");
        if p.turbulence.is_rans() && p.wall_treatment == WallTreatment::WallFunctions {
            v.push(
                Issue::warning(node.clone(), format!("solids {names} exchange heat with the fluid, but the walls use wall functions: the heat through them comes from a wall law, and the solids' temperatures follow its error; resolve the wall (all y+ with y+ ≈ 1)"))
                    .rule("bp.cht.interface_wall_law")
                    .fix("Use all y+", "physics.set", json!({"name": p.name, "wall_treatment": WallTreatment::AllYPlus.id()})),
            );
        } else if let Some(y) = f.run.as_ref().and_then(|r| r.wall_y_plus.as_ref()).filter(|y| p.turbulence.is_rans() && y.median > 5.0) {
            v.push(
                Issue::info(
                    node.clone(),
                    format!("solids {names} exchange heat with the fluid, and the first cells on the walls sit at y+ {} (median): the heat through the interface comes from the thermal wall law there; for heat transfer numbers make the first prism layer thinner (y+ ≈ 1)", short(y.median)),
                )
                .rule("bp.cht.interface_wall_law"),
            );
        }
    }
    // a transient run against the solids' heating time
    if p.time == Time::Transient {
        let run = match (&f.flow, f.time.flow_throughs) {
            (Some(fl), Some(n)) if fl.speed > 0.0 => Some(n * fl.body() / fl.speed),
            _ => None,
        };
        let slowest = f
            .solids
            .iter()
            .filter(|s| !s.thin_wall)
            .filter_map(|s| {
                let l = s.length?;
                let through = l * l / s.diffusivity().max(1e-300);
                let follow = s.h.map_or(0.0, |h| s.density * s.specific_heat * l / h.max(1e-300));
                Some((s, through.max(follow)))
            })
            .max_by(|a, b| a.1.total_cmp(&b.1));
        if let (Some(run), Some((s, tau))) = (run, slowest) {
            if tau > 10.0 * run {
                v.push(
                    Issue::warning(
                        physics_node(&p.name),
                        format!(
                            "solid \"{}\" takes about {} to heat through and follow the flow, the run covers about {}: it ends with the solid still near its starting temperature; for the settled state run steady",
                            s.name,
                            duration(tau),
                            duration(run)
                        ),
                    )
                    .rule("bp.cht.time_scales")
                    .fix("Run steady", "physics.set", json!({"name": p.name, "time": "steady"})),
                );
            }
        }
    }
}

/// How much cooler a part that makes heat would be if it radiated as a black surface, where that is 5 K or more and a tenth of how
/// far it is over the gas.
fn radiation_left_out(f: &Facts, s: &SolidFacts) -> Option<(Severity, String)> {
    let r = s.radiating.as_ref()?;
    // how hot a steady run has it, and what the gas takes of its surface: by the run where it is one part at one temperature
    // (a small Biot number), else as a flow along a plate of its length does
    let ran = f.run.as_ref().filter(|x| x.finished && x.steady).and_then(|x| x.settled.iter().find(|q| Some(&q.report) == r.report.as_ref())).map(|q| q.mean);
    let ran = ran.filter(|t| *t > r.gas);
    let by_the_run = ran.filter(|_| r.alone).map(|t| r.flux / (t - r.gas)).filter(|h| s.length.is_some_and(|l| h * l < 0.1 * s.conductivity));
    let h = by_the_run.or(s.h).filter(|h| *h > 0.0)?;
    let surface = r.gas + r.flux / h;
    let cooler = surface - if_it_radiated(surface, r.gas, h, r.open);
    // (among several parts the one that makes the heat is hotter than the surface they have together)
    let hot = ran.or(r.alone.then_some(surface))?;
    let share = cooler / (hot - r.gas);
    (cooler >= 5.0 && share >= 0.1).then(|| {
        let has = if ran.is_some() { format!("the run has solid \"{}\" at {:.0}", s.name, In(hot, "K")) } else { format!("the flow alone would leave solid \"{}\" at about {:.0}", s.name, In(hot, "K")) };
        let text = format!(
            "{has}, but it also radiates, and a run does not take that heat from a solid yet: with a black surface it would be at about {:.0}. Paint, most plastics and anodised aluminium are nearly black; bare metal radiates little and stays near the {}",
            In(hot - cooler, "K"),
            if ran.is_some() { "run's temperature" } else { "first temperature" }
        );
        (if share >= 0.25 { Severity::Warning } else { Severity::Info }, text)
    })
}

/// The temperature, K, of a surface that the gas alone leaves at `hot`, when it radiates as a black one to surroundings as warm as
/// the gas: its heat h (hot − gas) is then h (T − gas) + open σ (T⁴ − gas⁴).
fn if_it_radiated(hot: f64, gas: f64, h: f64, open: f64) -> f64 {
    let (mut lo, mut hi) = (gas, hot);
    for _ in 0..50 {
        let t = 0.5 * (lo + hi);
        let away = h * (t - gas) + open * fluidcraft_case::radiation::STEFAN_BOLTZMANN * (t.powi(4) - gas.powi(4));
        *(if away < h * (hot - gas) { &mut lo } else { &mut hi }) = t;
    }
    lo
}

/// About how long `t` seconds are, in the unit that reads best and in two digits.
fn duration(t: f64) -> String {
    let (x, unit) = if t < 120.0 {
        (t, "s")
    } else if t < 7200.0 {
        (t / 60.0, "min")
    } else {
        (t / 3600.0, "h")
    };
    if x >= 10.0 || x <= 0.0 {
        return format!("{x:.0} {unit}");
    }
    let digits = 10f64.powf(1.0 - x.log10().floor());
    format!("{} {unit}", (x * digits).round() / digits)
}

fn species(f: &Facts, v: &mut Vec<Issue>) {
    use fluidcraft_case::species::DensityModel;
    let Some(s) = &f.species else { return };
    let node = NodePath::new(&["physics", &s.physics, "species"]);
    let dnode = NodePath::new(&["physics", &s.physics, "density"]);
    let lattice = f.solver == SolverKind::Lbm;
    let variable = json!({"physics": s.physics, "density": DensityModel::ideal_gas()});
    // the source that differs most from the surroundings
    let most = s.source_densities.iter().max_by(|a, b| (a.1 - 1.0).abs().total_cmp(&(b.1 - 1.0).abs()));
    if let Some((gas, r)) = most {
        let d = (r - 1.0).abs();
        let what = format!("{gas} comes in at {} times the surroundings' density", short(*r));
        match (&s.density, s.g) {
            (DensityModel::Boussinesq, Some(_)) if d > 0.1 => v.push(
                Issue::warning(dnode.clone(), format!("{what}: a density difference of {:.0} %, beyond the Boussinesq approximation's 10 %", d * 100.0))
                    .rule("bp.species.boussinesq_limit")
                    .fix("Use variable density", "density.set", variable.clone()),
            ),
            (DensityModel::Constant, Some(_)) if d > 0.01 => {
                let text = format!("{what}, but the density is constant: the gas neither rises nor sinks");
                if d > 0.1 {
                    v.push(Issue::warning(dnode.clone(), text).rule("bp.species.buoyancy_off").fix("Use variable density", "density.set", variable.clone()));
                } else {
                    v.push(Issue::info(dnode.clone(), text).rule("bp.species.buoyancy_off").fix(
                        "Use Boussinesq density",
                        "density.set",
                        json!({"physics": s.physics, "density": DensityModel::Boussinesq}),
                    ));
                }
            }
            (m, None) if !m.is_constant() && d > 0.01 => {
                v.push(Issue::warning(dnode.clone(), format!("{what}, but gravity is off: it has no weight, so it neither rises nor sinks")).rule("bp.species.gravity_off").fix(
                    "Switch gravity on",
                    "physics.set",
                    json!({"name": s.physics, "gravity": fluidcraft_case::setup::STANDARD_GRAVITY}),
                ))
            }
            _ => {}
        }
        // (the lattice lets an ideal gas be as quick as it is light, down to a quarter of the surroundings' density)
        if lattice && s.g.is_some() && matches!(s.density, DensityModel::IdealGas { .. }) && *r < 0.25 {
            v.push(
                Issue::info(dnode, format!("{what}. The lattice gives it all of its lift, but it is as slow to set in motion there as a gas of a quarter of that density: close to where it comes out it starts a little too slowly"))
                    .rule("bp.species.lattice_inertia"),
            );
        }
    }
    if let Some(m) = s.mixture.as_ref().filter(|m| (s.turbulent || lattice) && !m.components.is_empty() && !(0.2..=1.3).contains(&m.turbulent_schmidt)) {
        let fixed = fluidcraft_case::species::Species { turbulent_schmidt: fluidcraft_case::species::SCHMIDT_T, ..m.clone() };
        v.push(
            Issue::warning(node.clone(), format!("the turbulent Schmidt number is {}, outside the 0.2 to 1.3 that dispersion studies use", short(m.turbulent_schmidt)))
                .rule("bp.species.schmidt")
                .fix("Use 0.7", "species.set", json!({"physics": s.physics, "species": fixed})),
        );
    }
    for r in &s.releases {
        if let Some(h) = r.cell.filter(|h| *h > 0.0) {
            let n = r.size / h;
            if n < 4.0 {
                v.push(
                    Issue::warning(
                        node.child("releases").child(&r.name),
                        format!(
                            "release zone \"{}\" is about {} cells across ({} in {} cells): give it a refinement zone with at least 4 cells across",
                            r.name,
                            short(n),
                            written(r.size, "m", short),
                            written(h, "m", short)
                        ),
                    )
                    .rule("bp.species.release_resolution"),
                );
            }
        }
        if r.duration.is_some() && !s.transient && !lattice {
            v.push(
                Issue::warning(
                    node.child("releases").child(&r.name),
                    format!("release \"{}\" stops after {} s, but the run is steady: it releases all the time", r.name, short(r.duration.unwrap_or(0.0))),
                )
                .rule("bp.species.puff_steady")
                .fix("Make the run transient", "physics.set", json!({"name": s.physics, "time": "transient"})),
            );
        }
    }
    if let (Some(_), Some((gas, r))) = (s.g, s.source_densities.iter().filter(|(_, r)| *r > 1.1).max_by(|a, b| a.1.total_cmp(&b.1))) {
        if !s.density.is_constant() {
            v.push(
                Issue::info(node, format!("{gas} is {} times as dense as the surroundings: it spreads along the ground as a thin layer; give the mesh several cells across the first metre or two above the ground", short(*r)))
                    .rule("bp.species.heavy_gas_ground"),
            );
        }
    }
}

fn inlet(f: &Facts, v: &mut Vec<Issue>) {
    let Some(t) = &f.inlet else { return };
    if f.solver != SolverKind::Fv || !f.physics.as_ref().is_some_and(|p| p.turbulence.is_rans()) {
        return;
    }
    let node = NodePath::new(&["regions", &t.region, &t.boundary]);
    if t.wind {
        // the profile sets the turbulence; the intensity and ratio are not used
        return;
    }
    // (a road that moves with the air belongs to a car, and then the air is still)
    let road = f.rotation.as_ref().is_some_and(|r| r.moving_walls.iter().any(|(region, _, m)| *region == t.region && matches!(m, WallMotion::Slides { .. })));
    if !road && f.domain.as_ref().is_some_and(|d| d.z_min == 0.0) {
        let text = "the wind comes in with the same speed at every height, which is right for a car or a train that drives through still air. A building, a mast or a ship stands in a wind that is slower and more turbulent near the ground or the sea";
        v.push(Issue::info(node.clone(), text).rule("bp.boundary.wind_profile").fix(
            "Use an open-sea wind profile",
            "boundary.wind",
            json!({"region": t.region, "name": t.boundary, "wind": {"reference_height": 10.0, "roughness_length": 0.0002}}),
        ));
    }
    let tnode = format!("regions/{}/{}/turbulence", t.region, t.boundary);
    if t.intensity > 0.05 && t.intensity <= 1.0 {
        let text = format!("the inlet turbulence intensity is {:.0} %; wind tunnels and open air have 0.1–5 %", 100.0 * t.intensity);
        let i = if t.intensity > 0.1 { Issue::warning(node.clone(), text) } else { Issue::info(node.clone(), text) };
        v.push(i.rule("bp.boundary.inlet_turbulence").fix("Use the automatic 1 %", "value.reset", json!({"node": tnode, "field": "intensity"})));
    }
    if t.viscosity_ratio > 100.0 {
        v.push(
            Issue::warning(node, format!("the inlet's eddy-viscosity ratio is {:.0}; above about 100 the free stream itself is viscous enough to thicken the boundary layers", t.viscosity_ratio))
                .rule("bp.boundary.inlet_turbulence")
                .fix("Use the automatic ratio", "value.reset", json!({"node": tnode, "field": "viscosity_ratio"})),
        );
    }
}

/// Largest median wall y+ at which the all-y+ treatment's edge past the log layer is a tip, not a
/// warning (VALIDATION.md: the flat plate is within a few per cent up to y+ 100).
const ALL_Y_PLUS_TIP_MEDIAN: f64 = 100.0;
/// Largest y+ of the wall, as a multiple of the log layer's end, for the same tip.
const ALL_Y_PLUS_TIP_MAX_FACTOR: f64 = 1.5;
/// The y+ where the viscous sublayer ends.
const SUBLAYER: f64 = 5.0;

fn mesh(f: &Facts, v: &mut Vec<Issue>) {
    if let Some(l) = &f.lattice {
        let node = NodePath::new(&["meshes", &l.mesh]);
        let fix = |i: Issue| i.rule("bp.mesh.lattice_resolution").fix("Use the Standard level (32 cells)", "case.level", json!({"level": "standard"}));
        // over a fire in still air nobody asks for the drag, and the cells that its plume needs have a rule of their own
        let forces = !(f.still_air && f.fire.is_some());
        if forces && l.cells_across < 16 {
            v.push(fix(Issue::warning(node, format!("{} cells across the body is too coarse for forces: drag can be off by 5–10 %", l.cells_across))));
        } else if forces && l.cells_across < 32 {
            v.push(fix(Issue::info(node, format!("{} cells across the body gives a rough answer; use 32 or more for numbers", l.cells_across))));
        }
    }
    if let Some(m) = &f.fv_mesh {
        if m.source == FvSource::Block && f.flow.is_some() {
            let text = "a block mesh is the empty box round the part, which is not in it: the flow goes straight through where the part stands, and the forces on it are zero";
            let i = Issue::warning(NodePath::new(&["meshes", &m.mesh]), text).rule("bp.mesh.block_for_body");
            v.push(match &m.automated_alternative {
                Some(a) => i.fix(format!("Use mesh \"{a}\""), "solver.use_mesh", json!({"mesh": a})),
                None => i.hint("add an automated mesh (Meshes > New > Automated mesh) and let the solver use it"),
            });
        }
        if let Some(t) = m.thin.as_ref().filter(|t| t.along_the_flow()) {
            let node = NodePath::new(&["meshes", &m.mesh]);
            let what = format!("the parts are thin for their length, {} on average, and only {:.1} surface cells lie across", metres(t.thickness), t.across);
            v.push(
                match t.draft {
                    true => Issue::info(node, format!("{what} at Draft: the lift comes out too small and the drag far too large")).fix(
                        "Use the Standard level, with cells half as large",
                        "case.level",
                        json!({"level": "standard"}),
                    ),
                    false => {
                        let set = json!({"node": node.0, "field": "surface_size", "value": t.needs});
                        let text =
                            format!("{what}: the lift comes out too small and the drag too large, however well the run settles. Two or three across take more cells and time");
                        Issue::warning(node, text).fix(format!("Make the surface cells {}", metres(t.needs)), "value.set", set)
                    }
                }
                .rule("bp.mesh.thin_part"),
            );
        }
    }
    let (Some(r), Some(p)) = (&f.run, &f.physics) else { return };
    let Some(y) = &r.wall_y_plus else { return };
    if f.solver != SolverKind::Fv || !p.turbulence.is_rans() {
        return;
    }
    let mesh = f.fv_mesh.as_ref().map_or("meshes".to_string(), |m| format!("meshes/{}", m.mesh));
    // prism layers you switched off: `bp.mesh.prism_layers` asks for them back, and is quiet once you
    // have given a reason, so what the wall got without them is for information
    let bare = f.sea.is_none() && f.fv_mesh.as_ref().and_then(|m| m.layers.as_ref()).is_some_and(|l| l.none);
    let told = |mut i: Issue| {
        if bare {
            i.severity = Severity::Info;
        }
        i.rule("bp.mesh.wall_y_plus")
    };
    // the transition model resolves the laminar sublayer: first cells at y+ about 1, at most 2
    let (lo, hi) = if p.turbulence.resolves_transition() { (0.0, 2.0) } else { p.wall_treatment.y_plus_range() };
    let what = format!("wall y+ was {}", y.in_words(2));
    let pct = |x: f64| format!("{:.0} %", 100.0 * x);
    // the density-based solver's k-ω SST has no wall functions, whatever the physics' wall treatment says
    if density_based(f) {
        if y.above > 0.1 {
            let text = format!("{what}: {} of the wall is above y+ 2, and the density-based solver's k-ω SST has no wall functions: it needs the first cells at y+ about 1 to resolve the boundary layer", pct(y.above));
            let i = told(Issue::warning(mesh.as_str(), text));
            v.push(if f.sea.is_some() || bare { i } else { i.hint("make the first prism layer thinner, or grade the wall mesh finer towards the wall") });
        }
        return;
    }
    // the sea mesh of a ship or lifeboat case has no prism layers (`bp.mesh.prism_layers` says so):
    // there is no first layer to change, only what to read from the run
    let layer = |remedy: &'static str| {
        if f.sea.is_some() {
            "the sea mesh puts no prism layers on the hull, so there is no first layer to change; read pressure loads, motions and the wave pattern from this run, not friction"
        } else if bare {
            "the mesh has no prism layers, so these are its surface cells"
        } else {
            remedy
        }
    };
    let set_wall = |i: Issue| i.fix("Use all y+", "physics.set", json!({"name": p.name, "wall_treatment": WallTreatment::AllYPlus.id()}));
    // the elliptic-blending k-ε model runs at low y+ whatever is asked: all y+ is no fix for it
    let set_wall = |i: Issue| match p.turbulence {
        Turbulence::EllipticBlendingKEpsilon if f.sea.is_some() => i.hint("the elliptic-blending k-ε model has no wall law: use k-ω SST with all y+"),
        Turbulence::EllipticBlendingKEpsilon => i.hint("the elliptic-blending k-ε model has no wall law: make the first prism layer thinner, or use k-ω SST with all y+"),
        _ => set_wall(i),
    };
    let issue = match p.wall_treatment {
        WallTreatment::LowYPlus if y.above > 0.1 => Some(set_wall(Issue::warning(
            mesh.as_str(),
            format!("{what}: {} of the wall is above y+ {hi}, too coarse for the low-y+ treatment; {}", pct(y.above), layer("make the first prism layer thinner")),
        ))),
        WallTreatment::WallFunctions if y.below > 0.1 => Some(set_wall(Issue::warning(
            mesh.as_str(),
            format!("{what}: {} of the wall is below y+ {lo}, in the buffer layer where wall functions are inaccurate; {}", pct(y.below), layer("make the first prism layer thicker")),
        ))),
        _ if y.above > 0.1 && p.turbulence.resolves_transition() => Some(Issue::warning(
            mesh.as_str(),
            format!("{what}: {} of the wall is above y+ {hi}; the transition model needs the first cells at y+ about 1 to see the laminar boundary layer; {}", pct(y.above), layer("make the first prism layer thinner")),
        )),
        _ if p.free_surface && p.wall_treatment != WallTreatment::LowYPlus && y.median > crate::wall_layers::SHIP_MAX_Y_PLUS => Some(Issue::warning(
            mesh.as_str(),
            format!("{what}: for a hull in a free surface the ITTC guideline asks for y+ 30–100 on a wall law; {}", layer("make the first prism layer thinner")),
        )),
        // first cells inside the viscous sublayer are a fine layer mesh: there is nothing to make thinner
        _ if p.wall_treatment == WallTreatment::AllYPlus && y.median <= 1.0 && y.max <= SUBLAYER => None,
        // the all-y+ treatment blends into the log law, and VALIDATION.md's flat plate holds it
        // within a few per cent up to y+ 100: a median there with the top edge only a little
        // above the log layer's end (300) is a coarser wall mesh, not an error
        _ if p.wall_treatment == WallTreatment::AllYPlus && f.sea.is_none() && y.median <= ALL_Y_PLUS_TIP_MEDIAN && y.max <= ALL_Y_PLUS_TIP_MAX_FACTOR * hi => Some(Issue::info(
            mesh.as_str(),
            format!(
                "{what}: y+ is in the range the automatic wall treatment handles; results near the walls are less precise than with a fine layer mesh{}",
                if bare { "" } else { ". For friction or heat transfer at the walls, make the first prism layer thinner" }
            ),
        )),
        _ if y.above > 0.1 => Some(Issue::warning(mesh.as_str(), format!("{what}: {} of the wall is above y+ {hi}, beyond the log layer; {}", pct(y.above), layer("make the first prism layer thinner")))),
        _ if p.turbulence == Turbulence::SpalartAllmaras && (3.0..10.0).contains(&y.median) => Some(Issue::info(
            mesh.as_str(),
            format!("{what}: the first cells sit in the buffer layer, where Spalart–Allmaras gives skin friction up to 8 % high; aim for y+ ≤ 2 or ≥ 10"),
        )),
        _ => None,
    };
    v.extend(issue.map(told));
}

fn time(f: &Facts, v: &mut Vec<Issue>) {
    let transient = f.solver == SolverKind::Lbm || f.physics.as_ref().is_some_and(|p| p.time == Time::Transient);
    if !transient {
        return;
    }
    if let (Some(dt), Some(flow), Some(p)) = (f.time.user_dt, &f.flow, &f.physics) {
        let pass = flow.body() / flow.speed.max(1e-12);
        if f.solver == SolverKind::Fv && dt > 0.01 * pass {
            v.push(
                Issue::warning(physics_node(&p.name), format!("the time step {} s is {:.1} % of the {} s the flow takes to pass the body; best practice is at most 1 %", short(dt), 100.0 * dt / pass, short(pass)))
                    .rule("bp.time.step")
                    .fix("Let the solver choose the time step", "value.reset", json!({"node": format!("physics/{}", p.name), "field": "time_step"})),
            );
        }
    }
    if let Some(n) = f.time.flow_throughs {
        if n < 2.0 && !f.physics.as_ref().is_some_and(|p| p.moving_body || p.free_surface) {
            v.push(
                Issue::warning("stopping", format!("the run lasts {n} flow-throughs; the start-up transient needs about 2 to wash out before the forces mean anything"))
                    .rule("bp.time.run_length")
                    .hint("set the flow-through limit under Stopping criteria to 3 or more"),
            );
        }
    }
}

/// Flow-through times of averaging the time statistics want at least.
const AVERAGING_FLOW_THROUGHS: f64 = 5.0;

/// Large-eddy and detached-eddy simulation on the finite-volume solver: the Courant number
/// where the eddies are resolved, the wall resolution and cost of an LES, the DES formulation
/// and its grey area, and how long the time statistics average.
fn scale_resolving(f: &Facts, v: &mut Vec<Issue>) {
    use fluidcraft_case::setup::{DesVariant, ScaleResolving};
    let Some(s) = f.scale_resolving.as_ref().filter(|_| f.solver == SolverKind::Fv) else { return };
    let node = physics_node(&s.physics);
    let (les, des) = (s.turbulence == Turbulence::Les, s.turbulence == Turbulence::Des);
    let sas = s.turbulence == Turbulence::KOmegaSstSas;
    let name = if les { "an LES" } else if sas { "an SST-SAS run" } else { "a DES" };
    let reset_dt = json!({"node": format!("physics/{}", s.physics), "field": "time_step"});
    match &s.courant {
        Some(c) if (les || des || sas) && c.above_one > 0.05 => {
            let text = format!(
                "{:.0} % of the cells where the eddies are resolved had a Courant number above 1 (up to {}) at the end of the run: {name} needs it below 1{}",
                100.0 * c.above_one,
                short(c.max),
                if les {
                    ", best about ½"
                } else if sas {
                    " there, or the time step damps the eddies and the model falls back to unsteady RANS"
                } else {
                    " in its LES region"
                }
            );
            let i = Issue::warning(node.clone(), text).rule("bp.les.courant");
            v.push(match f.time.user_dt {
                Some(_) => i.fix("Let the solver choose the time step", "value.reset", reset_dt.clone()),
                None => i.hint("the flow is faster than the inflow somewhere: set a time step about half the one the run took"),
            });
        }
        None if (les || des || sas) && f.time.user_dt.is_some() => v.push(
            Issue::info(node.clone(), format!("you set the time step of {name}: the automatic one keeps the Courant number at {} in the smallest cells where the eddies are resolved", if les { "½" } else { "1" }))
                .rule("bp.les.courant")
                .fix("Let the solver choose the time step", "value.reset", reset_dt),
        ),
        _ => {}
    }
    if les {
        if let Some(y) = f.run.as_ref().and_then(|r| r.wall_y_plus.as_ref()).filter(|y| y.median > 2.0) {
            v.push(
                Issue::warning(
                    node.clone(),
                    format!(
                        "the first cells by the walls sit at y+ {} (median, up to {}): a wall-resolved LES needs y+ ≈ 1 and cells of 50–150 wall units along the flow and 15–40 across it; with these the wall law takes the eddies next to the wall",
                        short(y.median),
                        short(y.max)
                    ),
                )
                .rule("bp.les.wall_resolution")
                .hint("make the first prism layer thinner and the cells on the surfaces smaller, or use DES, which keeps RANS in the boundary layers")
                .fix("Use DES", "physics.set", set_turbulence(&s.physics, Turbulence::Des)),
            );
        }
        if let Some(re) = f.flow.as_ref().map(|fl| fl.re()).filter(|re| *re >= 1e6) {
            v.push(
                Issue::info(node.clone(), format!("an LES at Reynolds number {}: the cells a wall-resolved LES needs grow about as Re^(13/7), so resolving every boundary layer takes far more than a workstation has", sci(re)))
                    .rule("bp.les.reynolds")
                    .fix("Use DES", "physics.set", set_turbulence(&s.physics, Turbulence::Des)),
            );
        }
    }
    if des {
        if s.settings.des == DesVariant::Des {
            v.push(
                Issue::warning(node.clone(), "the original DES turns attached boundary layers to LES where the cells along the wall are finer than the layer is thick, and they can separate too early (grid-induced separation)")
                    .rule("bp.des.grid_induced_separation")
                    .fix("Use delayed DES (DDES)", "scale_resolving.set", json!({"physics": s.physics, "des": DesVariant::Ddes.id()})),
            );
        }
        v.push(
            Issue::info(node.clone(), "where the flow separates, the shear layer turns from RANS to LES and its eddies take a while to form (the grey area): keep the cells there fine, with sides of about equal length")
                .rule("bp.des.grey_area")
                .hint("check the result on a finer grid in the separated region; DES is most reliable where the flow separates at sharp edges"),
        );
    }
    if sas {
        v.push(
            Issue::info(node.clone(), "SST-SAS resolves eddies only where the flow breaks up into them by itself, as in the wake of a bluff body, a cavity or a jet in crossflow; in attached boundary layers and gently separated flow it stays unsteady RANS and gives what k-ω SST gives, at the cost of a transient run")
                .rule("bp.sas.instability")
                .hint("the field \"SAS source\" shows where the model resolves eddies; where a shear layer should break up and does not, DES switches to LES there by the cell size"),
        );
    }
    // how long the statistics average: the run's length in flow-throughs less their start
    if !s.settings.statistics_on(les || des || sas) {
        return;
    }
    let by_time = s.end_time.zip(s.flow_through).filter(|(_, ft)| *ft > 0.0).map(|(t, ft)| t / ft);
    let run = match (f.time.flow_throughs, by_time) {
        (Some(a), Some(b)) => Some(a.min(b)),
        (a, b) => a.or(b),
    };
    let start = match s.settings.statistics_start() {
        Some(t) => s.flow_through.filter(|ft| *ft > 0.0).map(|ft| t / ft),
        None => Some(ScaleResolving::WASH_OUT_FLOW_THROUGHS),
    };
    let (Some(run), Some(start)) = (run, start) else { return };
    let averaged = run - start;
    // flow-through times to one decimal, without a trailing ".0"
    let n = |x: f64| {
        let t = format!("{x:.1}");
        t.strip_suffix(".0").map(str::to_string).unwrap_or(t)
    };
    if averaged <= 0.0 {
        v.push(
            Issue::warning("stopping", format!("the run ends after {} flow-through times, before its time statistics start (after {}): it gives no mean flow", n(run), n(start)))
                .rule("bp.les.statistics_time")
                .hint(format!("make the run longer under Stopping criteria (to {} flow-throughs or more), or start the statistics earlier", n(start + AVERAGING_FLOW_THROUGHS))),
        );
    } else if averaged < AVERAGING_FLOW_THROUGHS {
        v.push(
            Issue::info("stopping", format!("the time statistics average over {} flow-through times: means need at least about {} to 10, RMS values more", n(averaged), n(AVERAGING_FLOW_THROUGHS)))
                .rule("bp.les.statistics_time")
                .hint(format!("make the run longer under Stopping criteria (to {} flow-throughs or more)", n(start + AVERAGING_FLOW_THROUGHS))),
        );
    }
}

/// A run long enough to lose real work if it dies: estimated at over an hour, or a transient
/// free-surface or moving-body run (they take hours on any useful mesh).
fn long_run(f: &Facts) -> Option<String> {
    if let Some(h) = f.time.expected_hours.filter(|h| *h > 1.0) {
        return Some(format!("this run is expected to take about {}", hours(h)));
    }
    let p = f.physics.as_ref()?;
    (f.solver == SolverKind::Fv && p.time == Time::Transient && (p.free_surface || p.moving_body))
        .then(|| format!("transient {} runs usually take hours", if p.moving_body { "moving-body" } else { "free-surface" }))
}

fn hours(h: f64) -> String {
    if h < 1.5 {
        format!("{:.0} minutes", h * 60.0)
    } else {
        format!("{h:.0} hours")
    }
}

fn autosave(f: &Facts, v: &mut Vec<Issue>) {
    let Some(why) = long_run(f) else { return };
    let off = f.time.autosave_minutes <= 0.0 && f.time.autosave_steps == 0;
    if off {
        v.push(
            Issue::warning("solvers/solver", format!("restart files are off and {why}: if the machine restarts or the run stops, it starts again from the beginning"))
                .rule("bp.time.autosave")
                .fix("Save restart files every 15 minutes", "run.autosave", json!({"every_minutes": 15.0, "keep": 2})),
        );
    } else if f.time.autosave_minutes > 60.0 {
        v.push(
            Issue::info("solvers/solver", format!("restart files are saved only every {:.0} minutes and {why}: a crash can lose up to that much", f.time.autosave_minutes))
                .rule("bp.time.autosave")
                .fix("Save every 15 minutes", "run.autosave", json!({"every_minutes": 15.0})),
        );
    }
}

/// Whether it does not matter to the result that `s` still moves: a small load beside a much
/// larger one, moving by less than a hundredth of that, which no stopping criterion watches and
/// which is not the value the run is made for.
fn hardly_counts(f: &Facts, s: &crate::Settling) -> bool {
    !wanted(f, s) && s.of_largest.is_some_and(|share| share * s.spread.max(s.drift) < 0.01)
}

/// Whether the run is made for `s`: a stopping criterion watches it, or should.
fn wanted(f: &Facts, s: &crate::Settling) -> bool {
    f.stopping.watched.contains(&s.report) || f.stopping.suggest.as_ref().is_some_and(|x| x.0 == s.report)
}

/// What the run in time `r` has the mean of although the mean of `s`, a load beside it, still drifts:
/// the largest load of the case and the drag, each judged by itself. The wake behind a ball swings a few
/// times to either side in a short run, too few for a side force that is nothing in the long run, while
/// the drag stands: its mean has in it already what the swings add. None where one of them is on its way
/// too, or where the run is made for `s`.
fn mean_stands(f: &Facts, r: &crate::RunFacts, s: &crate::Settling) -> Option<String> {
    let beside = |x: &crate::Settling| x.scale.is_some() || x.of_largest.is_some();
    let own: Vec<&crate::Settling> = r.settled.iter().filter(|x| !beside(x) && x.change.is_none()).collect();
    let stands = beside(s) && !wanted(f, s) && !own.is_empty() && own.iter().all(|x| x.trend(false) != Trend::Changing);
    stands.then(|| crate::properties::join(&own.iter().map(|x| x.report.clone()).collect::<Vec<_>>()))
}

/// A load across the flow that swings by less than this share of the case's largest load, from its
/// lowest to its highest, leaves an answer that has settled as it is. What the swing adds to the drag
/// is the same to either side, so it grows with the square of the swing: a cylinder at a Reynolds
/// number of 100 swings by nearly half its drag and has a quarter more of it than in the same flow
/// kept steady (1.33 beside 1.058, Fornberg, J. Fluid Mech. 98, 1980). A fifth stands for about 5 %.
pub const SWINGS_BESIDE_THE_ANSWER: f64 = 0.2;

/// Whether the answer of the steady run `r` stands although `s` swings to its end: all that the
/// stopping criteria watch has settled, `s` is a load that none of them watches, and it swings by
/// little beside the largest one. A run made for temperatures alone has the largest load and the drag
/// beside its answer too.
fn beside_the_answer(f: &Facts, r: &crate::RunFacts, s: &crate::Settling) -> bool {
    let watched = |x: &crate::Settling| f.stopping.watched.contains(&x.report);
    let for_temperatures = || s.change.is_none() && r.settled.iter().filter(|x| watched(x)).all(|x| x.change.is_some());
    let share = if s.scale.is_some() { Some(1.0) } else { s.of_largest.or_else(|| for_temperatures().then_some(1.0)) };
    let of_load = share.map(|share| share * s.spread);
    let swings = s.own_trend(true) != Trend::Settled && s.sways();
    swings && !watched(s) && of_load.is_some_and(|x| x < SWINGS_BESIDE_THE_ANSWER) && answer(f, r).is_some()
}

/// What the stopping criteria watch, when all of it has settled in the steady run `r`.
fn answer(f: &Facts, r: &crate::RunFacts) -> Option<String> {
    let watched: Vec<&crate::Settling> = r.settled.iter().filter(|s| f.stopping.watched.contains(&s.report)).collect();
    let names: Vec<String> = watched.iter().map(|s| s.report.clone()).collect();
    (!watched.is_empty() && watched.iter().all(|s| s.trend(true) == Trend::Settled)).then(|| crate::properties::join(&names))
}

/// How much `s` swings, in words: a force about zero against the case's largest load, not its own mean.
fn swings_by(s: &crate::Settling) -> String {
    match (&s.scale, s.change) {
        (Some((load, _)), _) => format!("{:.0} % of \"{load}\"", 100.0 * s.spread),
        (None, Some(_)) => s.moves_by(s.spread),
        (None, None) => format!("{:.0} %", 100.0 * s.spread),
    }
}

fn convergence(f: &Facts, v: &mut Vec<Issue>) {
    let steady_fv = f.solver == SolverKind::Fv && f.physics.as_ref().is_some_and(|p| p.time == Time::Steady && !p.free_surface);
    if steady_fv && f.stopping.watched.is_empty() {
        let i = Issue::info("stopping", "no stopping criterion watches the answer: the run stops at its residual limit or maximum steps whether or not the answer has settled")
            .rule("bp.convergence.criterion");
        v.push(match &f.stopping.suggest {
            Some((report, params)) => i.fix(format!("Stop when \"{report}\" settles"), "stopping.add", params.clone()),
            None => i,
        });
    }
    let Some(r) = &f.run else { return };
    // every time step ended at its most inner iterations, its residuals still above the limit
    if let (Some((at_max, steps)), None) = (r.inner_at_max, &r.failed) {
        if steps >= 5 && at_max == steps {
            let i = Issue::warning(
                "stopping",
                format!("every time step of the run ({steps}) took the most inner iterations it may and ended with its residuals above the inner limit: the time step is probably too large for the flow to settle within each step"),
            )
            .rule("bp.convergence.inner_iterations")
            .hint("a smaller time step (physics > Time step), time steps that adapt to the Courant number, or more inner iterations (stopping criterion Maximum inner iterations)");
            v.push(match &f.physics {
                Some(p) => i.fix("Adapt the time step to the Courant number", "value.set", json!({"node": format!("physics/{}", p.name), "field": "time_stepping", "value": "adaptive"})),
                None => i,
            });
        }
    }
    if let Some(e) = &r.failed {
        v.push(
            Issue::warning("solvers/solver", format!("the last run failed: {e}"))
                .rule("bp.convergence.run_failed")
                .hint("try the Draft level first to check the setup, a smaller time step, or look at the mesh quality"),
        );
        return;
    }
    if !r.finished {
        return;
    }
    // the solver itself found that its solution cannot be: that comes before how still it stands
    if let Some(e) = &r.energy_spot {
        let (what, hint) = match (e.cells, e.gained) {
            (0, Some(g)) => (
                format!("the flow leaves with more energy than it came in with, by {:.0} % of what drives it", 100.0 * g),
                "give the mesh one size of cells across the flow: the same Base size and Surface size, or both left to FluidCraft. If the answer still moves, let the run go on first",
            ),
            (n, _) => {
                let like = if n > 1 { format!(" ({n} cells like it)") } else { String::new() };
                let (near, speed) = (crate::courant::place(Some(e.at)), written(e.speed, "m/s", crate::courant::short));
                (
                    format!("the flow is wrong{near}: it moves at {speed} there and holds {:.0} times more energy than what drives it{like}", e.times),
                    if r.draft {
                        "run at Standard: its cells are half the size"
                    } else {
                        "make the cells finer there (a refinement box), or run at a finer fidelity. If the answer still moves, let the run go on first"
                    },
                )
            }
        };
        let text = format!("{what}. No steady flow gains energy on its way, so the answer cannot be used");
        v.push(Issue::warning("solvers/solver", text).rule("bp.convergence.energy").hint(hint));
    }
    let unsteady = v.iter().any(|i| i.rule == "bp.physics.unsteady_flow");
    let beside = |s: &crate::Settling| r.steady && beside_the_answer(f, r, s);
    let settled = r.settled.iter().all(|s| s.trend(r.steady) == Trend::Settled || hardly_counts(f, s) || beside(s)) && !r.settled.is_empty();
    if r.steady {
        if let Some((eq, orders)) = &r.residual_drop {
            if *orders < 3.0 && !unsteady {
                let text = format!("the {eq} residual fell only {orders:.1} orders of magnitude (best practice: at least 3)");
                v.push(if settled {
                    // (inside a pipe nobody asks for forces, nor of a part whose temperature is the answer)
                    let answer = f.passage.is_some() || r.settled.iter().any(beside) || r.settled.iter().all(|s| s.change.is_some());
                    let flat = if answer { "the answer has settled" } else { "the forces are flat" };
                    Issue::info("plots", format!("{text}, but {flat}")).rule("bp.convergence.residuals")
                } else if r.draft {
                    // more iterations on its coarse mesh make no result to use: Standard does
                    let why = if answer(f, r).is_some() { "a Draft stops as soon as its answer has roughly settled" } else { "this Draft ended before its answer had settled" };
                    Issue::info("plots", format!("{text}: {why}")).rule("bp.convergence.residuals")
                } else {
                    Issue::warning("plots", text).rule("bp.convergence.residuals").hint("run more iterations, or check the mesh quality where the residuals stay high")
                });
            }
        }
    }
    if unsteady {
        return;
    }
    // the drag stands still, but the rest of the force does not: told once, unless a report of its own tells it
    let load = |s: &crate::Settling| s.scale.is_some() || s.of_largest.is_some();
    let mut told = r.settled.iter().any(|s| load(s) && s.own_trend(true) == Trend::Changing && !hardly_counts(f, s));
    for s in &r.settled {
        let node = NodePath::new(&["reports", &s.report]);
        if let Some(rest) = s.rest_in_words().filter(|_| s.own_trend(r.steady) == Trend::Settled) {
            if !std::mem::replace(&mut told, true) {
                let text = format!("{} stands still, but {rest} over {}: the flow is still on its way, and may take it along", s.report, crate::judged_over(s.over));
                v.push(if r.draft {
                    Issue::info(node, text).rule("bp.convergence.settled").hint("a Draft is a quick look: run at Standard for a result to use")
                } else {
                    Issue::warning(node, text).rule("bp.convergence.settled").hint("run more iterations, until the whole force stands still")
                });
            }
            continue;
        }
        // a mean about zero is judged against the case's largest load: say so, and by what
        let of = match &s.scale {
            Some((load, size)) => format!(" (its mean {} is about zero beside \"{load}\", {}, so the share is of that)", short(s.mean), short(*size)),
            None => String::new(),
        };
        let trend = s.trend(r.steady);
        if hardly_counts(f, s) {
            if trend == Trend::Changing || (r.steady && trend == Trend::Swings) {
                let moves = 100.0 * s.spread.max(s.drift);
                let of_load = match moves * s.of_largest.unwrap_or(1.0) {
                    x if x < 0.1 => "less than 0.1 %".to_string(),
                    x => format!("only {x:.1} %"),
                };
                let text = format!("{} still moves by {moves:.1} % over {}, but that is {of_load} of the case's largest load", s.report, crate::judged_over(s.over));
                v.push(Issue::info(node, text).rule("bp.convergence.settled"));
            }
        } else if beside(s) {
            let of_what = answer(f, r).unwrap_or_default();
            // (the lift of what is much alike above and below is next to nothing, and swings by more than itself)
            let small = s.of_largest.filter(|share| *share < 0.1).map_or(String::new(), |share| format!(", {:.1} % of the case's largest load,", 100.0 * share * s.spread));
            v.push(
                Issue::info(node, format!("{} keeps swinging by {}{small} at the end of the steady run, but the answer has settled ({of_what})", s.report, swings_by(s)))
                    .rule("bp.convergence.settled")
                    .hint("if you need this load too, make the run transient and average it over several swings"),
            );
        } else if r.steady && trend != Trend::Settled {
            // a temperature is judged by how far it has gone, not by its value
            let flat = s.change.map_or("1 %".to_string(), |c| format!("{}, 1 % of how far it has gone", crate::kelvin(0.01 * c)));
            let (moves, over) = (s.moves_by(s.spread.max(s.drift)), crate::judged_over(s.over));
            let text = format!("{}{of} still moves by {moves} over {over}; a converged steady run ends flat (within {flat})", s.report);
            v.push(if r.draft {
                Issue::info(node, text).rule("bp.convergence.settled").hint("a Draft is a quick look: run at Standard for a result to use")
            } else {
                Issue::warning(node, text).rule("bp.convergence.settled").hint("run more iterations, or add a stopping criterion that waits for it to settle")
            });
        } else if !r.steady && trend == Trend::Changing && s.change.is_none() {
            // (a temperature that rises through a run in time is most often what the run is for)
            let text = format!("the mean of {}{of} still drifts by {:.1} % over the last fifth of the run", s.report, 100.0 * s.drift);
            let issue = match mean_stands(f, r, s) {
                Some(answer) => Issue::info(node, format!("{text}, but that of the answer stays ({answer})"))
                    .hint("run longer if you need this load too: it takes more swings to find its mean"),
                None => Issue::warning(node, format!("{text}: run longer before averaging")),
            };
            v.push(issue.rule("bp.convergence.settled"));
        }
    }
}

/// A finished run of an earlier setup: its checks are left out, and the case says why, so that
/// a case that changed since its run is not taken for one that was never run, or for a checked one.
fn run_outdated(f: &Facts, v: &mut Vec<Issue>) {
    let Some(x) = &f.stale_run else { return };
    let what = match x.changed.as_slice() {
        [] => "the setup".to_string(),
        [one] => one.clone(),
        [init @ .., last] => format!("{} and {last}", init.join(", ")),
    };
    v.push(
        Issue::info("solvers/solver", format!("the case changed since run {} ({what}): its checks (residuals, settled forces, wall y+) are not shown; run it again to check the result", x.run))
            .rule("bp.convergence.run_outdated")
            .hint("changing only the stopping criteria does not count: run.more goes on with new ones, and the run's checks stay"),
    );
}

fn verification(f: &Facts, v: &mut Vec<Issue>) {
    let Some(r) = &f.run else { return };
    if !r.finished || r.failed.is_some() || f.study.uncertainty {
        return;
    }
    let text = format!("the result has no numerical uncertainty yet: for numbers to hand over, {}", f.study.next());
    v.push(
        Issue::info("study", text)
            .rule("bp.verification.grid_study")
            .hint("the box above the tree, uncertainty.estimate and report.html then say how far a finer mesh may still move the result"),
    );
}

pub(crate) fn sci(x: f64) -> String {
    if x >= 1e4 {
        let e = x.log10().floor();
        format!("{:.1}·10^{}", x / 10f64.powf(e), e as i32)
    } else {
        format!("{x:.0}")
    }
}

/// A number to read: 12.50, and a small one in the digits that count, as 0.05 or 1.20e-5.
pub(crate) fn short(x: f64) -> String {
    if x.abs() >= 0.1 {
        format!("{x:.2}")
    } else {
        crate::courant::short(x)
    }
}

/// A structure coupled to the flow: explicit coupling of a light structure, the time step against
/// its natural period, how far the latest run took the morphing, and whether its coupling
/// converged.
fn fsi(f: &Facts, v: &mut Vec<Issue>) {
    let Some(x) = &f.fsi else { return };
    let c = &x.coupling;
    let node = NodePath::new(&["fsi", &c.name]);
    let set = |change: fluidcraft_case::fsi::FsiCoupling| json!({ "fsi": change });
    if x.transient && c.coupling == fluidcraft_case::fsi::CouplingScheme::Explicit {
        let implicit = set(fluidcraft_case::fsi::FsiCoupling { coupling: fluidcraft_case::fsi::CouplingScheme::Implicit, ..c.clone() });
        match x.added_mass_ratio {
            Some(r) if r >= 0.3 => v.push(
                Issue::warning(node.clone(), format!("the fluid this structure moves weighs about {} times the structure (added mass): one exchange per step is unstable whatever the time step", short(r)))
                    .rule("bp.fsi.added_mass_explicit")
                    .fix("Iterate every step (implicit)", "fsi.set", implicit),
            ),
            Some(_) => {}
            None => v.push(
                Issue::info(node.clone(), "explicit coupling is stable only for structures much heavier than the fluid they move (steel in air); for a light structure or one in water, iterate every step")
                    .rule("bp.fsi.added_mass_explicit")
                    .fix("Iterate every step (implicit)", "fsi.set", implicit),
            ),
        }
    }
    if let (true, Some(dt), Some(fr)) = (x.transient, x.dt, x.frequency.filter(|f| *f > 0.0)) {
        let steps = 1.0 / (fr * dt);
        if steps < 20.0 {
            let better = 1.0 / (40.0 * fr);
            v.push(
                Issue::warning(
                    NodePath::new(&["physics", &x.physics]),
                    format!("the time step {} s resolves the structure's first natural period ({} s, {} Hz) with only {:.0} steps; best practice is 20 to 50", short(dt), short(1.0 / fr), short(fr), steps),
                )
                .rule("bp.fsi.steps_per_period")
                .fix(format!("Use {} s (40 steps per period)", short(better)), "value.set", json!({"node": format!("physics/{}", x.physics), "field": "time_step", "value": better})),
            );
        }
    }
    let record = x.record.as_ref();
    let squeezed = record.filter(|r| r.min_volume_ratio < 0.3).map(|r| format!("in the latest run morphing squeezed cells to {:.0} % of their volume as built", 100.0 * r.min_volume_ratio));
    if let Some(how) = if x.folded { Some("the latest run stopped because morphing folded a cell".to_string()) } else { squeezed } {
        v.push(
            Issue::warning(node.clone(), format!("{how}: the structure moves about as far as morphing this mesh can follow"))
                .rule("bp.fsi.morphing_limit")
                .hint("widen the morphing radius, make the cells near the structure finer, or for larger motion use an overset mesh or remesh"),
        );
    }
    if let Some(r) = record.filter(|r| r.unconverged > 0 && x.transient) {
        let mut i = Issue::warning(node, format!("{} of {} time steps ended at the coupling iteration limit ({}) before loads and motion agreed", r.unconverged, r.steps, c.max_iterations)).rule("bp.fsi.coupling_unconverged");
        i = if c.acceleration != fluidcraft_case::fsi::Acceleration::IqnIls {
            i.fix("Use IQN-ILS", "fsi.set", set(fluidcraft_case::fsi::FsiCoupling { acceleration: fluidcraft_case::fsi::Acceleration::IqnIls, ..c.clone() }))
        } else {
            i.fix("Allow twice the coupling iterations", "fsi.set", set(fluidcraft_case::fsi::FsiCoupling { max_iterations: 2 * c.max_iterations.max(1), ..c.clone() }))
        };
        v.push(i);
    }
}
