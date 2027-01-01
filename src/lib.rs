//! FluidCraft — a virtual wind tunnel built on the lattice Boltzmann method.
//!
//! * `lattice`  – D3Q19 velocity set and equilibrium
//! * `geometry` – grid, analytic shapes and triangle meshes (voxelisation + exact wall distances)
//! * `stl`      – STL reading/writing and icosphere generation
//! * `solver`   – the LBM solver (TRT collision, interpolated bounce-back, momentum exchange)
//! * `gpu`      – the same solver as a wgpu compute shader (feature `gpu`)
//! * `output`   – PNG slices and VTK export for ParaView
//! * `validate` – benchmark cases with published reference values
//! * `tunnel`   – run an arbitrary STL part in a virtual wind tunnel
//! * `case`     – a case as named objects: meshes, solver, stopping criteria, reports, plots, scenes
//! * `reference` – reference area and length of coefficients, one rule for every solver; frontal areas
//! * `reports`  – surface statistics and the other reports computed beyond forces and probes
//! * `parts`    – solid parts: parametric SolidCraft designs, triangle and STEP files, simple shapes
//! * `threemf`  – 3MF reading and writing, with SolidCraft's CAD face tags
//! * `solidcraft` – rebuilding SolidCraft designs with new parameter values
//! * `study`    – parameter studies over part values
//! * `meshview` – what a mesh looks like on screen (sections, surfaces), for any solver
//! * `preflight` – what a run will cost (grid, memory, device, time) and the fidelity levels
//! * `process`  – child processes started without a console window on Windows

pub mod bindings;
pub mod buildings;
pub mod carried;
pub mod case;
pub mod geometry;
pub mod help;
#[cfg(feature = "gpu")]
pub mod gpu;
#[cfg(feature = "gpu")]
pub mod gpu_refine;
mod gusts;
pub mod inflow;
pub mod inside;
pub mod lattice;
pub mod lbm;
pub mod linear_solver;
pub mod meshview;
pub mod model;
pub mod moving;
pub mod output;
pub mod mean_wind;
pub mod parts;
pub mod surfaceops;
pub mod refine;
pub mod preflight;
pub mod process;
pub mod reference;
pub mod reports;
pub mod sim;
pub mod site;
pub mod solidcraft;
pub mod solver;
pub mod stl;
pub mod study;
pub mod threemf;
pub mod tunnel;
pub mod turntable;
pub mod wind_comfort;
pub mod wind_site;
pub mod zones;
pub mod validate;
