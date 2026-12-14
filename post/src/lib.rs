// SPDX-License-Identifier: AGPL-3.0-or-later
//! Post-processing for FluidCraft, the same for every solver.
//!
//! | Module | What it does |
//! |---|---|
//! | [`data`] | [`FieldSet`]: an owned snapshot of a solution (zones with their cells, mask and fields), taken from any `FieldSource` |
//! | [`derived`] | built-in derived fields: vorticity, Q-criterion, λ2, velocity gradient, pressure coefficient, ... |
//! | [`expr`] | field functions: expressions such as `mag($Velocity) / 10` evaluated per cell |
//! | [`grad`] | cell gradients: central differences on lattices, least squares on polyhedral meshes |
//! | [`interp`] | values at cell corners and at any point; locating points in cells |
//! | [`colormap`] | colour maps and colour-bar ticks |
//! | [`section`], [`surface`], [`iso`], [`threshold`], [`stream`], [`glyph`], [`probe`] | the shapes displayers draw, and probes |
//! | [`pick`] | which triangle a ray from the eye meets first: a bounding volume hierarchy for clicks and hovers in 3D views |
//! | [`highlight`] | what is selected drawn over a scene in the pick colour: its surfaces tinted see-through and outlined |
//! | [`parts`] | derived parts: planes, isosurfaces, thresholds, spheres, boxes, cylinders, surfaces from files, lines and points that any displayer draws on |
//! | [`surfstream`] | streamlines along surfaces ("Constrained streamlines") |
//! | [`tracks`] | the paths of a run's particles and the parcels in the flow ("Particle tracks") |
//! | [`geom`] | small vector helpers, zone frames, marching tetrahedra and vertex welding the shapes share |
//! | [`scene`] | a `FieldScene` + a `FieldSet` → a [`Drawing`] |
//! | [`prim`] | [`Drawing`]: triangles and lines with a colour-scale coordinate per vertex, ready for a renderer |
//! | [`camera`] | [`Camera`]: view presets, framing, view and projection matrices, orbit / zoom / pan |
//! | [`raster`] | [`render`]: a [`Drawing`] to an [`Image`] (PNG) on the CPU, with colour bars, axes, title and notes |
//! | [`model`] | 3D models from files (OBJ with materials, STL) drawn for show only |
//! | [`font`] | the bitmap font for text in pictures |
//! | [`blender`] | a scene over a run's saved time steps, written for Blender: meshes per frame, materials, camera, colour bars |
//! | [`io`] | post files: a [`FieldSet`] per time step on disk (`<run>/post/<step>.fcpf`), the solution history |
//!
//! Nothing here depends on a GUI or a GPU: Studio draws a [`Drawing`] on the GPU, the command layer can
//! rasterise one to PNG for agents and reports.

pub mod blender;
pub mod camera;
pub mod cellfill;
pub mod colormap;
pub mod data;
pub mod derived;
pub mod expr;
pub mod font;
pub mod geom;
pub mod glyph;
pub mod grad;
pub mod highlight;
pub mod interp;
pub mod io;
pub mod iso;
pub mod live;
pub mod model;
pub mod parts;
pub mod pick;
pub mod prim;
pub mod probe;
pub mod raster;
pub mod scene;
pub mod section;
pub mod stream;
pub mod surface;
pub mod surfstream;
pub mod threshold;
pub mod tracks;
pub mod transform;
pub mod volume;

pub use camera::Camera;
pub use data::{Field, FieldKind, FieldSet, Reference, Values, Zone, ZoneMesh};
pub use derived::{Evaluator, FieldInfo, Origin};
pub use expr::{ExprError, Expression};
pub use prim::{Drawing, LineSet, Primitive, Scale, TriSurface};
pub use raster::{overlay_only, pixel_of, pixel_ray, render, render_view, scene_area, view_camera, Image, RenderOptions};
