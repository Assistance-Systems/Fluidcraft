// SPDX-License-Identifier: AGPL-3.0-or-later
//! Help texts for overset: glossary entries and field help, in plain words, with the names
//! other programs use (shown in tooltips and found by search).
//!
//! Studio and the command layer render these; nothing here depends on a GUI.

/// One glossary entry.
#[derive(Clone, Copy, Debug)]
pub struct Term {
    /// The word FluidCraft shows.
    pub term: &'static str,
    /// What STAR-CCM+, Fluent and others call it, for search and tooltips.
    pub synonyms: &'static [&'static str],
    /// One or two sentences.
    pub text: &'static str,
}

pub const GLOSSARY: &[Term] = &[
    Term {
        term: "Overset mesh",
        synonyms: &["chimera", "overset grid", "overlapping grids", "STAR-CCM+ overset", "Fluent overset"],
        text: "A body gets its own mesh that moves with it, laid on top of a fixed background mesh. Where the two overlap, \
               each mesh takes values from the other, so the body can move freely without the mesh being stretched or remade.",
    },
    Term {
        term: "Background mesh",
        synonyms: &["background region", "background grid"],
        text: "The fixed mesh that fills the whole domain. Body meshes are placed on top of it and cut out the part they cover.",
    },
    Term {
        term: "Body mesh",
        synonyms: &["overset region", "component grid", "near-body grid"],
        text: "The mesh around a body, with prism layers at the wall. Its outer edge is the overset boundary, where it hands over to the background.",
    },
    Term {
        term: "Interpolated cell",
        synonyms: &["fringe cell", "acceptor cell", "receptor cell"],
        text: "A cell at the edge of the region a mesh is responsible for. It is not solved; it takes its values from donor cells of the other mesh. Shown in orange.",
    },
    Term {
        term: "Cut-out cell",
        synonyms: &["hole cell", "inactive cell", "blanked cell"],
        text: "A background cell inside the body, or covered by the body mesh close to the body. It is not solved and not drawn. Shown in grey in the overlap view.",
    },
    Term { term: "Donor cell", synonyms: &["donor"], text: "A solved cell on the other mesh that an interpolated cell takes its value from (together with the cells around it)." },
    Term {
        term: "Orphan cell",
        synonyms: &["orphan"],
        text: "An interpolated cell that found no donor, usually because the body mesh sticks out of the background or the meshes overlap too little. \
               The case cannot run until there are none. Shown in red.",
    },
    Term {
        term: "Overlap",
        synonyms: &["overlap width", "hole cutting depth"],
        text: "How far the body mesh and the background are both solved, in cell layers of the body mesh. FluidCraft picks the smallest overlap that gives \
               every interpolated cell a solved donor, plus one layer of margin; you can set it yourself.",
    },
    Term {
        term: "Waterline band",
        synonyms: &["free-surface refinement", "free surface zone"],
        text: "The band around the calm water surface (plus the expected wave or motion amplitude). Where a body mesh crosses it, the background must be \
               refined close to the body mesh's cell size (within a factor 2, or what the sea mesh plan sets) and grow gradually outwards, and the two hand-overs must be at least 4 cells \
               apart; the overset check warns where this is not the case.",
    },
];

/// Field help for the overset settings: (field, unit, help).
pub const FIELDS: &[(&str, &str, &str)] = &[
    (
        "Overlap",
        "cell layers",
        "How many layers of the body mesh, counted from its outer edge, are shared with the background. Automatic by default; more overlap is more robust but costs cells.",
    ),
    ("Interpolated layers", "cell layers", "Layers of interpolated cells at each hand-over. Two (the default) keep second-order accuracy; one is cheaper but less accurate."),
    ("Waterline band", "m", "Calm water level and half-width of the band around it, for the waterline checks. Set it from the case's water level and the wave height."),
    ("Interpolation", "", "Quadratic (default, keeps the solution second order), linear, or inverse distance (bounded, first order; for very distorted meshes)."),
];

/// Commands the overset feature adds to the command palette: (command id, label).
pub const COMMANDS: &[(&str, &str)] = &[
    ("overset.check", "Check overlap of overset meshes"),
    ("overset.show_cell_types", "Show solved, interpolated and cut-out cells"),
    ("overset.set_overlap", "Set the overset overlap"),
];
