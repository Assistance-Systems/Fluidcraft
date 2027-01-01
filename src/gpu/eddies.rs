// SPDX-License-Identifier: AGPL-3.0-or-later
//! The mean of the strain on the graphics card, where the turbulence model counts the strain by what it has more than that
//! ([`crate::solver::eddies`]).

/// What the kernels that couple two grid levels read and write of it, and the same without it. A kernel is bound to every buffer that
/// its text names, also behind a condition that never holds: so without it the text has none of them.
pub(super) fn refine_source(steady: bool) -> &'static str {
    if steady {
        concat!(include_str!("../refine_eddies.wgsl"), "\n")
    } else {
        "const STEADY: bool = false;\n\
         fn parent_steady(cell: u32) -> real { return 0.0; }\n\
         fn child_steady(cell: u32) -> real { return 0.0; }\n\
         fn set_child_steady(cell: u32, size: real) {}\n\n"
    }
}
