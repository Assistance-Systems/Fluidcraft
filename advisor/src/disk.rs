// SPDX-License-Identifier: AGPL-3.0-or-later
//! The rules for propeller disks and fans (`bp.disk.*`): the cells an automated mesh or a lattice
//! gives them, a propeller's advance ratio against its open-water curve, and a braking disk's load
//! against momentum theory. The solver checks the mesh it gets when it builds a disk.

use crate::{DiskFacts, Facts, SolverKind};
use fluidcraft_case::units::In;
use fluidcraft_case::zones::{CELLS_ALONG_RADIUS, CELLS_THROUGH_THICKNESS, FEW_CELLS};
use fluidcraft_case::{Issue, NodePath};
use std::f64::consts::PI;

pub(crate) fn disks(f: &Facts, v: &mut Vec<Issue>) {
    for d in &f.disks {
        let node = NodePath::new(&["regions", &d.region, "zones", &d.zone]);
        let what = if d.fan { format!("fan \"{}\"", d.zone) } else { format!("propeller disk \"{}\"", d.zone) };
        if f.solver == SolverKind::Lbm {
            lattice_cells(d, &node, &what, v);
        } else {
            cells(d, &node, &what, v);
        }
        advance_ratio(d, &node, &what, v);
        momentum_theory(d, &node, &what, v);
    }
}

/// The cells of an automated mesh in the disk: along its radius, through its thickness, in all.
fn cells(d: &DiskFacts, node: &NodePath, what: &str, v: &mut Vec<Issue>) {
    let Some((mesh, h)) = &d.mesh else { return };
    if !(*h > 0.0 && d.radius > 0.0 && d.thickness > 0.0) {
        return;
    }
    let (radial, axial) = (d.radius / h, d.thickness / h);
    let n = PI * (d.radius * d.radius - d.hub * d.hub) * d.thickness / h.powi(3);
    let want = (d.radius / CELLS_ALONG_RADIUS).min(d.thickness / CELLS_THROUGH_THICKNESS);
    let text = if n < FEW_CELLS as f64 {
        format!("{what} gets only about {n:.0} cells of {h:.3} from mesh \"{mesh}\": its force sits in a handful of cells", h = In(*h, "m"))
    } else if radial < CELLS_ALONG_RADIUS || axial < CELLS_THROUGH_THICKNESS {
        format!(
            "{what} gets cells of {h:.3} from mesh \"{mesh}\": about {radial:.0} along its radius (at least {CELLS_ALONG_RADIUS:.0}, ITTC) and {axial:.1} through its thickness (at least {CELLS_THROUGH_THICKNESS:.0})",
            h = In(*h, "m")
        )
    } else {
        return;
    };
    v.push(
        Issue::warning(node.clone(), text)
            .rule("bp.disk.cells")
            .hint(format!("give mesh \"{mesh}\" a refinement zone around the disk (a cylinder a little larger than it) with cells of at most {want:.3}", want = In(want, "m"))),
    );
}

/// The cells of a lattice along the disk's radius. They share its volume, so a thin disk is as good
/// as a thick one; they follow from the parts, and no zone refines them.
fn lattice_cells(d: &DiskFacts, node: &NodePath, what: &str, v: &mut Vec<Issue>) {
    let Some((_, h)) = d.mesh.as_ref().filter(|m| m.1 > 0.0 && d.radius > 0.0) else { return };
    let radial = d.radius / h;
    if radial < CELLS_ALONG_RADIUS {
        v.push(
            Issue::warning(node.clone(), format!("{what} gets cells of {h:.3} from the lattice: about {radial:.0} along its radius (at least {CELLS_ALONG_RADIUS:.0}, ITTC)", h = In(*h, "m")))
                .rule("bp.disk.cells")
                .hint("Take more cells across the part, or bring the disk into the refinement boxes around it (grid refinement, with a longer wake where the disk stands behind the part)."),
        );
    }
}

/// A propeller on its open-water curve whose advance ratio at the free-stream speed lies
/// beyond the curve.
fn advance_ratio(d: &DiskFacts, node: &NodePath, what: &str, v: &mut Vec<Issue>) {
    let Some((lo, hi)) = d.j_range else { return };
    if !(d.rps > 0.0 && d.speed > 0.0 && d.radius > 0.0) {
        return;
    }
    let j0 = d.speed / (d.rps * 2.0 * d.radius);
    let at = format!("{what} turns at {:.0} rpm: at the free-stream speed of {:.3} its advance ratio is J = {j0:.3}", 60.0 * d.rps, In(d.speed, "m/s"));
    if j0 < lo {
        v.push(
            Issue::warning(
                node.clone(),
                format!("{at}, below its open-water curve (J {lo} to {hi}), and a hull's wake only lowers it: KT and KQ will be held at the curve's first row"),
            )
            .rule("bp.disk.advance_ratio")
            .hint("extend the open-water curve towards J = 0, or check the rotation rate and the diameter (the zone's)"),
        );
    } else if j0 > hi {
        v.push(
            Issue::info(
                node.clone(),
                format!("{at}, above its open-water curve (J {lo} to {hi}): in open water it will work beyond the curve; behind a hull the wake lowers it to (1 − w) J"),
            )
            .rule("bp.disk.advance_ratio")
            .hint("check the J the run reports (in the output window), and extend the curve if it lies beyond"),
        );
    }
}

/// A braking disk (negative thrust) loaded beyond momentum theory's C_T = 1.
fn momentum_theory(d: &DiskFacts, node: &NodePath, what: &str, v: &mut Vec<Issue>) {
    let Some(t) = d.thrust.filter(|t| *t < 0.0) else { return };
    let area = PI * (d.radius * d.radius - d.hub * d.hub);
    let q = 0.5 * d.density * d.speed * d.speed * area;
    if q.is_nan() || q <= 0.0 {
        return;
    }
    let ct = -t / q;
    if ct > 1.0 {
        v.push(
            Issue::warning(
                node.clone(),
                format!("{what} takes {:.4} out of a flow of {:.3}: C_T = {ct:.2}, beyond the 1 momentum theory allows a braking disk (its far wake would flow backwards)", In(-t, "N"), In(d.speed, "m/s")),
            )
            .rule("bp.disk.momentum_theory")
            .hint("check the thrust's sign and size: a disk that pushes the flow along has a positive thrust; a braking disk this heavily loaded is in the turbulent wake state, which a steady disk does not capture"),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{advise, rule};
    use fluidcraft_case::Severity;

    fn disk() -> DiskFacts {
        DiskFacts { region: "Sea".into(), zone: "Prop".into(), radius: 0.125, hub: 0.0225, thickness: 0.05, speed: 2.0, density: 998.0, ..Default::default() }
    }

    fn found(d: DiskFacts) -> Vec<Issue> {
        let f = Facts { solver: SolverKind::Fv, disks: vec![d], ..Default::default() };
        let v = advise(&f);
        for i in &v {
            assert!(rule(&i.rule).is_some(), "{} is not in the catalog", i.rule);
        }
        v.into_iter().filter(|i| i.rule.starts_with("bp.disk.")).collect()
    }

    #[test]
    fn coarse_automated_cells_in_a_disk_are_found() {
        // 0.05 m cells: 2.5 along the radius, 1 through the thickness, about 19 in all
        let mut d = disk();
        d.mesh = Some(("Hull mesh".into(), 0.05));
        let v = found(d.clone());
        assert_eq!(v.len(), 1, "{v:?}");
        assert!(v[0].message.contains("about 19 cells") && v[0].node.to_string().ends_with("zones/Prop"), "{v:?}");
        // 0.02 m: 6 along the radius, 2.5 through the thickness
        d.mesh = Some(("Hull mesh".into(), 0.02));
        let v = found(d.clone());
        assert!(v[0].message.contains("about 6 along its radius"), "{v:?}");
        assert!(v[0].hint.as_deref().is_some_and(|h| h.contains("at most 0.013 m")), "{v:?}");
        // 0.012 m: 10 along the radius, 4 through the thickness
        d.mesh = Some(("Hull mesh".into(), 0.012));
        assert!(found(d.clone()).is_empty());
        // other meshes are checked by the solver
        d.mesh = None;
        assert!(found(d).is_empty());
    }

    #[test]
    fn an_advance_ratio_beyond_the_curve_is_found() {
        // 2 m/s at 600 rpm on a 0.25 m propeller: J = 0.8
        let mut d = disk();
        d.rps = 10.0;
        d.j_range = Some((0.1, 0.8));
        assert!(found(d.clone()).is_empty());
        d.j_range = Some((0.9, 1.2));
        let v = found(d.clone());
        assert!(v[0].severity == Severity::Warning && v[0].rule == "bp.disk.advance_ratio" && v[0].message.contains("J = 0.800"), "{v:?}");
        d.j_range = Some((0.1, 0.6));
        let v = found(d);
        assert!(v[0].severity == Severity::Info && v[0].message.contains("(1 − w) J"), "{v:?}");
    }

    #[test]
    fn a_braking_disk_beyond_momentum_theory_is_found() {
        let mut d = disk();
        let q = 0.5 * 998.0 * 4.0 * PI * (0.125f64.powi(2) - 0.0225f64.powi(2));
        d.thrust = Some(-0.9 * q);
        assert!(found(d.clone()).is_empty());
        d.thrust = Some(-1.5 * q);
        let v = found(d.clone());
        assert!(v[0].rule == "bp.disk.momentum_theory" && v[0].message.contains("C_T = 1.50"), "{v:?}");
        // a propeller pushing hard is no braking disk
        d.thrust = Some(10.0 * q);
        assert!(found(d).is_empty());
    }

    /// The lattice's cells follow from the parts and share the disk's volume: only those along the radius count,
    /// and the way to more of them is the part's. What is said of the load is the same.
    #[test]
    fn a_disk_on_a_lattice_needs_cells_along_its_radius() {
        let on = |d: DiskFacts| advise(&Facts { solver: SolverKind::Lbm, disks: vec![d], ..Default::default() }).into_iter().filter(|i| i.rule.starts_with("bp.disk.")).collect::<Vec<_>>();
        // 0.05 m thick: one cell, and 2.5 along the radius
        let mut d = disk();
        d.mesh = Some(("Lattice".into(), 0.05));
        let v = on(d.clone());
        assert!(v.len() == 1 && v[0].rule == "bp.disk.cells" && v[0].hint.as_deref().unwrap().contains("cells across the part"), "{v:?}");
        // 12 along the radius, and half of one through the thickness
        d.mesh = Some(("Lattice".into(), 0.0104));
        d.thickness = 0.005;
        assert!(on(d.clone()).is_empty());
        (d.rps, d.j_range) = (10.0, Some((0.9, 1.2)));
        assert_eq!(on(d)[0].rule, "bp.disk.advance_ratio");
    }
}
