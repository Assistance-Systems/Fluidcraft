// SPDX-License-Identifier: AGPL-3.0-or-later
//! The finest static mesh of the CSM1 and CSM2 refinement study (Turek & Hron 2006): 128 x 16 quadratic elements, four solves (two cases,
//! two roots), the two cases on two threads: 342 s and 720 MB peak, measured on a 4-core box with nothing else running. It repeats the
//! root-geometry argument of `solid_csm.rs` one level finer: the benchmark's flag is clamped on the cylinder's arc (0.35 m long on the
//! centre line, 0.35101 m on its edges), so the tip displacement of a straight-rooted block must bracket the benchmark's between the lengths
//! 0.35 m and 0.35101 m. The error of the longer block against the reference values does not shrink with the mesh: -1.5, -0.25, +0.26 and
//! +0.43 % in CSM1's ux on 16 x 2, 32 x 4, 64 x 8 and 128 x 16 (+0.24 % in uy on the last), which is the root, not the solid, and the
//! benchmark sits 78 % of the way to the longer block on 128 x 16 (87 % on 64 x 8). Reference values:
//! https://wwwold.mathematik.tu-dortmund.de/~featflow/ (CSM tests, finest level).

use fluidcraft_case::fsi::Mapping;
use fluidcraft_case::fsi_solid::{SolidAxis, SolidSpec};
use fluidcraft_fsi::solid::Solid;
use fluidcraft_fsi::StructuralSolver;

/// The flag of `solid_csm.rs`: a plane-strain block of the given length and 0.02 m thickness, clamped at its root.
fn flag_of_length(e: f64, ne: [usize; 3], length: f64) -> Solid {
    let mut spec = SolidSpec::new([0.0; 3], [length, 0.02, 0.01], ne, 1000.0, e, 0.4);
    spec.plane_strain = Some(SolidAxis::Z);
    spec.gravity = [0.0, -2.0, 0.0];
    Solid::new(&spec).unwrap()
}

fn static_tip(mu: f64, ne: [usize; 3], length: f64) -> [f64; 3] {
    let mut s = flag_of_length(2.0 * mu * 1.4, ne, length);
    s.begin_step(None).unwrap();
    let d = s.solve(&vec![0.0; s.dofs()]).unwrap();
    s.transfer(&[s.monitor_point().unwrap()], Mapping::Rbf).unwrap().displacements(&d)[0]
}

/// CSM1 and CSM2 on 128 x 16 elements for the two straight roots, one case per thread (about six minutes on two cores).
#[test]
#[ignore]
fn csm1_and_csm2_on_the_128_by_16_mesh_with_the_two_straight_roots() {
    let cases = [("CSM1", 0.5e6, -7.18767e-3, -66.1023e-3), ("CSM2", 2.0e6, -0.469e-3, -16.9739e-3)];
    let results: Vec<([f64; 3], [f64; 3])> = std::thread::scope(|sc| {
        let handles: Vec<_> = cases.iter().map(|&(_, mu, _, _)| sc.spawn(move || (static_tip(mu, [128, 16, 1], 0.35), static_tip(mu, [128, 16, 1], 0.35101)))).collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    // print every number before the first assertion: a run of six minutes should leave its table whatever it finds
    let mut fractions = Vec::new();
    for (&(name, _, rx, ry), (short, long)) in cases.iter().zip(&results) {
        // how far from the 0.35 m block to the 0.35101 m block the benchmark lies, in the two displacements
        let (fx, fy) = ((rx - short[0]) / (long[0] - short[0]), (ry - short[1]) / (long[1] - short[1]));
        println!(
            "{name} 128x16: root 0.35 m ux {:.5e} ({:+.3} %) uy {:.5e} ({:+.3} %); root 0.35101 m ux {:.5e} ({:+.3} %) uy {:.5e} ({:+.3} %); benchmark ux {rx:.5e} uy {ry:.5e}; \
             the benchmark lies {:.1} % (ux) and {:.1} % (uy) of the way to the longer block",
            short[0],
            100.0 * (short[0] / rx - 1.0),
            short[1],
            100.0 * (short[1] / ry - 1.0),
            long[0],
            100.0 * (long[0] / rx - 1.0),
            long[1],
            100.0 * (long[1] / ry - 1.0),
            100.0 * fx,
            100.0 * fy
        );
        fractions.push((name, fx, fy));
    }
    for (&(name, _, rx, ry), (short, long)) in cases.iter().zip(&results) {
        // displacements are negative: the longer flag bends more and the benchmark lies between the two blocks
        assert!(short[0] > rx && long[0] < rx && short[1] > ry && long[1] < ry, "{name}: {short:?} {long:?}");
    }
    // the position inside the bracket is measured, not derived: 0.87 on 64 x 8, 0.78 on 128 x 16 and about 0.74 extrapolated to the
    // mesh-independent solution; the window holds all three and excludes a benchmark that sits at either end of the bracket
    for (name, fx, fy) in fractions {
        assert!((0.6..0.95).contains(&fx) && (0.6..0.95).contains(&fy), "{name}: fractions {fx} {fy}");
    }
}
