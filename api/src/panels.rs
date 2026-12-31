// SPDX-License-Identifier: AGPL-3.0-or-later
//! Hull pressure panels from a run (the case's `panels`): a grid of boxes in the body's
//! geometry coordinates, each holding the hull faces whose centres fall in it, so the panels do
//! not depend on the mesh. After every time step the recorder writes each panel's
//! area-averaged pressure and its wetted area to the run folder (`panels.json`, `panels.csv`,
//! see [`fluidcraft_case::results`]); the report gives every panel's peak, its time, the
//! 10–90 % rise time before it and the wetted area then.

use fluidcraft_case::motion::{add, qconj, rotate, sub, RigidBodyState};
use fluidcraft_case::results::{read_panels, PanelLayout, RunWriter};
use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{Solver, WallFace};
use fluidcraft_case::units::In;
use fluidcraft_motion::panels::panel_grid;
use std::path::{Path, PathBuf};

/// A face is wet when its cell is at least half water.
pub const WET: f64 = 0.5;

/// The most panels a case records, all its `panels` objects together (`panels.csv` gets two
/// columns a panel every time step).
pub const MAX_PANELS: usize = 5000;

/// One `panels` object of the case: the patches (part surfaces) it covers, and its body.
struct Set {
    name: String,
    patches: Vec<String>,
    size: f64,
    /// The run moves the panels' body.
    moving: bool,
    /// The body's centre of gravity in its geometry coordinates [m].
    cg: [f64; 3],
}

/// The panels, once the recorder has seen the faces.
struct Layout {
    /// For every set, the panel each of its faces falls in (in [`Solver::wall_faces`] order).
    owner: Vec<Vec<Option<usize>>>,
    panels: Vec<PanelLayout>,
}

/// Records the case's hull panel pressures through a run.
pub struct PanelRecorder {
    sets: Vec<Set>,
    layout: Option<Layout>,
    /// A run continued from a restart file: the earlier run's folder and the restart time, so
    /// the panel pressures before the restart come along.
    resumed: Option<(PathBuf, f64)>,
    /// Recording stopped (no faces, or the faces changed).
    off: bool,
}

impl PanelRecorder {
    /// The recorder for the case's panels; None when the case has none. `moving` is the body
    /// the run moves (the case's first body, when it moves freely).
    pub fn new(setup: &Setup, moving: Option<&str>) -> Option<PanelRecorder> {
        let sets: Vec<Set> = setup
            .panels
            .iter()
            .filter(|p| p.size.value > 0.0 && !p.surfaces.is_empty())
            .filter_map(|p| {
                let b = setup.bodies.by_name(&p.body)?;
                Some(Set { name: p.name.clone(), patches: p.surfaces.clone(), size: p.size.value, moving: moving == Some(b.name.as_str()), cg: b.cg })
            })
            .collect();
        (!sets.is_empty()).then_some(PanelRecorder { sets, layout: None, resumed: None, off: false })
    }

    /// A run continued from the restart file `file` at `time`: the panel pressures before it
    /// come from the run folder the file is in (`<run>/restart/<file>`), when that has the same
    /// panels.
    pub fn resumed_from(&mut self, file: &Path, time: f64) {
        let run = file.parent().filter(|d| d.file_name().is_some_and(|n| n == "restart")).and_then(Path::parent).filter(|d| d.join("run.json").is_file());
        self.resumed = run.map(|d| (d.to_path_buf(), time));
    }

    /// After a time step at `time`, with the moving body at `pose`: one line of `panels.csv`.
    /// The first call lays the panels out over the faces the solver gives. Returns what the
    /// run should tell the user: a `panels` object without faces or with too many panels (left
    /// out), faces that changed or a file that could not be written (the recorder then stops),
    /// or earlier panel pressures that could not be carried over.
    pub fn record(&mut self, solver: &dyn Solver, time: f64, pose: Option<&RigidBodyState>, w: &mut RunWriter) -> Vec<String> {
        self.record_faces(&|p: &[String]| solver.wall_faces(p), time, pose, w)
    }

    /// [`Self::record`] with the faces from `wall_faces` (the solver's, by patch names).
    fn record_faces(&mut self, wall_faces: &dyn Fn(&[String]) -> Vec<WallFace>, time: f64, pose: Option<&RigidBodyState>, w: &mut RunWriter) -> Vec<String> {
        if self.off {
            return vec![];
        }
        let faces: Vec<Vec<WallFace>> = self.sets.iter().map(|s| wall_faces(&s.patches)).collect();
        if self.layout.as_ref().is_some_and(|l| l.owner.iter().zip(&faces).any(|(o, f)| o.len() != f.len())) {
            // the record would mix two layouts
            self.off = true;
            return vec![format!("the hull panels' mesh faces changed at t = {time:.4} s: the panel pressures stop there")];
        }
        let mut notes = vec![];
        if self.layout.is_none() {
            let (l, left_out) = lay_out(&self.sets, &faces, pose);
            notes = left_out;
            let Some(l) = l else {
                self.off = true;
                return notes;
            };
            if let Err(e) = w.panel_layout(&l.panels) {
                self.off = true;
                return vec![format!("no hull panel pressures: the panel files could not be written in the run folder ({e})")];
            }
            notes.extend(self.resumed.take().and_then(|(dir, t)| carry_over(&dir, t, &l.panels, w)));
            self.layout = Some(l);
        }
        let Some(l) = self.layout.as_ref() else {
            return notes;
        };
        let n = l.panels.len();
        let (mut pa, mut area, mut wet) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        for (own, f) in l.owner.iter().zip(&faces) {
            for (o, f) in own.iter().zip(f) {
                if let Some(j) = *o {
                    pa[j] += f.pressure * f.area;
                    area[j] += f.area;
                    if f.water >= WET {
                        wet[j] += f.area;
                    }
                }
            }
        }
        let p: Vec<f64> = pa.iter().zip(&area).map(|(pa, a)| if *a > 0.0 { pa / a } else { f64::NAN }).collect();
        if let Err(e) = w.panel_pressures(time, &p, &wet) {
            self.off = true;
            notes.push(format!("the hull panel pressures could not be written at t = {time:.4} s ({e}): they stop there"));
        }
        notes
    }
}

/// A face centre in the body's geometry coordinates: through the moving body's pose, else as
/// it is (a body that does not move stays where it is drawn).
fn geometry(s: &Set, pose: Option<&RigidBodyState>, x: [f64; 3]) -> [f64; 3] {
    match pose.filter(|_| s.moving) {
        Some(b) => add(s.cg, rotate(qconj(b.quat), sub(x, b.pos))),
        None => x,
    }
}

/// The panels over the faces: per set, a grid of boxes of about its panel size over the
/// faces' bounding box, port and starboard apart when the hull is drawn about y = 0, keeping
/// the boxes that hold a face. Names as [`panel_grid`]'s (`P03-02`: side, station from aft,
/// row from the keel), after the set's name when the case has several. The layout is None
/// when no set gives a panel; a note says why for every set left out (no faces, or more panels
/// than [`MAX_PANELS`] leaves room for).
fn lay_out(sets: &[Set], faces: &[Vec<WallFace>], pose: Option<&RigidBodyState>) -> (Option<Layout>, Vec<String>) {
    let many = sets.len() > 1;
    let (mut owner, mut panels, mut notes) = (vec![], vec![], vec![]);
    for (s, f) in sets.iter().zip(faces) {
        let pts: Vec<[f64; 3]> = f.iter().map(|f| geometry(s, pose, f.center)).collect();
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in pts.iter().filter(|p| p.iter().all(|v| v.is_finite())) {
            for i in 0..3 {
                lo[i] = lo[i].min(p[i]);
                hi[i] = hi[i].max(p[i]);
            }
        }
        if lo[0] > hi[0] {
            // no faces, or none with a finite centre
            owner.push(vec![None; pts.len()]);
            notes.push(format!(
                "no hull panel pressures on \"{}\": the run gives no wall faces on {} (a free-surface finite-volume run does, when its mesh has these surfaces)",
                s.name,
                s.patches.join(", ")
            ));
            continue;
        }
        let count = |a: f64, b: f64| (((b - a) / s.size).round() as usize).max(1);
        let split = lo[1] < 0.0 && hi[1] > 0.0 && (lo[1] + hi[1]).abs() < 0.1 * (hi[1] - lo[1]);
        let (nx, nz) = (count(lo[0], hi[0]), count(lo[2], hi[2]));
        let boxes = nx.saturating_mul(nz).saturating_mul(if split { 2 } else { 1 });
        let room = MAX_PANELS.saturating_sub(panels.len());
        if boxes > room {
            owner.push(vec![None; pts.len()]);
            let left = if panels.is_empty() { String::new() } else { format!("{room} left of the ") };
            notes.push(format!(
                "no hull panel pressures on \"{}\": panels of {} would make {boxes} of them over its faces, more than the {left}{MAX_PANELS} a case records: make them bigger",
                s.name,
                In(s.size, "m")
            ));
            continue;
        }
        let grid = panel_grid(lo.into(), hi.into(), nx, nz, split);
        // the box a face falls in, straight from its place in the grid ([`panel_grid`]'s order:
        // side, station, row), or a neighbour when rounding puts the face on the box's edge
        let (glo, ghi) = grid.iter().fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(lo, hi), g| {
            let (a, b): ([f64; 3], [f64; 3]) = (g.min.into(), g.max.into());
            (std::array::from_fn(|i| lo[i].min(a[i])), std::array::from_fn(|i| hi[i].max(b[i])))
        });
        let cell = |v: f64, a: f64, b: f64, n: usize| (((v - a) / (b - a) * n as f64).floor().max(0.0) as usize).min(n - 1);
        let find = |p: &[f64; 3]| -> Option<usize> {
            if !p.iter().all(|v| v.is_finite()) {
                return None;
            }
            let side = usize::from(split && p[1] >= 0.0);
            let (i, k) = (cell(p[0], glo[0], ghi[0], nx), cell(p[2], glo[2], ghi[2], nz));
            let (i0, i1) = (i.saturating_sub(1), (i + 1).min(nx - 1));
            let (k0, k1) = (k.saturating_sub(1), (k + 1).min(nz - 1));
            (i0..=i1).flat_map(|i| (k0..=k1).map(move |k| side * nx * nz + i * nz + k)).find(|&j| grid[j].contains((*p).into()))
        };
        let idx: Vec<Option<usize>> = pts.iter().map(find).collect();
        let (mut faces_in, mut area) = (vec![0usize; grid.len()], vec![0.0; grid.len()]);
        for (i, f) in idx.iter().zip(f) {
            if let Some(i) = *i {
                faces_in[i] += 1;
                area[i] += f.area;
            }
        }
        let mut kept = vec![None; grid.len()];
        for (j, g) in grid.iter().enumerate().filter(|(j, _)| faces_in[*j] > 0) {
            kept[j] = Some(panels.len());
            let name = if many { format!("{}: {}", s.name, g.name) } else { g.name.clone() };
            panels.push(PanelLayout { name, min: g.min.into(), max: g.max.into(), faces: faces_in[j], area: area[j] });
        }
        owner.push(idx.into_iter().map(|i| i.and_then(|i| kept[i])).collect());
    }
    ((!panels.is_empty()).then_some(Layout { owner, panels }), notes)
}

/// The earlier run's panel pressures up to the restart (`time`), when it has the same panels
/// (names and boxes; a face on a box's edge may land in the next box when the panels are laid
/// out again, so the face counts may differ). Returns a note when they cannot come along, or
/// do not reach the restart (the earlier record stopped before it).
fn carry_over(dir: &Path, time: f64, panels: &[PanelLayout], w: &mut RunWriter) -> Option<String> {
    let tol = 1e-9 * time.abs().max(1.0);
    let Ok(earlier) = read_panels(dir) else {
        return (time > tol).then(|| format!("the hull panel pressures before the restart were not found (panels.csv in {}): they start at t = {time:.4} s", dir.display()));
    };
    let close = |a: &[f64; 3], b: &[f64; 3]| a.iter().zip(b).all(|(x, y)| (x - y).abs() <= 1e-6 * (1.0 + x.abs()));
    let same = earlier.panels.len() == panels.len() && earlier.panels.iter().zip(panels).all(|(a, b)| a.name == b.name && close(&a.min, &b.min) && close(&a.max, &b.max));
    if !same {
        return Some(format!("the hull panels of the run before the restart ({}) differ from this run's: the panel pressures start at t = {time:.4} s", dir.display()));
    }
    let mut last = None;
    for ((t, p), wet) in earlier.times.iter().zip(&earlier.pressure).zip(&earlier.wetted).filter(|((t, _), _)| **t <= time + tol) {
        if let Err(e) = w.panel_pressures(*t, p, wet) {
            return Some(format!("the hull panel pressures before the restart could not be copied ({e})"));
        }
        last = Some(*t);
    }
    // the earlier run wrote its line for the restart's step before the restart file
    match last {
        _ if time <= tol => None,
        Some(l) if l >= time - tol => None,
        Some(l) => Some(format!("the hull panel pressures of the run before the restart ({}) end at t = {l:.4} s: they miss t = {l:.4} to {time:.4} s", dir.display())),
        None => Some(format!("the run before the restart ({}) recorded no hull panel pressures: they start at t = {time:.4} s", dir.display())),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::motion::quat_axis_angle;
    use fluidcraft_case::results::{RunManifest, RunWriter};
    use fluidcraft_case::setup::{Body, BodyMotion, Panels};

    const CG: [f64; 3] = [0.5, 0.0, 0.2];

    /// A boat with panels of `size` on its hull.
    fn setup(size: f64) -> Setup {
        let mut s = Setup::default();
        s.bodies.add(Body {
            name: "Boat".into(),
            surfaces: vec!["Hull/surface".into()],
            mass: 1000.0,
            cg: CG,
            inertia: [1e3; 3],
            motion: BodyMotion::Free { dofs: [true; 6] },
            initial_velocity: [0.0; 3],
            launch: None,
            mooring: Default::default(),
            provenance: Default::default(),
        });
        s.panels.add(Panels { name: "Hull panels".into(), body: "Boat".into(), surfaces: vec!["Hull/surface".into()], size: fluidcraft_case::Resolved::user(size), provenance: Default::default() });
        s
    }

    /// Faces of a 4 m × 1 m × 1 m box hull round the origin (bottom and both sides, 0.125 m
    /// squares), drawn in geometry coordinates: centre, area.
    fn hull() -> Vec<([f64; 3], f64)> {
        let c = |k: usize, n: usize, half: f64| -half + (k as f64 + 0.5) * 2.0 * half / n as f64;
        let a = 0.125 * 0.125;
        let mut v = vec![];
        for i in 0..32 {
            for j in 0..8 {
                v.push(([c(i, 32, 2.0), c(j, 8, 0.5), -0.5], a));
            }
            for k in 0..8 {
                v.push(([c(i, 32, 2.0), -0.5, c(k, 8, 0.5)], a));
                v.push(([c(i, 32, 2.0), 0.5, c(k, 8, 0.5)], a));
            }
        }
        v
    }

    /// The hull's faces in the world with the body at `pose`, water below its geometric
    /// z = 0, pressure `scale` × 1000 Pa per metre below that.
    fn faces(pose: &RigidBodyState, scale: f64) -> Vec<WallFace> {
        hull()
            .into_iter()
            .map(|(x, area)| WallFace {
                center: add(pose.pos, rotate(pose.quat, sub(x, CG))),
                area,
                pressure: scale * 1000.0 * (-x[2]).max(0.0),
                water: if x[2] < 0.0 { 1.0 } else { 0.0 },
            })
            .collect()
    }

    fn writer(out: &Path) -> RunWriter {
        RunWriter::create(out, RunManifest::new(0, "fv_rans"), "").unwrap()
    }

    #[test]
    fn panels_are_laid_out_on_the_drawn_hull_and_record_every_step() {
        let out = std::env::temp_dir().join(format!("fluidcraft-panels-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        // the boat moved and turned a quarter round the vertical
        let pose = RigidBodyState { pos: [10.0, 5.0, 3.0], quat: quat_axis_angle([0.0, 0.0, 1.0], std::f64::consts::FRAC_PI_2), ..Default::default() };
        let mut r = PanelRecorder::new(&setup(0.5), Some("Boat")).unwrap();
        let mut w = writer(&out);
        for k in 1..=3 {
            let f = faces(&pose, k as f64);
            assert_eq!(r.record_faces(&|_: &[String]| f.clone(), k as f64 * 1e-3, Some(&pose), &mut w), Vec::<String>::new());
        }
        w.finish("finished", None).unwrap();
        let rec = read_panels(&w.dir).unwrap();
        // 8 stations of 0.5 m, 2 rows, port and starboard, in the boat's own coordinates
        assert_eq!(rec.panels.len(), 32, "{:?}", rec.panels.iter().map(|p| &p.name).collect::<Vec<_>>());
        let (lo, hi) = rec.panels.iter().fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(lo, hi), p| (std::array::from_fn(|i| lo[i].min(p.min[i])), std::array::from_fn(|i| hi[i].max(p.max[i]))));
        for (got, want) in lo.iter().zip([-1.9375, -0.5, -0.5]).chain(hi.iter().zip([1.9375, 0.5, 0.4375])) {
            assert!((got - want).abs() < 1e-6, "{lo:?} {hi:?}");
        }
        assert_eq!(rec.panels.iter().map(|p| p.faces).sum::<usize>(), hull().len());
        assert_eq!(rec.times, [1e-3, 2e-3, 3e-3]);
        let by = |name: &str| rec.panels.iter().position(|p| p.name == name).unwrap();
        // aft port panel low down: the bottom's port half and the side below the row's top,
        // all wet; its upper neighbour is dry
        let (low, high) = (by("P01-01"), by("P01-02"));
        let p = &rec.panels[low];
        assert!(p.min[1] >= -1e-9 && p.max[2] < 0.0, "{p:?}");
        assert!((rec.wetted[2][low] - p.area).abs() < 1e-6 * p.area && rec.wetted[2][high] == 0.0);
        // area-weighted mean depth of its faces × 1000 Pa/m, three times at the third step
        let depth: f64 = hull().iter().filter(|(x, _)| x[0] < -1.45 && x[1] >= 0.0 && x[2] < -0.03).map(|(x, a)| -x[2] * a).sum::<f64>() / p.area;
        assert!((rec.pressure[2][low] - 3000.0 * depth).abs() < 1e-3 * 3000.0 * depth, "{} vs {}", rec.pressure[2][low], 3000.0 * depth);
        assert_eq!(rec.pressure[0][high], 0.0);
        std::fs::remove_dir_all(&out).ok();
    }

    #[test]
    fn a_continued_run_carries_the_earlier_pressures_over_when_the_panels_are_the_same() {
        let out = std::env::temp_dir().join(format!("fluidcraft-panels-resume-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        let pose = RigidBodyState { pos: [0.0, 0.0, -1.0], quat: quat_axis_angle([0.0, 1.0, 0.0], 0.3), ..Default::default() };
        let f = faces(&pose, 1.0);
        let all = |_: &[String]| f.clone();
        let mut first = writer(&out);
        let mut r = PanelRecorder::new(&setup(0.5), Some("Boat")).unwrap();
        for k in 1..=3 {
            r.record_faces(&all, k as f64 * 1e-3, Some(&pose), &mut first);
        }
        first.finish("stopped", None).unwrap();
        let file = first.dir.join("restart").join("restart-0000000002.fcck");

        // continued from step 2: steps 1 and 2 come along, then the new ones
        let mut w = writer(&out);
        let mut r = PanelRecorder::new(&setup(0.5), Some("Boat")).unwrap();
        r.resumed_from(&file, 2e-3);
        assert_eq!(r.record_faces(&all, 2.5e-3, Some(&pose), &mut w), Vec::<String>::new());
        w.finish("finished", None).unwrap();
        let (a, b) = (read_panels(&first.dir).unwrap(), read_panels(&w.dir).unwrap());
        assert_eq!(b.times, [1e-3, 2e-3, 2.5e-3]);
        assert_eq!(b.pressure[..2], a.pressure[..2]);

        // other panels: nothing comes along, and the run says so
        let mut w = writer(&out);
        let mut r = PanelRecorder::new(&setup(0.25), Some("Boat")).unwrap();
        r.resumed_from(&file, 2e-3);
        let note = r.record_faces(&all, 2.5e-3, Some(&pose), &mut w).join("\n");
        assert!(note.contains("differ"), "{note}");
        w.finish("finished", None).unwrap();
        assert_eq!(read_panels(&w.dir).unwrap().times, [2.5e-3]);

        // a restart after the earlier record ends (it stopped there): the gap is told
        let mut w = writer(&out);
        let mut r = PanelRecorder::new(&setup(0.5), Some("Boat")).unwrap();
        r.resumed_from(&file, 4e-3);
        let note = r.record_faces(&all, 4.5e-3, Some(&pose), &mut w).join("\n");
        assert!(note.contains("end at t = 0.0030 s") && note.contains("miss"), "{note}");
        w.finish("finished", None).unwrap();
        assert_eq!(read_panels(&w.dir).unwrap().times, [1e-3, 2e-3, 3e-3, 4.5e-3]);

        // a restart file outside a run folder: nothing to carry over, nothing to say
        let mut w = writer(&out);
        let mut r = PanelRecorder::new(&setup(0.5), Some("Boat")).unwrap();
        r.resumed_from(&out.join("restart-0000000002.fcck"), 2e-3);
        assert_eq!(r.record_faces(&all, 2.5e-3, Some(&pose), &mut w), Vec::<String>::new());
        w.finish("finished", None).unwrap();
        assert_eq!(read_panels(&w.dir).unwrap().times, [2.5e-3]);
        std::fs::remove_dir_all(&out).ok();
    }

    #[test]
    fn no_faces_or_changed_faces_stop_the_record_and_say_why() {
        let out = std::env::temp_dir().join(format!("fluidcraft-panels-off-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        let pose = RigidBodyState { pos: CG, ..Default::default() };
        assert!(PanelRecorder::new(&Setup::default(), None).is_none(), "no panels");
        let mut lost = setup(0.5);
        lost.panels.get_mut(0).unwrap().body = "Raft".into();
        assert!(PanelRecorder::new(&lost, None).is_none(), "panels on a body the case does not have");

        // a solver without wall faces
        let mut w = writer(&out);
        let mut r = PanelRecorder::new(&setup(0.5), Some("Boat")).unwrap();
        let note = r.record_faces(&|_: &[String]| vec![], 1e-3, Some(&pose), &mut w).join("\n");
        assert!(note.contains("no hull panel pressures") && note.contains("Hull/surface"), "{note}");
        assert!(read_panels(&w.dir).is_err());

        // panels on a surface the mesh does not have, next to panels on one it has
        let mut s = setup(0.5);
        s.panels.add(Panels { name: "Deck".into(), body: "Boat".into(), surfaces: vec!["Deck/surface".into()], size: fluidcraft_case::Resolved::user(0.5), provenance: Default::default() });
        let f = faces(&pose, 1.0);
        let hull_only = |p: &[String]| if p.iter().any(|s| s == "Hull/surface") { f.clone() } else { vec![] };
        let mut w = writer(&out);
        let mut r = PanelRecorder::new(&s, Some("Boat")).unwrap();
        let notes = r.record_faces(&hull_only, 1e-3, Some(&pose), &mut w);
        assert!(notes.len() == 1 && notes[0].contains("\"Deck\"") && notes[0].contains("Deck/surface"), "{notes:?}");
        w.finish("finished", None).unwrap();
        assert_eq!(read_panels(&w.dir).unwrap().panels.len(), 32);

        // faces that change under the panels
        let mut w = writer(&out);
        let mut r = PanelRecorder::new(&setup(0.5), Some("Boat")).unwrap();
        let f = faces(&pose, 1.0);
        r.record_faces(&|_: &[String]| f.clone(), 1e-3, Some(&pose), &mut w);
        let note = r.record_faces(&|_: &[String]| f[1..].to_vec(), 2e-3, Some(&pose), &mut w).join("\n");
        assert!(note.contains("changed"), "{note}");
        assert_eq!(r.record_faces(&|_: &[String]| f.clone(), 3e-3, Some(&pose), &mut w), Vec::<String>::new());
        w.finish("finished", None).unwrap();
        assert_eq!(read_panels(&w.dir).unwrap().times, [1e-3]);
        std::fs::remove_dir_all(&out).ok();
    }

    #[test]
    fn too_many_panels_are_left_out_and_say_why() {
        let out = std::env::temp_dir().join(format!("fluidcraft-panels-many-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        let pose = RigidBodyState { pos: CG, ..Default::default() };
        let f = faces(&pose, 1.0);
        let all = |_: &[String]| f.clone();

        // millimetre panels on the 4 m hull: millions of boxes, so none
        let mut w = writer(&out);
        let mut r = PanelRecorder::new(&setup(0.001), Some("Boat")).unwrap();
        let notes = r.record_faces(&all, 1e-3, Some(&pose), &mut w);
        assert!(notes.len() == 1 && notes[0].contains("\"Hull panels\"") && notes[0].contains(&format!("more than the {MAX_PANELS} a case records")), "{notes:?}");
        assert!(read_panels(&w.dir).is_err());
        assert_eq!(r.record_faces(&all, 2e-3, Some(&pose), &mut w), Vec::<String>::new());

        // next to panels that are fine: those are recorded
        let mut s = setup(0.5);
        s.panels.add(Panels { name: "Fine".into(), body: "Boat".into(), surfaces: vec!["Hull/surface".into()], size: fluidcraft_case::Resolved::user(0.001), provenance: Default::default() });
        let mut w = writer(&out);
        let mut r = PanelRecorder::new(&s, Some("Boat")).unwrap();
        let notes = r.record_faces(&all, 1e-3, Some(&pose), &mut w);
        assert!(notes.len() == 1 && notes[0].contains("\"Fine\"") && notes[0].contains(&format!("the {} left of the {MAX_PANELS}", MAX_PANELS - 32)), "{notes:?}");
        assert_eq!(r.record_faces(&all, 2e-3, Some(&pose), &mut w), Vec::<String>::new());
        w.finish("finished", None).unwrap();
        let rec = read_panels(&w.dir).unwrap();
        assert_eq!(rec.panels.len(), 32);
        assert!(rec.panels.iter().all(|p| p.name.starts_with("Hull panels: ")), "{:?}", rec.panels[0].name);
        assert_eq!(rec.times, [1e-3, 2e-3]);
        std::fs::remove_dir_all(&out).ok();
    }

    #[test]
    fn faces_on_the_boxes_edges_land_in_the_box_that_holds_them() {
        // face centres on a lattice that the box edges run through (10 mm and 50 mm steps under
        // 0.1 m panels, to within the grid's margin), and one without a place
        let set = Set { name: "Hull panels".into(), patches: vec![], size: 0.1, moving: false, cg: [0.0; 3] };
        let mut f = vec![];
        for i in 0..=70 {
            for j in [-3, -1, 0, 1, 3] {
                for k in 0..=12 {
                    f.push(WallFace { center: [i as f64 * 0.01 - 0.3, j as f64 * 0.1, k as f64 * 0.05 - 0.2], area: 1e-4, pressure: 0.0, water: 0.0 });
                }
            }
        }
        f.push(WallFace { center: [f64::NAN, 0.0, 0.0], area: 1e-4, pressure: 0.0, water: 0.0 });
        let (l, notes) = lay_out(std::slice::from_ref(&set), std::slice::from_ref(&f), None);
        assert_eq!(notes, Vec::<String>::new());
        let l = l.unwrap();
        // 7 stations, 6 rows, port and starboard
        assert_eq!(l.panels.len(), 7 * 6 * 2);
        for (face, o) in f.iter().zip(&l.owner[0]) {
            let x = face.center;
            match o {
                Some(j) => {
                    let p = &l.panels[*j];
                    assert!((0..3).all(|i| p.min[i] <= x[i] && x[i] < p.max[i]), "{x:?} in {p:?}");
                }
                None => assert!(x[0].is_nan(), "{x:?} in no panel"),
            }
        }
        assert_eq!(l.panels.iter().map(|p| p.faces).sum::<usize>(), f.len() - 1);
    }
}
