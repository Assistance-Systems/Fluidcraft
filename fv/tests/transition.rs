// SPDX-License-Identifier: AGPL-3.0-or-later
//! k-ω SST with Menter's γ transition model on zero-pressure-gradient flat plates with free-
//! stream turbulence: the boundary layer follows Blasius until it turns turbulent, and then the
//! fully turbulent friction. The free stream is set at an inlet ahead of the plate (a symmetry
//! plane between) and decays on its way, as in the AIAA transition workshop's set-up of the
//! ERCOFTAC T3 cases.

mod common;

use common::graded;
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};

/// A plate case: free stream `u` (m/s), viscosity `nu`, inlet turbulence intensity `tu` and
/// eddy-viscosity ratio `ratio`, the inlet `x_in` ahead of the leading edge, plate `length`.
#[derive(Clone, Copy, Debug)]
pub struct Plate {
    pub name: &'static str,
    pub u: f64,
    pub nu: f64,
    pub tu: f64,
    pub ratio: f64,
    pub x_in: f64,
    pub length: f64,
}

/// T3A as in the AIAA transition workshop (Langtry & Menter): 5.4 m/s, 3.5 % and ν_t/ν = 11.9
/// at an inlet 0.04 m ahead of the plate (3.3 % at the leading edge in the experiment).
pub const T3A: Plate = Plate {
    name: "T3A",
    u: 5.4,
    nu: 1.5e-5,
    tu: 0.035,
    ratio: 11.9,
    x_in: 0.04,
    length: 2.0,
};

/// T3A− (the workshop's conditions): 19.8 m/s, Re 1.328e6 per metre, 1 % and ν_t/ν = 9 at an
/// inlet 0.15 m ahead of the plate (0.875 % at the leading edge in the experiment).
pub const T3A_MINUS: Plate = Plate {
    name: "T3A-",
    u: 19.8,
    nu: 19.8 / 1.328e6,
    tu: 0.01,
    ratio: 9.0,
    x_in: 0.15,
    length: 2.0,
};

/// Column edges from 0 to `length`: widths growing from `first` by `ratio` up to `widest`,
/// then even (stretched a little to end at `length`).
pub fn columns(length: f64, first: f64, ratio: f64, widest: f64) -> Vec<f64> {
    let mut x = vec![0.0];
    let mut w = first;
    while w < widest && x.last().unwrap() + w < length {
        x.push(x.last().unwrap() + w);
        w *= ratio;
    }
    let start = *x.last().unwrap();
    let n = ((length - start) / widest).ceil().max(1.0) as usize;
    for i in 1..=n {
        x.push(start + (length - start) * i as f64 / n as f64);
    }
    x
}

/// The plate with `nx_up` columns ahead of it, columns at `along` (edges from 0 to the plate's
/// length) and `ny` rows up to `height`, the first row `first` high.
pub fn plate_mesh(p: &Plate, nx_up: usize, along: &[f64], ny: usize, height: f64, first: f64) -> PolyMesh {
    let ys = graded(ny, height, first);
    let up = graded(nx_up, p.x_in, 1e-3);
    let down = along;
    let mut xs: Vec<f64> = up.iter().rev().map(|v| -v).collect();
    xs.extend(down.iter().skip(1));
    let nxt = xs.len() - 1;
    let pid = |i: usize, j: usize, k: usize| i + (nxt + 1) * (j + (ny + 1) * k);
    let mut pts = vec![];
    for z in [0.0, 0.01] {
        for y in &ys {
            for x in &xs {
                pts.push([*x, *y, z]);
            }
        }
    }
    let mut cells = vec![];
    for j in 0..ny {
        for i in 0..nxt {
            let c = [
                pid(i, j, 0),
                pid(i + 1, j, 0),
                pid(i + 1, j + 1, 0),
                pid(i, j + 1, 0),
                pid(i, j, 1),
                pid(i + 1, j, 1),
                pid(i + 1, j + 1, 1),
                pid(i, j + 1, 1),
            ];
            cells.push(hex_faces(&c));
        }
    }
    let specs = vec![
        PatchSpec::new("inlet", PatchKind::Patch),
        PatchSpec::new("outlet", PatchKind::Patch),
        PatchSpec::new("plate", PatchKind::Wall),
        PatchSpec::new("ahead", PatchKind::Symmetry),
        PatchSpec::new("top", PatchKind::Symmetry),
        PatchSpec::new("frontAndBack", PatchKind::Empty),
    ];
    let (x0, x1) = (xs[0], xs[nxt]);
    build(pts, &cells, &specs, |_, q| {
        let all = |f: &dyn Fn(&[f64; 3]) -> bool| q.iter().all(f);
        if all(&|v| v[2].abs() < 1e-12) || all(&|v| (v[2] - 0.01).abs() < 1e-12) {
            5
        } else if all(&|v| (v[0] - x0).abs() < 1e-12) {
            0
        } else if all(&|v| (v[0] - x1).abs() < 1e-12) {
            1
        } else if all(&|v| v[1].abs() < 1e-14) {
            if q.iter().map(|v| v[0]).sum::<f64>() > 0.0 {
                2
            } else {
                3
            }
        } else {
            4
        }
    })
    .unwrap()
}

/// Solve the plate with `model` (laminar without one) to convergence (at most `iterations`).
pub fn solve(p: &Plate, mesh: PolyMesh, model: Option<Model>, iterations: usize) -> Simple {
    let u = p.u;
    let bcs = [
        ("inlet", FlowBc::inlet(move |_| [u, 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("plate", FlowBc::Wall([0.0; 3])),
    ];
    let mut s = Simple::new(
        FvMesh::new(mesh),
        &bcs,
        Settings {
            nu: p.nu,
            alpha_u: 0.7,
            alpha_p: 0.3,
            ..Default::default()
        },
    )
    .unwrap();
    s.set_velocity(|_| [u, 0.0, 0.0]);
    if let Some(model) = model {
        let inflow = Inflow::from_intensity(u, p.tu, p.ratio, p.nu);
        s.enable_turbulence(model, WallTreatment::LowYPlus, inflow, &[])
            .unwrap();
    }
    let label = model.map_or("laminar", |m| m.label());
    // T3_LOG=n prints the residuals and the transition every n iterations
    let every = std::env::var("T3_LOG")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(iterations);
    let mut done = 0;
    while done < iterations {
        let chunk = every.min(iterations - done);
        let (it, r) = s.solve(1e-7, chunk, |_, _| {});
        done += it;
        let (start, end) = transition(&s, p);
        println!(
            "{} {}: {done} iterations, u {:.1e} p {:.1e} k {:.1e} ω {:.1e}, transition {start:.3e} to {end:.3e}",
            p.name, label, r.u[0], r.p, r.turbulence[0], r.turbulence[1]
        );
        if it < chunk {
            break;
        }
    }
    s
}

/// (Re_x, C_f) of the plate's wall faces past Re_x = 2e4 (clear of the leading edge).
pub fn cf_by_re(s: &Simple, p: &Plate) -> Vec<(f64, f64)> {
    skin_friction(s, p)
        .into_iter()
        .map(|(x, c)| (p.u * x / p.nu, c))
        .filter(|q| q.0 > 2e4)
        .collect()
}

/// Where transition starts and ends: the start at the minimum of C_f, the end where C_f then
/// first reaches 90 % of the turbulent law. NaN for both when C_f never rises 10 % above its
/// minimum (the boundary layer stays laminar).
pub fn transition(s: &Simple, p: &Plate) -> (f64, f64) {
    let cf = cf_by_re(s, p);
    let end = cf.iter().find(|q| q.1 > 0.9 * turbulent(q.0)).map(|q| q.0);
    let laminar = cf.iter().filter(|q| end.is_none_or(|e| q.0 <= e));
    let Some(&(start, min)) = laminar.min_by(|a, b| a.1.total_cmp(&b.1)) else {
        return (f64::NAN, f64::NAN);
    };
    if !cf.iter().any(|q| q.0 > start && q.1 > 1.1 * min) {
        return (f64::NAN, f64::NAN);
    }
    (start, end.unwrap_or(f64::NAN))
}

/// C_f at `re` (interpolated), relative to `law` there, in percent.
pub fn off_law(s: &Simple, p: &Plate, re: f64, law: fn(f64) -> f64) -> f64 {
    let cf = cf_by_re(s, p);
    let k = cf.iter().position(|q| q.0 > re).unwrap();
    let (a, b) = (cf[k - 1], cf[k]);
    let c = a.1 + (b.1 - a.1) * (re - a.0) / (b.0 - a.0);
    100.0 * (c / law(re) - 1.0)
}

/// With `T3_PROFILE=x1,x2,…` (m), print the boundary layer across the plate at each x: y, u/U,
/// γ, k, ν_t/ν, R_T = k/(νω) and Tu_L = 100 √(2k/3)/(ω y), every few cells up to 3 δ.
pub fn profiles(s: &Simple, p: &Plate) {
    let Ok(list) = std::env::var("T3_PROFILE") else { return };
    let Some(t) = s.turbulence.as_ref() else { return };
    let cc = s.m.mesh.cell_centres();
    let (k, w, nut) = (t.k().unwrap(), t.omega().unwrap(), t.nut());
    let gamma = t
        .sst()
        .and_then(|m| m.transition.as_ref())
        .map(|g| g.gamma.cells.clone());
    for x in list.split(',').filter_map(|v| v.trim().parse::<f64>().ok()) {
        // the column of cells whose centres are nearest to x
        let near = (0..cc.len())
            .min_by(|&a, &b| (cc[a][0] - x).abs().total_cmp(&(cc[b][0] - x).abs()))
            .unwrap();
        let mut col: Vec<usize> = (0..cc.len())
            .filter(|&c| (cc[c][0] - cc[near][0]).abs() < 1e-9)
            .collect();
        col.sort_by(|&a, &b| cc[a][1].total_cmp(&cc[b][1]));
        let re = p.u * cc[near][0] / p.nu;
        let delta = 5.0 * cc[near][0] / re.sqrt();
        println!(
            "{} profile at x {:.3} (Re_x {re:.3e}), Blasius δ {:.2} mm",
            p.name,
            cc[near][0],
            1e3 * delta
        );
        println!("      y mm     u/U      γ          k      νt/ν      R_T     Tu_L");
        for (i, &c) in col.iter().enumerate() {
            let y = cc[c][1];
            if y > 3.0 * delta {
                break;
            }
            if i % 3 != 0 {
                continue;
            }
            let g = gamma.as_ref().map_or(1.0, |g| g[c]);
            println!(
                "{:9.4} {:7.4} {:6.3} {:10.3e} {:8.3} {:8.3} {:8.3}",
                1e3 * y,
                s.u[0].cells[c] / p.u,
                g,
                k[c],
                nut[c] / p.nu,
                k[c] / (p.nu * w[c]),
                100.0 * (2.0 * k[c] / 3.0).sqrt() / (w[c] * y)
            );
        }
    }
}

/// The measured transition of `case` ("T3A" or "T3A-") as cited in
/// validation/fv-transition-plate/reference.csv, found there as [`transition`] finds it in a run
/// (least C_f; then 90 % of the turbulent law): (Re_x of the start, Re_x of the end), the end
/// NaN where the measurements stop before it.
pub fn cited_transition(case: &str) -> (f64, f64) {
    let text = include_str!("../../validation/fv-transition-plate/reference.csv");
    let value = |metric: &str| {
        text.lines()
            .map(|l| l.split(',').map(str::trim).collect::<Vec<_>>())
            .find(|c| c.len() > 2 && c[0] == case && c[1] == metric)
            .map_or(f64::NAN, |c| c[2].parse().unwrap())
    };
    let start = value("transition_start_re_x");
    assert!(start.is_finite(), "reference.csv has no transition start for {case}");
    (start, value("transition_end_re_x"))
}

/// One measured station of the ERCOFTAC T3 series.
#[derive(Clone, Copy, Debug)]
pub struct Station {
    pub x: f64,
    pub re_x: f64,
    pub cf: f64,
    /// Free-stream turbulence intensity, %.
    pub tu: f64,
}

/// The measured stations of `case` from validation/fv-transition-plate/measurements.local.csv.
/// The station data are not in the repository (their licence does not allow it): whoever has
/// fetched them puts them in that git-ignored file (README.md of the case says where to get them
/// and gives the columns). None without the file or without rows for `case`.
pub fn measured(case: &str) -> Option<Vec<Station>> {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../validation/fv-transition-plate/measurements.local.csv"
    );
    // a packaged test binary looks for a path of the machine that built it: any failure to see
    // the file there means there is none
    if !std::path::Path::new(path).exists() {
        return None;
    }
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let stations: Vec<Station> = text
        .trim_start_matches('\u{feff}')
        .lines()
        .map(|l| l.split(',').map(str::trim).collect::<Vec<_>>())
        .filter(|c| c[0] == case)
        .map(|c| {
            let v = |i: usize| {
                c.get(i)
                    .and_then(|s| s.parse::<f64>().ok())
                    .unwrap_or_else(|| panic!("{path}: expected case,x_m,re_x,cf,tu_percent: {c:?}"))
            };
            Station {
                x: v(1),
                re_x: v(2),
                cf: v(3),
                tu: v(4),
            }
        })
        .collect();
    (!stations.is_empty()).then_some(stations)
}

/// C_f of the run at `re` (interpolated between wall faces).
pub fn cf_at_re(s: &Simple, p: &Plate, re: f64) -> f64 {
    let cf = cf_by_re(s, p);
    let k = cf.iter().position(|q| q.0 > re).unwrap_or(cf.len() - 1).max(1);
    let (a, b) = (cf[k - 1], cf[k]);
    a.1 + (b.1 - a.1) * (re - a.0) / (b.0 - a.0)
}

/// The run against the local measurements of `case` ([`measured`]), station by station at the
/// same Re_x (the measured free stream is a few percent slower than the nominal one, so x
/// differs): prints them and returns (Re_x, measured C_f, computed C_f, difference in %).
/// Without the file it says so and returns nothing.
pub fn compare(s: &Simple, p: &Plate, case: &str) -> Vec<(f64, f64, f64, f64)> {
    let Some(stations) = measured(case) else {
        println!("{case}: station-by-station comparison skipped, no measurements.local.csv rows (see validation/fv-transition-plate/README.md)");
        return vec![];
    };
    let len = p.u * p.length / p.nu;
    let rows: Vec<(f64, f64, f64, f64)> = stations
        .iter()
        .filter(|m| m.re_x > 2e4 && m.re_x < len)
        .map(|m| {
            let c = cf_at_re(s, p, m.re_x);
            let tu = 100.0 * free_stream_tu(s, p, m.x, 0.2);
            println!(
                "{case} Re_x {:8.3e}  measured C_f {:.6}  computed {c:.6}  {:+6.1} %  Tu measured {:.2} %, computed {tu:.2} %",
                m.re_x,
                m.cf,
                100.0 * (c / m.cf - 1.0),
                m.tu
            );
            (m.re_x, m.cf, c, 100.0 * (c / m.cf - 1.0))
        })
        .collect();
    rows
}

/// The least and greatest difference of C_f from `law`, in percent, over the plate's wall faces
/// with Re_x between `from` and `to`.
pub fn band(s: &Simple, p: &Plate, from: f64, to: f64, law: fn(f64) -> f64) -> (f64, f64) {
    let off: Vec<f64> = cf_by_re(s, p)
        .into_iter()
        .filter(|q| q.0 > from && q.0 < to)
        .map(|q| 100.0 * (q.1 / law(q.0) - 1.0))
        .collect();
    assert!(!off.is_empty(), "no wall faces from Re_x {from:.3e} to {to:.3e}");
    (
        off.iter().copied().fold(f64::INFINITY, f64::min),
        off.iter().copied().fold(f64::NEG_INFINITY, f64::max),
    )
}

/// The mesh of the T3 tests: 10 columns ahead of the plate; along it columns from 1 mm at the
/// leading edge growing by 1.1 up to Re_x 20 000 wide (1.5 cm on T3A−: where it turns, the
/// onset moves upstream on wider columns), then even; 60 rows to 0.5 m from 15 µm (y+ below
/// 0.5 on the turbulent part). `T3_MESH=nx_up,nx,ny` gives `nx` columns growing geometrically
/// from 1 mm instead, and T3_ROWS=ny other rows.
pub fn mesh_for(p: &Plate) -> PolyMesh {
    let n: Vec<usize> = std::env::var("T3_MESH")
        .ok()
        .map(|v| v.split(',').filter_map(|x| x.trim().parse().ok()).collect())
        .unwrap_or_default();
    if n.len() == 3 {
        return plate_mesh(p, n[0], &graded(n[1], p.length, 1e-3), n[2], 0.5, 1.5e-5);
    }
    let rows = std::env::var("T3_ROWS").ok().and_then(|v| v.parse().ok()).unwrap_or(60);
    let along = columns(p.length, 1e-3, 1.1, 2e4 * p.nu / p.u);
    println!("{}: {} columns along the plate, {rows} rows", p.name, along.len() - 1);
    plate_mesh(p, 10, &along, rows, 0.5, 1.5e-5)
}

/// (x, C_f) of the plate's wall faces, from the leading edge.
pub fn skin_friction(s: &Simple, p: &Plate) -> Vec<(f64, f64)> {
    let faces = s.face_forces(&["plate"]);
    let plate = s.m.mesh.patch("plate").unwrap();
    let sf = s.m.mesh.face_areas();
    let q = 0.5 * p.u * p.u;
    let mut v: Vec<(f64, f64)> = faces
        .iter()
        .enumerate()
        .map(|(i, (c, f))| (c[0], f[0] / fluidcraft_mesh::geom::norm(sf[plate.start + i]) / q))
        .collect();
    v.sort_by(|a, b| a.0.total_cmp(&b.0));
    v
}

/// Blasius: C_f = 0.664 / √Re_x.
pub fn blasius(re_x: f64) -> f64 {
    0.664 / re_x.sqrt()
}

/// Turbulent flat plate from the leading edge: C_f = 0.0592 Re_x^(−1/5) (Schlichting).
pub fn turbulent(re_x: f64) -> f64 {
    0.0592 * re_x.powf(-0.2)
}

/// Free-stream turbulence intensity (k at the cell nearest to (x, y)) along the plate.
pub fn free_stream_tu(s: &Simple, p: &Plate, x: f64, y: f64) -> f64 {
    let cc = s.m.mesh.cell_centres();
    let c = (0..cc.len())
        .min_by(|&a, &b| {
            let da = (cc[a][0] - x).powi(2) + (cc[a][1] - y).powi(2);
            let db = (cc[b][0] - x).powi(2) + (cc[b][1] - y).powi(2);
            da.total_cmp(&db)
        })
        .unwrap();
    let k = s.turbulence.as_ref().map_or(0.0, |t| t.k().unwrap()[c]);
    (2.0 * k / 3.0).sqrt() / p.u
}

/// Print C_f against Blasius and the turbulent law at a few Re_x, and return where transition
/// starts and ends ([`transition`]).
pub fn report(s: &Simple, p: &Plate) -> (f64, f64) {
    let cf = skin_friction(s, p);
    let (start, end) = transition(s, p);
    for re in [2e4, 5e4, 1e5, 1.5e5, 2e5, 3e5, 4e5, 6e5, 8e5, 1e6, 1.5e6, 2e6, 3e6] {
        let x = re * p.nu / p.u;
        if x > p.length {
            break;
        }
        let k = cf.iter().position(|q| q.0 > x).unwrap();
        let (a, b) = (cf[k - 1], cf[k]);
        let c = a.1 + (b.1 - a.1) * (x - a.0) / (b.0 - a.0);
        println!(
            "Re_x {re:8.2e}  x {x:6.3}  C_f {c:.5}  Blasius {:.5}  turbulent {:.5}  Tu {:.2} %",
            blasius(re),
            turbulent(re),
            100.0 * free_stream_tu(s, p, x, 0.2)
        );
    }
    println!(
        "{}: transition starts near Re_x {start:.3e}, ends near {end:.3e}",
        p.name
    );
    profiles(s, p);
    (start, end)
}

/// T3A, 3 % free-stream turbulence at the leading edge: bypass transition between Re_x of
/// about 1.35e5 (least C_f) and 2.7e5 (turbulent) in the experiment. Measured on the test mesh
/// (VALIDATION.md): start +13 %, end −4 %; C_f against the laminar and turbulent laws as in
/// tolerances.toml.
#[test]
fn t3a_turns_turbulent_on_the_plate() {
    let p = T3A;
    let s = solve(&p, mesh_for(&p), Some(Model::KOmegaSstGamma), 4000);
    let (start, end) = report(&s, &p);
    let (m_start, m_end) = cited_transition("T3A");
    println!("T3A measured: transition starts near Re_x {m_start:.3e}, ends near {m_end:.3e}");
    let rows = compare(&s, &p, "T3A");
    assert!(
        (start / m_start - 1.0).abs() < 0.2,
        "start {start:.3e}, measured {m_start:.3e}"
    );
    assert!((end / m_end - 1.0).abs() < 0.1, "end {end:.3e}, measured {m_end:.3e}");
    // the laminar part (free-stream turbulence raises it above Blasius) and the turbulent part;
    // in between C_f follows the onset
    let (lo, hi) = band(&s, &p, 2e4, 0.8 * m_start, blasius);
    println!("T3A laminar: C_f {lo:+.1} to {hi:+.1} % from Blasius");
    assert!(lo > 0.0 && hi < 25.0, "laminar: {lo:+.1} to {hi:+.1} % from Blasius");
    let (lo, hi) = band(&s, &p, 1.3 * m_end, f64::INFINITY, turbulent);
    println!("T3A turbulent: C_f {lo:+.1} to {hi:+.1} % from the turbulent law");
    assert!(lo > -6.0 && hi < 6.0, "turbulent: {lo:+.1} to {hi:+.1} % from the law");
    // with the station data, against the measured C_f itself
    for (re, _, _, d) in rows {
        if re < 0.8 * m_start {
            assert!(d.abs() < 15.0, "laminar, Re_x {re:.3e}: {d:+.1} %");
        }
        if re > 1.3 * m_end {
            assert!(d.abs() < 6.0, "turbulent, Re_x {re:.3e}: {d:+.1} %");
        }
    }
}

/// T3A−, 0.9 % free-stream turbulence: transition far down the plate, from Re_x of about
/// 1.44e6 in the experiment and still under way where the measurements end (2.0e6). Measured
/// on the test mesh: start −7 %; the model then turns turbulent within Re_x 1e5, where the
/// experiment takes more than 6e5 (VALIDATION.md).
#[test]
fn t3a_minus_turns_turbulent_on_the_plate() {
    let p = T3A_MINUS;
    let s = solve(&p, mesh_for(&p), Some(Model::KOmegaSstGamma), 4000);
    let (start, end) = report(&s, &p);
    let (m_start, _) = cited_transition("T3A-");
    println!("T3A- measured: transition starts near Re_x {m_start:.3e}, not finished by 2.0e6");
    let rows = compare(&s, &p, "T3A-");
    assert!(
        (start / m_start - 1.0).abs() < 0.15,
        "start {start:.3e}, measured {m_start:.3e}"
    );
    assert!(end.is_finite() && end > start, "transition {start:.3e} to {end:.3e}");
    let (lo, hi) = band(&s, &p, 2e4, 0.8 * m_start, blasius);
    println!("T3A- laminar: C_f {lo:+.1} to {hi:+.1} % from Blasius");
    assert!(lo > -3.0 && hi < 10.0, "laminar: {lo:+.1} to {hi:+.1} % from Blasius");
    for (re, _, _, d) in rows {
        if re < 0.8 * m_start {
            assert!(d.abs() < 12.0, "laminar, Re_x {re:.3e}: {d:+.1} %");
        }
    }
}

/// The same plate without a turbulence model: the solver's own laminar skin friction on the
/// test mesh, the baseline for the transition model's laminar part. It lies 2–4 % above
/// Blasius: the boundary layer's displacement narrows the 0.5 m tall channel and speeds up
/// the free stream downstream (about 1 % at the end), and the long cells there add the rest.
#[test]
fn the_laminar_plate_follows_blasius() {
    let p = T3A;
    let s = solve(&p, mesh_for(&p), None, 4000);
    report(&s, &p);
    for re in [5e4, 1e5, 3e5, 6e5] {
        let off = off_law(&s, &p, re, blasius);
        println!("Re_x {re:.1e}: C_f {off:+.1} % from Blasius");
        assert!(off.abs() < 5.0, "Re_x {re}: {off} %");
    }
}
