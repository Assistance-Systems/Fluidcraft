//! Parameter studies: run a case once per design point, with part values changed, and
//! collect the reports in one table.
//!
//! A variable names a part and one of its values (`Wing/param.span` for a SolidCraft design
//! parameter, `Wing/rotate.y` for placement, `Ball/radius` for a shape) and lists the values to
//! try. Variables are combined as a full grid (every combination) or side by side (`zip`: the
//! first values together, then the second, ...). Each design point rebuilds its geometry from
//! the part's source, so a parametric part is remade by SolidCraft, never stretched triangles.
//!
//! ```toml
//! [study]
//! combine = "grid"
//! [[study.variables]]
//! target = "Wing/param.angle"
//! values = ["0 deg", "4 deg", "8 deg"]
//! ```

use crate::case::Case;
use crate::parts;
use serde::{Deserialize, Serialize};
use std::fmt::Write as _;
use std::io;
use std::path::Path;

/// Most design points one study may have.
pub const MAX_POINTS: usize = 10_000;

/// A value in a study: a number or text (an expression with a unit).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Value {
    Number(f64),
    Text(String),
}

impl std::fmt::Display for Value {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Value::Number(n) => write!(f, "{n}"),
            Value::Text(t) => f.write_str(t),
        }
    }
}

/// One thing a study changes.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Variable {
    /// `Part/value`, e.g. `Wing/param.span` or `Wing/rotate.y`.
    pub target: String,
    pub values: Vec<Value>,
}

/// How the variables' values are combined into design points.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Combine {
    /// Every combination.
    #[default]
    Grid,
    /// The n-th values of all variables together; all lists must be equally long.
    Zip,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Study {
    pub combine: Combine,
    pub variables: Vec<Variable>,
}

/// One design point: a value for each variable, in the study's order.
pub type Point = Vec<(String, String)>;

impl Study {
    pub fn is_empty(&self) -> bool {
        self.variables.is_empty()
    }

    /// The design points, in run order.
    pub fn points(&self) -> Result<Vec<Point>, String> {
        if self.variables.is_empty() {
            return Err("the study has no variables".into());
        }
        for v in &self.variables {
            parts::split_target(&v.target)?;
            if v.values.is_empty() {
                return Err(format!("study variable {} has no values", v.target));
            }
        }
        let vals = |v: &Variable| v.values.iter().map(|x| x.to_string()).collect::<Vec<_>>();
        match self.combine {
            Combine::Zip => {
                let n = self.variables[0].values.len();
                if let Some(v) = self.variables.iter().find(|v| v.values.len() != n) {
                    return Err(format!("with combine = \"zip\" every variable needs {n} values, and {} has {}", v.target, v.values.len()));
                }
                Ok((0..n).map(|i| self.variables.iter().map(|v| (v.target.clone(), vals(v)[i].clone())).collect()).collect())
            }
            Combine::Grid => {
                let total = self.variables.iter().try_fold(1usize, |acc, v| acc.checked_mul(v.values.len())).filter(|&n| n <= MAX_POINTS);
                if total.is_none() {
                    return Err(format!("the study has more than {MAX_POINTS} design points"));
                }
                let mut pts: Vec<Point> = vec![vec![]];
                for v in &self.variables {
                    let vs = vals(v);
                    pts = pts.into_iter().flat_map(|p| vs.iter().map(move |x| [p.clone(), vec![(v.target.clone(), x.clone())]].concat())).collect();
                }
                Ok(pts)
            }
        }
    }
}

/// The case for one design point: the study's values set on its parts, output in `out`.
pub fn point_case(case: &Case, point: &Point, out: &Path) -> Result<Case, String> {
    let mut c = case.clone();
    for (t, v) in point {
        parts::set(&mut c.tunnel.parts, t, v)?;
    }
    c.tunnel.out = out.to_path_buf();
    c.study = Study::default();
    Ok(c)
}

fn csv_field(s: &str) -> String {
    if s.contains([',', '"', '\n']) {
        format!("\"{}\"", s.replace('"', "\"\""))
    } else {
        s.to_string()
    }
}

/// Run every design point of the case's study from the command line. Each point's results go
/// to `point_NNN` in the case's output folder, and `study.csv` there gets one row per point
/// with the values and the reports. A point that fails is recorded and the study goes on.
pub fn run(case: &Case) -> io::Result<()> {
    // every point runs on the lattice Boltzmann solver, on the GPU when the case asks for it and falling back to the
    // CPU, with a warning, when it cannot be used (see tunnel::run_from)
    crate::tunnel::require_lattice(case)?;
    if case.tunnel.parts.is_empty() {
        return Err(io::Error::other("a study changes parts, and the case has none: add [[tunnel.parts]] to the case file"));
    }
    let points = case.study.points().map_err(io::Error::other)?;
    let out = case.tunnel.out.clone();
    std::fs::create_dir_all(&out)?;
    // check every point before the first long run
    let cases: Vec<Case> = points
        .iter()
        .enumerate()
        .map(|(i, p)| point_case(case, p, &out.join(format!("point_{i:03}"))))
        .collect::<Result<_, _>>()
        .map_err(io::Error::other)?;
    let mut csv = String::from("point");
    for v in &case.study.variables {
        csv += &format!(",{}", csv_field(&v.target));
    }
    csv += ",C_D,Fx_N,Fy_N,Fz_N";
    for r in case.reports.iter() {
        let u = if r.unit().is_empty() { String::new() } else { format!(" ({})", r.unit()) };
        csv += &format!(",{}", csv_field(&format!("{}{u}", r.name)));
    }
    csv += ",status\n";
    let file = out.join("study.csv");
    let (mut ok, mut failed) = (0, 0);
    for (i, (p, c)) in points.iter().zip(&cases).enumerate() {
        println!("=== design point {}/{}: {}", i + 1, points.len(), p.iter().map(|(t, v)| format!("{t} = {v}")).collect::<Vec<_>>().join(", "));
        let mut row = format!("{i}");
        for (_, v) in p {
            row += &format!(",{}", csv_field(v));
        }
        match crate::tunnel::run(c) {
            Ok(s) => {
                ok += 1;
                let _ = write!(row, ",{:.6},{:.6e},{:.6e},{:.6e}", s.cd, s.force[0], s.force[1], s.force[2]);
                for (_, v, _) in &s.reports {
                    let _ = write!(row, ",{v:.6e}");
                }
                row += ",ok";
            }
            Err(e) => {
                failed += 1;
                eprintln!("design point {i} failed: {e}");
                row += &",".repeat(4 + case.reports.len());
                row += &format!(",{}", csv_field(&format!("failed: {e}")));
            }
        }
        csv += &row;
        csv.push('\n');
        // written after every point, so a long study can be followed and stopped
        std::fs::write(&file, &csv)?;
    }
    println!("study finished: {ok} design points ran, {failed} failed; table in {}", file.display());
    if ok == 0 {
        return Err(io::Error::other("no design point ran"));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parts::{Part, PartSource, Placement};

    fn var(t: &str, v: &[f64]) -> Variable {
        Variable { target: t.into(), values: v.iter().map(|&x| Value::Number(x)).collect() }
    }

    #[test]
    fn grid_and_zip_points() {
        let s = Study { combine: Combine::Grid, variables: vec![var("A/scale", &[1.0, 2.0]), var("A/rotate.z", &[0.0, 10.0, 20.0])] };
        let p = s.points().unwrap();
        assert_eq!(p.len(), 6);
        assert_eq!(p[1], vec![("A/scale".to_string(), "1".to_string()), ("A/rotate.z".to_string(), "10".to_string())]);
        let z = Study { combine: Combine::Zip, ..s.clone() };
        assert!(z.points().is_err(), "unequal lists");
        let z = Study { combine: Combine::Zip, variables: vec![var("A/scale", &[1.0, 2.0]), var("A/rotate.z", &[0.0, 10.0])] };
        assert_eq!(z.points().unwrap().len(), 2);
        assert!(Study::default().points().is_err());
        assert!(Study { variables: vec![var("scale", &[1.0])], ..Default::default() }.points().is_err());
        let huge = Study { variables: (0..5).map(|i| var(&format!("A/v{i}"), &[0.0; 10])).collect(), ..Default::default() };
        assert!(huge.points().is_err());
    }

    #[test]
    fn point_case_sets_part_values_and_toml_round_trips() {
        let mut c = Case::default();
        c.tunnel.parts.push(Part { name: "Ball".into(), source: PartSource::Sphere { radius: 0.05 }, placement: Placement::default(), surface_ops: vec![], feature_angle: crate::parts::auto_feature_angle() });
        c.study = Study { combine: Combine::Grid, variables: vec![Variable { target: "Ball/radius".into(), values: vec![Value::Text("40 mm".into()), Value::Number(0.06)] }] };
        let text = c.to_toml().unwrap();
        let back = Case::from_toml(&text).unwrap();
        assert_eq!(back.study, c.study, "{text}");
        assert_eq!(back.tunnel.parts, c.tunnel.parts, "{text}");
        let pts = c.study.points().unwrap();
        let pc = point_case(&c, &pts[0], Path::new("out/p0")).unwrap();
        assert_eq!(pc.tunnel.parts[0].source, PartSource::Sphere { radius: 0.04 });
        assert!(pc.study.is_empty());
        let bad = vec![("Ball/size.x".to_string(), "1".to_string())];
        assert!(point_case(&c, &bad, Path::new("x")).is_err());
    }

    #[test]
    fn example_cases_load() {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/parts");
        let ball = Case::load(&dir.join("ball_study.fluidcraft.toml")).unwrap();
        assert_eq!(ball.study.points().unwrap().len(), 3);
        let s = ball.tunnel.parts[0].surface(Path::new(".")).unwrap();
        assert_eq!(s.groups, vec!["Ball/Surface"]);
        let wing = Case::load(&dir.join("wing_study.fluidcraft.toml")).unwrap();
        assert_eq!(wing.study.points().unwrap().len(), 6);
        let PartSource::Parametric { design, parameters, .. } = &wing.tunnel.parts[0].source else { panic!("parametric") };
        assert_eq!(design, &dir.join("wing.sc"), "relative to the case file");
        assert_eq!(parameters["span"], "300 mm");
        assert_eq!(wing.tunnel.parts[0].placement.rotate, [0.0, -4.0, 0.0]);
        let p = point_case(&wing, &wing.study.points().unwrap()[5], Path::new("o")).unwrap();
        let PartSource::Parametric { parameters, .. } = &p.tunnel.parts[0].source else { panic!("parametric") };
        assert_eq!(parameters["chord"], "100 mm");
        assert_eq!(p.tunnel.parts[0].placement.rotate[1], -8.0);
    }

    #[test]
    fn a_study_of_a_finite_volume_case_is_refused_before_any_point_runs() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-study-fv-{}", std::process::id()));
        let mut c = Case::default();
        c.tunnel.parts.push(Part { name: "Ball".into(), source: PartSource::Sphere { radius: 0.01 }, placement: Placement::default(), surface_ops: vec![], feature_angle: crate::parts::auto_feature_angle() });
        c.tunnel.out = dir.clone();
        c.solver.method = crate::case::SolverMethod::FvRans { time: Default::default(), turbulence: Default::default() };
        c.study = Study { combine: Combine::Grid, variables: vec![var("Ball/radius", &[0.01, 0.02])] };
        let e = run(&c).unwrap_err().to_string();
        assert!(e.contains("Finite volume RANS") && e.contains("lattice Boltzmann cases only"), "{e}");
        assert!(!dir.exists(), "no output folder was made");
    }

    #[test]
    fn study_runs_a_sphere_radius_sweep() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-study-{}", std::process::id()));
        let mut c = Case::default();
        c.tunnel.parts.push(Part { name: "Ball".into(), source: PartSource::Sphere { radius: 0.01 }, placement: Placement::default(), surface_ops: vec![], feature_angle: crate::parts::auto_feature_angle() });
        c.tunnel.speed = 0.1;
        c.tunnel.nu = 1e-4;
        c.tunnel.out = dir.clone();
        if let Some(m) = c.meshes.get_mut(0) {
            m.kind = crate::case::MeshKind::Lattice { cells: 6 };
        }
        if let Some(s) = c.stopping.get_mut(0) {
            s.kind = crate::case::StopKind::FlowThroughs { passes: 0.05 };
        }
        if let crate::case::SolverMethod::Lbm { gpu, .. } = &mut c.solver.method {
            *gpu = false;
        }
        c.study = Study { combine: Combine::Grid, variables: vec![var("Ball/radius", &[0.01, 0.02])] };
        run(&c).unwrap();
        let table = std::fs::read_to_string(dir.join("study.csv")).unwrap();
        let rows: Vec<&str> = table.lines().collect();
        assert_eq!(rows.len(), 3, "{table}");
        assert!(rows[0].starts_with("point,Ball/radius,C_D"), "{table}");
        assert!(rows[1].ends_with(",ok") && rows[2].ends_with(",ok"), "{table}");
        assert!(dir.join("point_001").join("forces.csv").is_file());
        let _ = std::fs::remove_dir_all(&dir);
    }
}
