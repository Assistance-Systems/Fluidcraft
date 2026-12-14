//! Rebuilding SolidCraft designs for parametric parts.
//!
//! FluidCraft runs SolidCraft's own command-line tool, `solidcraft-cli`, in the background: it
//! opens the design, sets the parameter values, rebuilds the model and exports it as a 3MF with
//! face tags; a second call lists each body's faces with their persistent names. A STEP file
//! goes the same way, without parameters: SolidCraft opens it as a design. SolidCraft is a
//! separate program (MIT/Apache-2.0) and is not built into FluidCraft.
//!
//! The tool is found through the `FLUIDCRAFT_SOLIDCRAFT_CLI` environment variable, then `PATH`,
//! then the default install folders. Results are cached by the design's bytes and the
//! parameter values, so a case runs again without a rebuild.

use crate::threemf;
use serde_json::{json, Value};
use std::collections::hash_map::DefaultHasher;
use std::collections::BTreeMap;
use std::hash::{Hash, Hasher};
use std::path::{Path, PathBuf};

/// One rebuilt body and the name of each of its CAD faces (by face index).
#[derive(Clone, Debug, PartialEq)]
pub struct Built {
    pub body: threemf::Body,
    pub face_names: Vec<Option<String>>,
}

/// Environment variable naming the `solidcraft-cli` executable.
pub const CLI_ENV: &str = "FLUIDCRAFT_SOLIDCRAFT_CLI";

/// Held by every test that reads or sets [`CLI_ENV`]: the tests run on several threads of one
/// process, and one of them sets the variable to a stand-in for `solidcraft-cli`.
#[cfg(test)]
pub(crate) static CLI_ENV_LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());

/// Take [`CLI_ENV_LOCK`], also after a test that held it failed.
#[cfg(test)]
pub(crate) fn lock_cli_env() -> std::sync::MutexGuard<'static, ()> {
    CLI_ENV_LOCK.lock().unwrap_or_else(std::sync::PoisonError::into_inner)
}

/// Sets [`CLI_ENV`] for a test and puts back the value it had when dropped, also when the test
/// fails. Hold [`lock_cli_env`] while it lives.
#[cfg(test)]
pub(crate) struct CliEnv(Option<std::ffi::OsString>);

#[cfg(test)]
impl CliEnv {
    pub(crate) fn set(value: impl AsRef<std::ffi::OsStr>) -> CliEnv {
        let old = std::env::var_os(CLI_ENV);
        // SAFETY: every test that reads or sets the variable holds CLI_ENV_LOCK
        unsafe { std::env::set_var(CLI_ENV, value) };
        CliEnv(old)
    }
}

#[cfg(test)]
impl Drop for CliEnv {
    fn drop(&mut self) {
        // SAFETY: every test that reads or sets the variable holds CLI_ENV_LOCK
        match self.0.take() {
            Some(v) => unsafe { std::env::set_var(CLI_ENV, v) },
            None => unsafe { std::env::remove_var(CLI_ENV) },
        }
    }
}

fn exe_name() -> &'static str {
    if cfg!(windows) {
        "solidcraft-cli.exe"
    } else {
        "solidcraft-cli"
    }
}

/// The `solidcraft-cli` executable to use.
pub fn cli() -> Result<PathBuf, String> {
    if let Some(p) = std::env::var_os(CLI_ENV).filter(|p| !p.is_empty()) {
        let p = PathBuf::from(p);
        return if p.is_file() { Ok(p) } else { Err(format!("{CLI_ENV} names {}, which is not a file", p.display())) };
    }
    if let Some(path) = std::env::var_os("PATH") {
        for dir in std::env::split_paths(&path) {
            let p = dir.join(exe_name());
            if p.is_file() {
                return Ok(p);
            }
        }
    }
    let mut known: Vec<PathBuf> = vec![];
    if cfg!(windows) {
        for var in ["ProgramFiles", "LOCALAPPDATA"] {
            if let Some(base) = std::env::var_os(var) {
                known.push(PathBuf::from(&base).join("SolidCraft").join(exe_name()));
                known.push(PathBuf::from(base).join("Programs").join("SolidCraft").join(exe_name()));
            }
        }
    } else if cfg!(target_os = "macos") {
        known.push("/Applications/SolidCraft.app/Contents/MacOS/solidcraft-cli".into());
    } else {
        known.push("/usr/bin/solidcraft-cli".into());
    }
    known.into_iter().find(|p| p.is_file()).ok_or_else(|| {
        format!("SolidCraft's command-line tool (solidcraft-cli) was not found: install SolidCraft from solidcraft.io, or set {CLI_ENV} to the full path of solidcraft-cli")
    })
}

fn cache_dir(design: &Path, params: &BTreeMap<String, String>, cli: &Path) -> Result<PathBuf, String> {
    let bytes = std::fs::read(design).map_err(|e| format!("{}: {e}", design.display()))?;
    let mut h = DefaultHasher::new();
    bytes.hash(&mut h);
    params.hash(&mut h);
    cli.hash(&mut h);
    if let Ok(m) = std::fs::metadata(cli).and_then(|m| m.modified()) {
        m.hash(&mut h);
    }
    Ok(std::env::temp_dir().join("fluidcraft-solidcraft").join(format!("{:016x}", h.finish())))
}

/// Run one command script on the design with the parameter values; returns its results.
fn run_script(cli: &Path, design: &Path, params_file: &Path, dir: &Path, name: &str, commands: Value) -> Result<Value, String> {
    let script = dir.join(format!("{name}.json"));
    let out = dir.join(format!("{name}-results.json"));
    std::fs::write(&script, serde_json::to_vec_pretty(&json!({ "commands": commands })).map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
    let o = crate::process::command(cli)
        .arg("run")
        .arg("--in")
        .arg(design)
        .arg("--params-file")
        .arg(params_file)
        .arg("--results")
        .arg("--quiet")
        .arg("--json-out")
        .arg(&out)
        .arg(&script)
        .output()
        .map_err(|e| format!("could not start {}: {e}", cli.display()))?;
    if !o.status.success() {
        let err = String::from_utf8_lossy(&o.stderr);
        return Err(format!("SolidCraft could not rebuild {}: {}", design.display(), err.trim()));
    }
    let text = std::fs::read_to_string(&out).map_err(|e| format!("SolidCraft wrote no results: {e}"))?;
    serde_json::from_str(&text).map_err(|e| format!("SolidCraft's results could not be read: {e}"))
}

/// The results of a script run as a list, one per command.
fn results_list(v: &Value) -> Vec<&Value> {
    match v {
        Value::Array(a) => a.iter().collect(),
        Value::Object(o) => o.get("results").and_then(Value::as_array).map(|a| a.iter().collect()).unwrap_or_default(),
        _ => vec![],
    }
}

/// Face names by face index from a `model.faces` result.
pub fn face_names(result: &Value) -> Vec<Option<String>> {
    let faces = result.get("faces").or_else(|| result.get("result").and_then(|r| r.get("faces")));
    let mut names: Vec<Option<String>> = vec![];
    for f in faces.and_then(Value::as_array).into_iter().flatten() {
        let Some(i) = f.get("index").and_then(Value::as_u64) else { continue };
        let i = i as usize;
        if i >= 1 << 24 {
            continue;
        }
        if names.len() <= i {
            names.resize(i + 1, None);
        }
        names[i] = f.get("name").and_then(Value::as_str).map(str::to_string);
    }
    names
}

/// Rebuild `design` (a SolidCraft design, or a STEP file) with `params` and return its bodies,
/// in metres, with CAD face names.
pub fn rebuild(design: &Path, params: &BTreeMap<String, String>) -> Result<Vec<Built>, String> {
    let cli = cli()?;
    let dir = cache_dir(design, params, &cli)?;
    let model = dir.join("model.3mf");
    let names_file = dir.join("faces.json");
    if model.is_file() && names_file.is_file() {
        if let (Ok(bodies), Ok(text)) = (threemf::read(&model), std::fs::read_to_string(&names_file)) {
            if let Ok(names) = serde_json::from_str::<Vec<Vec<Option<String>>>>(&text) {
                if names.len() == bodies.len() {
                    return Ok(bodies.into_iter().zip(names).map(|(body, face_names)| Built { body, face_names }).collect());
                }
            }
        }
    }
    std::fs::create_dir_all(&dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let params_file = dir.join("parameters.json");
    std::fs::write(&params_file, serde_json::to_vec_pretty(params).map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
    run_script(&cli, design, &params_file, &dir, "export", json!([{ "command": "file.export", "params": { "path": model, "format": "3mf-tagged" } }]))?;
    let bodies = threemf::read(&model).map_err(|e| format!("the model SolidCraft exported could not be read: {e}"))?;
    if bodies.is_empty() {
        return Err(format!("{} has no bodies", design.display()));
    }
    let faces: Vec<Value> = bodies.iter().map(|b| json!({ "command": "model.faces", "params": { "body": b.name } })).collect();
    let r = run_script(&cli, design, &params_file, &dir, "faces", Value::Array(faces))?;
    let list = results_list(&r);
    let names: Vec<Vec<Option<String>>> = (0..bodies.len()).map(|i| list.get(i).map(|v| face_names(v)).unwrap_or_default()).collect();
    std::fs::write(&names_file, serde_json::to_vec(&names).map_err(|e| e.to_string())?).map_err(|e| e.to_string())?;
    Ok(bodies.into_iter().zip(names).map(|(body, face_names)| Built { body, face_names }).collect())
}

/// The design's parameters as SolidCraft reports them (`solidcraft-cli eval`'s `params`).
pub fn parameters(design: &Path) -> Result<Value, String> {
    let cli = cli()?;
    let o = crate::process::command(&cli).arg("eval").arg("--in").arg(design).output().map_err(|e| format!("could not start {}: {e}", cli.display()))?;
    if !o.status.success() {
        return Err(format!("SolidCraft could not open {}: {}", design.display(), String::from_utf8_lossy(&o.stderr).trim()));
    }
    let v: Value = serde_json::from_slice(&o.stdout).map_err(|e| format!("SolidCraft's report could not be read: {e}"))?;
    Ok(v.get("params").cloned().unwrap_or(Value::Null))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn face_names_by_index() {
        let r = json!({"body": "Wing", "faces": [
            {"index": 2, "name": "F1:top", "exact": true},
            {"index": 0, "name": null},
            {"index": 1, "name": "F1:side"}
        ]});
        assert_eq!(face_names(&r), vec![None, Some("F1:side".into()), Some("F1:top".into())]);
        assert_eq!(results_list(&json!([1, 2])).len(), 2);
        assert_eq!(results_list(&json!({"results": [1]})).len(), 1);
        assert!(face_names(&json!({"faces": [{"index": 99999999u64}]})).is_empty());
    }

    /// The protocol end to end against a stand-in for solidcraft-cli (a Python script that
    /// answers the two calls the way SolidCraft does).
    #[cfg(unix)]
    #[test]
    fn rebuild_through_a_stand_in_cli() {
        use std::os::unix::fs::PermissionsExt;
        let _env = lock_cli_env();
        if std::process::Command::new("python3").arg("--version").output().is_err() {
            return;
        }
        let dir = std::env::temp_dir().join(format!("fluidcraft-sc-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fake = dir.join("solidcraft-cli");
        std::fs::write(
            &fake,
            r#"#!/usr/bin/env python3
import json, sys, zipfile
a = sys.argv[1:]
assert a[0] == "run"
open(__file__ + ".calls", "a").write("call\n")
opt = lambda k: a[a.index(k) + 1]
params = json.load(open(opt("--params-file")))
size = float(params.get("size", "10").split()[0])
script = json.load(open(a[-1]))["commands"]
res = []
for c in script:
    if c["command"] == "file.export":
        assert c["params"]["format"] == "3mf-tagged"
        v = "".join('<vertex x="%g" y="%g" z="%g"/>' % p for p in [(0,0,0),(size,0,0),(0,size,0),(0,0,size)])
        t = "".join('<triangle v1="%d" v2="%d" v3="%d" ft:face="%d"/>' % (*f, i) for i, f in enumerate([(0,2,1),(0,1,3),(0,3,2),(1,2,3)]))
        m = ('<model unit="millimeter" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02" xmlns:ft="https://github.com/bherbruck/solidcraft/formats/3mf-face-tags/2026/10">'
             '<resources><object id="1" type="model" name="Tetra" ft:faces="4"><mesh><vertices>%s</vertices><triangles>%s</triangles></mesh></object></resources>'
             '<build><item objectid="1"/></build></model>') % (v, t)
        with zipfile.ZipFile(c["params"]["path"], "w") as z:
            z.writestr("3D/3dmodel.model", m)
        res.append({"path": c["params"]["path"]})
    elif c["command"] == "model.faces":
        assert c["params"]["body"] == "Tetra"
        res.append({"body": "Tetra", "faces": [{"index": i, "name": n} for i, n in enumerate(["F1:bottom", "F1:front", "F1:side", None])]})
json.dump(res, open(opt("--json-out"), "w"))
"#,
        )
        .unwrap();
        std::fs::set_permissions(&fake, std::fs::Permissions::from_mode(0o755)).unwrap();
        let design = dir.join("tetra.sc");
        std::fs::write(&design, format!("design {}", std::process::id())).unwrap();
        // the variable as it was comes back when the test ends, also when it fails
        let _cli = CliEnv::set(&fake);
        let params: BTreeMap<String, String> = [("size".to_string(), "20 mm".to_string())].into();
        let built = rebuild(&design, &params).unwrap();
        assert_eq!(built.len(), 1);
        assert_eq!(built[0].body.name, "Tetra");
        assert_eq!(built[0].face_names[0].as_deref(), Some("F1:bottom"));
        assert!((built[0].body.tris[0][1][1] - 0.02).abs() < 1e-12, "20 mm in metres");
        // a parametric part: groups by CAD face name, study value changes the model
        let mut part = crate::parts::Part {
            name: "T".into(),
            source: crate::parts::PartSource::Parametric { design: design.clone(), parameters: params.clone(), bodies: vec![] },
            placement: Default::default(),
            surface_ops: vec![],
            feature_angle: crate::parts::auto_feature_angle(),
        };
        let s = part.surface(&dir).unwrap();
        assert_eq!(s.groups, vec!["T/Tetra/F1:bottom", "T/Tetra/F1:front", "T/Tetra/F1:side", "T/Tetra/Face4"]);
        part.set("param.size", "40 mm").unwrap();
        let (lo, hi) = part.surface(&dir).unwrap().aabb();
        assert!((hi[0] - lo[0] - 0.04).abs() < 1e-12);
        // values already built come from the cache: two calls for each of the two new builds
        assert!(rebuild(&design, &params).is_ok());
        let calls = std::fs::read_to_string(dir.join("solidcraft-cli.calls")).unwrap().lines().count();
        assert_eq!(calls, 4);
        // a failing rebuild is an error that says so
        let bad: BTreeMap<String, String> = [("size".to_string(), "oops".to_string())].into();
        let e = rebuild(&design, &bad).unwrap_err();
        assert!(e.contains("SolidCraft could not rebuild"), "{e}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Runs against a real SolidCraft when `FLUIDCRAFT_SOLIDCRAFT_CLI` and
    /// `FLUIDCRAFT_SOLIDCRAFT_DESIGN` are set (a design with at least one body):
    /// `cargo test --lib solidcraft -- --ignored`.
    #[test]
    #[ignore]
    fn rebuild_real_design() {
        let _env = lock_cli_env();
        let Some(design) = std::env::var_os("FLUIDCRAFT_SOLIDCRAFT_DESIGN") else { return };
        let built = rebuild(Path::new(&design), &BTreeMap::new()).unwrap();
        assert!(!built.is_empty());
        for b in &built {
            assert!(!b.body.tris.is_empty());
            assert!(!b.body.tri_face.is_empty(), "SolidCraft exports face tags");
            println!("{}: {} triangles, {} faces, names {:?}", b.body.name, b.body.tris.len(), b.body.faces, b.face_names);
        }
    }
}
