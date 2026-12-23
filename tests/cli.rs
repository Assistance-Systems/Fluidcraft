//! The command-line tool: help, exit codes and what it says about wrong usage. Every command here ends before
//! any simulation starts, needs no GPU and no network, and writes only into a folder of its own in the system's
//! temporary folder.

use fluidcraft::case::{Case, SolverMethod};
use fluidcraft::tunnel::TunnelOpts;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

/// A folder for one test, empty, removed when the test is done.
struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Scratch {
        let dir = std::env::temp_dir().join(format!("fluidcraft-cli-{}-{name}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        Scratch(dir)
    }

    /// Run `fluidcraft args` with this folder as its working folder.
    fn run(&self, args: &[&str]) -> Run {
        let o = Command::new(env!("CARGO_BIN_EXE_fluidcraft")).args(args).current_dir(&self.0).output().expect("start fluidcraft");
        Run(o)
    }

    /// A small sphere as `ball.stl`.
    fn write_stl(&self) {
        fluidcraft::stl::write_stl(&self.0.join("ball.stl"), &fluidcraft::stl::icosphere([0.0; 3], 0.5, 1)).unwrap();
    }

    fn path(&self) -> &Path {
        &self.0
    }

    /// A lattice Boltzmann case of a small sphere (its STL file written beside it, its results folder `out`), saved
    /// as `ball.fluidcraft.toml`; a run of it gets as far as its set-up and no further when something stops it there.
    fn lattice_case(&self) -> PathBuf {
        let part = self.0.join("ball.stl");
        fluidcraft::stl::write_stl(&part, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 1)).unwrap();
        let mut c = Case::from_tunnel(TunnelOpts { stl: part, cells: 8, out: self.0.join("out"), ..Default::default() });
        if let SolverMethod::Lbm { gpu, .. } = &mut c.solver.method {
            *gpu = false;
        }
        let file = self.0.join("ball.fluidcraft.toml");
        c.save(&file).unwrap();
        file
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

struct Run(Output);

impl Run {
    /// The exit code (`None` when a signal killed the program, as a panic with `panic = "abort"` does on Unix; Windows
    /// gives a code of its own then).
    fn code(&self) -> Option<i32> {
        self.0.status.code()
    }

    fn out(&self) -> String {
        String::from_utf8_lossy(&self.0.stdout).into_owned()
    }

    fn err(&self) -> String {
        String::from_utf8_lossy(&self.0.stderr).into_owned()
    }

    /// Exit code 2 with `error` as the first line of stderr and no panic; with `usage` the usage text follows on stderr.
    #[track_caller]
    fn assert_usage_error(&self, error: &str, usage: bool) {
        let err = self.err();
        assert_eq!(self.code(), Some(2), "stderr: {err}");
        assert_eq!(err.lines().next(), Some(error), "stderr: {err}");
        assert!(!err.contains("panicked"), "stderr: {err}");
        assert_eq!(err.contains("USAGE:"), usage, "stderr: {err}");
        assert!(self.out().is_empty(), "stdout: {}", self.out());
    }
}

#[test]
fn help_goes_to_stdout_and_exits_0() {
    let s = Scratch::new("help");
    for a in ["--help", "-h", "help"] {
        let r = s.run(&[a]);
        assert_eq!(r.code(), Some(0), "{a}: {}", r.err());
        assert!(r.out().starts_with("fluidcraft — a virtual wind tunnel: finite-volume and lattice Boltzmann CFD"), "{a}: {}", r.out());
        assert!(r.out().contains("USAGE:") && r.out().contains("fluidcraft --help") && r.out().contains("fluidcraft --version"), "{a}");
        assert!(r.out().contains("EXIT CODES"), "{a}");
        assert!(r.err().is_empty(), "{a}: {}", r.err());
    }
    // it makes nothing in the working folder
    assert_eq!(std::fs::read_dir(s.path()).unwrap().count(), 0);
}

/// `--help` was read as the first argument only: after a command it was taken for the part or the case file, or left
/// out of account while the run it was asked about started.
#[test]
fn help_after_a_command_shows_its_lines_and_starts_nothing() {
    let s = Scratch::new("command-help");
    let case = s.lattice_case();
    let case = case.to_str().unwrap();
    let before = std::fs::read_dir(s.path()).unwrap().count();
    // what was typed, a text of that command's own lines and a text of another's
    for (args, own, other) in [
        (&["validate", "sphere", "--help"][..], "--max-error METRIC=PCT", "fluidcraft tunnel"),
        (&["validate", "--help"], "fluidcraft validate square", "fluidcraft-studio"),
        (&["tunnel", "--help"], "[--scale 0.001]", "fluidcraft run"),
        (&["tunnel", "ball.stl", "--cells", "8", "-h"], "0.001 for a part", "fluidcraft validate"),
        (&["run", case, "--help"], "--resume alone continues from the newest", "fluidcraft tunnel"),
        (&["study", case, "--help"], "every design point", "fluidcraft parts"),
        (&["mesh", "block", "2", "2", "2", "--help"], "fluidcraft mesh check", "fluidcraft study"),
        (&["help", "parts"], "their surfaces and study values", "fluidcraft study"),
    ] {
        let r = s.run(args);
        assert_eq!(r.code(), Some(0), "{args:?}: {}", r.err());
        assert!(r.err().is_empty(), "{args:?}: {}", r.err());
        assert!(r.out().contains(own) && !r.out().contains(other), "{args:?}: {}", r.out());
        assert!(r.out().trim_end().ends_with("and the exit codes."), "{args:?}: {}", r.out());
    }
    // a command there is none of: all of the help
    let r = s.run(&["frobnicate", "--help"]);
    assert_eq!(r.code(), Some(0));
    assert!(r.out().contains("START HERE:") && r.out().contains("EXIT CODES"), "{}", r.out());
    let r = s.run(&["validate", "sphere", "--version"]);
    assert_eq!((r.code(), r.out().trim()), (Some(0), concat!("fluidcraft ", env!("CARGO_PKG_VERSION"))));
    // no run made its results folder
    assert_eq!(std::fs::read_dir(s.path()).unwrap().count(), before);
}

#[test]
fn the_version_is_the_crates() {
    let s = Scratch::new("version");
    for a in ["--version", "-V", "version"] {
        let r = s.run(&[a]);
        assert_eq!(r.code(), Some(0), "{a}");
        assert_eq!(r.out().trim(), format!("fluidcraft {}", env!("CARGO_PKG_VERSION")));
    }
}

#[test]
fn no_arguments_is_a_usage_error() {
    let r = Scratch::new("none").run(&[]);
    assert_eq!(r.code(), Some(2));
    assert!(r.out().is_empty(), "stdout: {}", r.out());
    assert!(r.err().starts_with("fluidcraft — a virtual wind tunnel") && r.err().contains("USAGE:"), "stderr: {}", r.err());
}

#[test]
fn an_unknown_command_is_named_and_the_usage_follows() {
    let s = Scratch::new("unknown");
    s.run(&["frobnicate"]).assert_usage_error("error: unknown command \"frobnicate\"", true);
    s.run(&["--frobnicate"]).assert_usage_error("error: unknown command \"--frobnicate\"", true);
}

#[test]
fn help_starts_with_example_commands() {
    let r = Scratch::new("start-here").run(&["--help"]);
    let out = r.out();
    let start = out.find("START HERE:").expect("a start block");
    assert!(start < out.find("USAGE:").unwrap());
    assert!(out[start..out.find("USAGE:").unwrap()].contains("fluidcraft tunnel part.stl"));
}

#[test]
fn an_unknown_option_is_named_and_stops_before_any_run() {
    let s = Scratch::new("unknown-option");
    s.write_stl();
    s.run(&["tunnel", "ball.stl", "--bogus", "1"]).assert_usage_error("error: unknown option --bogus", false);
    s.run(&["tunnel", "ball.stl", "--cell", "64"]).assert_usage_error("error: unknown option --cell", false);
    let r = s.run(&["tunnel", "ball.stl", "--bogus"]);
    assert!(r.err().contains("--help"), "{}", r.err());
    s.run(&["validate", "sphere", "--bogus"]).assert_usage_error("error: unknown option --bogus", false);
    s.run(&["validate", "cylinder", "--span", "2"]).assert_usage_error("error: unknown option --span", false);
    s.run(&["validate", "poiseuille", "-x"]).assert_usage_error("error: unknown option -x", false);
    let case = s.lattice_case();
    let case = case.to_str().unwrap();
    s.run(&["run", case, "--bogus"]).assert_usage_error("error: unknown option --bogus", false);
    s.run(&["study", case, "--bogus"]).assert_usage_error("error: unknown option --bogus", false);
    s.run(&["parts", case, "--bogus"]).assert_usage_error("error: unknown option --bogus", false);
    s.run(&["mesh", "block", "2", "2", "2", "--bogus"]).assert_usage_error("error: unknown option --bogus", false);
    s.run(&["mesh", "check", "x.msh", "--size", "1"]).assert_usage_error("error: unknown option --size", false);
    s.run(&["solidcraft-params", "d.sc", "--bogus"]).assert_usage_error("error: unknown option --bogus", false);
    // nothing ran: no results folder
    assert!(!s.path().join("out").exists());
}

#[test]
fn validate_and_mesh_need_a_known_case_or_subcommand() {
    let s = Scratch::new("subcommands");
    s.run(&["validate"]).assert_usage_error("error: validate needs a case: poiseuille, cylinder, sphere or square", true);
    s.run(&["validate", "wing"]).assert_usage_error("error: unknown validation case \"wing\": expected poiseuille, cylinder, sphere or square", true);
    s.run(&["mesh"]).assert_usage_error("error: mesh needs a subcommand: check or block", true);
    s.run(&["mesh", "paint"]).assert_usage_error("error: unknown mesh subcommand \"paint\": expected check or block", true);
    // a file or case that is missing
    s.run(&["mesh", "check"]).assert_usage_error("error: mesh check needs a mesh: a Gmsh .msh file or an OpenFOAM polyMesh directory", true);
    s.run(&["tunnel"]).assert_usage_error("error: tunnel needs a part file (an STL)", true);
    s.run(&["run"]).assert_usage_error("error: run needs a case file", true);
    s.run(&["study"]).assert_usage_error("error: study needs a case file", true);
    s.run(&["parts"]).assert_usage_error("error: parts needs a case file", true);
    s.run(&["solidcraft-params"]).assert_usage_error("error: solidcraft-params needs a SolidCraft design file", true);
    // nothing was made in the working folder
    assert_eq!(std::fs::read_dir(s.path()).unwrap().count(), 0);
}

#[test]
fn a_bad_value_is_a_usage_error_and_not_a_panic() {
    let s = Scratch::new("bad-value");
    s.run(&["validate", "cylinder", "--n", "abc"]).assert_usage_error("error: bad value for --n: abc", false);
    s.run(&["validate", "cylinder", "--u", "fast"]).assert_usage_error("error: bad value for --u: fast", false);
    s.run(&["validate", "cylinder", "--n", "15"]).assert_usage_error("error: bad value for --n: 15 (expected a multiple of 10: 10, 20, 30, ...)", false);
    s.run(&["validate", "cylinder", "--case", "3"]).assert_usage_error("error: bad value for --case: 3 (expected 1 or 2)", false);
    s.run(&["validate", "sphere", "--re", "high"]).assert_usage_error("error: bad value for --re: high", false);
    s.run(&["tunnel", "part.stl", "--cells", "many"]).assert_usage_error("error: bad value for --cells: many", false);
    s.run(&["tunnel", "part.stl", "--cells", "-1"]).assert_usage_error("error: bad value for --cells: -1", false);
    // a count of 0 would be a grid of no cells, which stops the solver with a panic
    let count = |name: &str| format!("error: bad value for {name}: 0 (expected a whole number of 1 or more)");
    s.run(&["tunnel", "part.stl", "--cells", "0"]).assert_usage_error(&count("--cells"), false);
    s.run(&["validate", "sphere", "--n", "0"]).assert_usage_error(&count("--n"), false);
    s.run(&["validate", "square", "--n", "0"]).assert_usage_error(&count("--n"), false);
    s.run(&["validate", "cylinder", "--n", "0"]).assert_usage_error("error: bad value for --n: 0 (expected a multiple of 10: 10, 20, 30, ...)", false);
    // none of them started a run, which would have made the results folder
    assert_eq!(std::fs::read_dir(s.path()).unwrap().count(), 0);
}

#[test]
fn an_option_without_its_value_is_a_usage_error() {
    let s = Scratch::new("missing-value");
    s.run(&["validate", "cylinder", "--n"]).assert_usage_error("error: --n needs a value", false);
    s.run(&["tunnel", "part.stl", "--speed"]).assert_usage_error("error: --speed needs a value", false);
    s.run(&["tunnel", "part.stl", "--refine"]).assert_usage_error("error: --refine needs a value", false);
    s.run(&["tunnel", "part.stl", "--save"]).assert_usage_error("error: --save needs a value", false);
    s.run(&["mesh", "block", "3", "3", "3", "--vtu"]).assert_usage_error("error: --vtu needs a value", false);
    s.run(&["mesh", "block", "3", "3", "3", "--size"]).assert_usage_error("error: --size needs a value", false);
    s.run(&["mesh", "block", "3", "3", "3", "--foam"]).assert_usage_error("error: --foam needs a value", false);
    s.run(&["mesh", "check", "x.msh", "--thickness"]).assert_usage_error("error: --thickness needs a value", false);
    s.run(&["validate", "cylinder", "--max-error"]).assert_usage_error("error: --max-error needs a value", false);
    // the next argument is another option: it is not the value (no file or folder is named "--cells", "--foam", ...)
    s.run(&["validate", "cylinder", "--n", "--double"]).assert_usage_error("error: --n needs a value", false);
    s.run(&["validate", "cylinder", "--max-error", "--n", "10"]).assert_usage_error("error: --max-error needs a value", false);
    s.run(&["tunnel", "part.stl", "--save", "--cells", "64"]).assert_usage_error("error: --save needs a value", false);
    s.run(&["tunnel", "part.stl", "--out", "--cumulant"]).assert_usage_error("error: --out needs a value", false);
    s.run(&["mesh", "block", "3", "3", "3", "--vtu", "--foam", "out"]).assert_usage_error("error: --vtu needs a value", false);
    s.run(&["mesh", "block", "3", "3", "3", "--vtu", "a.vtu", "--foam", "--shape", "tet"]).assert_usage_error("error: --foam needs a value", false);
    // none of them made a file
    assert_eq!(std::fs::read_dir(s.path()).unwrap().count(), 0);
}

#[test]
fn a_malformed_max_error_limit_is_a_usage_error() {
    let s = Scratch::new("max-error");
    // the limits are read before any case runs: no simulation was started, and no results folder made
    s.run(&["validate", "cylinder", "--max-error", "Cd"]).assert_usage_error("error: --max-error expects METRIC=PERCENT, got Cd", false);
    s.run(&["validate", "poiseuille", "--max-error", "Cd=big"]).assert_usage_error("error: --max-error Cd=big: big is not a number", false);
    s.run(&["validate", "square", "--max-error", "Cd=5", "--max-error", "St"]).assert_usage_error("error: --max-error expects METRIC=PERCENT, got St", false);
    assert_eq!(std::fs::read_dir(s.path()).unwrap().count(), 0);
}

#[test]
fn values_that_were_replaced_in_silence_are_errors_that_list_the_choices() {
    let s = Scratch::new("choices");
    s.run(&["tunnel", "part.stl", "--refine", "7"]).assert_usage_error("error: bad value for --refine: 7 (expected off, auto or 1 to 4)", false);
    s.run(&["tunnel", "part.stl", "--refine", "fine"]).assert_usage_error("error: bad value for --refine: fine (expected off, auto or 1 to 4)", false);
    s.run(&["tunnel", "part.stl", "--init", "warm"]).assert_usage_error("error: bad value for --init: warm (expected rest, freestream or precursor)", false);
    s.run(&["tunnel", "part.stl", "--refine-follow", "curl"]).assert_usage_error("error: bad value for --refine-follow: curl (expected vorticity or gradient)", false);
    s.run(&["mesh", "block", "3", "3", "3", "--shape", "cube"]).assert_usage_error("error: bad value for --shape: cube (expected hex, tet or poly)", false);
    s.run(&["mesh", "block", "3", "x", "3"]).assert_usage_error("error: bad value for <ny>: x (expected a whole number of cells)", false);
    s.run(&["mesh", "block", "3.5"]).assert_usage_error("error: bad value for <nx>: 3.5 (expected a whole number of cells)", false);
    let size = |v: &str| format!("error: bad value for --size: {v} (expected up to three numbers separated by commas, such as 1,1,1)");
    s.run(&["mesh", "block", "3", "3", "3", "--size", "1,a,1"]).assert_usage_error(&size("1,a,1"), false);
    s.run(&["mesh", "block", "3", "3", "3", "--size", "1,1,1,1"]).assert_usage_error(&size("1,1,1,1"), false);
    assert_eq!(std::fs::read_dir(s.path()).unwrap().count(), 0);
}

#[test]
fn what_is_accepted_still_is() {
    let s = Scratch::new("accepted");
    // numbers left out keep their defaults, also a size with fewer than three numbers
    let r = s.run(&["mesh", "block", "3", "--size", "2,2", "--shape", "tet"]);
    assert_eq!(r.code(), Some(0), "stderr: {}", r.err());
    // a run that cannot read its file fails with 1, not 2: --refine-follow and --resume may stand alone
    for args in [
        &["tunnel", "missing.stl", "--cells", "8", "--refine", "auto", "--refine-follow"][..],
        &["tunnel", "missing.stl", "--cells", "8", "--refine", "2", "--refine-follow", "gradient", "--refine-threshold", "0.1"],
        &["tunnel", "missing.stl", "--cells", "8", "--refine", "0", "--refine-follow", "--passes", "1"],
    ] {
        let r = s.run(args);
        assert_eq!(r.code(), Some(1), "{args:?}: {}", r.err());
        assert!(r.err().contains("error:") && !r.err().contains("needs a value"), "{args:?}: {}", r.err());
    }
    // --resume alone is "latest": a case that loads, whose part reads and whose results folder has no restart
    // file, gets as far as looking for the file, and no further
    let case = s.lattice_case();
    std::fs::create_dir_all(s.path().join("out").join("restart")).unwrap();
    let r = s.run(&["run", case.to_str().unwrap(), "--resume"]);
    assert_eq!(r.code(), Some(1), "stderr: {}", r.err());
    assert!(r.err().contains("error: no restart file in "), "stderr: {}", r.err());
    assert!(r.out().is_empty(), "stdout: {}", r.out());
    // the same with the word spelled out
    let r = s.run(&["run", case.to_str().unwrap(), "--resume", "latest"]);
    assert_eq!(r.code(), Some(1), "stderr: {}", r.err());
    assert!(r.err().contains("error: no restart file in "), "stderr: {}", r.err());
    // and with another option after it: that is an option, not the restart file
    let r = s.run(&["run", case.to_str().unwrap(), "--resume", "--cumulant"]);
    assert_eq!(r.code(), Some(1), "stderr: {}", r.err());
    assert!(r.err().contains("error: no restart file in "), "stderr: {}", r.err());
}

#[test]
fn a_case_that_cannot_be_read_fails_with_1() {
    let s = Scratch::new("unreadable");
    for cmd in ["run", "study", "parts"] {
        let r = s.run(&[cmd, "missing.fluidcraft.toml"]);
        assert_eq!(r.code(), Some(1), "{cmd}: {}", r.err());
        assert!(r.err().starts_with("error: missing.fluidcraft.toml:"), "{cmd}: {}", r.err());
    }
}

#[test]
fn a_finite_volume_case_is_refused_by_run_and_study() {
    let s = Scratch::new("finite-volume");
    let mut c = Case::default();
    c.solver.method = SolverMethod::FvRans { time: Default::default(), turbulence: Default::default() };
    let file = s.path().join("fv.fluidcraft.toml");
    c.save(&file).unwrap();
    let file = file.to_str().unwrap();
    for cmd in ["run", "study"] {
        let r = s.run(&[cmd, file]);
        let err = r.err();
        assert_eq!(r.code(), Some(1), "{cmd}: {err}");
        assert!(err.starts_with("error: "), "{cmd}: {err}");
        assert!(err.contains(&c.solver.method.describe()), "{cmd} names the method: {err}");
        assert!(err.contains("lattice Boltzmann cases only") && err.contains("FluidCraft Studio") && err.contains("fluidcraft-mcp --headless"), "{cmd}: {err}");
        assert!(r.out().is_empty(), "{cmd}: {}", r.out());
    }
    // the density-based method is named too
    c.solver.method = SolverMethod::FvDensity { flux: Default::default(), time: Default::default() };
    c.save(Path::new(file)).unwrap();
    let r = s.run(&["run", file]);
    assert_eq!(r.code(), Some(1), "{}", r.err());
    assert!(r.err().contains("density-based") && r.err().contains("lattice Boltzmann cases only"), "{}", r.err());
    // no output folder was made: the run stopped before any work
    let made: Vec<String> = std::fs::read_dir(s.path()).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().into_owned()).collect();
    assert_eq!(made, vec!["fv.fluidcraft.toml".to_string()]);
}

#[cfg(not(feature = "gpu"))]
#[test]
fn gpu_is_refused_by_a_build_without_it() {
    let s = Scratch::new("no-gpu");
    let r = s.run(&["validate", "poiseuille", "--gpu"]);
    assert_eq!(r.code(), Some(2));
    assert!(r.err().contains("this build has no GPU support"), "stderr: {}", r.err());
    assert_eq!(std::fs::read_dir(s.path()).unwrap().count(), 0);
}
