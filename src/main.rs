use fluidcraft::{tunnel, validate};
use std::io::Write as _;
use std::path::PathBuf;

const USAGE: &str = "\
fluidcraft — a virtual wind tunnel: finite-volume and lattice Boltzmann CFD for one part, with parameter studies and meshes

START HERE:
  fluidcraft tunnel part.stl --speed 10 --cells 32 --save case.fluidcraft.toml   run a part in a wind tunnel
  fluidcraft run case.fluidcraft.toml                                          run a saved case
  fluidcraft validate sphere                                                   check the solver against a benchmark
  (fluidcraft-studio is the window; fluidcraft-mcp lets an AI agent drive it. This program is the command line.)

USAGE:
  fluidcraft --help                         (this text; also -h and help)
  fluidcraft <command> --help               (the lines about that command; nothing is run)
  fluidcraft --version
  fluidcraft validate poiseuille
  fluidcraft validate cylinder [--case 1|2] [--n 20] [--u 0.075]   (--n: a multiple of 10)
  fluidcraft validate sphere   [--n 16] [--re 100] [--width 4] [--up 6] [--stl]
  fluidcraft validate square   [--n 10] [--span 4] [--cs 0.12]   (turbulent, Re = 22 000)
                 any validate case: add --max-error METRIC=PCT (repeatable) to exit with code 1 when a
                 metric's |error| against its reference is above PCT percent (a metric the case does
                 not report is skipped)
  fluidcraft tunnel <part.stl> [--scale 0.001] [--speed 10] [--nu 1.46e-5] [--rho 1.225]
                              [--cells 32] [--passes 3] [--out out] [--save case.fluidcraft.toml]
                              (--scale turns the lengths in the file into metres: 0.001 for a part
                               in mm, 1 when left out; --speed is in m/s, --nu in m²/s and --rho in
                               kg/m³; --cells counts across the part, and --passes is how many times
                               the flow goes through the tunnel)
                              [--init rest|freestream|precursor] (default freestream)
                              [--init-coarsen 2] [--init-re 500] [--init-passes 1]
                              (precursor: a laminar TRT run, Re capped, on a coarser grid,
                               whose field starts the full run)
                              [--refine off|auto|1..4] [--refine-margin 0.5] [--refine-wake 1]
                              (nested grid levels around the part and wake; --cells is
                               across the part on the finest level)
                              [--refine-follow [vorticity|gradient]] [--refine-threshold 0.05]
                              [--refine-every 0.05] [--refine-max-cells 0]
                              (the boxes follow the flow: refined where |ω|Δx/U or |∇u|Δx/U
                               exceeds the threshold, checked every 0.05 flow-throughs;
                               max cells in millions, 0 = no limit; --refine-follow alone
                               follows the vorticity)
  fluidcraft run <case.fluidcraft.toml>     (a case saved by --save or by FluidCraft Studio;
                                          lattice Boltzmann cases only; runs until its
                                          stopping criteria are met)
                [--resume [latest|<file>]] (continue from the newest restart file in
                                          <out>/restart, or from the file given; runs save them
                                          every 15 min and at the end, see the case's
                                          [solver.autosave]: every_minutes, every_steps, keep;
                                          --resume alone continues from the newest)

DEVICE AND NUMERICS (--gpu, --cumulant and --double go after the command and its file or case name):
  --gpu         run on the GPU, and stop with an error if the GPU cannot be used (needs a
                build with `--features gpu`)
                Without --gpu, validate and tunnel run on the CPU. run and study use the GPU
                when the case asks for it ([solver] gpu, on by default) and this build has GPU
                support, and go on on the CPU, with a warning, when the GPU cannot be used.
  --cumulant    the cumulant collision on D3Q27 instead of TRT on D3Q19 (validate and tunnel;
                run and study take the collision from the case's [solver])
  --double      double precision, 64-bit (validate and tunnel; run and study take the precision
                from the case's [solver]); on a GPU only where it computes in 64-bit

PARTS AND PARAMETER STUDIES:
  fluidcraft parts <case.fluidcraft.toml>   (the case's parts, their surfaces and study values)
  fluidcraft study <case.fluidcraft.toml>   (lattice Boltzmann cases only; runs every design point
                                          of the case's [study]; table in <out>/study.csv)
  fluidcraft solidcraft-params <design.sc> (the parameters of a SolidCraft design)
        Parametric parts and STEP files are made by SolidCraft's solidcraft-cli, found on PATH
        or through FLUIDCRAFT_SOLIDCRAFT_CLI. See docs/parts.md.

MESHES (for the finite-volume solver):
  fluidcraft mesh check <mesh> [--thickness 0.01] [--vtu out.vtu] [--foam out/polyMesh]
        <mesh> is a Gmsh .msh file (2.2 or 4.1, ASCII; 2D files are extruded by --thickness)
        or an OpenFOAM polyMesh directory. Prints size, cell shapes, quality and patches.
  fluidcraft mesh block <nx> <ny> <nz> [--size 1,1,1] [--shape hex|tet|poly] [--distort 0.2]
                       [--vtu out.vtu] [--foam out/polyMesh]
        <nx> <ny> <nz> are the cell counts along x, y and z (10 when left out); --size is the block's
        extent along them (1 when left out).

EXIT CODES: 0 done; 1 the work failed (a case or mesh that cannot be read, a run that ends in an
error, a validation case that misses a --max-error limit, a mesh that fails its quality check, a
--gpu run that cannot get the GPU); 2 wrong usage (an unknown command, an option without its value
or with one that is not a number or not among the choices, --gpu with a build that has no GPU
support). A study exits 0 when at least one design point ran: the ones that failed are in the
status column of <out>/study.csv.
";

/// The help on `command`: its own lines of [`USAGE`], or all of the text for one that has none.
fn help_on(command: Option<&str>) -> String {
    let mut own = false;
    let lines: Vec<&str> = USAGE
        .lines()
        .filter(|l| {
            own = match l.strip_prefix("  fluidcraft ") {
                Some(rest) => rest.split_whitespace().next() == command,
                // what is said about a command stands further in than the command
                None => own && l.starts_with("   "),
            };
            own
        })
        .collect();
    if lines.is_empty() {
        return USAGE.into();
    }
    format!("{}\n\nRun `fluidcraft --help` for the other commands, --gpu, --cumulant and --double, and the exit codes.\n", lines.join("\n"))
}

/// Wrong usage: `msg`, then the usage text, on stderr, and exit code 2.
fn usage_error(msg: &str) -> ! {
    eprintln!("error: {msg}");
    eprint!("{USAGE}");
    std::process::exit(2);
}

/// A bad option or value: `msg` on stderr (the long usage text would bury it), and exit code 2.
fn bad_option(msg: &str) -> ! {
    eprintln!("error: {msg}");
    std::process::exit(2);
}

/// A value that is none of the `expected` ones, listed in words.
fn bad_choice(name: &str, value: &str, expected: &str) -> ! {
    bad_option(&format!("bad value for {name}: {value} (expected {expected})"))
}

/// The value after option `name`, `None` when the option is not given; the option as the last
/// argument, or followed by another option, has no value and is a usage error.
fn option_value<'a>(args: &'a [String], name: &str) -> Option<&'a str> {
    let i = args.iter().position(|a| a == name)?;
    match args.get(i + 1) {
        Some(v) if !v.starts_with("--") => Some(v.as_str()),
        _ => bad_option(&format!("{name} needs a value")),
    }
}

/// An option whose value may be left out (`--resume`, `--refine-follow`): `None` when it is not
/// given, `Some(None)` when it stands alone (last, or followed by another option).
fn option_maybe_value<'a>(args: &'a [String], name: &str) -> Option<Option<&'a str>> {
    let i = args.iter().position(|a| a == name)?;
    Some(args.get(i + 1).map(String::as_str).filter(|v| !v.starts_with("--")))
}

/// The value of option `name` as a `T`: `default` when the option is not given, a usage error when it is
/// given without a value or with one that is not a `T`.
fn opt<T: std::str::FromStr>(args: &[String], name: &str, default: T) -> T {
    match option_value(args, name) {
        Some(v) => v.parse().unwrap_or_else(|_| bad_option(&format!("bad value for {name}: {v}"))),
        None => default,
    }
}

/// A count option: [`opt`], with 0 a usage error too (a grid of no cells would stop the solver with a panic).
fn opt_count(args: &[String], name: &str, default: usize) -> usize {
    match opt(args, name, default) {
        0 => bad_choice(name, "0", "a whole number of 1 or more"),
        n => n,
    }
}

/// The `--max-error METRIC=PCT` limits of a validation (the option may be given more than once): the run exits with
/// code 1 when a metric's |error| against its reference is larger than PCT percent.
fn max_error_limits(args: &[String]) -> Vec<(String, f64)> {
    let mut limits = Vec::new();
    for (i, a) in args.iter().enumerate().filter(|(_, a)| *a == "--max-error") {
        let Some(v) = args.get(i + 1).filter(|v| !v.starts_with("--")) else {
            bad_option(&format!("{a} needs a value"));
        };
        let Some((metric, pct)) = v.split_once('=') else {
            bad_option(&format!("--max-error expects METRIC=PERCENT, got {v}"));
        };
        let pct = pct.parse().unwrap_or_else(|_| bad_option(&format!("--max-error {v}: {pct} is not a number")));
        limits.push((metric.to_string(), pct));
    }
    limits
}

/// The options (`--name`) each command knows, besides `--gpu`, `--cumulant` and `--double`.
/// `None` for a command or subcommand with none to check (it is reported by its own code).
fn known_options(args: &[String]) -> Option<&'static [&'static str]> {
    Some(match (args.first()?.as_str(), args.get(1).map(String::as_str)) {
        ("validate", Some("poiseuille")) => &["--max-error"],
        ("validate", Some("cylinder")) => &["--max-error", "--case", "--n", "--u"],
        ("validate", Some("sphere")) => &["--max-error", "--n", "--re", "--width", "--up", "--stl"],
        ("validate", Some("square")) => &["--max-error", "--n", "--span", "--cs"],
        ("validate", _) => &["--max-error"],
        ("tunnel", _) => &[
            "--scale", "--speed", "--nu", "--rho", "--cells", "--passes", "--out", "--save", "--init", "--init-coarsen", "--init-re", "--init-passes", "--refine", "--refine-margin", "--refine-wake", "--refine-follow", "--refine-threshold",
            "--refine-every", "--refine-max-cells",
        ],
        ("run", _) => &["--resume"],
        ("study" | "parts" | "solidcraft-params", _) => &[],
        ("mesh", Some("check")) => &["--thickness", "--vtu", "--foam"],
        ("mesh", Some("block")) => &["--size", "--shape", "--distort", "--vtu", "--foam"],
        _ => return None,
    })
}

/// An option the command does not know is a usage error, so a typo such as `--cell 64` does not start
/// a run with the default grid.
fn reject_unknown_options(args: &[String]) {
    const GLOBAL: [&str; 3] = ["--gpu", "--cumulant", "--double"];
    let Some(known) = known_options(args) else { return };
    for a in args.iter().skip(1) {
        // a value such as -1 or -.5 is no option; only --name and -x are
        let is_option = a.starts_with("--") || (a.len() > 1 && a.starts_with('-') && a[1..].starts_with(|c: char| c.is_ascii_alphabetic()));
        if is_option && !known.contains(&a.as_str()) && !GLOBAL.contains(&a.as_str()) {
            eprintln!("error: unknown option {a}");
            eprintln!("Run `fluidcraft --help` to see the options of each command.");
            std::process::exit(2);
        }
    }
}

fn flag(args: &[String], name: &str) -> bool {
    args.iter().any(|a| a == name)
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let Some(first) = args.first() else {
        eprint!("{USAGE}");
        std::process::exit(2);
    };
    // a question about the program never starts a run, wherever it stands among the arguments
    if first == "help" || flag(&args, "--help") || flag(&args, "-h") {
        let command = args.iter().map(String::as_str).find(|a| !matches!(*a, "help" | "--help" | "-h"));
        let _ = std::io::stdout().write_all(help_on(command).as_bytes());
        return;
    }
    if matches!(first.as_str(), "-V" | "version") || flag(&args, "--version") {
        println!("fluidcraft {}", env!("CARGO_PKG_VERSION"));
        return;
    }
    reject_unknown_options(&args);
    if flag(&args, "--gpu") {
        if !cfg!(feature = "gpu") {
            eprintln!("error: this build has no GPU support: rebuild with `cargo build --release --features gpu`");
            std::process::exit(2);
        }
        fluidcraft::sim::USE_GPU.store(true, std::sync::atomic::Ordering::Relaxed);
    }
    if flag(&args, "--cumulant") {
        fluidcraft::sim::USE_CUMULANT.store(true, std::sync::atomic::Ordering::Relaxed);
    }
    if flag(&args, "--double") {
        fluidcraft::sim::USE_DOUBLE.store(true, std::sync::atomic::Ordering::Relaxed);
    }
    match first.as_str() {
        "validate" => {
            const CASES: &str = "poiseuille, cylinder, sphere or square";
            // read before anything runs, so that a malformed limit stops the command at once
            let limits = max_error_limits(&args);
            let mut passed = true;
            match args.get(1).map(String::as_str) {
                Some("poiseuille") => {
                    let results = validate::results_file();
                    for (h, off) in [(10.0, 0.5), (20.0, 0.5), (10.0, 0.25), (20.0, 0.25), (10.0, 0.8), (20.0, 0.8)] {
                        let r = validate::poiseuille(h, off);
                        r.print();
                        passed &= r.check_max_errors(&limits);
                        r.append_json(&results);
                    }
                }
                Some("cylinder") => {
                    let n = opt(&args, "--n", 20usize);
                    let case = opt(&args, "--case", 1u32);
                    let u = opt(&args, "--u", 0.075);
                    // the channel's width must be a whole number of cells
                    if n == 0 || !n.is_multiple_of(10) {
                        bad_choice("--n", &n.to_string(), "a multiple of 10: 10, 20, 30, ...");
                    }
                    if !matches!(case, 1 | 2) {
                        bad_choice("--case", &case.to_string(), "1 or 2");
                    }
                    let results = validate::results_file();
                    let r = validate::cylinder(n, case, u, true);
                    r.print();
                    passed &= r.check_max_errors(&limits);
                    r.append_json(&results);
                }
                Some("sphere") => {
                    let (n, re, stl, width, up) = (opt_count(&args, "--n", 16), opt(&args, "--re", 100.0), flag(&args, "--stl"), opt(&args, "--width", 4.0), opt(&args, "--up", 6.0));
                    let results = validate::results_file();
                    let r = validate::sphere(n, re, stl, width, up, true);
                    r.print();
                    passed &= r.check_max_errors(&limits);
                    r.append_json(&results);
                }
                Some("square") => {
                    let (n, span, cs) = (opt_count(&args, "--n", 10), opt(&args, "--span", 4.0), opt(&args, "--cs", 0.12));
                    let results = validate::results_file();
                    let r = validate::square_cylinder(n, span, cs, true);
                    r.print();
                    passed &= r.check_max_errors(&limits);
                    r.append_json(&results);
                }
                Some(other) => usage_error(&format!("unknown validation case \"{other}\": expected {CASES}")),
                None => usage_error(&format!("validate needs a case: {CASES}")),
            }
            if !passed {
                std::process::exit(1);
            }
        }
        "tunnel" => {
            let Some(stl) = args.get(1) else {
                usage_error("tunnel needs a part file (an STL)");
            };
            let follow = option_maybe_value(&args, "--refine-follow");
            let (refine_mode, refine_levels) = match opt(&args, "--refine", String::from("off")).as_str() {
                "off" | "0" => (tunnel::RefineMode::Off, 0),
                "auto" => (tunnel::RefineMode::Auto, 0),
                v => match v.parse::<usize>() {
                    Ok(n @ 1..=4) => (tunnel::RefineMode::Fixed, n),
                    _ => bad_choice("--refine", v, "off, auto or 1 to 4"),
                },
            };
            let o = tunnel::TunnelOpts {
                stl: PathBuf::from(stl),
                scale: opt(&args, "--scale", 1.0),
                speed: opt(&args, "--speed", 10.0),
                // the library's air unless given
                nu: opt(&args, "--nu", tunnel::AIR_NU),
                rho: opt(&args, "--rho", tunnel::AIR_RHO),
                cells: opt_count(&args, "--cells", 32),
                flow_throughs: opt(&args, "--passes", 3.0),
                out: PathBuf::from(opt(&args, "--out", String::from("out"))),
                // no setup: the free-stream tunnel faces, the fluid nu and rho make
                faces: None,
                fluid: None,
                domain: None,
                zones: Vec::new(),
                up: [0.0, 0.0, 1.0],
                moving: Vec::new(),
                rough: Vec::new(),
                wall_treatment: Default::default(),
                carries: Default::default(),
                means: None,
                collision: fluidcraft::sim::collision(),
                init: tunnel::InitOpts {
                    mode: match opt(&args, "--init", String::from("freestream")).as_str() {
                        "rest" => tunnel::InitMode::Rest,
                        "precursor" => tunnel::InitMode::Precursor,
                        "freestream" => tunnel::InitMode::Freestream,
                        m => bad_choice("--init", m, "rest, freestream or precursor"),
                    },
                    precursor: tunnel::PrecursorOpts {
                        coarsen: opt(&args, "--init-coarsen", 2),
                        max_reynolds: opt(&args, "--init-re", 500.0),
                        flow_throughs: opt(&args, "--init-passes", 1.0),
                        ..Default::default()
                    },
                    ..Default::default()
                },
                parts: Vec::new(),
                refinement: tunnel::RefineOpts {
                    mode: refine_mode,
                    levels: refine_levels,
                    margin: opt(&args, "--refine-margin", 0.5),
                    wake: opt(&args, "--refine-wake", 1.0),
                    dynamic: follow.is_some(),
                    criterion: match follow.flatten().unwrap_or("vorticity") {
                        "gradient" | "velocity-gradient" => fluidcraft::refine::Criterion::VelocityGradient,
                        "vorticity" => fluidcraft::refine::Criterion::Vorticity,
                        m => bad_choice("--refine-follow", m, "vorticity or gradient"),
                    },
                    threshold: opt(&args, "--refine-threshold", tunnel::DEFAULT_THRESHOLD),
                    interval: opt(&args, "--refine-every", 0.05),
                    max_cells_m: opt(&args, "--refine-max-cells", 0.0),
                },
                precision: fluidcraft::sim::precision(),
            };
            let save = option_value(&args, "--save");
            let mut c = fluidcraft::case::Case::from_tunnel(o);
            if let fluidcraft::case::SolverMethod::Lbm { gpu, .. } = &mut c.solver.method {
                *gpu = fluidcraft::sim::USE_GPU.load(std::sync::atomic::Ordering::Relaxed);
            }
            if let Some(p) = save {
                if let Err(e) = c.save(std::path::Path::new(p)) {
                    eprintln!("error: {p}: {e}");
                    std::process::exit(1);
                }
                println!("saved case to {p}");
            }
            if let Err(e) = tunnel::run(&c) {
                eprintln!("error: {e}");
                std::process::exit(1);
            }
        }
        "run" => {
            let c = load_case(&args);
            let resume = option_maybe_value(&args, "--resume").map(|v| v.unwrap_or("latest"));
            if let Err(e) = tunnel::run_from(&c, resume) {
                eprintln!("error: {e}");
                std::process::exit(1);
            }
        }
        "mesh" => mesh_command(&args),
        "parts" => parts_command(&args),
        "study" => {
            let c = load_case(&args);
            if let Err(e) = fluidcraft::study::run(&c) {
                eprintln!("error: {e}");
                std::process::exit(1);
            }
        }
        "solidcraft-params" => {
            let Some(d) = args.get(1) else {
                usage_error("solidcraft-params needs a SolidCraft design file");
            };
            match fluidcraft::solidcraft::parameters(std::path::Path::new(d)) {
                Ok(v) => println!("{}", serde_json::to_string_pretty(&v).unwrap_or_default()),
                Err(e) => {
                    eprintln!("error: {e}");
                    std::process::exit(1);
                }
            }
        }
        other => usage_error(&format!("unknown command \"{other}\"")),
    }
}

fn load_case(args: &[String]) -> fluidcraft::case::Case {
    let Some(case) = args.get(1) else {
        usage_error(&format!("{} needs a case file", args[0]));
    };
    fluidcraft::case::Case::load(std::path::Path::new(case)).unwrap_or_else(|e| {
        eprintln!("error: {case}: {e}");
        std::process::exit(1);
    })
}

/// `fluidcraft parts <case>`: each part, the surfaces it makes and the values a study can set.
fn parts_command(args: &[String]) {
    let c = load_case(args);
    if c.tunnel.parts.is_empty() {
        println!("the case has no [[tunnel.parts]]; its geometry is the STL file {}", c.tunnel.stl.display());
        return;
    }
    let mut failed = false;
    for p in &c.tunnel.parts {
        let src = match &p.source {
            fluidcraft::parts::PartSource::Parametric { design, .. } => format!("parametric, SolidCraft design {}", design.display()),
            fluidcraft::parts::PartSource::Discrete { file, .. } => format!("discrete, {}", file.display()),
            fluidcraft::parts::PartSource::Buildings { file, .. } => format!("buildings of the map file {}", file.display()),
            other => format!("shape, {other:?}"),
        };
        println!("part \"{}\": {src}", p.name);
        println!("  values: {}", p.variables().into_iter().map(|(k, v)| format!("{k} = {v}")).collect::<Vec<_>>().join(", "));
        match p.in_lab(&c.setup).and_then(|p| p.surface(std::path::Path::new("."))) {
            Ok(s) => {
                let (lo, hi) = s.aabb();
                println!("  {} triangles, size {:.4} × {:.4} × {:.4} m, volume {:.4e} m³", s.tris.len(), hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2], fluidcraft::parts::volume(&s.tris));
                for (g, n) in s.groups.iter().zip(s.group_sizes()) {
                    println!("    surface {g}: {n} triangles");
                }
            }
            Err(e) => {
                failed = true;
                println!("  error: {e}");
            }
        }
    }
    if !c.study.is_empty() {
        match c.study.points() {
            Ok(p) => println!("study: {} design points", p.len()),
            Err(e) => {
                failed = true;
                println!("study: error: {e}");
            }
        }
    }
    if failed {
        std::process::exit(1);
    }
}

fn bad_size(v: &str) -> ! {
    bad_option(&format!("bad value for --size: {v} (expected up to three numbers separated by commas, such as 1,1,1)"))
}

fn mesh_command(args: &[String]) {
    use fluidcraft_mesh::{block, foam, gmsh, quality, vtk};
    use std::path::Path;
    let fail = |e: &dyn std::fmt::Display| -> ! {
        eprintln!("error: {e}");
        std::process::exit(1);
    };
    const SUBCOMMANDS: &str = "check or block";
    // read before the mesh is made, so that an option left without its value stops the command at once
    let (vtu, foam_dir) = (option_value(args, "--vtu"), option_value(args, "--foam"));
    let mesh = match args.get(1).map(String::as_str) {
        Some("check") => {
            let Some(src) = args.get(2) else {
                usage_error("mesh check needs a mesh: a Gmsh .msh file or an OpenFOAM polyMesh directory");
            };
            let thickness = opt(args, "--thickness", 0.01);
            let p = Path::new(src);
            let r = if p.is_dir() { foam::read(p) } else { gmsh::read(p, thickness) };
            r.unwrap_or_else(|e| fail(&e))
        }
        Some("block") => {
            // <nx> <ny> <nz>: the numbers up to the first option; one left out is 10
            let mut n = [10usize; 3];
            for (i, v) in args[2..].iter().take_while(|a| !a.starts_with("--")).take(3).enumerate() {
                n[i] = v.parse().unwrap_or_else(|_| bad_option(&format!("bad value for {}: {v} (expected a whole number of cells)", ["<nx>", "<ny>", "<nz>"][i])));
            }
            // --size: up to three numbers; one left out is 1
            let mut size = [1.0f64; 3];
            if let Some(v) = option_value(args, "--size") {
                if v.split(',').count() > 3 {
                    bad_size(v);
                }
                for (i, x) in v.split(',').enumerate() {
                    size[i] = x.trim().parse().unwrap_or_else(|_| bad_size(v));
                }
            }
            let shape = match opt(args, "--shape", String::from("hex")).as_str() {
                "hex" => block::CellShape::Hex,
                "tet" => block::CellShape::Tet,
                "poly" => block::CellShape::Poly,
                v => bad_choice("--shape", v, "hex, tet or poly"),
            };
            block::BlockMesh::new(n, [0.0; 3], size).shape(shape).distort(opt(args, "--distort", 0.0)).build().unwrap_or_else(|e| fail(&e))
        }
        Some(other) => usage_error(&format!("unknown mesh subcommand \"{other}\": expected {SUBCOMMANDS}")),
        None => usage_error(&format!("mesh needs a subcommand: {SUBCOMMANDS}")),
    };
    let q = quality::check(&mesh);
    println!("{q}");
    if let Some(out) = vtu {
        let vol = mesh.cell_volumes().to_vec();
        let faces: Vec<f64> = (0..mesh.n_cells()).map(|c| mesh.cell_faces(c).len() as f64).collect();
        vtk::write_vtu(Path::new(out), &mesh, &[vtk::CellField::Scalar("volume", &vol), vtk::CellField::Scalar("faces", &faces)])
            .unwrap_or_else(|e| fail(&e));
        println!("wrote {out}");
    }
    if let Some(out) = foam_dir {
        foam::write(Path::new(out), &mesh).unwrap_or_else(|e| fail(&e));
        println!("wrote {out}");
    }
    if !q.ok() {
        std::process::exit(1);
    }
}
