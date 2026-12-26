//! FluidCraft Studio: set up, run and inspect a virtual wind tunnel.

#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

mod acoustics;
mod advisor;
mod answer;
mod app;
mod tableprops;
mod automesh;
mod blender_window;
mod casestate;
mod defaultact;
mod compare;
mod derived_parts;
mod examples;
mod exportdialog;
mod dragdrop;
mod expr_input;
mod foldertable;
mod given;
mod fieldfunctions;
mod fieldview;
mod folds;
mod fonts;
mod groupui;
mod help;
mod history;
mod history_nav;
mod icons;
mod layout;
mod macros;
mod manage;
mod meshcheck;
mod more;
mod meshimport;
mod meshscene;
mod meshstatus;
mod modal;
mod naming;
mod newcase;
mod settingsimport;
mod nodeactions;
mod modelswindow;
mod mouse;
mod notice;
mod outlog;
mod palette;
mod partprops;
mod partsurface;
mod pick;
mod plotview;
mod preflight;
mod prefs;
mod quantity;
mod recent;
mod recovery_banner;
mod reportdialog;
mod render3d;
mod report_expr;
mod ribbon;
mod runs;
mod ribbon_icons;
mod scene_editor;
mod importdialog;
mod insideview;
mod keys;
mod selection;
mod setupdialogs;
mod setupprops;
mod setuptree;
mod solution;
mod start;
mod pictures;
mod states;
mod tables;
mod theme;
mod stored;
mod study;
mod timebar;
mod tree;
mod treefilter;
mod edits;
mod undo;
mod unitswindow;
mod bugreport;
mod updatecheck;
mod viewport;
mod views3d;
mod watched;
mod windcomfort;
mod worker;
mod xyplot;
mod xyz;

const HELP: &str = "\
FluidCraft Studio: set up, run and inspect a virtual wind tunnel.

USAGE:
  fluidcraft-studio [case.fluidcraft.toml]   open the window (with a case, when one is given)
  fluidcraft-studio --version                print the version and exit
  fluidcraft-studio --help                   this text

Studio needs a display. On a server without one use fluidcraft (the command line) or
fluidcraft-mcp --headless (for an AI agent).
";

const NO_DISPLAY: &str = "FluidCraft Studio needs a display. On a server use fluidcraft or fluidcraft-mcp --headless.";

/// Whether this computer has a display to open a window on (always assumed on Windows and macOS).
fn has_display() -> bool {
    if cfg!(all(unix, not(target_os = "macos"))) {
        let set = |k: &str| std::env::var_os(k).is_some_and(|v| !v.is_empty());
        set("DISPLAY") || set("WAYLAND_DISPLAY")
    } else {
        true
    }
}

fn main() -> eframe::Result {
    // before any window: --version and --help print and exit
    match std::env::args().nth(1).as_deref() {
        Some("--version" | "-V") => {
            println!("fluidcraft-studio {}", env!("CARGO_PKG_VERSION"));
            return Ok(());
        }
        Some("--help" | "-h") => {
            print!("{HELP}");
            return Ok(());
        }
        Some(other) if other.starts_with('-') => {
            eprintln!("error: unknown option {other}\n");
            eprint!("{HELP}");
            std::process::exit(2);
        }
        _ => {}
    }
    if !has_display() {
        eprintln!("{NO_DISPLAY}");
        std::process::exit(1);
    }
    let _whole = bugreport::install_panic_hook();
    let icon = eframe::icon_data::from_png_bytes(include_bytes!("../../site/assets/app.png")).expect("invalid embedded Studio icon");
    let opts = eframe::NativeOptions {
        viewport: eframe::egui::ViewportBuilder::default()
            .with_title("FluidCraft Studio")
            .with_icon(icon)
            .with_inner_size([1400.0, 860.0])
            .with_min_inner_size([900.0, 560.0]),
        ..Default::default()
    };
    let start = std::env::args().nth(1).map(std::path::PathBuf::from);
    let run = eframe::run_native("FluidCraft Studio", opts, Box::new(move |cc| Ok(Box::new(app::Studio::new(cc, start)))));
    // the window is gone, and a run that was under way stops after the step it is in
    fluidcraft_api::run::wait_for_runs(fluidcraft_api::run::LAST_STEP);
    if let Err(e) = &run {
        // the event loop could not start: no display server answered, say so in plain words
        let text = format!("{e:?}");
        if text.contains("WinitEventLoop") || text.contains("EventLoop") {
            eprintln!("{NO_DISPLAY}");
            std::process::exit(1);
        }
    }
    run
}
