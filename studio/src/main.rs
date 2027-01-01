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
mod ribbon_icons;
mod runs;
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

/// What to install when a keyboard library is missing on Linux, or None when Studio can start.
/// The window library stops with a crash without them, which says nothing to the person.
/// `wayland`: the window opens on Wayland, which does not use the X11 library.
#[cfg(any(target_os = "linux", test))]
fn missing_keyboard_library(wayland: bool, has_base: bool, has_x11: bool) -> Option<String> {
    let (library, debian, fedora) = if wayland {
        if has_base {
            return None;
        }
        ("libxkbcommon", "libxkbcommon0", "libxkbcommon")
    } else {
        if has_base && has_x11 {
            return None;
        }
        // these packages bring libxkbcommon with them
        ("libxkbcommon-x11", "libxkbcommon-x11-0", "libxkbcommon-x11")
    };
    Some(format!(
        "FluidCraft Studio cannot start: the keyboard library {library} is not installed.\n\
         Install it, then start Studio again:\n  \
         Debian, Ubuntu, Mint:  sudo apt install {debian}\n  \
         Fedora:                sudo dnf install {fedora}\n\
         On other systems, look for a package named {library}."
    ))
}

#[cfg(target_os = "linux")]
fn keyboard_library_problem() -> Option<String> {
    // the same choice as winit: Wayland when it is there, else X11
    let set = |k: &str| std::env::var_os(k).is_some_and(|v| !v.is_empty());
    let wayland = set("WAYLAND_DISPLAY") || set("WAYLAND_SOCKET");
    let has_base = xkbcommon_dl::xkbcommon_option().is_some();
    let has_x11 = wayland || xkbcommon_dl::x11::xkbcommon_x11_option().is_some();
    missing_keyboard_library(wayland, has_base, has_x11)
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
    #[cfg(target_os = "linux")]
    if let Some(problem) = keyboard_library_problem() {
        eprintln!("{problem}");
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

#[cfg(test)]
mod tests {
    use super::missing_keyboard_library;

    #[test]
    fn a_missing_keyboard_library_is_named_with_its_package() {
        let x11 = missing_keyboard_library(false, true, false).expect("X11 needs the X11 library");
        assert!(x11.contains("sudo apt install libxkbcommon-x11-0"), "{x11}");
        let wayland = missing_keyboard_library(true, false, false).expect("Wayland needs the base library");
        assert!(wayland.contains("sudo apt install libxkbcommon0"), "{wayland}");
        assert!(missing_keyboard_library(false, false, false).is_some());
    }

    #[test]
    fn studio_starts_when_the_window_has_what_it_uses() {
        assert_eq!(missing_keyboard_library(false, true, true), None);
        assert_eq!(missing_keyboard_library(true, true, false), None, "Wayland does not use the X11 library");
    }
}
