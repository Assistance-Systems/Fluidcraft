//! FluidCraft Studio: set up, run and inspect a virtual wind tunnel.

#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

mod acoustics;
mod advisor;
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
mod scene_editor;
mod importdialog;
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
mod viewport;
mod views3d;
mod worker;
mod xyplot;
mod xyz;

fn main() -> eframe::Result {
    bugreport::install_panic_hook();
    let opts = eframe::NativeOptions {
        viewport: eframe::egui::ViewportBuilder::default()
            .with_title("FluidCraft Studio")
            .with_inner_size([1400.0, 860.0])
            .with_min_inner_size([900.0, 560.0]),
        ..Default::default()
    };
    let start = std::env::args().nth(1).map(std::path::PathBuf::from);
    eframe::run_native("FluidCraft Studio", opts, Box::new(move |cc| Ok(Box::new(app::Studio::new(cc, start)))))
}
