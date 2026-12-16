// SPDX-License-Identifier: AGPL-3.0-or-later
//! The example cases on the start page: each folder under `examples\` next to the program (or the
//! folder `FLUIDCRAFT_EXAMPLES` names) that holds an `example.txt` is one card. `example.txt` has
//! the title on its first line and a one-line description on its second; the folder holds one
//! `*.fluidcraft.toml` and may hold a `preview.png` the card shows.
//!
//! An example opens from a copy in the user's own Documents folder, so a run's results are
//! written somewhere that can be written to, and a copy the user has changed is not overwritten.

use eframe::egui;
use std::path::{Path, PathBuf};

/// One example case.
#[derive(Clone, Debug)]
pub struct Example {
    pub title: String,
    pub description: String,
    /// The folder the example ships in.
    pub folder: PathBuf,
    pub case_file: PathBuf,
    pub preview: Option<PathBuf>,
}

/// The examples there are, in the order of their folder names.
pub fn find() -> Vec<Example> {
    let mut roots: Vec<PathBuf> = vec![];
    if let Some(p) = std::env::var_os("FLUIDCRAFT_EXAMPLES") {
        roots.push(p.into());
    }
    if let Some(dir) = std::env::current_exe().ok().and_then(|e| e.parent().map(Path::to_path_buf)) {
        roots.push(dir.join("examples"));
    }
    let mut found = vec![];
    for root in roots {
        let Ok(rd) = std::fs::read_dir(&root) else { continue };
        let mut dirs: Vec<PathBuf> = rd.flatten().map(|e| e.path()).filter(|p| p.is_dir()).collect();
        dirs.sort();
        for d in dirs {
            if let Some(x) = read(&d) {
                if !found.iter().any(|f: &Example| f.title == x.title) {
                    found.push(x);
                }
            }
        }
    }
    found
}

fn read(folder: &Path) -> Option<Example> {
    let text = std::fs::read_to_string(folder.join("example.txt")).ok()?;
    let mut lines = text.lines().map(str::trim).filter(|l| !l.is_empty());
    let title = lines.next()?.to_string();
    let description = lines.next().unwrap_or("").to_string();
    let case_file = std::fs::read_dir(folder).ok()?.flatten().map(|e| e.path()).find(|p| p.file_name().and_then(|n| n.to_str()).is_some_and(|n| n.ends_with(".fluidcraft.toml")))?;
    let preview = Some(folder.join("preview.png")).filter(|p| p.is_file());
    Some(Example { title, description, folder: folder.to_path_buf(), case_file, preview })
}

/// Where the user's copy of an example lives: `Documents\FluidCraft examples\<folder name>`.
pub fn copy_dir(e: &Example) -> PathBuf {
    let home = std::env::var_os("USERPROFILE").or_else(|| std::env::var_os("HOME")).map(PathBuf::from);
    let base = home.map(|h| h.join("Documents")).filter(|d| d.is_dir()).unwrap_or_else(std::env::temp_dir);
    base.join("FluidCraft examples").join(e.folder.file_name().unwrap_or_default())
}

/// Copy the example to the user's folder, unless a copy is there, and give the case file to open.
pub fn open_path(e: &Example) -> std::io::Result<PathBuf> {
    let dest = copy_dir(e);
    let case = dest.join(e.case_file.file_name().unwrap_or_default());
    if !case.is_file() {
        copy_tree(&e.folder, &dest)?;
    }
    Ok(case)
}

fn copy_tree(from: &Path, to: &Path) -> std::io::Result<()> {
    std::fs::create_dir_all(to)?;
    for entry in std::fs::read_dir(from)?.flatten() {
        let (p, name) = (entry.path(), entry.file_name());
        // a run's results are not part of the example
        if p.is_dir() {
            if name != "results" {
                copy_tree(&p, &to.join(&name))?;
            }
        } else if name != "preview.png" {
            std::fs::copy(&p, to.join(&name))?;
        }
    }
    Ok(())
}

/// The preview picture of an example as a texture, loaded once.
pub fn preview_texture(ctx: &egui::Context, path: &Path) -> Option<egui::TextureHandle> {
    thread_local! {
        static LOADED: std::cell::RefCell<std::collections::HashMap<PathBuf, Option<egui::TextureHandle>>> = Default::default();
    }
    LOADED.with(|m| {
        m.borrow_mut()
            .entry(path.to_path_buf())
            .or_insert_with(|| decode(path).map(|img| ctx.load_texture(format!("example {}", path.display()), img, egui::TextureOptions::LINEAR)))
            .clone()
    })
}

fn decode(path: &Path) -> Option<egui::ColorImage> {
    let mut dec = png::Decoder::new(std::io::BufReader::new(std::fs::File::open(path).ok()?));
    dec.set_transformations(png::Transformations::EXPAND | png::Transformations::STRIP_16);
    let mut reader = dec.read_info().ok()?;
    let mut buf = vec![0; reader.output_buffer_size()?];
    let info = reader.next_frame(&mut buf).ok()?;
    let (w, h) = (info.width as usize, info.height as usize);
    let data = &buf[..info.buffer_size()];
    Some(match info.color_type {
        png::ColorType::Rgb => egui::ColorImage::from_rgb([w, h], data),
        png::ColorType::Rgba => egui::ColorImage::from_rgba_unmultiplied([w, h], data),
        png::ColorType::Grayscale => egui::ColorImage::from_gray([w, h], data),
        _ => return None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_example_folder_becomes_a_card_and_is_copied_without_its_results() {
        let d = std::env::temp_dir().join(format!("fluidcraft-examples-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        let f = d.join("ball");
        std::fs::create_dir_all(f.join("results")).unwrap();
        std::fs::write(f.join("example.txt"), "A ball\n\nWind past a ball.\n").unwrap();
        std::fs::write(f.join("ball.fluidcraft.toml"), "x").unwrap();
        std::fs::write(f.join("ball.stl"), "x").unwrap();
        std::fs::write(f.join("results/big.bin"), "x").unwrap();
        let e = read(&f).unwrap();
        assert_eq!((e.title.as_str(), e.description.as_str()), ("A ball", "Wind past a ball."));
        assert!(e.preview.is_none());
        let to = d.join("copy");
        copy_tree(&f, &to).unwrap();
        assert!(to.join("ball.stl").is_file() && !to.join("results").exists());
        assert!(read(&d.join("nothing")).is_none());
        let _ = std::fs::remove_dir_all(&d);
    }
}
