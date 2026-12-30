// SPDX-License-Identifier: AGPL-3.0-or-later
//! The mesh files FluidCraft makes itself, a wing section's (`mesh.airfoil`), which a case reads as it
//! reads any mesh file. They lie in `meshes` beside the case file, or in the temporary folder while the
//! case has no file, and they go along when it gets one. Each is named by what is in it, so one mesh
//! never takes the place of another, and a file is known again in another folder.

use super::{recall, remember, Digest, Made, Recipe};
use fluidcraft::case::{Case, MeshKind, PolySource};
use fluidcraft_case::restart::{move_into_place, PATIENCE};
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// Where they lie for a case with this file, or with none yet.
fn folder(case_file: Option<&Path>) -> PathBuf {
    match case_file.map(crate::session::absolute).as_deref().and_then(Path::parent) {
        Some(d) => d.join("meshes"),
        None => std::env::temp_dir().join("fluidcraft-meshes"),
    }
}

/// Put a file in its place whole: it is made under another name first, so a reader never sees half of it.
fn put(file: &Path, make: impl FnOnce(&Path) -> std::io::Result<()>) -> std::io::Result<()> {
    static MADE: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
    let part = file.with_extension(format!("tmp{}-{}", std::process::id(), MADE.fetch_add(1, std::sync::atomic::Ordering::Relaxed)));
    let r = make(&part).and_then(|_| move_into_place(&part, file, PATIENCE));
    if r.is_err() {
        let _ = std::fs::remove_file(&part);
    }
    r
}

/// Write the mesh `contents` of `what` ("naca0012") for a case with this file; returns where it is.
pub(crate) fn write(case_file: Option<&Path>, what: &str, contents: &str) -> Result<PathBuf, String> {
    let dir = folder(case_file);
    std::fs::create_dir_all(&dir).map_err(|e| format!("cannot make {}: {e}", dir.display()))?;
    let digest = Digest::default().text(contents).hex();
    let file = dir.join(format!("{what}-{}.msh", &digest[..8]));
    // the same mesh made again leaves its file as it is: another case or window that has read it
    // would take a new one for a change, and not know its cells until it read it again
    if !std::fs::read(&file).is_ok_and(|old| old == contents.as_bytes()) {
        put(&file, |part| std::fs::write(part, contents)).map_err(|e| format!("cannot write {}: {e}", file.display()))?;
    }
    Ok(file)
}

/// Whether FluidCraft made the mesh file `p`, by its name.
fn ours(p: &Path) -> bool {
    let name = p.file_name().and_then(|n| n.to_str()).and_then(|n| n.strip_suffix(".msh")).and_then(|n| n.rsplit_once('-'));
    name.is_some_and(|(what, digest)| what.starts_with("naca") && digest.len() == 8 && digest.bytes().all(|b| b.is_ascii_hexdigit()))
}

/// Whether two mesh files are the same one, which may have gone along with its case to another folder.
pub(crate) fn same(a: &Path, b: &Path) -> bool {
    a == b || ours(a) && a.file_name() == b.file_name()
}

/// Take the mesh files FluidCraft made for `case` along to the case file `to`: the case reads them
/// there from now on. Returns notes on those that had to stay where they are.
pub(crate) fn take_along(case: &mut Case, to: &Path) -> Vec<String> {
    let dir = folder(Some(to));
    let mut notes = vec![];
    for m in &mut case.meshes.0 {
        let MeshKind::Polyhedral { source: PolySource::File { path, unit, thickness_2d, .. } } = &mut m.kind else { continue };
        let Some(there) = path.file_name().filter(|_| ours(path)).map(|n| dir.join(n)) else { continue };
        // (a file that is gone is for the case check to tell of)
        if there == *path || !path.exists() {
            continue;
        }
        // only the folder itself is made: a case saved to a folder that does not exist fails for that
        let made = if dir.is_dir() { Ok(()) } else { std::fs::create_dir(&dir) };
        let copied = made.and_then(|_| if there.exists() { Ok(()) } else { put(&there, |part| std::fs::copy(&*path, part).map(|_| ())) });
        if let Err(e) = copied {
            notes.push(format!("the mesh of \"{}\" could not be copied to {}: {e}; the case still reads {}", m.name, there.display(), path.display()));
            continue;
        }
        let inputs = |path: &Path| Recipe::File { path: path.to_path_buf(), unit: *unit, thickness_2d: *thickness_2d }.inputs();
        let (before, now) = (inputs(path), inputs(&there));
        *path = there;
        // what was read of it is the same mesh, and so is one kept with the case
        if let Some(r) = recall(&before.hash()) {
            remember(Arc::new(Made {
                mesh: r.mesh.clone(),
                quality: r.quality.clone(),
                checks: r.checks.clone(),
                warnings: r.warnings.clone(),
                hash: now.hash(),
                inputs: now.map(),
                reference: r.reference,
                made_at_ms: r.made_at_ms,
                seconds: r.seconds,
            }));
        }
        if let Some(st) = m.generated.as_mut().filter(|st| st.inputs_hash == before.hash()) {
            (st.inputs_hash, st.inputs) = (now.hash(), now.map());
        }
    }
    notes
}
