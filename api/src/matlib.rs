// SPDX-License-Identifier: AGPL-3.0-or-later
//! The material library (STAR-CCM+ "Standard database" and user material databases, Fluent
//! "Fluent Database" and "User-Defined Database"): about twenty fluids compiled into the program
//! from `data/material_library.json`, each value with its temperature and its published source,
//! the case's built-in materials, and the user's own library, a file that lives across cases.
//!
//! The user library file is `$FLUIDCRAFT_MATERIAL_LIBRARY` when set (tests, shared folders),
//! else `materials.json` in the user's config folder: `$XDG_CONFIG_HOME/fluidcraft` (or
//! `~/.config/fluidcraft`) on Linux, `~/Library/Application Support/FluidCraft` on macOS,
//! `%APPDATA%\FluidCraft` on Windows.

use fluidcraft_case::provenance::Provenance;
use fluidcraft_case::setup::{Material, Sutherland};
use fluidcraft_case::thermal::ThermalProperties;
use serde::{Deserialize, Serialize};
use std::path::PathBuf;

const DATA: &str = include_str!("../data/material_library.json");

/// One row of the compiled data file.
#[derive(Deserialize)]
struct Row {
    name: String,
    /// "gas", "liquid" or "liquid (saturated)".
    state: String,
    temperature_k: f64,
    density: f64,
    viscosity: f64,
    specific_heat: f64,
    conductivity: f64,
    expansion: f64,
    #[serde(default)]
    vapour_pressure: Option<f64>,
    #[serde(default)]
    sutherland_constant: Option<f64>,
    source: String,
    /// How the properties follow the temperature (the temperature-dependent entries: air by
    /// Lemmon & Jacobsen, water and water vapour by IAPWS, gases by kinetic theory).
    #[serde(default)]
    laws: fluidcraft_case::setup::PropertyLaws,
}

/// A library material with where it comes from.
#[derive(Clone, Debug)]
pub struct Entry {
    pub material: Material,
    /// "library" (compiled in), "built-in" (the case's built-in materials) or "user".
    pub origin: &'static str,
    /// "gas", "liquid", ...; empty when not known (user and built-in entries).
    pub state: String,
    /// The temperature the values hold at, K (None: not stated).
    pub temperature_k: Option<f64>,
    pub source: String,
}

fn from_row(r: Row) -> Entry {
    let sutherland = r.sutherland_constant.map(|constant| Sutherland { temperature: r.temperature_k, constant });
    let material = Material {
        name: r.name,
        density: r.density,
        viscosity: r.viscosity,
        thermal: Some(ThermalProperties { specific_heat: r.specific_heat, conductivity: r.conductivity, expansion: r.expansion }),
        sutherland,
        non_newtonian: None,
        vapour_pressure: r.vapour_pressure,
        phase_change: None,
        laws: r.laws,
        provenance: Provenance::User,
    };
    Entry { material, origin: "library", state: r.state, temperature_k: Some(r.temperature_k), source: r.source }
}

/// The compiled-in fluids (the data file).
pub fn compiled() -> Vec<Entry> {
    serde_json::from_str::<Vec<Row>>(DATA).expect("material_library.json is valid").into_iter().map(from_row).collect()
}

/// A user library entry as stored in the file.
#[derive(Clone, Debug, Serialize, Deserialize)]
struct Stored {
    material: Material,
    #[serde(default)]
    source: String,
}

/// The user library file.
pub fn user_path() -> PathBuf {
    if let Some(p) = std::env::var_os("FLUIDCRAFT_MATERIAL_LIBRARY") {
        return PathBuf::from(p);
    }
    let home = || std::env::var_os("HOME").map(PathBuf::from).unwrap_or_else(std::env::temp_dir);
    let dir = if cfg!(windows) {
        std::env::var_os("APPDATA").map(PathBuf::from).unwrap_or_else(home).join("FluidCraft")
    } else if cfg!(target_os = "macos") {
        home().join("Library/Application Support/FluidCraft")
    } else {
        std::env::var_os("XDG_CONFIG_HOME").map(PathBuf::from).unwrap_or_else(|| home().join(".config")).join("fluidcraft")
    };
    dir.join("materials.json")
}

fn read_user() -> Result<Vec<Stored>, String> {
    let path = user_path();
    match std::fs::read_to_string(&path) {
        Ok(t) if t.trim().is_empty() => Ok(vec![]),
        Ok(t) => serde_json::from_str(&t).map_err(|e| format!("the user material library {} is not valid: {e}", path.display())),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(vec![]),
        Err(e) => Err(format!("cannot read the user material library {}: {e}", path.display())),
    }
}

/// Change the user library with `change`, and write it when that says that it did. One change at a
/// time, in this program and in others: a second one that had read the library before the first was
/// written would put it back without what the first changed.
fn change_user(change: impl FnOnce(&mut Vec<Stored>) -> bool) -> Result<bool, String> {
    let path = user_path();
    if let Some(d) = path.parent() {
        std::fs::create_dir_all(d).map_err(|e| format!("cannot make the folder {}: {e}", d.display()))?;
    }
    let _held = hold(&path)?;
    let mut v = read_user()?;
    if !change(&mut v) {
        return Ok(false);
    }
    let text = serde_json::to_string_pretty(&v).map_err(|e| e.to_string())?;
    fluidcraft_case::restart::write_atomic(&path, text.as_bytes()).map_err(|e| format!("cannot write the user material library {}: {e}", path.display()))?;
    Ok(true)
}

/// The library is this change's alone until the file returned is dropped: a lock on a file beside
/// it (every save puts a new file in the library's place, so a lock on the library itself would hold
/// nobody back), which the system lets go when a program ends in the middle. None where the folder
/// takes no new files or its disk has no locks: the change is made without one there. Opened to be read
/// too, since Windows locks no file that is opened for appending only.
fn hold(path: &std::path::Path) -> Result<Option<std::fs::File>, String> {
    use std::fs::TryLockError;
    let Ok(f) = std::fs::File::options().create(true).read(true).append(true).open(path.with_extension("lock")) else { return Ok(None) };
    for _ in 0..200 {
        match f.try_lock() {
            Ok(()) => return Ok(Some(f)),
            Err(TryLockError::WouldBlock) => std::thread::sleep(std::time::Duration::from_millis(25)),
            Err(TryLockError::Error(_)) => return Ok(None),
        }
    }
    Err(format!("the user material library {} has been in use by another program for 5 seconds: try again", path.display()))
}

/// Every material of the library: the user's first, then the compiled-in fluids and the case's
/// built-in materials (a name the user library has hides the same name after it).
pub fn entries() -> Result<Vec<Entry>, String> {
    let mut v: Vec<Entry> = read_user()?
        .into_iter()
        .map(|s| Entry {
            material: Material { provenance: Provenance::User, ..s.material },
            origin: "user",
            state: String::new(),
            temperature_k: None,
            source: if s.source.is_empty() { "saved by the user".into() } else { s.source },
        })
        .collect();
    let mut rest = compiled();
    rest.extend(fluidcraft_case::setup::materials().into_iter().map(|m| Entry {
        material: m,
        origin: "built-in",
        state: String::new(),
        temperature_k: None,
        source: "FluidCraft built-in material (sources in the material's tooltip and the user guide)".into(),
    }));
    for e in rest {
        if !v.iter().any(|x| x.material.name.eq_ignore_ascii_case(&e.material.name)) {
            v.push(e);
        }
    }
    Ok(v)
}

/// The entries whose name, state or source contain `search` (case ignored; all words).
pub fn search(search: Option<&str>) -> Result<Vec<Entry>, String> {
    let words: Vec<String> = search.unwrap_or("").split_whitespace().map(str::to_lowercase).collect();
    Ok(entries()?
        .into_iter()
        .filter(|e| {
            let hay = format!("{} {} {}", e.material.name, e.state, e.source).to_lowercase();
            words.iter().all(|w| hay.contains(w))
        })
        .collect())
}

/// The entry called `name` (case ignored).
pub fn find(name: &str) -> Result<Entry, String> {
    let all = entries()?;
    if let Some(e) = all.iter().find(|e| e.material.name.eq_ignore_ascii_case(name.trim())) {
        return Ok(e.clone());
    }
    let near: Vec<&str> = all.iter().map(|e| e.material.name.as_str()).filter(|n| n.to_lowercase().contains(&name.trim().to_lowercase())).take(6).collect();
    Err(format!(
        "no library material named \"{name}\"{}",
        if near.is_empty() { "; material.library.list shows what there is".into() } else { format!("; did you mean {}", near.join(", ")) }
    ))
}

/// Save `m` to the user library (replacing a material of that name there).
pub fn save(m: &Material, source: &str) -> Result<(), String> {
    if m.name.trim().is_empty() {
        return Err("a material needs a name to be saved".into());
    }
    let mut material = m.clone();
    material.provenance = Provenance::User;
    change_user(|v| {
        v.retain(|s| !s.material.name.eq_ignore_ascii_case(&m.name));
        v.push(Stored { material, source: source.into() });
        true
    })?;
    Ok(())
}

/// Delete a material from the user library. False when it has none of that name.
pub fn delete(name: &str) -> Result<bool, String> {
    let named = |s: &Stored| s.material.name.eq_ignore_ascii_case(name.trim());
    if !read_user()?.iter().any(named) {
        return Ok(false);
    }
    change_user(|v| {
        let n = v.len();
        v.retain(|s| !named(s));
        v.len() < n
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_data_file_has_the_fluids_with_sources() {
        let v = compiled();
        assert!(v.len() >= 18);
        for e in &v {
            assert!(!e.source.is_empty(), "{}", e.material.name);
            assert!(e.material.density > 0.0 && e.material.viscosity > 0.0 && e.temperature_k.unwrap() > 200.0, "{}", e.material.name);
            assert!(e.material.thermal.is_some());
        }
        for t in ["0", "15", "20", "25", "40"] {
            assert!(v.iter().any(|e| e.material.name == format!("Air {t} C")), "air at {t}");
        }
        for t in ["4", "20", "40", "80"] {
            assert!(v.iter().any(|e| e.material.name == format!("Water {t} C")), "water at {t}");
        }
        for n in ["Glycerol", "Engine oil", "Ethanol", "Carbon dioxide", "Helium", "Hydrogen", "Nitrogen", "R134a", "Sea water"] {
            assert!(v.iter().any(|e| e.material.name.starts_with(n)), "{n}");
        }
    }

    /// The library is one change's alone until it is done, on every system.
    #[test]
    fn a_change_holds_the_library() {
        let path = std::env::temp_dir().join(format!("fluidcraft-matlib-held-{}.json", std::process::id()));
        let first = hold(&path).unwrap().expect("a lock");
        let other = std::fs::File::options().read(true).append(true).open(path.with_extension("lock")).unwrap();
        assert!(matches!(other.try_lock(), Err(std::fs::TryLockError::WouldBlock)));
        drop(first);
        other.try_lock().unwrap();
        drop(other);
        let _ = std::fs::remove_file(path.with_extension("lock"));
    }

    /// The temperature-dependent entries: their laws are good ones, and their constant values
    /// are their laws' at the entry's temperature (to the four figures kept); the gases' density
    /// is the ideal gas's at 1 atm. Nitrogen at 300 K by kinetic theory against Incropera &
    /// DeWitt, Table A.4 (μ 178.2 μPa·s, λ 25.9 mW/(m·K), c_p 1041 J/(kg·K)): within 2 %.
    #[test]
    fn the_temperature_dependent_entries_agree_with_their_laws() {
        use fluidcraft_case::properties::State;
        let v: Vec<Entry> = compiled().into_iter().filter(|e| !e.material.laws.is_empty()).collect();
        let names: Vec<&str> = v.iter().map(|e| e.material.name.as_str()).collect();
        for n in [
            "Air (Lemmon & Jacobsen)",
            "Water (IAPWS)",
            "Water vapour (IAPWS)",
            "Nitrogen (kinetic theory)",
            "Oxygen (kinetic theory)",
            "Carbon dioxide (kinetic theory)",
            "Methane (kinetic theory)",
            "Hydrogen (kinetic theory)",
        ] {
            assert!(names.contains(&n), "{n} in {names:?}");
        }
        for e in &v {
            let m = &e.material;
            assert_eq!(m.laws.problem(), None, "{}", m.name);
            let t = e.temperature_k.unwrap();
            let s = State::at(m, t);
            let th = m.thermal.unwrap();
            for (what, law, value) in
                [("viscosity", s.viscosity, m.viscosity), ("conductivity", s.conductivity, th.conductivity), ("specific heat", s.specific_heat, th.specific_heat)]
            {
                assert!((law - value).abs() < 1e-3 * value, "{} {what}: law {law}, value {value}", m.name);
            }
            if m.laws.density.is_some() {
                assert!((s.density - m.density).abs() < 1e-3 * m.density, "{}", m.name);
            }
        }
        let n2 = v.iter().find(|e| e.material.name.starts_with("Nitrogen")).unwrap();
        let s = State::at(&n2.material, 300.0);
        for (x, r) in [(s.viscosity, 178.2e-7), (s.conductivity, 25.9e-3), (s.specific_heat, 1041.0)] {
            assert!((x - r).abs() < 0.02 * r, "{x} against {r}");
        }
    }
}
