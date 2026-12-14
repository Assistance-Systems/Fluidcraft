// SPDX-License-Identifier: AGPL-3.0-or-later
//! The signs Studio's text uses that egui's own fonts lack. egui's default fonts (Ubuntu Light,
//! Hack and egui's icons) have no check mark, cross or warning sign, and the proportional one no
//! arrows; egui's optional emoji fonts would add ⚠ and ⌘ only. So Studio adds a subset of DejaVu
//! Sans (`assets/fonts`, with its licence, listed in THIRD_PARTY_LICENSES.txt) after the fonts of
//! each family: it only fills in what they do not have, so text looks as before.

use eframe::egui;

/// The subset: arrows, mathematical operators, super- and subscripts, box drawing, geometric
/// shapes, check marks and crosses, ⚠ and ⌘ (how it was made: `assets/fonts/DejaVuSans-LICENSE.txt`).
const SIGNS: &[u8] = include_bytes!("../assets/fonts/DejaVuSans-Signs.ttf");

/// Add the signs to `ctx`'s fonts, after those each family has.
pub fn install(ctx: &egui::Context) {
    let last = |family| egui::InsertFontFamily { family, priority: egui::FontPriority::Lowest };
    ctx.add_font(egui::FontInsert::new("DejaVuSans-Signs", egui::FontData::from_static(SIGNS), vec![last(egui::FontFamily::Proportional), last(egui::FontFamily::Monospace)]));
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The characters other than ASCII in the code of the crates whose words Studio shows (outside
    /// comment lines, `\u{…}` escapes too) and in the user guide it shows.
    fn used() -> std::collections::BTreeSet<char> {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
        let mut files = vec![root.join("docs/user-guide.md")];
        let mut dirs: Vec<std::path::PathBuf> = ["studio/src", "api/src", "case/src", "advisor/src", "src"].iter().map(|d| root.join(d)).collect();
        while let Some(d) = dirs.pop() {
            for e in std::fs::read_dir(&d).unwrap().flatten() {
                let p = e.path();
                if p.is_dir() {
                    dirs.push(p);
                } else if p.extension().is_some_and(|x| x == "rs") {
                    files.push(p);
                }
            }
        }
        let mut chars = std::collections::BTreeSet::new();
        for f in files {
            let text = std::fs::read_to_string(&f).unwrap();
            let rust = f.extension().is_some_and(|x| x == "rs");
            for line in text.lines().filter(|l| !(rust && l.trim_start().starts_with("//"))) {
                chars.extend(line.chars().filter(|c| !c.is_ascii()));
                // escapes: "\u{2713}"
                for part in line.split("\\u{").skip(1) {
                    if let Some(c) = part.split('}').next().and_then(|h| u32::from_str_radix(h, 16).ok()).and_then(char::from_u32) {
                        chars.insert(c);
                    }
                }
            }
        }
        // marks that combine with the letter before them, not drawn on their own
        chars.retain(|c| !('\u{300}'..='\u{36f}').contains(c) && *c != '\u{fe0f}');
        chars
    }

    #[test]
    fn every_sign_studio_writes_is_drawn() {
        let ctx = egui::Context::default();
        let missing = |ctx: &egui::Context| {
            let out = ctx.run_ui(egui::RawInput::default(), |_| {});
            out.drop_without_applying_deltas();
            let chars = used();
            ctx.fonts_mut(|f| chars.into_iter().filter(|c| !f.has_glyph(&egui::FontId::proportional(14.0), *c)).collect::<String>())
        };
        // egui's fonts alone lack the check mark, the warning sign and the arrows
        let without = missing(&ctx);
        assert!(['✓', '⚠', '→'].iter().all(|c| without.contains(*c)), "{without}");
        install(&ctx);
        assert_eq!(missing(&ctx), "", "signs without a glyph in Studio's fonts");
        ctx.fonts_mut(|f| assert!(f.has_glyph(&egui::FontId::monospace(12.0), '✓'), "in code and tables too"));
    }
}
