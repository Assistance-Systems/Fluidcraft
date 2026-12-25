// SPDX-License-Identifier: AGPL-3.0-or-later
//! The naming rule for Studio's text: a direction is X, Y or Z (and "towards +X", "from the −X
//! side"), never up, down, upstream, downstream, above, below, left, right, top or bottom, which
//! mean different things in different cases (a lifeboat, a tunnel, a car). This test scans every
//! string of the program's code (not its tests) for those words and fails on one that is not in
//! [`ALLOWED`]: a phrase where the word is not a direction in the case. A new phrase goes in the
//! list with the reason, or the text is reworded with X, Y and Z.

#[cfg(test)]
mod tests {
    use std::path::{Path, PathBuf};

    const WORDS: [&str; 10] = ["up", "down", "upstream", "downstream", "above", "below", "left", "right", "top", "bottom"];

    /// Phrases (lower case) in which one of the words is no direction of the case, with why.
    /// A string that holds one of them is let through whole.
    const ALLOWED: &[(&str, &str)] = &[
        // idioms
        ("set up", "to set something up"),
        ("set-up", "the set-up of a case"),
        ("setting up", "to set something up"),
        ("start-up", "a start-up transient"),
        ("made-up", "an invented scene"),
        ("up to", "a limit, \"Up to date\""),
        ("solution up", "to initialise"),
        ("equations below", "a place in the panel"),
        ("below / above a value", "a report limit: a comparison"),
        ("show up", "to appear"),
        ("shows up", "to appear"),
        ("speeds up", "to accelerate"),
        ("add up", "a sum"),
        ("stir it up", "to mix"),
        ("keeps up", "to follow"),
        ("looks right", "correct"),
        ("is right", "correct"),
        ("left out", "omitted"),
        ("left empty", "empty"),
        ("left with", "remaining"),
        ("left in", "remaining"),
        ("left to", "remaining"),
        ("are left", "omitted"),
        ("{} left", "what remains"),
        ("right only while", "correct"),
        ("pin to the top", "the top of a list"),
        ("on top of", "drawn over"),
        ("top of the list", "the top of a list"),
        ("drop-down", "a picker"),
        ("breakdown", "a part of a word"),
        // the mouse and the keyboard
        ("right-click", "the mouse button"),
        ("right-drag", "the mouse button"),
        ("left-drag", "the mouse button"),
        ("right- or", "the mouse button"),
        ("alt+left", "the arrow key"),
        ("alt+right", "the arrow key"),
        ("right-hand", "the right-hand rule, a sign convention"),
        ("right-handed", "the right-hand rule, a sign convention"),
        // a number compared with a limit, or a place in the panel (the row above, the legend below)
        ("above 0", "a number above a limit"),
        ("below zero", "a number below a limit"),
        ("below 0", "a number below a limit"),
        ("below 2.25", "a number below a limit"),
        ("above 90", "a number above a limit"),
        ("above 70", "a number above a limit"),
        ("at or below", "a number below a limit"),
        ("must be above", "a number above a limit"),
        ("is above the threshold", "a value above a limit"),
        ("is above this", "a value above a limit"),
        ("is above {}", "a value above a limit"),
        ("risen above", "a value above a limit"),
        ("dropped below", "a value below a limit"),
        ("drops below", "a value below a limit"),
        ("is below", "a value below a limit"),
        ("far below the grid", "a size below another"),
        ("above reynolds", "a number above a limit"),
        ("above {} faces", "a count above a limit"),
        ("above {} and", "a number above a limit"),
        ("above it", "a limit"),
        ("stops above", "a limit"),
        ("residuals below", "a value below a limit"),
        ("below a value", "a value below a limit"),
        ("below the value", "a value below a limit"),
        ("below over", "a value below a limit"),
        ("the variation below", "the text below in the panel"),
        ("legend below", "a place in the panel"),
        ("row below", "a place in the panel"),
        ("set them below", "a place in the panel"),
        ("(below)", "a place in the panel"),
        ("set above", "a place in the panel"),
        ("size below follows", "a place in the panel"),
        ("surfaces below load", "a place in the panel"),
        ("choose its mirror below", "a place in the panel"),
        ("tab above", "a place in the panel"),
        ("value above", "a place in the panel"),
        ("speed above", "a place in the panel"),
        ("pressure above", "a place in the panel"),
        ("drawn above", "drawn over"),
        ("point above", "a place in the panel"),
        ("x above 0", "a number above a limit"),
        ("x below 0", "a number below a limit"),
        ("min above", "a number above a limit"),
        ("cut above", "a number above a limit"),
        ("cut below", "a number below a limit"),
        ("mass above", "a number above a limit"),
        ("rough above", "a number above a limit"),
        ("is below min", "a number below a limit"),
        ("max is below", "a number below a limit"),
        ("pinned: stays on top", "the top of a list"),
        ("stays on top", "the top of a list"),
        ("above the water", "the height above calm water, a measured depth"),
        ("above the ground", "the height over the land the wind is measured at"),
        ("below the water", "a depth below calm water"),
        ("below the horizon", "a sun elevation"),
        ("far below it", "a depth below calm water"),
        ("just above the water", "a height above calm water"),
        ("(36.8 % of the mass above)", "a place in a table"),
        ("bottom of the view", "a place on the screen"),
        // views: the camera is placed by the axis it looks along and the axis that points up on
        // the screen, which is how every 3D view says it
        ("z up", "the camera's up axis on the screen"),
        ("y up", "the camera's up axis on the screen"),
        ("up on screen", "the camera's up axis on the screen"),
        ("up direction)", "the camera's up axis on the screen"),
        ("from above", "a view from +Z: said with its axis next to it"),
        ("from below", "a view from −Z: said with its axis next to it"),
        // other threads' words: physics zones, periodic pairs and noise, read by their owners
        ("upstream", "physics zones, periodic pairs and noise: another thread's panels"),
        ("downstream", "noise receivers: another thread's panel"),
        ("slide down the ramp", "a lifeboat launch described as it is"),
        ("net across the bottom", "a table row label"),
    ];

    /// Whole strings (lower case) that are one of the words: a label or a key, with why.
    const EXACT: &[(&str, &str)] = &[
        ("up", "a key (`up`) and the camera preset of the scene editor: the axis that points up on the screen"),
        ("down", "the scene editor's camera preset"),
        ("bottom", "a table row label of a blade section"),
        ("above", "the first of a pair of choices of a report limit (STAR-CCM+'s own words for a comparison)"),
        ("below", "the second of a pair of choices of a report limit (a comparison)"),
    ];

    fn files(dir: &Path, out: &mut Vec<PathBuf>) {
        for e in std::fs::read_dir(dir).unwrap().flatten() {
            let p = e.path();
            if p.is_dir() {
                files(&p, out);
            } else if p.extension().is_some_and(|x| x == "rs") {
                out.push(p);
            }
        }
    }

    /// The string literals of code, outside comments and `#[cfg(test)]` modules.
    fn strings(src: &str) -> Vec<String> {
        let code = src.split("#[cfg(test)]").next().unwrap_or(src);
        let mut out = vec![];
        for line in code.lines() {
            let t = line.trim_start();
            if t.starts_with("//") {
                continue;
            }
            let b: Vec<char> = line.chars().collect();
            let mut i = 0;
            while i < b.len() {
                if b[i] == '"' {
                    let mut s = String::new();
                    i += 1;
                    while i < b.len() && b[i] != '"' {
                        if b[i] == '\\' && i + 1 < b.len() {
                            i += 1;
                        }
                        s.push(b[i]);
                        i += 1;
                    }
                    out.push(s);
                } else if b[i] == '/' && b.get(i + 1) == Some(&'/') {
                    break;
                }
                i += 1;
            }
        }
        out
    }

    fn has_word(s: &str, w: &str) -> bool {
        let l = s.to_lowercase();
        l.match_indices(w).any(|(i, _)| {
            let before = l[..i].chars().next_back();
            let after = l[i + w.len()..].chars().next();
            !before.is_some_and(|c| c.is_alphanumeric() || c == '_') && !after.is_some_and(|c| c.is_alphanumeric() || c == '_')
        })
    }

    #[test]
    fn the_words_for_a_direction_are_x_y_and_z() {
        let mut all = vec![];
        files(&Path::new(env!("CARGO_MANIFEST_DIR")).join("src"), &mut all);
        let mut bad = vec![];
        for f in all {
            // this file lists the words
            if f.file_name().is_some_and(|n| n == "naming.rs") {
                continue;
            }
            let src = std::fs::read_to_string(&f).unwrap();
            for s in strings(&src) {
                let l = s.to_lowercase();
                if !WORDS.iter().any(|w| has_word(&s, w)) {
                    continue;
                }
                if !ALLOWED.iter().any(|(p, _)| l.contains(p)) && !EXACT.iter().any(|(p, _)| l == *p) {
                    bad.push(format!("{}: \"{s}\"", f.strip_prefix(env!("CARGO_MANIFEST_DIR")).unwrap().display()));
                }
            }
        }
        assert!(bad.is_empty(), "text with a word for a direction that is not X, Y or Z (reword it, or add the phrase to ALLOWED with why):\n{}", bad.join("\n"));
    }
}
