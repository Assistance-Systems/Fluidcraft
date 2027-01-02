// SPDX-License-Identifier: AGPL-3.0-or-later
//! The QA stamp of a report: software version, time, and a hash of the inputs, so a report can
//! be tied to exactly the case and part that produced it (QA-01).

use crate::model::Stamp;
use sha2::{Digest, Sha256};
use std::time::{SystemTime, UNIX_EPOCH};

/// SHA-256 over the given inputs, each prefixed with its length so that the split between
/// inputs counts. Lower-case hex.
pub fn input_hash(parts: &[&[u8]]) -> String {
    let mut h = Sha256::new();
    for p in parts {
        h.update((p.len() as u64).to_le_bytes());
        h.update(p);
    }
    h.finalize().iter().map(|b| format!("{b:02x}")).collect()
}

/// UTC date and time for seconds since 1970, as `YYYY-MM-DDTHH:MM:SSZ`.
pub fn iso_utc(secs: u64) -> String {
    let days = (secs / 86_400) as i64;
    let rem = secs % 86_400;
    // civil-from-days (H. Hinnant's public-domain algorithm)
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + i64::from(m <= 2);
    format!("{y:04}-{m:02}-{d:02}T{:02}:{:02}:{:02}Z", rem / 3600, rem % 3600 / 60, rem % 60)
}

pub fn now_utc() -> String {
    iso_utc(SystemTime::now().duration_since(UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0))
}

impl Stamp {
    /// A stamp for FluidCraft `version`, made now, over the case text and the bytes of the files its parts are read from.
    pub fn new(version: &str, case_text: &str, parts: &[Vec<u8>]) -> Stamp {
        let all: Vec<&[u8]> = std::iter::once(case_text.as_bytes()).chain(parts.iter().map(Vec::as_slice)).collect();
        Stamp { software: "FluidCraft".into(), version: version.into(), generated: now_utc(), input_hash: input_hash(&all), case_file: None, part_files: vec![] }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dates() {
        assert_eq!(iso_utc(0), "1970-01-01T00:00:00Z");
        assert_eq!(iso_utc(951_782_400), "2000-02-29T00:00:00Z");
        assert_eq!(iso_utc(1_795_874_400 + 3661), "2026-11-28T15:01:01Z");
    }

    #[test]
    fn hash_known_and_split_sensitive() {
        // the length prefix makes ("ab","c") and ("a","bc") differ
        assert_ne!(input_hash(&[b"ab", b"c"]), input_hash(&[b"a", b"bc"]));
        assert_eq!(input_hash(&[b"x"]).len(), 64);
        assert_eq!(input_hash(&[b"x"]), input_hash(&[b"x"]));
        // the case with every file that its parts are read from
        let of = |parts: &[&[u8]]| Stamp::new("0", "case", &parts.iter().map(|p| p.to_vec()).collect::<Vec<_>>()).input_hash;
        assert_eq!(of(&[b"chip", b"board"]), of(&[b"chip", b"board"]));
        assert_ne!(of(&[b"chip", b"board"]), of(&[b"chip", b"plate"]));
        assert_ne!(of(&[b"chip"]), of(&[]));
    }
}
