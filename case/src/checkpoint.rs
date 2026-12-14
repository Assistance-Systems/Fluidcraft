// SPDX-License-Identifier: AGPL-3.0-or-later
//! Checkpoints: everything a time-stepping run needs to restart exactly. Solvers (old time
//! levels for BDF2), body states, Aitken relaxation, overset state and the Δt controller each
//! implement [`Checkpointable`] and write named entries into one [`Writer`].
//!
//! The format is little-endian: the magic `FCCK`, the contract version, then entries of
//! (name, type, length, payload). Readers look entries up by name, so adding a field never
//! breaks old checkpoints, and a missing field is a clear error rather than garbage.
//! [`Writer::scope`] prefixes names (`solver/u`, `bodies/0/pos`) so parts never collide.
//!
//! [`Writer::finish`] ends the file with a checksum entry (`#checksum`, FNV-1a 64 of everything
//! before it), so a file damaged on disk or cut short at an entry boundary is refused rather than
//! loaded. Files written before the checksum existed have none and still load.

use std::collections::HashMap;
use std::fmt;

const MAGIC: &[u8; 4] = b"FCCK";
/// Name of the trailing checksum entry.
const CHECKSUM: &str = "#checksum";

/// FNV-1a, 64 bit, eight bytes at a time folded in (fast enough for checkpoints of several GB).
fn checksum(data: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let (chunks, rest) = data.as_chunks::<8>();
    for c in chunks {
        h ^= u64::from_le_bytes(*c);
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    for &b in rest {
        h ^= b as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    h
}

#[derive(Debug, Clone, PartialEq)]
pub enum CheckpointError {
    /// Not a FluidCraft checkpoint, or cut short.
    Corrupt(String),
    /// A required entry is not in the checkpoint.
    Missing(String),
    /// An entry has another type or length than expected.
    Mismatch(String),
}

impl fmt::Display for CheckpointError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            CheckpointError::Corrupt(m) => write!(f, "the checkpoint is damaged: {m}"),
            CheckpointError::Missing(n) => write!(f, "the checkpoint has no \"{n}\" (it may be from another case or version)"),
            CheckpointError::Mismatch(m) => write!(f, "the checkpoint does not fit this case: {m}"),
        }
    }
}

impl std::error::Error for CheckpointError {}

/// State that can be saved and restored exactly.
pub trait Checkpointable {
    fn save(&self, w: &mut Writer);
    fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError>;
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
enum Tag {
    U64 = 1,
    F64 = 2,
    F64s = 3,
    Bytes = 4,
    Str = 5,
    U64s = 6,
}

impl Tag {
    fn of(b: u8) -> Option<Tag> {
        Some(match b {
            1 => Tag::U64,
            2 => Tag::F64,
            3 => Tag::F64s,
            4 => Tag::Bytes,
            5 => Tag::Str,
            6 => Tag::U64s,
            _ => return None,
        })
    }
}

#[derive(Default)]
pub struct Writer {
    buf: Vec<u8>,
    scope: Vec<String>,
}

impl Writer {
    pub fn new() -> Writer {
        let mut buf = MAGIC.to_vec();
        buf.extend_from_slice(&crate::CONTRACT_VERSION.to_le_bytes());
        Writer { buf, scope: vec![] }
    }

    /// Write the entries `f` makes under `name/`.
    pub fn scope(&mut self, name: &str, f: impl FnOnce(&mut Writer)) {
        self.scope.push(name.to_string());
        f(self);
        self.scope.pop();
    }

    fn full(&self, name: &str) -> String {
        let mut s = self.scope.join("/");
        if !s.is_empty() {
            s.push('/');
        }
        s.push_str(name);
        s
    }

    fn entry(&mut self, name: &str, tag: Tag, payload: &[u8]) {
        let n = self.full(name);
        self.buf.extend_from_slice(&(n.len() as u16).to_le_bytes());
        self.buf.extend_from_slice(n.as_bytes());
        self.buf.push(tag as u8);
        self.buf.extend_from_slice(&(payload.len() as u64).to_le_bytes());
        self.buf.extend_from_slice(payload);
    }

    pub fn u64(&mut self, name: &str, v: u64) {
        self.entry(name, Tag::U64, &v.to_le_bytes());
    }

    pub fn f64(&mut self, name: &str, v: f64) {
        self.entry(name, Tag::F64, &v.to_le_bytes());
    }

    pub fn f64s(&mut self, name: &str, v: &[f64]) {
        let b: Vec<u8> = v.iter().flat_map(|x| x.to_le_bytes()).collect();
        self.entry(name, Tag::F64s, &b);
    }

    pub fn u64s(&mut self, name: &str, v: &[u64]) {
        let b: Vec<u8> = v.iter().flat_map(|x| x.to_le_bytes()).collect();
        self.entry(name, Tag::U64s, &b);
    }

    pub fn bytes(&mut self, name: &str, v: &[u8]) {
        self.entry(name, Tag::Bytes, v);
    }

    pub fn str(&mut self, name: &str, v: &str) {
        self.entry(name, Tag::Str, v.as_bytes());
    }

    /// Save a whole object under `name/`.
    pub fn object(&mut self, name: &str, o: &dyn Checkpointable) {
        self.scope(name, |w| o.save(w));
    }

    /// The checkpoint's bytes, ending with the checksum entry.
    pub fn finish(mut self) -> Vec<u8> {
        let h = checksum(&self.buf);
        self.scope.clear();
        self.entry(CHECKSUM, Tag::U64, &h.to_le_bytes());
        self.buf
    }
}

pub struct Reader {
    data: Vec<u8>,
    index: HashMap<String, (Tag, usize, usize)>,
    scope: Vec<String>,
    /// Contract version of the writer.
    pub version: u32,
    /// The file ended with a checksum and it matched. Older files have none; a file cut short
    /// exactly before its checksum has none either, so restarts require it.
    pub verified: bool,
}

impl Reader {
    pub fn new(data: Vec<u8>) -> Result<Reader, CheckpointError> {
        let bad = |m: &str| CheckpointError::Corrupt(m.to_string());
        if data.len() < 8 || &data[..4] != MAGIC {
            return Err(bad("not a FluidCraft checkpoint"));
        }
        let version = u32::from_le_bytes(data[4..8].try_into().unwrap());
        let mut index = HashMap::new();
        let mut p = 8;
        let mut checked = false;
        while p < data.len() {
            if checked {
                return Err(bad("data after the checksum"));
            }
            let start = p;
            let take = |p: usize, n: usize| (p + n <= data.len()).then_some(p..p + n).ok_or_else(|| bad("cut short"));
            let nl = u16::from_le_bytes(data[take(p, 2)?].try_into().unwrap()) as usize;
            let name = std::str::from_utf8(&data[take(p + 2, nl)?]).map_err(|_| bad("bad entry name"))?.to_string();
            p += 2 + nl;
            let tag = Tag::of(data[take(p, 1)?][0]).ok_or_else(|| bad("unknown entry type"))?;
            let len = u64::from_le_bytes(data[take(p + 1, 8)?].try_into().unwrap()) as usize;
            p += 9;
            take(p, len)?;
            if name == CHECKSUM {
                let want = (tag == Tag::U64 && len == 8).then(|| u64::from_le_bytes(data[p..p + 8].try_into().unwrap()));
                if want != Some(checksum(&data[..start])) {
                    return Err(bad("the checksum does not match (the file was changed or damaged)"));
                }
                checked = true;
            } else {
                index.insert(name, (tag, p, len));
            }
            p += len;
        }
        Ok(Reader { data, index, scope: vec![], version, verified: checked })
    }

    pub fn scope<T>(&mut self, name: &str, f: impl FnOnce(&mut Reader) -> T) -> T {
        self.scope.push(name.to_string());
        let r = f(self);
        self.scope.pop();
        r
    }

    fn full(&self, name: &str) -> String {
        let mut s = self.scope.join("/");
        if !s.is_empty() {
            s.push('/');
        }
        s.push_str(name);
        s
    }

    /// The names of every entry under the current scope (without the scope), in no set order.
    pub fn names(&self) -> Vec<String> {
        let prefix = self.full("");
        self.index.keys().filter_map(|k| k.strip_prefix(&prefix)).map(str::to_string).collect()
    }

    pub fn has(&self, name: &str) -> bool {
        self.index.contains_key(&self.full(name))
    }

    fn get(&self, name: &str, tag: Tag) -> Result<&[u8], CheckpointError> {
        let n = self.full(name);
        let &(t, at, len) = self.index.get(&n).ok_or_else(|| CheckpointError::Missing(n.clone()))?;
        if t != tag {
            return Err(CheckpointError::Mismatch(format!("\"{n}\" has another type")));
        }
        Ok(&self.data[at..at + len])
    }

    pub fn u64(&self, name: &str) -> Result<u64, CheckpointError> {
        Ok(u64::from_le_bytes(self.get(name, Tag::U64)?.try_into().map_err(|_| CheckpointError::Corrupt(name.into()))?))
    }

    pub fn f64(&self, name: &str) -> Result<f64, CheckpointError> {
        Ok(f64::from_le_bytes(self.get(name, Tag::F64)?.try_into().map_err(|_| CheckpointError::Corrupt(name.into()))?))
    }

    pub fn f64s(&self, name: &str) -> Result<Vec<f64>, CheckpointError> {
        Ok(self.get(name, Tag::F64s)?.as_chunks::<8>().0.iter().map(|c| f64::from_le_bytes(*c)).collect())
    }

    /// Read into `out`, which must have the saved length (e.g. one value per cell).
    pub fn f64s_into(&self, name: &str, out: &mut [f64]) -> Result<(), CheckpointError> {
        let v = self.f64s(name)?;
        if v.len() != out.len() {
            return Err(CheckpointError::Mismatch(format!("\"{}\" has {} values, {} expected", self.full(name), v.len(), out.len())));
        }
        out.copy_from_slice(&v);
        Ok(())
    }

    pub fn u64s(&self, name: &str) -> Result<Vec<u64>, CheckpointError> {
        Ok(self.get(name, Tag::U64s)?.as_chunks::<8>().0.iter().map(|c| u64::from_le_bytes(*c)).collect())
    }

    pub fn bytes(&self, name: &str) -> Result<Vec<u8>, CheckpointError> {
        Ok(self.get(name, Tag::Bytes)?.to_vec())
    }

    pub fn str(&self, name: &str) -> Result<String, CheckpointError> {
        String::from_utf8(self.get(name, Tag::Str)?.to_vec()).map_err(|_| CheckpointError::Corrupt(name.into()))
    }

    pub fn object(&mut self, name: &str, o: &mut dyn Checkpointable) -> Result<(), CheckpointError> {
        self.scope(name, |r| o.load(r))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[derive(Default, PartialEq, Debug)]
    struct Bdf2 {
        t: f64,
        step: u64,
        old: Vec<f64>,
        older: Vec<f64>,
    }

    impl Checkpointable for Bdf2 {
        fn save(&self, w: &mut Writer) {
            w.f64("t", self.t);
            w.u64("step", self.step);
            w.f64s("u_n", &self.old);
            w.f64s("u_n-1", &self.older);
        }
        fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
            self.t = r.f64("t")?;
            self.step = r.u64("step")?;
            r.f64s_into("u_n", &mut self.old)?;
            r.f64s_into("u_n-1", &mut self.older)?;
            Ok(())
        }
    }

    #[test]
    fn round_trip() {
        let a = Bdf2 { t: 0.125, step: 42, old: vec![1.0, -2.0, 3.5], older: vec![0.5, 0.25, f64::MIN_POSITIVE] };
        let mut w = Writer::new();
        w.object("solver", &a);
        w.str("case", "lifeboat");
        let bytes = w.finish();

        let mut r = Reader::new(bytes.clone()).unwrap();
        assert_eq!(r.version, crate::CONTRACT_VERSION);
        let mut b = Bdf2 { old: vec![0.0; 3], older: vec![0.0; 3], ..Default::default() };
        r.object("solver", &mut b).unwrap();
        assert_eq!(a, b);
        assert_eq!(r.str("case").unwrap(), "lifeboat");
        assert!(r.has("solver/t") && !r.has("t"));

        // wrong mesh size, missing entry, wrong type, damage
        let mut c = Bdf2 { old: vec![0.0; 4], older: vec![0.0; 3], ..Default::default() };
        assert!(matches!(r.object("solver", &mut c), Err(CheckpointError::Mismatch(_))));
        assert!(matches!(r.f64("nope"), Err(CheckpointError::Missing(_))));
        assert!(matches!(r.u64("case"), Err(CheckpointError::Mismatch(_))));
        assert!(Reader::new(bytes[..bytes.len() - 3].to_vec()).is_err());
        assert!(Reader::new(b"nope".to_vec()).is_err());
        // cut at an entry boundary (the checksum entry lost) still loads what is there, but a
        // flipped bit anywhere is caught
        let mut flipped = bytes.clone();
        flipped[20] ^= 1;
        assert!(matches!(Reader::new(flipped), Err(CheckpointError::Corrupt(_))));
        assert!(!r.has("#checksum") && r.verified);
        let cut = bytes.len() - (2 + 9 + 9 + 8);
        assert!(!Reader::new(bytes[..cut].to_vec()).unwrap().verified);
    }
}
