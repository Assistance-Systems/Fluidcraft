// SPDX-License-Identifier: AGPL-3.0-or-later
//! Stored fingerprints, and the machines that can compare them.
//!
//! A stored fingerprint is a hash of every bit of the fields a small run ends with, kept in a test as a
//! constant. It is taken when a model goes in, and it lets the test say "runs without the model are
//! unchanged, bit for bit": a change to the old path, down to the last bit of one cell, changes the hash.
//!
//! The hash also sees the maths library. exp, ln, powf, sin, cos, tanh, hypot and the rest are rounded in
//! the last bit differently by different libraries and by different versions of one library, and glibc
//! picks variants of exp, log, pow, sin and cos by CPU feature (FMA, AVX2), so even one library gives
//! different bits on different CPUs. The stored fingerprints therefore hold only on the machine they were
//! taken on, the reference machine: Linux x86-64, glibc 2.39, a CPU with FMA and AVX2.
//!
//! Elsewhere (macOS, Windows, a newer glibc, a CPU without FMA) this module sees that the library is not the
//! reference machine's and the stored fingerprints are not compared. At first use it evaluates every maths
//! function the solver crates call ([`PROBES`]) at 32768 fixed arguments each, hashes the results, and
//! compares each hash with the table [`REFERENCE`], taken on the reference machine.
//!
//! * [`reference_maths`] is true when all hashes match. [`check`] and [`baseline`] then use the stored
//!   fingerprints, and the test is as strict as it ever was.
//! * Otherwise [`check`] compares the run with a second run of the same case on this machine, and
//!   [`baseline`] gives this machine's own result for the plain configuration. Both runs happen in one
//!   process, on one thread pool. That still catches a result that varies from run to run (thread timing,
//!   the random hash order of a map), but not a change of the model and not a dependence on the thread
//!   count: the reference machine catches the model, and the tests of the linear solvers catch the threads.
//!
//! The probe samples: it sees a library that differs in one result in about ten thousand, not one that
//! differs in a single rare argument. If a machine passes the probe and a stored fingerprint still differs,
//! raise [`ARGS`] and retake [`REFERENCE`].
//!
//! Set `FLUIDCRAFT_GOLDEN=require` on the machine that keeps the fingerprints. A library that differs from
//! the reference then makes [`baseline`] and [`check`] panic, with the functions that differ and the
//! measured table as Rust source, instead of quietly comparing nothing after a library update. The
//! variable is unset or empty (off) or `require`; any other value ("1", "true", "Require") panics, because
//! a misspelt switch would quietly leave the guard off.
//!
//! To retake a fingerprint after an intended change of results, work on the reference machine with
//! `FLUIDCRAFT_GOLDEN=require` set, so that the new value is not taken on another library. Run the test with
//! `-- --nocapture`: it prints the fingerprints it measured. Paste them into the constant and name the commit
//! in the constant's doc comment.
//!
//! To move the reference to another machine or library, run any test that uses this module there with
//! `FLUIDCRAFT_GOLDEN=require`, paste the table from the panic message over [`REFERENCE`], and retake every
//! stored fingerprint, because they change with the library. When the solver starts to use another maths
//! function, add it to [`PROBES`] and retake the table; `golden_probe.rs` fails until you do.
//!
//! A test crate includes this file with `mod golden;`. Each crate uses some of the functions, so unused ones
//! are allowed.
#![allow(dead_code)]

use std::env::consts::{ARCH, OS};
use std::fmt::{Debug, Write as _};
use std::hint::black_box;
use std::sync::OnceLock;

/// What the reference table was taken on.
const REFERENCE_MACHINE: &str = "Linux x86-64, glibc 2.39, a CPU with FMA and AVX2";

/// The hash of every probed function's results on the reference machine, in the order of [`PROBES`]. Taken
/// with `FLUIDCRAFT_GOLDEN=require` (see above).
const REFERENCE: &[(&str, u64)] = &[
    ("exp", 0x221fff978995d246),
    ("exp_m1", 0x1cdf893ba9523572),
    ("ln", 0x1c0fc719d2a489fa),
    ("ln_1p", 0x7a4edc01f1f41081),
    ("log2", 0x9f36a95fa3d64e79),
    ("log10", 0xb0be20b0dee2f90f),
    ("powf", 0x60590210a6773831),
    ("powf (whole exponent)", 0xa9de52b7f7bfb952),
    ("powi", 0x3d815c4cd21140c1),
    ("sin", 0x783a2795b34a4628),
    ("cos", 0xf04f3fb34f8a4cfd),
    ("tan", 0x8aacebf8312ddbf8),
    ("sin_cos", 0xf4c228b7699bd9f0),
    ("asin", 0xbe044cf310d09126),
    ("acos", 0xffc82e1e12a12941),
    ("atan", 0x8f7a4df13a674162),
    ("atan2", 0xa9beec1757d79bcd),
    ("sinh", 0x2e15f063835847bf),
    ("cosh", 0x26a7a848d9afa129),
    ("tanh", 0x134fd4f059e9801e),
    ("asinh", 0x35cb8261dba35f57),
    ("acosh", 0xd44953eaefcefaad),
    ("atanh", 0x7f8aad7d5a23c1e1),
    ("hypot", 0x7bad18ea744ef51c),
    ("cbrt", 0xfb284bbee8773cc3),
];

/// Arguments per function.
const ARGS: usize = 32768;

/// Where the argument generator starts; part of what the table was taken with.
const SEED: u64 = 0x9e37_79b9_7f4a_7c15;

/// Whether this machine's maths library gives the reference machine's bits in every probed function.
pub fn reference_maths() -> bool {
    differing().is_empty()
}

/// For messages: that the library is the reference machine's, or the functions in which it differs.
pub fn report() -> String {
    let differ = differing();
    if differ.is_empty() {
        format!("the maths library gives the reference machine's bits in all {} functions probed", PROBES.len())
    } else {
        format!("the maths library of this machine ({ARCH} {OS}) differs from the reference machine's ({REFERENCE_MACHINE}) in: {}", differ.join(", "))
    }
}

/// The stored fingerprints on the reference machine; elsewhere `local()`, this machine's own fingerprints of
/// the same runs. With `FLUIDCRAFT_GOLDEN=require` a library that differs from the reference panics instead.
/// A value of `FLUIDCRAFT_GOLDEN` other than unset, empty or `require` panics on every call, on the reference
/// machine too, so that a misspelt switch is seen at once.
#[track_caller]
pub fn baseline<T>(stored: T, local: impl FnOnce() -> T) -> T {
    let require = require_reference();
    if reference_maths() {
        stored
    } else if require {
        panic!(
            "FLUIDCRAFT_GOLDEN=require, but {}\nthe table measured here, as it goes into REFERENCE in fv/tests/golden/mod.rs if this machine is the new reference:\n{}",
            report(),
            table_source()
        )
    } else {
        local()
    }
}

/// Whether `FLUIDCRAFT_GOLDEN=require` is set: see [`parse_switch`]. Panics on a value it does not know.
#[track_caller]
fn require_reference() -> bool {
    parse_switch(std::env::var("FLUIDCRAFT_GOLDEN")).unwrap_or_else(|message| panic!("{message}"))
}

/// What the value of `FLUIDCRAFT_GOLDEN` asks for. Unset or empty: `Ok(false)`. `require`: `Ok(true)`. Any
/// other value, or one that is not Unicode, is a mistake that would leave the guard off without a word, so
/// it is an `Err` with the message.
pub fn parse_switch(value: Result<String, std::env::VarError>) -> Result<bool, String> {
    const RULE: &str = "FLUIDCRAFT_GOLDEN takes the value \"require\" (or is unset or empty, which leaves the check off)";
    match value {
        Ok(v) if v == "require" => Ok(true),
        Ok(v) if v.is_empty() => Ok(false),
        Ok(v) => Err(format!("FLUIDCRAFT_GOLDEN is {v:?}, but {RULE}")),
        Err(std::env::VarError::NotPresent) => Ok(false),
        Err(std::env::VarError::NotUnicode(v)) => Err(format!("FLUIDCRAFT_GOLDEN is {v:?}, which is not Unicode, but {RULE}")),
    }
}

/// `now` must equal [`baseline`]`(stored, again)`: the stored fingerprints on the reference machine, a second
/// run on this machine elsewhere. `what` names the runs in the message ("runs without fires": "... changed"
/// on the reference machine, "... do not repeat" elsewhere).
#[track_caller]
pub fn check<T: PartialEq + Debug>(what: &str, now: T, stored: T, again: impl FnOnce() -> T) {
    let want = baseline(stored, again);
    if now != want {
        let verb = if reference_maths() { "changed" } else { "do not repeat" };
        panic!("{what} {verb}\n  now:  {now:?}\n  want: {want:?}\n{}", report());
    }
}

/// Whether the boundary field `name` is one that the solver shows for reports on surfaces. It works them out from the same
/// state as the other fields, and more of them have come since the first fingerprints were taken: a fingerprint leaves them out.
pub fn for_reports(name: &str) -> bool {
    let flow = ["Velocity", "Pressure", "Pressure without hydrostatics", "Mass flux", "Volume flux"];
    let carried = ["Density", "Temperature", "Water fraction"];
    flow.contains(&name) || carried.contains(&name) || name.ends_with(" mass fraction")
}

/// A maths function and the arguments it is probed at: `a` and `b` are the ranges of its first and second
/// argument (`b` is empty for one argument), cycled through over the 32768 draws. `f` returns up to two
/// results (`sin_cos` gives two, the others leave the second at zero).
pub struct Probe {
    pub name: &'static str,
    a: &'static [Span],
    b: &'static [Span],
    f: fn(f64, f64) -> [f64; 2],
}

/// Where an argument is drawn from. Everything is built from integer operations and exact scaling, never
/// from a maths function, so every machine draws the same numbers.
#[derive(Clone, Copy)]
enum Span {
    /// Uniform in [lo, hi).
    Lin(f64, f64),
    /// Positive, with a binary exponent uniform in [lo, hi) and a uniform mantissa: log-uniform over the decades.
    Log(i32, i32),
    /// The same with a random sign.
    Both(i32, i32),
    /// One of these values.
    Pick(&'static [f64]),
}

/// The exponents the solver's laws use.
const POWERS: &[f64] = &[0.25, 1.0 / 3.0, 0.5, 2.0 / 3.0, 0.75, 1.5, 1.75, 2.5, 3.5, -0.25, -1.0 / 3.0, -0.5, -0.75, -1.5, -2.0, 0.2, 0.8, 1.2, 1.4, 0.0999, 0.3];

/// Whole exponents, for `powi` and for `powf` of a number of either sign.
const WHOLE: &[f64] = &[-6.0, -4.0, -3.0, -2.0, -1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0, 12.0];

use Span::{Both, Lin, Log, Pick};

/// Every maths function the solver crates (fv, case, mesh, motion, waves) and the stored-fingerprint tests
/// call. sqrt, abs, floor, round, mul_add and the like are exact and need no probe. `golden_probe.rs`
/// checks the list against the sources.
pub const PROBES: &[Probe] = &[
    Probe { name: "exp", a: &[Lin(-1.0, 1.0), Lin(-30.0, 30.0), Lin(-700.0, 700.0), Both(-40, -1)], b: &[], f: |x, _| [x.exp(), 0.0] },
    Probe { name: "exp_m1", a: &[Both(-30, 0), Lin(-1.0, 1.0), Lin(-40.0, 40.0)], b: &[], f: |x, _| [x.exp_m1(), 0.0] },
    Probe { name: "ln", a: &[Log(-40, 40), Lin(0.9, 1.1), Lin(0.0, 1.0), Lin(1.0, 10.0)], b: &[], f: |x, _| [x.ln(), 0.0] },
    Probe { name: "ln_1p", a: &[Both(-30, -1), Log(-10, 30), Lin(-0.9, 10.0)], b: &[], f: |x, _| [x.ln_1p(), 0.0] },
    Probe { name: "log2", a: &[Log(-30, 30), Lin(0.5, 2.0)], b: &[], f: |x, _| [x.log2(), 0.0] },
    Probe { name: "log10", a: &[Log(-40, 40), Lin(0.9, 1.1), Lin(0.0, 1000.0)], b: &[], f: |x, _| [x.log10(), 0.0] },
    Probe { name: "powf", a: &[Log(-30, 30), Lin(0.0, 2.0), Lin(0.0, 1.0), Log(-6, 6)], b: &[Pick(POWERS), Lin(-3.0, 3.0), Lin(0.0, 1.0)], f: |x, y| [x.powf(y), 0.0] },
    Probe { name: "powf (whole exponent)", a: &[Both(-10, 10), Lin(-3.0, 3.0)], b: &[Pick(WHOLE)], f: |x, y| [x.powf(y), 0.0] },
    Probe { name: "powi", a: &[Log(-20, 20), Both(-10, 10), Lin(-3.0, 3.0)], b: &[Pick(WHOLE)], f: |x, n| [x.powi(n as i32), 0.0] },
    Probe { name: "sin", a: &[Lin(-7.0, 7.0), Lin(-100.0, 100.0), Both(-30, 0), Lin(-10000.0, 10000.0)], b: &[], f: |x, _| [x.sin(), 0.0] },
    Probe { name: "cos", a: &[Lin(-7.0, 7.0), Lin(-100.0, 100.0), Both(-30, 0), Lin(-10000.0, 10000.0)], b: &[], f: |x, _| [x.cos(), 0.0] },
    Probe { name: "tan", a: &[Lin(-1.5, 1.5), Lin(-7.0, 7.0), Both(-30, 0)], b: &[], f: |x, _| [x.tan(), 0.0] },
    Probe { name: "sin_cos", a: &[Lin(-7.0, 7.0), Lin(-100.0, 100.0), Both(-30, 0)], b: &[], f: |x, _| x.sin_cos().into() },
    Probe { name: "asin", a: &[Lin(-1.0, 1.0), Both(-30, -1)], b: &[], f: |x, _| [x.asin(), 0.0] },
    Probe { name: "acos", a: &[Lin(-1.0, 1.0), Both(-30, -1)], b: &[], f: |x, _| [x.acos(), 0.0] },
    Probe { name: "atan", a: &[Lin(-1.0, 1.0), Both(-20, 20)], b: &[], f: |x, _| [x.atan(), 0.0] },
    Probe { name: "atan2", a: &[Both(-20, 20), Lin(-1.0, 1.0)], b: &[Both(-20, 20), Lin(-1.0, 1.0)], f: |y, x| [y.atan2(x), 0.0] },
    Probe { name: "sinh", a: &[Lin(-1.0, 1.0), Lin(-20.0, 20.0), Both(-30, 0), Lin(-700.0, 700.0)], b: &[], f: |x, _| [x.sinh(), 0.0] },
    Probe { name: "cosh", a: &[Lin(-1.0, 1.0), Lin(-20.0, 20.0), Both(-30, 0), Lin(-700.0, 700.0)], b: &[], f: |x, _| [x.cosh(), 0.0] },
    Probe { name: "tanh", a: &[Lin(-1.0, 1.0), Lin(-10.0, 10.0), Both(-30, -1), Lin(0.0, 22.0), Lin(-400.0, 400.0)], b: &[], f: |x, _| [x.tanh(), 0.0] },
    Probe { name: "asinh", a: &[Both(-30, 30), Lin(-5.0, 5.0)], b: &[], f: |x, _| [x.asinh(), 0.0] },
    Probe { name: "acosh", a: &[Lin(1.0, 3.0), Log(0, 30)], b: &[], f: |x, _| [x.acosh(), 0.0] },
    Probe { name: "atanh", a: &[Lin(-0.99, 0.99), Both(-30, -1), Lin(0.99, 1.0)], b: &[], f: |x, _| [x.atanh(), 0.0] },
    Probe { name: "hypot", a: &[Both(-30, 30), Lin(-1.0, 1.0)], b: &[Both(-30, 30), Lin(-1.0, 1.0)], f: |x, y| [x.hypot(y), 0.0] },
    Probe { name: "cbrt", a: &[Both(-40, 40), Lin(-10.0, 10.0)], b: &[], f: |x, _| [x.cbrt(), 0.0] },
];

impl Span {
    fn draw(self, rng: &mut Rng) -> f64 {
        match self {
            Span::Lin(lo, hi) => lo + (hi - lo) * rng.unit(),
            Span::Log(lo, hi) | Span::Both(lo, hi) => {
                let e = lo + (rng.bits() % (hi - lo) as u64) as i32;
                // 2^e from its bits, and a mantissa in [1, 2): both exact
                let x = (1.0 + rng.unit()) * f64::from_bits(((e + 1023) as u64) << 52);
                if matches!(self, Span::Both(..)) && rng.bits() & 1 == 1 {
                    -x
                } else {
                    x
                }
            }
            Span::Pick(values) => values[(rng.bits() % values.len() as u64) as usize],
        }
    }
}

/// xorshift64*: a fixed integer generator.
struct Rng(u64);

impl Rng {
    fn bits(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }

    /// Uniform in [0, 1): the top 53 bits, scaled by a power of two.
    fn unit(&mut self) -> f64 {
        (self.bits() >> 11) as f64 / 9_007_199_254_740_992.0
    }
}

/// FNV-1a over the bits of the results of probe number `index` at its fixed arguments. The arguments go
/// through `black_box`, so that the compiler cannot work the calls out at build time with its own library.
fn measure(index: usize, p: &Probe) -> u64 {
    let mut rng = Rng(SEED.wrapping_mul(index as u64 + 1) | 1);
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mut eat = |x: f64| {
        // every NaN is the same: its sign and payload are the library's business
        let bits = if x.is_nan() { f64::NAN.to_bits() } else { x.to_bits() };
        for b in bits.to_le_bytes() {
            h ^= u64::from(b);
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
    };
    for k in 0..ARGS {
        let x = p.a[k % p.a.len()].draw(&mut rng);
        let y = if p.b.is_empty() { 0.0 } else { p.b[(k / p.a.len()) % p.b.len()].draw(&mut rng) };
        for r in (p.f)(black_box(x), black_box(y)) {
            eat(r);
        }
    }
    h
}

/// This machine's hash of each probe's results, worked out once per process.
fn measured() -> &'static [(&'static str, u64)] {
    static MEASURED: OnceLock<Vec<(&'static str, u64)>> = OnceLock::new();
    MEASURED.get_or_init(|| PROBES.iter().enumerate().map(|(i, p)| (p.name, measure(i, p))).collect())
}

/// The functions whose hash is not the table's, and the table's rows for functions no longer probed.
fn differing() -> Vec<&'static str> {
    let changed = measured().iter().filter(|(name, hash)| !REFERENCE.contains(&(*name, *hash))).map(|(name, _)| *name);
    let stale = REFERENCE.iter().filter(|(name, _)| !PROBES.iter().any(|p| p.name == *name)).map(|(name, _)| *name);
    changed.chain(stale).collect()
}

/// The measured table as Rust source, to paste over [`REFERENCE`].
fn table_source() -> String {
    let mut s = String::from("const REFERENCE: &[(&str, u64)] = &[\n");
    for (name, hash) in measured() {
        let _ = writeln!(s, "    (\"{name}\", {hash:#018x}),");
    }
    s.push_str("];\n");
    s
}
