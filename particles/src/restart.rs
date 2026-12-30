// SPDX-License-Identifier: AGPL-3.0-or-later
//! How the particles go into a run's restart file: as lines of 64-bit words, every number by its bits and every
//! list after its length, so that a run that goes on from the file goes on as if it had never stopped.
//!
//! [`stored!`] names the fields of a struct in the order they are written in. Reading them builds the whole
//! struct, so a field that it gets later and that is forgotten there does not compile. The names go into the file
//! too ([`Stored::layout`]), so the particles of a version with other fields are known for what they are.

use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::film::ImpactCounts;
use fluidcraft_case::particles::{BoundaryFate, FateCount, Fates, Track};

/// The words that are left to read.
pub(crate) struct Words<'a>(&'a [u64]);

impl Words<'_> {
    fn next(&mut self) -> Option<u64> {
        let (first, rest) = self.0.split_first()?;
        self.0 = rest;
        Some(*first)
    }

    /// The length of a list whose items take a word each, or more.
    fn length(&mut self) -> Option<usize> {
        self.next().and_then(|n| usize::try_from(n).ok()).filter(|n| *n <= self.0.len())
    }
}

/// A value that goes into words and comes out of them as it was.
pub(crate) trait Stored: Sized {
    fn put(&self, out: &mut Vec<u64>);
    /// The value the next words hold; None when they hold no such thing.
    fn take(words: &mut Words) -> Option<Self>;
    /// What the words stand for.
    fn layout() -> String;
}

/// Store the struct as the fields named, in that order. After `..` stands what the others come back as.
macro_rules! stored {
    ($t:ident { $($field:ident),+ $(, ..$others:expr)? }) => {
        impl $crate::restart::Stored for $t {
            fn put(&self, out: &mut Vec<u64>) {
                $(self.$field.put(out);)+
            }
            fn take(words: &mut $crate::restart::Words) -> Option<Self> {
                Some($t { $($field: $crate::restart::Stored::take(words)?,)+ $(..$others)? })
            }
            fn layout() -> String {
                let fields = [$(format!("{}: {}", stringify!($field), $crate::restart::layout_of(|s: &$t| &s.$field))),+];
                format!("{{{}}}", fields.join(", "))
            }
        }
    };
}
pub(crate) use stored;

/// The layout of a field, told by how it is reached.
pub(crate) fn layout_of<S, T: Stored>(_: fn(&S) -> &T) -> String {
    T::layout()
}

/// Write `v` as the entry `name`.
pub(crate) fn save<T: Stored>(w: &mut Writer, name: &str, v: &T) {
    let mut words = vec![];
    v.put(&mut words);
    w.u64s(name, &words);
}

/// What [`save`] wrote as the entry `name`.
pub(crate) fn load<T: Stored>(r: &Reader, name: &str) -> Result<T, CheckpointError> {
    let words = r.u64s(name)?;
    let mut left = Words(&words);
    T::take(&mut left).filter(|_| left.0.is_empty()).ok_or_else(|| CheckpointError::Corrupt(format!("the {name} of its particles cannot be read")))
}

/// Values of one word.
macro_rules! word {
    ($($t:ty: |$v:ident| $put:expr, |$w:ident| $take:expr;)+) => {$(
        impl Stored for $t {
            fn put(&self, out: &mut Vec<u64>) {
                let $v = *self;
                out.push($put);
            }
            fn take(words: &mut Words) -> Option<Self> {
                let $w = words.next()?;
                $take
            }
            fn layout() -> String {
                stringify!($t).into()
            }
        }
    )+};
}

word! {
    u64: |v| v, |w| Some(w);
    u32: |v| v.into(), |w| w.try_into().ok();
    u16: |v| v.into(), |w| w.try_into().ok();
    usize: |v| v as u64, |w| w.try_into().ok();
    bool: |v| v.into(), |w| (w < 2).then_some(w == 1);
    f64: |v| v.to_bits(), |w| Some(f64::from_bits(w));
    f32: |v| v.to_bits().into(), |w| w.try_into().ok().map(f32::from_bits);
}

impl Stored for String {
    fn put(&self, out: &mut Vec<u64>) {
        self.len().put(out);
        out.extend(self.bytes().map(u64::from));
    }
    fn take(words: &mut Words) -> Option<Self> {
        let n = words.length()?;
        String::from_utf8((0..n).map(|_| words.next().and_then(|w| u8::try_from(w).ok())).collect::<Option<_>>()?).ok()
    }
    fn layout() -> String {
        "text".into()
    }
}

impl<T: Stored + Copy + Default, const N: usize> Stored for [T; N] {
    fn put(&self, out: &mut Vec<u64>) {
        self.iter().for_each(|v| v.put(out));
    }
    fn take(words: &mut Words) -> Option<Self> {
        let mut a = [T::default(); N];
        for v in &mut a {
            *v = T::take(words)?;
        }
        Some(a)
    }
    fn layout() -> String {
        format!("[{}; {N}]", T::layout())
    }
}

impl<T: Stored> Stored for Vec<T> {
    fn put(&self, out: &mut Vec<u64>) {
        self.len().put(out);
        self.iter().for_each(|v| v.put(out));
    }
    fn take(words: &mut Words) -> Option<Self> {
        let n = words.length()?;
        (0..n).map(|_| T::take(words)).collect()
    }
    fn layout() -> String {
        format!("[{}]", T::layout())
    }
}

impl<T: Stored> Stored for Option<T> {
    fn put(&self, out: &mut Vec<u64>) {
        self.is_some().put(out);
        self.iter().for_each(|v| v.put(out));
    }
    fn take(words: &mut Words) -> Option<Self> {
        Some(if bool::take(words)? { Some(T::take(words)?) } else { None })
    }
    fn layout() -> String {
        format!("{}?", T::layout())
    }
}

/// Values side by side.
macro_rules! together {
    ($($t:ident $i:tt),+) => {
        impl<$($t: Stored),+> Stored for ($($t,)+) {
            fn put(&self, out: &mut Vec<u64>) {
                $(self.$i.put(out);)+
            }
            fn take(words: &mut Words) -> Option<Self> {
                Some(($($t::take(words)?,)+))
            }
            fn layout() -> String {
                format!("({})", [$($t::layout()),+].join(", "))
            }
        }
    };
}

together!(A 0, B 1);
together!(A 0, B 1, C 2);
together!(A 0, B 1, C 2, D 3);

stored!(Track { injector, diameter, fate, points, time, speed, diameters, temperature, weber });
stored!(FateCount { parcels, mass, mean_time, min_time, max_time });
stored!(BoundaryFate { boundary, escaped, stuck, rebounds, film });
stored!(ImpactCounts { stick, rebound, spread, splash, adhesion, splashed_mass, film_mass });
stored!(Fates { injected, boundaries, in_flow, lost, evaporated, impacts });
