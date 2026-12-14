// SPDX-License-Identifier: AGPL-3.0-or-later
//! From a pressure record at a receiver to the numbers acousticians read: the power spectral
//! density by Welch's method, narrow-band levels, the overall sound pressure level (OASPL),
//! third-octave bands and A-weighting.
//!
//! * **Spectrum.** The record (its mean taken off) is cut into blocks half overlapping, each
//!   multiplied by a Hann window, transformed (radix-2 FFT) and its periodogram averaged over the
//!   blocks (Welch 1967, IEEE Trans. Audio Electroacoust. 15, "The use of fast Fourier transform
//!   for the estimation of power spectra"). One-sided density
//!   `G_k = 2 |X_k|² / (f_s Σ w²)` (not doubled at 0 and at the Nyquist frequency), so
//!   `Σ G_k Δf` is the record's mean square: Parseval's theorem with the window's power taken
//!   out (Bendat & Piersol, Random Data, 4th ed., §11.5).
//! * **Levels.** `L = 10 log10(p²/p_ref²)` dB with p_ref = 20 µPa in gases and 1 µPa in water
//!   (ISO 1683:2015). A narrow band's level is that of its share `G_k Δf`; the spectrum level
//!   (dB/Hz) is that of `G_k` itself.
//! * **Third-octave bands** of IEC 61260-1:2014 (base-10): exact mid-band frequencies
//!   `f_m = 1000 · 10^(n/10)` Hz, edges `f_m · 10^(∓1/20)`, named by the nominal frequencies of
//!   ISO 266 (25, 31.5, 40, … Hz). A narrow band's share is split between the third-octave bands
//!   it overlaps in proportion to the overlap, so the bands add up to the total exactly.
//! * **A-weighting** of IEC 61672-1:2013, Annex E: poles at 20.598997, 107.65265, 737.86223 and
//!   12194.217 Hz, normalised to 0 dB at 1 kHz.

/// In-place radix-2 fast Fourier transform (Cooley–Tukey, decimation in time):
/// `X_k = Σ x_n e^{−2πi kn/N}`. The length must be a power of two.
pub fn fft(re: &mut [f64], im: &mut [f64]) {
    let n = re.len();
    assert_eq!(n, im.len());
    assert!(n.is_power_of_two(), "the FFT length must be a power of two");
    if n < 2 {
        return;
    }
    // bit-reversed order
    let bits = n.trailing_zeros();
    for i in 0..n {
        let j = i.reverse_bits() >> (usize::BITS - bits);
        if j > i {
            re.swap(i, j);
            im.swap(i, j);
        }
    }
    let mut len = 2;
    while len <= n {
        let half = len / 2;
        let step = -2.0 * std::f64::consts::PI / len as f64;
        for k in 0..half {
            let (s, c) = (step * k as f64).sin_cos();
            let mut i = k;
            while i < n {
                let j = i + half;
                let (xr, xi) = (re[j] * c - im[j] * s, re[j] * s + im[j] * c);
                re[j] = re[i] - xr;
                im[j] = im[i] - xi;
                re[i] += xr;
                im[i] += xi;
                i += len;
            }
        }
        len *= 2;
    }
}

/// The periodic Hann window of `n` points, `w_j = ½ (1 − cos 2πj/n)`.
pub fn hann(n: usize) -> Vec<f64> {
    (0..n).map(|j| 0.5 * (1.0 - (2.0 * std::f64::consts::PI * j as f64 / n as f64).cos())).collect()
}

/// A one-sided power spectral density.
#[derive(Clone, Debug, PartialEq)]
pub struct Psd {
    /// Frequency of each line, Hz: `k Δf`, k = 0 … L/2.
    pub freq: Vec<f64>,
    /// Pa²/Hz (or the input's unit squared per Hz).
    pub density: Vec<f64>,
    /// Line spacing (frequency resolution), Hz.
    pub df: f64,
    /// Blocks averaged and their length in samples.
    pub blocks: usize,
    pub block_len: usize,
    /// Sampling rate of the record, Hz.
    pub fs: f64,
}

impl Psd {
    /// The mean square in the spectrum: `Σ G_k Δf`, the line at 0 Hz left out.
    pub fn mean_square(&self) -> f64 {
        self.density.iter().skip(1).sum::<f64>() * self.df
    }

    /// The mean square with each line weighted by `gain_db(f)` (an A-weighting, say).
    pub fn weighted_mean_square(&self, gain_db: impl Fn(f64) -> f64) -> f64 {
        self.freq.iter().zip(&self.density).skip(1).map(|(f, g)| g * 10f64.powf(gain_db(*f) / 10.0)).sum::<f64>() * self.df
    }

    /// The highest frequency of the spectrum (Nyquist), Hz.
    pub fn nyquist(&self) -> f64 {
        0.5 * self.fs
    }
}

/// The block length Welch's method uses for `n` samples cut into `blocks` half-overlapping
/// blocks: the largest power of two up to `2n / (blocks + 1)`, at least 16; None when the record
/// is shorter than 16 samples.
pub fn block_length(n: usize, blocks: u32) -> Option<usize> {
    if n < 16 {
        return None;
    }
    let target = (2 * n / (blocks.max(1) as usize + 1)).max(16).min(n);
    let l = if target.is_power_of_two() { target } else { target.next_power_of_two() / 2 };
    Some(l.max(16))
}

/// Welch's averaged, modified periodogram of `x` sampled at `fs` Hz: the mean taken off, blocks
/// of [`block_length`] samples half overlapping, a Hann window on each. None when the record is
/// too short (under 16 samples) or `fs` is not a rate.
pub fn welch(x: &[f64], fs: f64, blocks: u32) -> Option<Psd> {
    if !(fs.is_finite() && fs > 0.0) {
        return None;
    }
    let l = block_length(x.len(), blocks)?;
    let mean = x.iter().sum::<f64>() / x.len() as f64;
    let w = hann(l);
    let u: f64 = w.iter().map(|v| v * v).sum();
    let hop = l / 2;
    let count = (x.len() - l) / hop + 1;
    let half = l / 2;
    let mut acc = vec![0.0; half + 1];
    let (mut re, mut im) = (vec![0.0; l], vec![0.0; l]);
    for b in 0..count {
        let seg = &x[b * hop..b * hop + l];
        for j in 0..l {
            re[j] = (seg[j] - mean) * w[j];
            im[j] = 0.0;
        }
        fft(&mut re, &mut im);
        for k in 0..=half {
            acc[k] += re[k] * re[k] + im[k] * im[k];
        }
    }
    let norm = 1.0 / (fs * u * count as f64);
    let density: Vec<f64> = acc.iter().enumerate().map(|(k, a)| a * norm * if k == 0 || k == half { 1.0 } else { 2.0 }).collect();
    let df = fs / l as f64;
    Some(Psd { freq: (0..=half).map(|k| k as f64 * df).collect(), density, df, blocks: count, block_len: l, fs })
}

/// Level in decibels of the mean square `ms` re `p_ref` (−∞ for silence).
pub fn level(ms: f64, p_ref: f64) -> f64 {
    10.0 * (ms / (p_ref * p_ref)).log10()
}

/// The mean square of `x` about its mean.
pub fn mean_square(x: &[f64]) -> f64 {
    if x.is_empty() {
        return 0.0;
    }
    let m = x.iter().sum::<f64>() / x.len() as f64;
    x.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / x.len() as f64
}

/// The A-weighting gain at `f` Hz, dB (IEC 61672-1:2013, Annex E, eq. E.6); −∞ at 0 Hz.
/// Normalised to 0 dB at 1 kHz exactly (the standard's A1000, −2.000 dB, is this to 0.001 dB),
/// which reproduces the standard's table rounded to 0.1 dB at every exact mid-band frequency.
pub fn a_weighting(f: f64) -> f64 {
    const F1: f64 = 20.598_997;
    const F2: f64 = 107.652_65;
    const F3: f64 = 737.862_23;
    const F4: f64 = 12_194.217;
    let gain = |f: f64| {
        let f2 = f * f;
        F4 * F4 * f2 * f2 / ((f2 + F1 * F1) * ((f2 + F2 * F2) * (f2 + F3 * F3)).sqrt() * (f2 + F4 * F4))
    };
    20.0 * (gain(f) / gain(1000.0)).log10()
}

/// The nominal mid-band frequency (ISO 266) of the third-octave band `n` (n = 0 at 1 kHz).
pub fn nominal_third_octave(n: i32) -> f64 {
    const R10: [f64; 10] = [1.0, 1.25, 1.6, 2.0, 2.5, 3.15, 4.0, 5.0, 6.3, 8.0];
    R10[n.rem_euclid(10) as usize] * 10f64.powi(3 + n.div_euclid(10))
}

/// One third-octave band of a spectrum.
#[derive(Clone, Debug, PartialEq)]
pub struct Band {
    /// The band's nominal mid-band frequency (ISO 266), Hz.
    pub nominal: f64,
    /// Exact mid-band frequency and edges (IEC 61260-1, base 10), Hz.
    pub centre: f64,
    pub lower: f64,
    pub upper: f64,
    /// The spectrum's mean square in the band, and with A-weighting at its lines.
    pub mean_square: f64,
    pub mean_square_a: f64,
}

/// The third-octave bands from the one holding `f_lo` to the one holding `f_hi`, with the
/// spectrum's mean square in each: every narrow band's share split by overlap, so the bands add
/// up to the spectrum's total between the lowest band's lower edge and the highest one's upper
/// edge.
pub fn third_octaves(psd: &Psd, f_lo: f64, f_hi: f64) -> Vec<Band> {
    if !(f_lo > 0.0 && f_hi >= f_lo) {
        return vec![];
    }
    let index = |f: f64| (10.0 * (f / 1000.0).log10()).round() as i32;
    let (n0, n1) = (index(f_lo), index(f_hi));
    let mut bands: Vec<Band> = (n0..=n1)
        .map(|n| {
            let c = 1000.0 * 10f64.powf(n as f64 / 10.0);
            let g = 10f64.powf(1.0 / 20.0);
            Band { nominal: nominal_third_octave(n), centre: c, lower: c / g, upper: c * g, mean_square: 0.0, mean_square_a: 0.0 }
        })
        .collect();
    let half = psd.df / 2.0;
    for (f, g) in psd.freq.iter().zip(&psd.density).skip(1) {
        // the narrow band's own stretch of the axis, Δf wide (the Nyquist line too: it is not
        // doubled, and Parseval counts it over a whole Δf)
        let (a, b) = (f - half, f + half);
        let wa = 10f64.powf(a_weighting(*f) / 10.0);
        for band in bands.iter_mut() {
            let overlap = b.min(band.upper) - a.max(band.lower);
            if overlap > 0.0 {
                band.mean_square += g * overlap;
                band.mean_square_a += g * overlap * wa;
            }
        }
    }
    bands
}

/// A spectrum reduced to `max` points at most, by keeping every k-th line from the start (the
/// line nearest each kept frequency, so peaks may be thinned; use it for plotting only).
pub fn thin<T: Clone>(v: &[T], max: usize) -> Vec<T> {
    if v.len() <= max || max < 2 {
        return v.to_vec();
    }
    (0..max).map(|i| v[i * (v.len() - 1) / (max - 1)].clone()).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn fft_matches_the_discrete_fourier_transform() {
        let n = 64;
        let x: Vec<f64> = (0..n).map(|j| (0.3 * j as f64).sin() + 0.1 * j as f64 - (j % 5) as f64).collect();
        let (mut re, mut im) = (x.clone(), vec![0.0; n]);
        fft(&mut re, &mut im);
        for k in 0..n {
            let (mut a, mut b) = (0.0, 0.0);
            for (j, v) in x.iter().enumerate() {
                let t = -2.0 * PI * (k * j) as f64 / n as f64;
                a += v * t.cos();
                b += v * t.sin();
            }
            assert!((a - re[k]).abs() < 1e-9 && (b - im[k]).abs() < 1e-9, "k = {k}");
        }
    }

    /// A tone of amplitude A has p_rms² = A²/2: its level, its spectrum's total, its peak lines
    /// and its third-octave band all give it, at a frequency on a line and between lines.
    #[test]
    fn a_pure_tone_gives_its_level() {
        let p_ref = 20e-6;
        let fs = 51200.0;
        let amplitude = 2.0; // Pa: 96.99 dB
        let want = level(amplitude * amplitude / 2.0, p_ref);
        assert!((want - 96.99).abs() < 0.001, "{want}");
        for f0 in [1000.0, 1037.3] {
            let x: Vec<f64> = (0..32768).map(|j| 5.0 + amplitude * (2.0 * PI * f0 * j as f64 / fs).sin()).collect();
            assert!((level(mean_square(&x), p_ref) - want).abs() < 0.01);
            let psd = welch(&x, fs, 8).unwrap();
            assert_eq!(psd.block_len, 4096);
            assert_eq!(psd.blocks, 15);
            // the whole spectrum (Parseval) and the lines round the peak hold the tone
            assert!((level(psd.mean_square(), p_ref) - want).abs() < 0.02, "{f0}: {}", level(psd.mean_square(), p_ref));
            let peak = psd.density.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1)).unwrap().0;
            assert!((psd.freq[peak] - f0).abs() <= psd.df, "peak at {}", psd.freq[peak]);
            let near: f64 = psd.density[peak - 3..=peak + 3].iter().sum::<f64>() * psd.df;
            assert!((level(near, p_ref) - want).abs() < 0.05, "{f0}: {}", level(near, p_ref));
            // its third-octave band (1 kHz) holds it, and A-weighting leaves 1 kHz as it is
            let bands = third_octaves(&psd, 25.0, 20000.0);
            let b = bands.iter().find(|b| b.nominal == 1000.0).unwrap();
            assert!((level(b.mean_square, p_ref) - want).abs() < 0.05, "{}", level(b.mean_square, p_ref));
            let a = level(psd.weighted_mean_square(a_weighting), p_ref);
            assert!((a - (want + a_weighting(f0))).abs() < 0.05, "{a}");
        }
    }

    /// IEC 61672-1:2013 Table 3: the A-weighting at the nominal frequencies, computed at the
    /// exact base-10 frequencies and rounded to 0.1 dB.
    #[test]
    fn a_weighting_matches_the_standard_table() {
        let table: [(i32, f64); 34] = [
            (-20, -70.4),
            (-19, -63.4),
            (-18, -56.7),
            (-17, -50.5),
            (-16, -44.7),
            (-15, -39.4),
            (-14, -34.6),
            (-13, -30.2),
            (-12, -26.2),
            (-11, -22.5),
            (-10, -19.1),
            (-9, -16.1),
            (-8, -13.4),
            (-7, -10.9),
            (-6, -8.6),
            (-5, -6.6),
            (-4, -4.8),
            (-3, -3.2),
            (-2, -1.9),
            (-1, -0.8),
            (0, 0.0),
            (1, 0.6),
            (2, 1.0),
            (3, 1.2),
            (4, 1.3),
            (5, 1.2),
            (6, 1.0),
            (7, 0.5),
            (8, -0.1),
            (9, -1.1),
            (10, -2.5),
            (11, -4.3),
            (12, -6.6),
            (13, -9.3),
        ];
        for (n, want) in table {
            let f = 1000.0 * 10f64.powf(n as f64 / 10.0);
            let got = a_weighting(f);
            assert!((got - want).abs() <= 0.05 + 1e-9, "{} Hz: {got:.3} dB, table {want}", nominal_third_octave(n));
        }
        assert_eq!(nominal_third_octave(-15), 31.5);
        assert_eq!(nominal_third_octave(13), 20000.0);
        assert_eq!(nominal_third_octave(-1), 800.0);
    }

    /// Broadband noise: the bands add up to the spectrum's total over the span they cover, and
    /// to the record's mean square when they cover the whole spectrum.
    #[test]
    fn third_octave_bands_add_up_to_the_total() {
        // a deterministic broadband record: a sum of many tones with scattered phases
        let fs = 8192.0;
        let x: Vec<f64> = (0..16384)
            .map(|j| {
                let t = j as f64 / fs;
                (1..200).map(|m| (1.0 / (m as f64).sqrt()) * (2.0 * PI * 17.3 * m as f64 * t + (m * m) as f64 * 0.7).sin()).sum::<f64>()
            })
            .collect();
        let psd = welch(&x, fs, 4).unwrap();
        let bands = third_octaves(&psd, 1.0, fs / 2.0);
        let (lo, hi) = (bands[0].lower, bands.last().unwrap().upper);
        assert!(lo < psd.df / 2.0 && hi > fs / 2.0, "{lo} {hi}");
        let sum: f64 = bands.iter().map(|b| b.mean_square).sum();
        assert!((sum - psd.mean_square()).abs() < 1e-9 * psd.mean_square(), "{sum} vs {}", psd.mean_square());
        assert!((level(sum, 1.0) - level(mean_square(&x), 1.0)).abs() < 0.1, "{} vs {}", level(sum, 1.0), level(mean_square(&x), 1.0));
        // a part of the axis: the bands hold what the lines in it hold
        let some = third_octaves(&psd, 100.0, 1000.0);
        let (a, b) = (some[0].lower, some.last().unwrap().upper);
        let lines: f64 = psd.freq.iter().zip(&psd.density).skip(1).map(|(f, g)| g * ((f + psd.df / 2.0).min(b) - (f - psd.df / 2.0).max(a)).max(0.0)).sum();
        let sum: f64 = some.iter().map(|b| b.mean_square).sum();
        assert!((sum - lines).abs() < 1e-12 * lines.max(1e-30));
        assert_eq!(some.iter().map(|b| b.nominal).collect::<Vec<_>>(), [100.0, 125.0, 160.0, 200.0, 250.0, 315.0, 400.0, 500.0, 630.0, 800.0, 1000.0]);
    }

    #[test]
    fn short_records_and_block_lengths() {
        assert_eq!(block_length(10, 8), None);
        assert_eq!(block_length(1000, 1), Some(512));
        assert_eq!(block_length(1024, 1), Some(1024));
        assert_eq!(block_length(4096, 7), Some(1024));
        assert!(welch(&[1.0; 8], 100.0, 1).is_none());
        // a constant record has no sound
        let p = welch(&[3.0; 64], 100.0, 2).unwrap();
        assert!(p.mean_square() < 1e-24);
    }
}
