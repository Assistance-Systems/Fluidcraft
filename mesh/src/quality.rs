//! Mesh checks: the numbers a finite-volume solver cares about.
//!
//! * **Non-orthogonality**: angle between the line joining two cell centres and the face
//!   normal. Above about 70° the diffusion term needs strong correction.
//! * **Skewness**: how far the face centre lies from the point where that line crosses the
//!   face, relative to the line's length. It degrades interpolation accuracy.
//! * **Closedness**: the face area vectors of a closed cell sum to zero.
//! * **Volumes**: no cell may have a zero or negative volume.
//! * **Volume change**: a cell's volume over that of its largest neighbour, at most 1 (STAR-CCM+'s
//!   "Volume Change"). A cell far smaller than its neighbour (below about 0.01) is handled poorly.
//! * **Aspect ratio**: the largest over the smallest of a cell's distances from its centre to its
//!   faces (along each face's normal) and to its corners (Fluent's "Aspect Ratio"; a cube has
//!   √3). Thin prism layer cells at a wall have hundreds to thousands, which is what they are for.
//! * **Extents**: the box around the mesh's points, to check the scale of an imported mesh.
//!
//! [`check`] gives the totals; [`cell_quality`] gives each cell's value, [`cell_values`] one
//! [`Metric`] of each cell, to colour a mesh by it or find the worst cells ([`worst`]).

use crate::geom::{dot, norm, sub};
use crate::{PolyMesh, V3};
use rayon::prelude::*;
use std::fmt;

pub mod audit;
pub mod shape;

/// Above this non-orthogonality (degrees) a face is severely non-orthogonal and its cells bad.
pub const MAX_NON_ORTHOGONALITY: f64 = 70.0;
/// Above this skewness values taken to a face get inaccurate.
pub const MAX_SKEWNESS: f64 = 0.5;
/// At or below this volume change a cell is a hundred times smaller than its neighbour.
pub const MIN_VOLUME_CHANGE: f64 = 0.01;
/// Above this aspect ratio a cell is stretched more than prism layers need.
pub const MAX_ASPECT_RATIO: f64 = 10_000.0;

/// A quality number every cell has, judged by the limit the mesh check uses for it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Metric {
    /// The largest non-orthogonality of the cell's faces, degrees.
    NonOrthogonality,
    /// The largest skewness of its faces.
    Skewness,
    /// Its volume over its largest neighbour's.
    VolumeChange,
    /// Its aspect ratio.
    AspectRatio,
    /// Its volume, m³.
    CellVolume,
}

impl Metric {
    pub const ALL: [Metric; 5] = [Metric::NonOrthogonality, Metric::Skewness, Metric::VolumeChange, Metric::AspectRatio, Metric::CellVolume];

    /// Its name on screen and as a field: "Non-orthogonality".
    pub fn name(self) -> &'static str {
        match self {
            Metric::NonOrthogonality => "Non-orthogonality",
            Metric::Skewness => "Skewness",
            Metric::VolumeChange => "Volume change",
            Metric::AspectRatio => "Aspect ratio",
            Metric::CellVolume => "Cell volume",
        }
    }

    /// The metric of a field name ([`Metric::name`]).
    pub fn from_name(name: &str) -> Option<Metric> {
        Metric::ALL.into_iter().find(|m| m.name() == name)
    }

    /// Its key in JSON: "non_orthogonality".
    pub fn key(self) -> &'static str {
        match self {
            Metric::NonOrthogonality => "non_orthogonality",
            Metric::Skewness => "skewness",
            Metric::VolumeChange => "volume_change",
            Metric::AspectRatio => "aspect_ratio",
            Metric::CellVolume => "cell_volume",
        }
    }

    /// "°", "m³" or "" (no unit).
    pub fn unit(self) -> &'static str {
        match self {
            Metric::NonOrthogonality => "°",
            Metric::CellVolume => "m³",
            _ => "",
        }
    }

    /// True when a cell with value `v` fails the check: above 70° non-orthogonality, skewness
    /// above 0.5, volume change at most 0.01, aspect ratio above 10000, or no volume.
    pub fn fails(self, v: f64) -> bool {
        match self {
            Metric::NonOrthogonality => v > MAX_NON_ORTHOGONALITY,
            Metric::Skewness => v > MAX_SKEWNESS,
            Metric::VolumeChange => v <= MIN_VOLUME_CHANGE,
            Metric::AspectRatio => v > MAX_ASPECT_RATIO,
            Metric::CellVolume => v <= 0.0,
        }
    }

    /// When a cell fails, in words: "above 70°".
    pub fn bad_when(self) -> &'static str {
        match self {
            Metric::NonOrthogonality => "above 70°",
            Metric::Skewness => "above 0.5",
            Metric::VolumeChange => "at most 0.01",
            Metric::AspectRatio => "above 10000",
            Metric::CellVolume => "no volume (0 m³ or less)",
        }
    }

    /// True when larger values are worse (all but volume change and cell volume).
    pub fn higher_is_worse(self) -> bool {
        !matches!(self, Metric::VolumeChange | Metric::CellVolume)
    }

    /// A value to read: "78.1°", "0.62", "3.2e-3", "1.25e-6 m³".
    pub fn text(self, v: f64) -> String {
        match self {
            Metric::NonOrthogonality => format!("{v:.1}°"),
            Metric::CellVolume => format!("{v:.3e} m³"),
            Metric::AspectRatio if !v.is_finite() => "a flat cell".into(),
            Metric::AspectRatio if v >= 1000.0 => format!("{v:.0}"),
            _ if v != 0.0 && v.abs() < 0.01 => format!("{v:.2e}"),
            _ => format!("{v:.3}"),
        }
    }
}

/// Each cell's value of `metric` (what [`cell_quality`] gives, one metric only).
pub fn cell_values(m: &PolyMesh, metric: Metric) -> Vec<f64> {
    match metric {
        Metric::NonOrthogonality | Metric::Skewness => {
            let mut v = vec![0.0f64; m.n_cells()];
            let faces: Vec<(f64, f64)> = (0..m.n_internal_faces()).into_par_iter().with_min_len(4096).map(|f| face_metrics(m, f)).collect();
            for (f, (angle, skew)) in faces.into_iter().enumerate() {
                let x = if metric == Metric::Skewness { skew } else { angle };
                for c in [m.owner()[f], m.neighbour()[f]] {
                    v[c] = v[c].max(x);
                }
            }
            v
        }
        Metric::VolumeChange => volume_changes(m),
        Metric::AspectRatio => (0..m.n_cells()).into_par_iter().with_min_len(1024).map(|c| aspect_ratio(m, c)).collect(),
        Metric::CellVolume => m.cell_volumes().to_vec(),
    }
}

/// The cells the check counts as bad: a face above 70° non-orthogonality, or no volume.
pub fn bad_cells(m: &PolyMesh) -> Vec<bool> {
    let angle = cell_values(m, Metric::NonOrthogonality);
    angle.iter().zip(m.cell_volumes()).map(|(&a, &v)| Metric::NonOrthogonality.fails(a) || Metric::CellVolume.fails(v)).collect()
}

/// The `n` worst cells by `values` of `metric`, worst first (the largest values, or the smallest
/// for volume change and cell volume); a flat cell's infinite aspect ratio comes first.
pub fn worst(values: &[f64], metric: Metric, n: usize) -> Vec<usize> {
    let key = |c: usize| {
        let v = values[c];
        let v = if v.is_nan() { f64::NEG_INFINITY } else { v };
        if metric.higher_is_worse() {
            v
        } else {
            -v
        }
    };
    let order = |a: &usize, b: &usize| key(*b).total_cmp(&key(*a)).then(a.cmp(b));
    let mut cells: Vec<usize> = (0..values.len()).collect();
    let n = n.min(cells.len());
    if n == 0 {
        return vec![];
    }
    if n < cells.len() {
        cells.select_nth_unstable_by(n - 1, order);
        cells.truncate(n);
    }
    cells.sort_by(order);
    cells
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Quality {
    pub n_cells: usize,
    pub n_faces: usize,
    pub n_internal_faces: usize,
    pub n_points: usize,
    pub volume: f64,
    pub min_volume: f64,
    pub max_volume: f64,
    /// Degrees.
    pub max_non_orthogonality: f64,
    pub mean_non_orthogonality: f64,
    /// Internal faces above 70°.
    pub n_severely_non_orthogonal: usize,
    pub max_skewness: f64,
    /// Largest |Σ S_f| / Σ |S_f| over all cells.
    pub max_open_ratio: f64,
    pub n_negative_volumes: usize,
    /// Number of cells with each face count.
    pub face_counts: Vec<(usize, usize)>,
    pub patches: Vec<(String, String, usize)>,
    /// The box around the points (the domain extents): (min, max), m.
    pub bounds: (V3, V3),
    /// Smallest volume change: a cell's volume over its largest neighbour's (1 when none is
    /// larger).
    pub min_volume_change: f64,
    /// Largest aspect ratio (a cube has √3).
    pub max_aspect_ratio: f64,
    /// Cells with a face above 70° non-orthogonality, or no volume.
    pub n_bad_cells: usize,
}

impl Quality {
    /// True when the mesh has no defects that stop a solver: closed cells, positive volumes.
    pub fn ok(&self) -> bool {
        self.n_negative_volumes == 0 && self.max_open_ratio < 1e-6
    }

    /// The size of the box around the mesh along X, Y and Z, m.
    pub fn extents(&self) -> V3 {
        let (lo, hi) = self.bounds;
        [0, 1, 2].map(|a| (hi[a] - lo[a]).max(0.0))
    }
}

/// Non-orthogonality (degrees) and skewness of internal face `f`.
/// Non-orthogonality of internal face `f`, degrees.
pub fn face_angle(m: &PolyMesh, f: usize) -> f64 {
    face_metrics(m, f).0
}

fn face_metrics(m: &PolyMesh, f: usize) -> (f64, f64) {
    let (fc, fa, cc) = (m.face_centres(), m.face_areas(), m.cell_centres());
    let o = m.owner()[f];
    let d = sub(m.neighbour_centre(f), cc[o]);
    let s = fa[f];
    let cos = dot(d, s) / (norm(d) * norm(s)).max(1e-300);
    let angle = cos.clamp(-1.0, 1.0).acos().to_degrees();
    // where the centre-to-centre line crosses the face plane
    let denom = dot(d, s);
    let skew = if denom.abs() > 1e-300 {
        let t = dot(sub(fc[f], cc[o]), s) / denom;
        let x = [cc[o][0] + t * d[0], cc[o][1] + t * d[1], cc[o][2] + t * d[2]];
        norm(sub(fc[f], x)) / norm(d).max(1e-300)
    } else {
        0.0
    };
    (angle, skew)
}

/// Aspect ratio of cell `c`: the largest over the smallest of the distances from its centre to
/// its faces' centres along their normals and to its points. Infinite for a flat cell.
fn aspect_ratio(m: &PolyMesh, c: usize) -> f64 {
    let (fa, x, pts) = (m.face_areas(), m.cell_centres()[c], m.points());
    let (mut lo, mut hi) = (f64::INFINITY, 0.0f64);
    for &f in m.cell_faces(c) {
        let a = norm(fa[f]);
        if a > 0.0 {
            let d = dot(sub(m.face_centre_seen_by(f, c), x), fa[f]).abs() / a;
            lo = lo.min(d);
            hi = hi.max(d);
        }
        // a point may come twice (on two faces): the extremes are the same
        if m.coupled_face(f).is_none() || m.owner()[f] == c {
            for &p in m.face(f) {
                let d = norm(sub(pts[p], x));
                lo = lo.min(d);
                hi = hi.max(d);
            }
        }
    }
    if lo > 0.0 && lo.is_finite() {
        hi / lo
    } else {
        f64::INFINITY
    }
}

/// Each cell's volume over the largest of its own and its neighbours' volumes (at most 1; 0 or
/// below for a cell with no volume).
fn volume_changes(m: &PolyMesh) -> Vec<f64> {
    let vol = m.cell_volumes();
    let mut big = vol.to_vec();
    for (f, &n) in m.neighbour().iter().enumerate() {
        let o = m.owner()[f];
        big[o] = big[o].max(vol[n]);
        big[n] = big[n].max(vol[o]);
    }
    vol.iter().zip(&big).map(|(&v, &b)| if b > 0.0 { (v / b).min(1.0) } else { 0.0 }).collect()
}

pub fn check(m: &PolyMesh) -> Quality {
    let fa = m.face_areas();
    let vol = m.cell_volumes();
    let own = m.owner();
    let nb = m.neighbour();

    let mut q = Quality {
        n_cells: m.n_cells(),
        n_faces: m.n_faces(),
        n_internal_faces: m.n_internal_faces(),
        n_points: m.n_points(),
        volume: m.volume(),
        min_volume: vol.iter().copied().fold(f64::INFINITY, f64::min),
        max_volume: vol.iter().copied().fold(f64::NEG_INFINITY, f64::max),
        n_negative_volumes: vol.iter().filter(|&&v| v <= 0.0).count(),
        face_counts: m.face_count_histogram(),
        patches: m
            .patches()
            .iter()
            .map(|p| (p.name.clone(), p.kind.foam_name().to_string(), p.len))
            .collect(),
        bounds: m.bounds(),
        min_volume_change: 1.0,
        ..Default::default()
    };
    if m.n_cells() == 0 {
        q.min_volume = 0.0;
        q.max_volume = 0.0;
    }

    let mut bad: Vec<bool> = vol.iter().map(|&v| v <= 0.0).collect();
    let mut sum_angle = 0.0;
    for f in 0..m.n_internal_faces() {
        let (angle, skew) = face_metrics(m, f);
        sum_angle += angle;
        q.max_non_orthogonality = q.max_non_orthogonality.max(angle);
        if angle > MAX_NON_ORTHOGONALITY {
            q.n_severely_non_orthogonal += 1;
            bad[own[f]] = true;
            bad[nb[f]] = true;
        }
        q.max_skewness = q.max_skewness.max(skew);
    }
    if m.n_internal_faces() > 0 {
        q.mean_non_orthogonality = sum_angle / m.n_internal_faces() as f64;
    }
    q.n_bad_cells = bad.iter().filter(|b| **b).count();
    q.min_volume_change = volume_changes(m).into_iter().fold(1.0, f64::min);

    for c in 0..m.n_cells() {
        let mut sum = [0.0; 3];
        let mut mag = 0.0;
        for &f in m.cell_faces(c) {
            let sign = if own[f] == c { 1.0 } else { -1.0 };
            for k in 0..3 {
                sum[k] += sign * fa[f][k];
            }
            mag += norm(fa[f]);
        }
        q.max_open_ratio = q.max_open_ratio.max(norm(sum) / mag.max(1e-300));
        q.max_aspect_ratio = q.max_aspect_ratio.max(aspect_ratio(m, c));
    }
    q
}

/// Each cell's quality: what [`check`] sums up, cell by cell.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct CellQuality {
    /// The largest non-orthogonality of the cell's internal faces, degrees (0 without any).
    pub non_orthogonality: Vec<f64>,
    /// The largest skewness of its internal faces.
    pub skewness: Vec<f64>,
    /// Its volume over its largest neighbour's, at most 1.
    pub volume_change: Vec<f64>,
    /// Its aspect ratio.
    pub aspect_ratio: Vec<f64>,
}

/// Each cell's non-orthogonality, skewness, volume change and aspect ratio.
pub fn cell_quality(m: &PolyMesh) -> CellQuality {
    let n = m.n_cells();
    let mut non_orthogonality = vec![0.0f64; n];
    let mut skewness = vec![0.0f64; n];
    for f in 0..m.n_internal_faces() {
        let (angle, skew) = face_metrics(m, f);
        for c in [m.owner()[f], m.neighbour()[f]] {
            non_orthogonality[c] = non_orthogonality[c].max(angle);
            skewness[c] = skewness[c].max(skew);
        }
    }
    CellQuality { non_orthogonality, skewness, volume_change: volume_changes(m), aspect_ratio: (0..n).map(|c| aspect_ratio(m, c)).collect() }
}

impl fmt::Display for Quality {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "cells            {}", self.n_cells)?;
        writeln!(
            f,
            "faces            {} ({} internal)",
            self.n_faces, self.n_internal_faces
        )?;
        writeln!(f, "points           {}", self.n_points)?;
        let (lo, hi) = self.bounds;
        let e = self.extents();
        writeln!(
            f,
            "extents          X {:.4} to {:.4} ({:.4}), Y {:.4} to {:.4} ({:.4}), Z {:.4} to {:.4} ({:.4})",
            lo[0], hi[0], e[0], lo[1], hi[1], e[1], lo[2], hi[2], e[2]
        )?;
        let shapes: Vec<String> = self
            .face_counts
            .iter()
            .map(|(n, c)| format!("{c} with {n} faces"))
            .collect();
        writeln!(f, "cell shapes      {}", shapes.join(", "))?;
        writeln!(
            f,
            "volume           {:.6e} (cells {:.3e} to {:.3e})",
            self.volume, self.min_volume, self.max_volume
        )?;
        writeln!(
            f,
            "non-orthogonality max {:.1}°, mean {:.1}°, {} faces above 70°",
            self.max_non_orthogonality, self.mean_non_orthogonality, self.n_severely_non_orthogonal
        )?;
        writeln!(f, "skewness         max {:.3}", self.max_skewness)?;
        writeln!(f, "volume change    min {:.3}", self.min_volume_change)?;
        writeln!(f, "aspect ratio     max {:.1}", self.max_aspect_ratio)?;
        writeln!(f, "cell closedness  max {:.2e}", self.max_open_ratio)?;
        writeln!(f, "negative volumes {}", self.n_negative_volumes)?;
        writeln!(f, "patches:")?;
        for (name, kind, n) in &self.patches {
            writeln!(f, "  {name:<24} {kind:<14} {n} faces")?;
        }
        write!(f, "{}", if self.ok() { "mesh OK" } else { "MESH HAS ERRORS" })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::block::BlockMesh;

    #[test]
    fn a_cube_block_has_the_textbook_numbers() {
        // 4 × 2 × 1 cubes of 0.5 m: extents, volume change 1, aspect ratio √3
        let m = BlockMesh::new([4, 2, 1], [-1.0, 0.0, 0.0], [1.0, 1.0, 0.5]).build().unwrap();
        let q = check(&m);
        assert_eq!(q.bounds, ([-1.0, 0.0, 0.0], [1.0, 1.0, 0.5]));
        assert_eq!(q.extents(), [2.0, 1.0, 0.5]);
        assert!((q.min_volume_change - 1.0).abs() < 1e-12, "{}", q.min_volume_change);
        assert!((q.max_aspect_ratio - 3f64.sqrt()).abs() < 1e-9, "{}", q.max_aspect_ratio);
        assert_eq!((q.n_bad_cells, q.n_negative_volumes), (0, 0));
        assert!(q.max_non_orthogonality < 1e-6 && q.max_skewness < 1e-9);
        let c = cell_quality(&m);
        assert_eq!(c.volume_change.len(), 8);
        assert!(c.aspect_ratio.iter().all(|a| (a - 3f64.sqrt()).abs() < 1e-9));
        assert!(format!("{q}").contains("aspect ratio     max 1.7"));
    }

    #[test]
    fn stretched_and_graded_cells_show() {
        // cells ten times as long in X as across: aspect ratio about 10·√(1 + …)/1
        let m = BlockMesh::new([2, 4, 4], [0.0; 3], [2.0, 0.4, 0.4]).build().unwrap();
        let q = check(&m);
        // half thickness 0.05 to the nearest face, half diagonal √(0.5² + 0.05² + 0.05²) to a corner
        let want = (0.5f64 * 0.5 + 2.0 * 0.05 * 0.05).sqrt() / 0.05;
        assert!((q.max_aspect_ratio - want).abs() < 1e-9, "{} {want}", q.max_aspect_ratio);
        // a distorted block: cells of different sizes next to each other
        let d = BlockMesh::new([6, 6, 6], [0.0; 3], [1.0; 3]).distort(0.3).build().unwrap();
        let (qd, cd) = (check(&d), cell_quality(&d));
        assert!(qd.min_volume_change < 1.0 && qd.min_volume_change > 0.0, "{}", qd.min_volume_change);
        let min = cd.volume_change.iter().copied().fold(1.0, f64::min);
        assert_eq!(min, qd.min_volume_change);
        let worst = cd.non_orthogonality.iter().copied().fold(0.0, f64::max);
        assert!((worst - qd.max_non_orthogonality).abs() < 1e-12);
        let skew = cd.skewness.iter().copied().fold(0.0, f64::max);
        assert!((skew - qd.max_skewness).abs() < 1e-12);
    }

    #[test]
    fn each_metric_of_each_cell_and_the_worst_cells() {
        let d = BlockMesh::new([6, 6, 6], [0.0; 3], [1.0; 3]).distort(0.3).build().unwrap();
        let (q, all) = (check(&d), cell_quality(&d));
        assert_eq!(cell_values(&d, Metric::NonOrthogonality), all.non_orthogonality);
        assert_eq!(cell_values(&d, Metric::Skewness), all.skewness);
        assert_eq!(cell_values(&d, Metric::VolumeChange), all.volume_change);
        assert_eq!(cell_values(&d, Metric::AspectRatio), all.aspect_ratio);
        assert_eq!(cell_values(&d, Metric::CellVolume), d.cell_volumes());
        assert_eq!(bad_cells(&d).iter().filter(|b| **b).count(), q.n_bad_cells);
        // worst first: the largest angle, the smallest volume change
        let angle = &all.non_orthogonality;
        let w = worst(angle, Metric::NonOrthogonality, 3);
        assert_eq!(w.len(), 3);
        assert_eq!(angle[w[0]], q.max_non_orthogonality);
        assert!(angle[w[0]] >= angle[w[1]] && angle[w[1]] >= angle[w[2]]);
        assert!(angle.iter().filter(|&&a| a > angle[w[2]]).count() <= 2);
        let vc = worst(&all.volume_change, Metric::VolumeChange, 2);
        assert_eq!(all.volume_change[vc[0]], q.min_volume_change);
        assert_eq!(worst(angle, Metric::Skewness, 1000).len(), angle.len());
        assert!(worst(&[], Metric::Skewness, 5).is_empty() && worst(angle, Metric::Skewness, 0).is_empty());
        // a flat cell's aspect ratio counts as the worst
        assert_eq!(worst(&[2.0, f64::INFINITY, 5.0], Metric::AspectRatio, 1), [1]);
        // the limits of the check
        assert!(Metric::NonOrthogonality.fails(70.5) && !Metric::NonOrthogonality.fails(70.0));
        assert!(Metric::VolumeChange.fails(0.01) && !Metric::VolumeChange.fails(0.02));
        assert!(Metric::CellVolume.fails(0.0) && Metric::AspectRatio.fails(2e4) && Metric::Skewness.fails(0.6));
        assert_eq!(Metric::from_name("Volume change"), Some(Metric::VolumeChange));
        assert_eq!((Metric::NonOrthogonality.text(78.123), Metric::VolumeChange.text(0.0042)), ("78.1°".to_string(), "4.20e-3".to_string()));
    }
}
