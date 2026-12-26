// SPDX-License-Identifier: AGPL-3.0-or-later
//! Inlet values from a table file ("Table" of STAR-CCM+, "Profile..." of Fluent): a CSV with a
//! header row naming the columns `x`, `y`, `z`, `u`, `v` and `w` (position in m, velocity in
//! m/s, in any order, other columns ignored), one point per row. The inlet's velocity at a
//! face is looked up from the points: the nearest point, or the inverse-distance weighted mean
//! of the nearest few. The points may come from a table of the case instead of a file
//! ([`InletProfile::table`], see [`crate::given`]), by the same lookup.

use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

/// How the velocity at a face is taken from the points of a profile.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum ProfileMethod {
    /// The velocity of the point nearest to the face.
    Nearest,
    /// The mean of the four nearest points, weighted by one over the squared distance.
    #[default]
    InverseDistance,
}

fn path_is_empty(p: &Path) -> bool {
    p.as_os_str().is_empty()
}

impl ProfileMethod {
    pub(crate) fn is_default(&self) -> bool {
        *self == ProfileMethod::default()
    }
}

/// An inlet's velocity given by a profile file (`boundary.profile`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct InletProfile {
    /// The CSV file: columns x, y, z, u, v, w with a header row. A relative path is taken from
    /// the case file's folder (the case file writes it relative when the file is beside it).
    /// Empty when the profile reads a case table.
    #[serde(default, skip_serializing_if = "path_is_empty")]
    pub file: PathBuf,
    /// A case table (Tools > Tables: a file table, or an extracted one such as an outlet's faces)
    /// the points come from instead of a file: its X, Y, Z columns and the three velocity columns.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub table: Option<crate::given::TableColumns>,
    /// How a face takes its velocity from the points.
    #[serde(default, skip_serializing_if = "ProfileMethod::is_default")]
    pub method: ProfileMethod,
}

/// The points of a profile file.
#[derive(Clone, Debug, PartialEq)]
pub struct ProfileTable {
    points: Vec<[f64; 3]>,
    velocities: Vec<[f64; 3]>,
}

impl ProfileTable {
    /// The table in `text`; the error says which line is wrong.
    pub fn parse(text: &str) -> Result<ProfileTable, String> {
        let mut lines = text.lines().enumerate().map(|(i, l)| (i + 1, l.trim())).filter(|(_, l)| !l.is_empty() && !l.starts_with('#'));
        let (_, header) = lines.next().ok_or("the file is empty: it needs a header row x,y,z,u,v,w and a row for each point")?;
        let names: Vec<String> = header.split(',').map(|c| c.trim().trim_matches('"').to_lowercase()).collect();
        let mut col = [0usize; 6];
        for (k, want) in ["x", "y", "z", "u", "v", "w"].iter().enumerate() {
            col[k] = names.iter().position(|n| n == want).ok_or_else(|| format!("the header row has no column \"{want}\": it needs x,y,z,u,v,w (found: {header})"))?;
        }
        let (mut points, mut velocities) = (vec![], vec![]);
        for (n, line) in lines {
            let cells: Vec<&str> = line.split(',').map(str::trim).collect();
            let mut v = [0.0; 6];
            for k in 0..6 {
                let cell = cells.get(col[k]).ok_or_else(|| format!("line {n}: too few columns"))?;
                v[k] = cell.parse::<f64>().ok().filter(|x| x.is_finite()).ok_or_else(|| format!("line {n}: \"{cell}\" is not a number"))?;
            }
            points.push([v[0], v[1], v[2]]);
            velocities.push([v[3], v[4], v[5]]);
        }
        if points.is_empty() {
            return Err("the file has a header row but no points".into());
        }
        Ok(ProfileTable { points, velocities })
    }

    /// A table of `points` (m) with the `velocities` (m/s) at them; the scalar profiles of a
    /// table keep their values in the first component of each.
    pub fn from_points(points: Vec<[f64; 3]>, velocities: Vec<[f64; 3]>) -> ProfileTable {
        ProfileTable { points, velocities }
    }

    /// The table in the file at `path`.
    pub fn load(path: &Path) -> Result<ProfileTable, String> {
        let text = std::fs::read_to_string(path).map_err(|e| format!("cannot read the profile file {}: {e}", path.display()))?;
        ProfileTable::parse(&text).map_err(|e| format!("profile file {}: {e}", path.display()))
    }

    /// How many points it has.
    pub fn len(&self) -> usize {
        self.points.len()
    }

    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }

    /// The velocity at `x`.
    pub fn at(&self, x: [f64; 3], method: ProfileMethod) -> [f64; 3] {
        let d2 = |p: &[f64; 3]| (0..3).map(|i| (p[i] - x[i]).powi(2)).sum::<f64>();
        match method {
            ProfileMethod::Nearest => {
                let i = (0..self.points.len()).min_by(|a, b| d2(&self.points[*a]).total_cmp(&d2(&self.points[*b]))).unwrap_or(0);
                self.velocities[i]
            }
            ProfileMethod::InverseDistance => {
                let mut near: Vec<(f64, usize)> = self.points.iter().enumerate().map(|(i, p)| (d2(p), i)).collect();
                let k = near.len().min(4);
                near.select_nth_unstable_by(k - 1, |a, b| a.0.total_cmp(&b.0));
                near.truncate(k);
                if let Some((_, i)) = near.iter().find(|(d, _)| *d < 1e-24) {
                    return self.velocities[*i];
                }
                let (mut sum, mut w) = ([0.0; 3], 0.0);
                for (d, i) in near {
                    let wi = 1.0 / d;
                    w += wi;
                    for (c, v) in sum.iter_mut().zip(self.velocities[i]) {
                        *c += wi * v;
                    }
                }
                sum.map(|s| s / w)
            }
        }
    }

    /// The mean speed of the points, m/s.
    pub fn mean_speed(&self) -> f64 {
        self.velocities.iter().map(|v| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()).sum::<f64>() / self.velocities.len() as f64
    }
}

impl InletProfile {
    /// The profile's file made absolute from `base`, the case file's folder, when it is relative, with this
    /// system's separators (a case file has `/`).
    pub fn resolve(&mut self, base: &Path) {
        if self.file.is_relative() && !self.file.as_os_str().is_empty() {
            self.file = base.join(self.file.components().collect::<std::path::PathBuf>());
        }
    }

    /// The profile's file written relative to `base` when it lies under it.
    pub fn relativize(&mut self, base: &Path) {
        if let Ok(r) = self.file.strip_prefix(base) {
            self.file = r.to_path_buf();
        }
    }

    /// What is wrong with the file, if anything: missing, unreadable or badly formed; for a
    /// profile from a table, what is wrong with the columns picked (the table itself is checked
    /// against the case's tables).
    pub fn problem(&self) -> Option<String> {
        match &self.table {
            Some(t) => t.problem(&[3], "a velocity"),
            None if self.file.as_os_str().is_empty() => Some("the profile has neither a file nor a table: choose one (boundary.profile)".into()),
            None => ProfileTable::load(&self.file).err(),
        }
    }

    /// The points of the profile: read from its file, or (a table) those read from the case's
    /// tables when the run started.
    pub fn points(&self) -> Result<ProfileTable, String> {
        match &self.table {
            Some(t) => t.points().map(|p| (**p).clone()),
            None => ProfileTable::load(&self.file),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const CSV: &str = "x,y,z,u,v,w\n0,0,0,1,0,0\n0,1,0,2,0,0\n0,2,0,3,0,0\n";

    #[test]
    fn parses_any_column_order_and_names_bad_lines() {
        let t = ProfileTable::parse("# comment\nW, Z ,y,x,v,u,extra\n0,0,5,0,0,7,9\n").unwrap();
        assert_eq!((t.len(), t.at([0.0, 5.0, 0.0], ProfileMethod::Nearest)), (1, [7.0, 0.0, 0.0]));
        assert!(ProfileTable::parse("").unwrap_err().contains("empty"));
        assert!(ProfileTable::parse("x,y,z,u,v\n").unwrap_err().contains("\"w\""));
        assert!(ProfileTable::parse("x,y,z,u,v,w\n").unwrap_err().contains("no points"));
        assert!(ProfileTable::parse("x,y,z,u,v,w\n0,0,0,1,0,abc\n").unwrap_err().contains("line 2"));
        assert!(ProfileTable::parse("x,y,z,u,v,w\n0,0,0\n").unwrap_err().contains("too few"));
    }

    #[test]
    fn looks_up_nearest_and_between() {
        let t = ProfileTable::parse(CSV).unwrap();
        assert_eq!(t.at([0.0, 1.1, 0.0], ProfileMethod::Nearest), [2.0, 0.0, 0.0]);
        assert_eq!(t.at([0.0, 2.0, 0.0], ProfileMethod::InverseDistance), [3.0, 0.0, 0.0], "on a point");
        let mid = t.at([0.0, 0.5, 0.0], ProfileMethod::InverseDistance)[0];
        assert!(mid > 1.0 && mid < 2.0, "{mid}");
        assert!((t.mean_speed() - 2.0).abs() < 1e-12);
    }

    #[test]
    fn paths_resolve_and_relativize() {
        let mut p = InletProfile { file: "in.csv".into(), table: None, method: ProfileMethod::Nearest };
        p.resolve(Path::new("/case"));
        assert_eq!(p.file, Path::new("/case/in.csv"));
        p.relativize(Path::new("/case"));
        assert_eq!(p.file, Path::new("in.csv"));
        assert!(p.problem().is_some());
        // in a folder of its own: it reads as this system writes a path
        p.file = "profiles/in.csv".into();
        p.resolve(Path::new("/case"));
        assert_eq!(p.file.as_os_str(), Path::new("/case").join("profiles").join("in.csv").as_os_str());
    }
}
