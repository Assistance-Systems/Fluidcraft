// SPDX-License-Identifier: AGPL-3.0-or-later
//! Boundary values given by a case table ("Given as: Table" of a number field, "Table" of
//! STAR-CCM+, "Profile" of Fluent). Two kinds:
//!
//! - In time ([`TimeTable`]): a velocity inlet's speed and a temperature wall's temperature follow
//!   a table with a time column and a value column, linear between rows and held at the first and
//!   last value outside them. A run in time takes the value at the end of each time step; a
//!   steady run takes the value at time 0.
//! - In space ([`TableColumns`]): the velocity of an inlet, a wall's temperature or an inlet's
//!   turbulence from the X, Y, Z and value columns of a table, looked up by the profile's
//!   method (nearest point or inverse distance) as a profile file is.
//!
//! The case keeps the table's name and the columns picked, not the numbers: a table is read from
//! the case's tables when a run starts (`bake`), after which the reference holds its points. Units of the
//! table's columns are honoured (a time in min, a length in mm, a temperature in °C).
//! Boundaries without such a table run exactly as before.

use crate::profile::{ProfileMethod, ProfileTable};
use crate::table::Table;
use crate::units::{self, Dim};
use serde::{Deserialize, Serialize};
use std::sync::Arc;

/// The values of column `name` of `t` in SI units: its unit says what they are in (none: SI), and
/// must be of the kind `dim` the number stands for. `what` says what the column is for.
pub fn column_si(t: &Table, name: &str, dim: Dim, what: &str) -> Result<Vec<f64>, String> {
    let k = t.column(name).ok_or_else(|| {
        let have: Vec<&str> = t.columns.iter().map(|c| c.name.as_str()).collect();
        format!("table \"{}\" has no column \"{}\" for {what} (its columns: {})", t.name, name.trim(), if have.is_empty() { "none".to_string() } else { have.join(", ") })
    })?;
    let unit = t.columns[k].unit.trim();
    let scale = |v: f64| -> Result<f64, String> {
        match unit {
            "" => Ok(v),
            "%" if dim == Dim::NONE => Ok(v / 100.0),
            _ => {
                let (_, d) = units::parse_unit(unit).map_err(|e| format!("table \"{}\", column \"{}\": {e}", t.name, t.columns[k].name))?;
                // a temperature in °C or °F parses as a step of one degree: its kind is the same
                if d != dim {
                    return Err(format!("table \"{}\", column \"{}\" is in {unit}, {}; {what} needs {}", t.name, t.columns[k].name, d.describe(), dim.describe()));
                }
                units::to_si(v, unit)
            }
        }
    };
    let mut out = Vec::with_capacity(t.rows.len());
    for (i, v) in t.values(k).into_iter().enumerate() {
        if !v.is_finite() {
            return Err(format!("table \"{}\", column \"{}\": row {} has no number", t.name, t.columns[k].name, i + 1));
        }
        out.push(scale(v)?);
    }
    Ok(out)
}

/// A value that follows a table in time ("Table (time)" of the Given as menu).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct TimeTable {
    /// The case table (Tools > Tables), a file table or an extracted one.
    pub name: String,
    /// Its column with the time (s, or the unit the column has).
    pub time: String,
    /// Its column with the value (m/s for a speed, K for a temperature, or the unit the column has).
    pub value: String,
    /// The rows, time and value in SI units, in order of time. Read from the table when a run
    /// starts; not in the case file.
    #[serde(skip)]
    #[cfg_attr(feature = "schema", schemars(skip))]
    rows: Arc<Vec<[f64; 2]>>,
}

impl TimeTable {
    pub fn new(name: &str, time: &str, value: &str) -> TimeTable {
        TimeTable { name: name.into(), time: time.into(), value: value.into(), rows: Arc::default() }
    }

    /// What is wrong with the reference itself (names left out).
    pub fn problem(&self) -> Option<String> {
        if self.name.trim().is_empty() {
            return Some("pick the table (Tools > Tables) the value follows".into());
        }
        if self.time.trim().is_empty() || self.value.trim().is_empty() {
            return Some(format!("pick the time column and the value column of table \"{}\"", self.name));
        }
        None
    }

    /// Read the rows from `t`, a value of kind `dim`. Refused with the reason when a column is
    /// missing, holds a cell without a number, or the table has no rows.
    pub fn bake(&mut self, t: &Table, dim: Dim, what: &str) -> Result<(), String> {
        let time = column_si(t, &self.time, Dim::TIME, "the time")?;
        let value = column_si(t, &self.value, dim, what)?;
        if time.is_empty() {
            return Err(format!("table \"{}\" has no rows{}", t.name, if t.extract.is_some() { ": extract it first (table.extract)" } else { "" }));
        }
        let mut rows: Vec<[f64; 2]> = time.into_iter().zip(value).map(|(a, b)| [a, b]).collect();
        rows.sort_by(|a, b| a[0].total_cmp(&b[0]));
        self.rows = Arc::new(rows);
        Ok(())
    }

    /// Whether the rows are read.
    pub fn is_baked(&self) -> bool {
        !self.rows.is_empty()
    }

    /// The value at time `t` (SI): linear between rows, the first value before the first row and
    /// the last after the last. None while the rows are not read.
    pub fn at(&self, t: f64) -> Option<f64> {
        let r = &self.rows;
        let (first, last) = (r.first()?, r.last()?);
        if t <= first[0] {
            return Some(first[1]);
        }
        if t >= last[0] {
            return Some(last[1]);
        }
        let i = r.partition_point(|row| row[0] <= t);
        let (a, b) = (r[i - 1], r[i]);
        Some(a[1] + (b[1] - a[1]) * (t - a[0]) / (b[0] - a[0]))
    }

    /// The rows as the solver takes them: `[time, value]` in SI units.
    pub fn rows(&self) -> &[[f64; 2]] {
        &self.rows
    }
}

/// The columns of a case table a spatial profile reads: a point's X, Y and Z and its values.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct TableColumns {
    /// The case table (Tools > Tables): a file table, or an extracted one (an outlet's faces).
    pub name: String,
    /// Its columns with the X, Y and Z of the points (m, or the unit the column has).
    pub x: String,
    pub y: String,
    pub z: String,
    /// Its value columns: for a velocity the X, Y and Z components (three, m/s); for a
    /// temperature one (K); for turbulence the intensity (one), or k and the second quantity
    /// (two).
    pub value: Vec<String>,
    #[serde(skip)]
    #[cfg_attr(feature = "schema", schemars(skip))]
    data: Option<Arc<ProfileTable>>,
}

/// What a profile reads: the kinds of value its value columns hold, in order.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Values {
    Velocity,
    Temperature,
    /// The turbulence intensity (a fraction; % in a column is understood).
    Intensity,
    /// k and ω, or k and ε.
    KAndSecond(Second),
}

/// The second quantity of an inlet's turbulence next to k.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Second {
    /// The specific dissipation rate ω, 1/s (k-ω models).
    #[default]
    Omega,
    /// The dissipation rate ε, m²/s³ (k-ε models).
    Epsilon,
}

impl TableColumns {
    pub fn new(name: &str, x: &str, y: &str, z: &str, value: &[&str]) -> TableColumns {
        TableColumns { name: name.into(), x: x.into(), y: y.into(), z: z.into(), value: value.iter().map(|v| v.to_string()).collect(), data: None }
    }

    /// What is wrong with the reference itself, for `n` value columns.
    pub fn problem(&self, n: &[usize], what: &str) -> Option<String> {
        if self.name.trim().is_empty() {
            return Some("pick the table (Tools > Tables) the profile reads".into());
        }
        if [&self.x, &self.y, &self.z].iter().any(|c| c.trim().is_empty()) {
            return Some(format!("pick the X, Y and Z columns of table \"{}\"", self.name));
        }
        if !n.contains(&self.value.len()) || self.value.iter().any(|c| c.trim().is_empty()) {
            let want = n.iter().map(|k| k.to_string()).collect::<Vec<_>>().join(" or ");
            return Some(format!("table \"{}\": {what} takes {want} value column(s), {} picked", self.name, self.value.iter().filter(|c| !c.trim().is_empty()).count()));
        }
        None
    }

    /// Read the points from `t`: a point per row, the value columns as `kind` says (a missing
    /// third value is 0). Refused with the reason when a column is missing or has a cell without
    /// a number, or the table has no rows.
    pub fn bake(&mut self, t: &Table, kind: Values) -> Result<(), String> {
        let (x, y, z) = (column_si(t, &self.x, Dim::LENGTH, "X")?, column_si(t, &self.y, Dim::LENGTH, "Y")?, column_si(t, &self.z, Dim::LENGTH, "Z")?);
        let dims: Vec<(Dim, &str)> = match kind {
            Values::Velocity => vec![(Dim::VELOCITY, "the velocity along X"), (Dim::VELOCITY, "the velocity along Y"), (Dim::VELOCITY, "the velocity along Z")],
            Values::Temperature => vec![(Dim::TEMPERATURE, "the temperature")],
            Values::Intensity => vec![(Dim::NONE, "the turbulence intensity")],
            Values::KAndSecond(Second::Omega) => vec![(Dim::SPECIFIC_ENERGY, "k"), (Dim::FREQUENCY, "ω")],
            Values::KAndSecond(Second::Epsilon) => vec![(Dim::SPECIFIC_ENERGY, "k"), (Dim([2, 0, -3, 0, 0, 0]), "ε")],
        };
        if self.value.len() != dims.len() {
            return Err(format!("table \"{}\": {} value column(s) are needed, {} picked", t.name, dims.len(), self.value.len()));
        }
        let mut cols = Vec::new();
        for (c, (dim, what)) in self.value.iter().zip(&dims) {
            cols.push(column_si(t, c, *dim, what)?);
        }
        if x.is_empty() {
            return Err(format!("table \"{}\" has no rows{}", t.name, if t.extract.is_some() { ": extract it first (table.extract)" } else { "" }));
        }
        let points: Vec<[f64; 3]> = (0..x.len()).map(|i| [x[i], y[i], z[i]]).collect();
        let values: Vec<[f64; 3]> = (0..x.len()).map(|i| [cols[0][i], cols.get(1).map_or(0.0, |c| c[i]), cols.get(2).map_or(0.0, |c| c[i])]).collect();
        self.data = Some(Arc::new(ProfileTable::from_points(points, values)));
        Ok(())
    }

    /// The points, once read.
    pub fn points(&self) -> Result<&Arc<ProfileTable>, String> {
        self.data.as_ref().ok_or_else(|| format!("the points of table \"{}\" are not read yet", self.name))
    }
}

/// A wall's temperature from a table of points ("Profile" of a temperature wall).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct TemperatureProfile {
    /// X, Y, Z and one value column: the temperature, K.
    pub table: TableColumns,
    /// How a face takes its temperature from the points.
    #[serde(default, skip_serializing_if = "ProfileMethod::is_default")]
    pub method: ProfileMethod,
}

/// An inlet's turbulence from a table of points: the intensity (one value column), or k and the
/// second quantity (two).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct TurbulenceProfile {
    /// X, Y, Z and the value columns: the intensity (a fraction), or k (m²/s²) and `second`.
    pub table: TableColumns,
    /// What the second value column is, with k: ω (k-ω models) or ε (k-ε models).
    #[serde(default)]
    pub second: Second,
    /// How a face takes its values from the points.
    #[serde(default, skip_serializing_if = "ProfileMethod::is_default")]
    pub method: ProfileMethod,
}

impl TurbulenceProfile {
    pub fn kind(&self) -> Values {
        if self.table.value.len() == 1 {
            Values::Intensity
        } else {
            Values::KAndSecond(self.second)
        }
    }
}

/// The values of a boundary that come from tables of the case. Empty for most boundaries.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct BoundaryTables {
    /// A velocity inlet's speed in time.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub speed: Option<TimeTable>,
    /// A wall's temperature in time.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature: Option<TimeTable>,
    /// A wall's temperature over its surface.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature_profile: Option<TemperatureProfile>,
    /// An inlet's turbulence over its surface.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub turbulence_profile: Option<TurbulenceProfile>,
}

impl BoundaryTables {
    pub fn is_empty(&self) -> bool {
        *self == BoundaryTables::default()
    }
}

/// The value a boundary's number takes in a command: a plain number, or a table in time.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum NumberOrTable {
    Number(f64),
    Table { table: TimeTable },
}

/// What a boundary's table in time sets.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Timed {
    /// A velocity inlet's speed.
    Speed,
    /// A temperature wall's temperature.
    Temperature,
}

impl Timed {
    pub fn label(self) -> &'static str {
        match self {
            Timed::Speed => "speed",
            Timed::Temperature => "temperature",
        }
    }

    /// Refuse a table whose values cannot be this quantity (a negative speed, a temperature
    /// that is not above zero kelvin), with the row.
    pub fn check_rows(self, t: &TimeTable) -> Result<(), String> {
        match t.rows().iter().find(|r| if self == Timed::Speed { r[1] < 0.0 } else { r[1] <= 0.0 }) {
            Some(bad) if self == Timed::Speed => Err(format!("table \"{}\": the speed {} m/s at time {} s is negative: a speed is zero or more", t.name, bad[1], bad[0])),
            Some(bad) => Err(format!("table \"{}\": the temperature {} K at time {} s is not above zero (temperatures are in kelvin: 20 °C is 293.15 K)", t.name, bad[1], bad[0])),
            None => Ok(()),
        }
    }

    pub fn dim(self) -> Dim {
        match self {
            Timed::Speed => Dim::VELOCITY,
            Timed::Temperature => Dim::TEMPERATURE,
        }
    }
}

impl crate::setup::Boundary {
    /// Read the rows and points of every table the boundary follows from `find` (the case's
    /// tables by name). The first reference that cannot be read is the error.
    pub fn bake_tables(&mut self, find: &dyn Fn(&str) -> Option<Table>) -> Result<(), String> {
        let get = |name: &str| find(name).ok_or_else(|| format!("table \"{name}\" is not in the case (Tools > Tables)"));
        for (which, t) in [(Timed::Speed, self.tables.speed.as_mut()), (Timed::Temperature, self.tables.temperature.as_mut())] {
            if let Some(t) = t {
                let table = get(&t.name)?;
                t.bake(&table, which.dim(), &format!("the {}", which.label()))?;
                which.check_rows(t)?;
            }
        }
        if let Some(p) = self.tables.temperature_profile.as_mut() {
            let table = get(&p.table.name)?;
            p.table.bake(&table, Values::Temperature)?;
        }
        if let Some(p) = self.tables.turbulence_profile.as_mut() {
            let table = get(&p.table.name)?;
            let kind = p.kind();
            p.table.bake(&table, kind)?;
        }
        if let Some(c) = self.profile.as_mut().and_then(|p| p.table.as_mut()) {
            let table = get(&c.name)?;
            c.bake(&table, Values::Velocity)?;
        }
        Ok(())
    }

    /// The names of the case tables the boundary reads.
    pub fn table_names(&self) -> Vec<&str> {
        let mut v = vec![];
        v.extend(self.tables.speed.iter().map(|t| t.name.as_str()));
        v.extend(self.tables.temperature.iter().map(|t| t.name.as_str()));
        v.extend(self.tables.temperature_profile.iter().map(|t| t.table.name.as_str()));
        v.extend(self.tables.turbulence_profile.iter().map(|t| t.table.name.as_str()));
        v.extend(self.profile.iter().filter_map(|p| p.table.as_ref()).map(|t| t.name.as_str()));
        v
    }

    /// Point every reference to table `old` at `new` (the table was renamed).
    pub fn rename_table(&mut self, old: &str, new: &str) {
        for n in [
            self.tables.speed.as_mut().map(|t| &mut t.name),
            self.tables.temperature.as_mut().map(|t| &mut t.name),
            self.tables.temperature_profile.as_mut().map(|t| &mut t.table.name),
            self.tables.turbulence_profile.as_mut().map(|t| &mut t.table.name),
            self.profile.as_mut().and_then(|p| p.table.as_mut()).map(|t| &mut t.name),
        ]
        .into_iter()
        .flatten()
        {
            if n == old {
                *n = new.to_string();
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::table::TableColumn;

    fn table(name: &str, cols: &[(&str, &str)], rows: Vec<Vec<f64>>) -> Table {
        let mut t = Table::extracted(name, vec![], vec![]);
        t.extract = None;
        t.columns = cols.iter().map(|(n, u)| TableColumn { name: n.to_string(), unit: u.to_string() }).collect();
        t.rows = Arc::new(rows);
        t
    }

    #[test]
    fn a_time_table_is_linear_between_rows_and_held_at_the_ends() {
        let t = table("U(t)", &[("t", "s"), ("U", "m/s")], vec![vec![2.0, 10.0], vec![0.0, 4.0], vec![1.0, 4.0]]);
        let mut g = TimeTable::new("U(t)", "t", "U");
        assert_eq!(g.at(0.5), None, "not read yet");
        g.bake(&t, Dim::VELOCITY, "the speed").unwrap();
        assert_eq!(g.rows(), &[[0.0, 4.0], [1.0, 4.0], [2.0, 10.0]], "sorted by time");
        assert_eq!(g.at(-1.0), Some(4.0));
        assert_eq!(g.at(0.5), Some(4.0));
        assert_eq!(g.at(1.5), Some(7.0));
        assert_eq!(g.at(9.0), Some(10.0));
    }

    #[test]
    fn units_of_the_columns_are_honoured_and_wrong_kinds_refused() {
        let t = table("T", &[("t", "min"), ("T", "°C")], vec![vec![0.0, 20.0], vec![1.0, 80.0]]);
        let mut g = TimeTable::new("T", "t", "T");
        g.bake(&t, Dim::TEMPERATURE, "the temperature").unwrap();
        assert!((g.at(60.0).unwrap() - 353.15).abs() < 1e-9);
        assert!((g.at(30.0).unwrap() - 323.15).abs() < 1e-9);
        let e = TimeTable::new("T", "t", "T").bake(&t, Dim::VELOCITY, "the speed").unwrap_err();
        assert!(e.contains("column \"T\"") && e.contains("the speed"), "{e}");
        let e = TimeTable::new("T", "T", "t").bake(&t, Dim::VELOCITY, "the speed").unwrap_err();
        assert!(e.contains("the time"), "{e}");
    }

    #[test]
    fn a_missing_column_and_an_empty_table_are_refused_with_the_reason() {
        let t = table("U(t)", &[("t", "s"), ("U", "m/s")], vec![]);
        let e = TimeTable::new("U(t)", "t", "V").bake(&t, Dim::VELOCITY, "the speed").unwrap_err();
        assert!(e.contains("no column \"V\"") && e.contains("t, U"), "{e}");
        let e = TimeTable::new("U(t)", "t", "U").bake(&t, Dim::VELOCITY, "the speed").unwrap_err();
        assert!(e.contains("no rows"), "{e}");
        let t = table("U(t)", &[("t", "s"), ("U", "m/s")], vec![vec![0.0, f64::NAN]]);
        assert!(TimeTable::new("U(t)", "t", "U").bake(&t, Dim::VELOCITY, "the speed").unwrap_err().contains("row 1 has no number"));
        assert!(TimeTable::new("", "t", "U").problem().is_some());
    }

    #[test]
    fn a_profile_reads_points_and_values() {
        let t = table("Out", &[("X", "mm"), ("Y", "m"), ("Z", "m"), ("Ux", "m/s"), ("Uy", "m/s"), ("Uz", "m/s")], vec![vec![0.0, 0.0, 0.0, 1.0, 0.0, 0.0], vec![0.0, 1000.0, 0.0, 3.0, 0.0, 0.0]]);
        let mut c = TableColumns::new("Out", "X", "Y", "Z", &["Ux", "Uy", "Uz"]);
        assert!(c.points().is_err());
        c.bake(&t, Values::Velocity).unwrap();
        assert_eq!(c.points().unwrap().at([0.0, 0.0, 0.0], ProfileMethod::Nearest), [1.0, 0.0, 0.0]);
        // Y is in m, X in mm: the second point is at X = 0, Y = 1000 m
        assert_eq!(c.points().unwrap().at([0.0, 1000.0, 0.0], ProfileMethod::Nearest), [3.0, 0.0, 0.0]);
        assert!(TableColumns::new("Out", "X", "Y", "Z", &["Ux"]).bake(&t, Values::Velocity).unwrap_err().contains("3 value column"));
        assert!(c.problem(&[3], "a velocity").is_none());
        assert!(c.problem(&[1], "a temperature").unwrap().contains("1 value column"));
    }
}
