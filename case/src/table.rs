// SPDX-License-Identifier: AGPL-3.0-or-later
//! Tables: rows of numbers kept with the case, of two kinds.
//!
//! File tables ("File table" in STAR-CCM+, "File Data" of an XY plot in Fluent): measurements read
//! from a CSV file, kept with the case so it stays portable, and plotted against results. Such a
//! [`Table`] holds its columns (name and unit, guessed from headers such as `X [m]` or
//! `Force (N)`) and its rows. The rows come from the file: a copy of it lives in the case
//! folder (`tables/<name>.csv`, written when the case is saved), and [`Table::reload`] rereads the
//! original file. [`TableSeries`] names a column pair of a table that a plot draws.
//!
//! Extracted tables ([`Extract`]): the values of several fields on boundaries and derived parts,
//! one row per face centre, cell centre or vertex, with its X, Y and Z ("XYZ Internal Table" in
//! STAR-CCM+, the export of solution data on surfaces in Fluent). The case keeps how such a table
//! is made, not its rows: they are read from the run's fields when the table is extracted or
//! exported.

use crate::objects::named;
use crate::scene::FieldRef;
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// One column of a table: its name and the unit its numbers are in (free text, may be empty).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct TableColumn {
    pub name: String,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub unit: String,
}

/// A table of the case: read from a file, or (with `extract`) extracted from a run's fields.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Table {
    pub name: String,
    /// The file it was imported from, as given (Reload file reads it again). Empty when unknown.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub source: String,
    /// Its copy in the case folder, relative to the case file: `tables/<name>.csv`. Empty for an
    /// extracted table.
    #[serde(default, skip_serializing_if = "is_empty_path")]
    pub file: PathBuf,
    /// The column separator of the source file: `,`, `;`, tab or space (a run of spaces).
    #[serde(default = "comma", skip_serializing_if = "is_comma")]
    pub delimiter: String,
    /// Lines to skip before the header line (comment lines and others), 0 when the first line
    /// that is not a comment has the names.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub skip: usize,
    /// A file table's columns; an extracted table's come from its fields when it is extracted.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub columns: Vec<TableColumn>,
    /// The numbers, one `Vec` per row, a value per column (NaN where a cell was empty). Not in
    /// the case file: it is read from `file` when the case opens.
    #[serde(skip)]
    #[cfg_attr(feature = "schema", schemars(skip))]
    pub rows: Arc<Vec<Vec<f64>>>,
    /// What an extracted table reads from a run's fields; None for a table read from a file.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub extract: Option<Extract>,
}

fn comma() -> String {
    ",".into()
}

fn is_comma(s: &str) -> bool {
    s == ","
}

fn is_zero(n: &usize) -> bool {
    *n == 0
}

fn is_empty_path(p: &Path) -> bool {
    p.as_os_str().is_empty()
}

named!(Table);

/// A column pair of a table that a plot draws: measured data against results.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct TableSeries {
    pub table: String,
    /// The column on the horizontal axis.
    pub x: String,
    /// The column drawn.
    pub y: String,
}

impl TableSeries {
    /// The series' name in the plot's legend.
    pub fn label(&self) -> String {
        format!("{}: {}", self.table, self.y)
    }
}

/// What an extracted table reads: columns X, Y, Z (m) and one per field, a row per place.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Extract {
    /// Boundaries (by name, or a part's surface as "<part>/<surface>"; a wind tunnel's parts by
    /// name) and derived parts, whose rows follow each other in this order.
    #[serde(default)]
    pub parts: Vec<String>,
    /// The fields, a column each: the solver's ("Pressure", "Velocity" with component x),
    /// derived fields and field functions. A vector without a component gives its magnitude.
    #[serde(default)]
    pub fields: Vec<FieldRef>,
    /// Where the rows are.
    #[serde(default)]
    pub at: ExtractAt,
    /// The run whose saved fields are read (its number in results.list). None: the solution at
    /// hand (the saved state opened, the run in memory, else the latest run's saved fields).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub run: Option<u32>,
    /// The saved step of that run. None: its latest.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub step: Option<u64>,
}

/// Where an extracted table's rows are.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum ExtractAt {
    /// A row per face, at its centre: a boundary's faces with the values of the cells beside
    /// them; a derived surface's pieces, one per cell it cuts, with that cell's values.
    #[default]
    FaceCentres,
    /// A row per cell, at its centre: the cells beside a boundary, the cells a derived part
    /// passes through, with their values.
    CellCentres,
    /// A row per vertex, with the values there as the scenes draw them (from the cells around).
    Vertices,
}

impl ExtractAt {
    pub const ALL: [ExtractAt; 3] = [ExtractAt::FaceCentres, ExtractAt::CellCentres, ExtractAt::Vertices];

    /// Plain name for menus.
    pub fn label(self) -> &'static str {
        match self {
            ExtractAt::FaceCentres => "Face centres",
            ExtractAt::CellCentres => "Cell centres",
            ExtractAt::Vertices => "Vertices",
        }
    }
}

/// What a table's file holds, parsed.
#[derive(Clone, Debug, PartialEq)]
pub struct Parsed {
    pub delimiter: String,
    pub skip: usize,
    pub columns: Vec<TableColumn>,
    pub rows: Vec<Vec<f64>>,
}

/// A column name and unit from a header cell: `X [m]` and `X (m)` give ("X", "m"); a cell
/// without brackets has no unit.
pub fn split_header(cell: &str) -> (String, String) {
    let c = cell.trim().trim_matches('"').trim();
    for (open, close) in [('[', ']'), ('(', ')')] {
        if let (Some(a), true) = (c.rfind(open), c.ends_with(close)) {
            let name = c[..a].trim();
            if !name.is_empty() {
                return (name.to_string(), c[a + 1..c.len() - 1].trim().to_string());
            }
        }
    }
    (c.to_string(), String::new())
}

fn number(cell: &str, decimal_comma: bool) -> Option<f64> {
    let c = cell.trim().trim_matches('"').trim();
    if c.is_empty() {
        return Some(f64::NAN);
    }
    let v = if decimal_comma { c.replace(',', ".").parse::<f64>() } else { c.parse::<f64>() };
    v.ok().filter(|v| !v.is_infinite())
}

fn is_number(cell: &str, decimal_comma: bool) -> bool {
    let c = cell.trim();
    !c.is_empty() && number(c, decimal_comma).is_some_and(|v| !v.is_nan())
}

fn cells<'a>(line: &'a str, delimiter: &str) -> Vec<&'a str> {
    if delimiter == " " {
        line.split_whitespace().collect()
    } else {
        line.split(delimiter.chars().next().unwrap_or(',')).collect()
    }
}

/// The delimiter of a file: the one of `, ; tab` that splits the first lines into the same
/// number (two or more) of cells, else whitespace.
fn guess_delimiter(lines: &[&str]) -> String {
    for d in [",", ";", "\t"] {
        let counts: Vec<usize> = lines.iter().take(6).map(|l| l.matches(d).count()).collect();
        if counts[0] > 0 && counts.iter().all(|c| *c == counts[0]) {
            return d.into();
        }
    }
    // a comma that is a decimal comma has semicolon or tab beside it, handled above; one line
    // with commas is a table of one row
    if lines.first().is_some_and(|l| l.contains(',')) {
        return ",".into();
    }
    " ".into()
}

/// Read the text of a CSV file: comment lines (`#`, `//`) and empty lines are left out, the delimiter
/// is guessed (or given), the header line is the first line with a word in it (a file of numbers only
/// has columns "Column 1", "Column 2", ...), and `X [m]` or `X (m)` gives name X and unit m. A cell
/// that is not a number is an error naming its line.
pub fn parse(text: &str, delimiter: Option<&str>) -> Result<Parsed, String> {
    let all: Vec<(usize, &str)> = text.lines().enumerate().map(|(i, l)| (i, l.trim().trim_start_matches('\u{feff}'))).filter(|(_, l)| !l.is_empty() && !l.starts_with('#') && !l.starts_with("//")).collect();
    if all.is_empty() {
        return Err("the file has no data".into());
    }
    let lines: Vec<&str> = all.iter().map(|(_, l)| *l).collect();
    let delimiter = delimiter.map(str::to_string).unwrap_or_else(|| guess_delimiter(&lines));
    // a comma is a decimal comma where the cells are separated by something else
    let decimal_comma = delimiter != "," && lines.iter().skip(1).take(6).any(|l| cells(l, &delimiter).iter().any(|c| c.contains(',') && is_number(c, true) && !is_number(c, false)));
    let first = cells(lines[0], &delimiter);
    let numeric_first = first.iter().all(|c| number(c, decimal_comma).is_some());
    let (names, data_from): (Vec<TableColumn>, usize) = if numeric_first {
        ((1..=first.len()).map(|k| TableColumn { name: format!("Column {k}"), unit: String::new() }).collect(), 0)
    } else {
        let mut seen: Vec<String> = vec![];
        let cols = first
            .iter()
            .enumerate()
            .map(|(k, c)| {
                let (mut name, unit) = split_header(c);
                if name.is_empty() {
                    name = format!("Column {}", k + 1);
                }
                while seen.contains(&name) {
                    name = format!("{name} 2");
                }
                seen.push(name.clone());
                TableColumn { name, unit }
            })
            .collect();
        (cols, 1)
    };
    let n = names.len();
    let mut rows = vec![];
    for (i, l) in all.iter().skip(data_from) {
        let c = cells(l, &delimiter);
        if c.len() != n {
            return Err(format!("line {}: {} values, the header has {n} columns", i + 1, c.len()));
        }
        let mut row = Vec::with_capacity(n);
        for (k, cell) in c.iter().enumerate() {
            row.push(number(cell, decimal_comma).ok_or_else(|| format!("line {}, column \"{}\": \"{}\" is not a number", i + 1, names[k].name, cell.trim()))?);
        }
        rows.push(row);
    }
    if rows.is_empty() {
        return Err("the file has a header but no rows".into());
    }
    Ok(Parsed { delimiter, skip: all[0].0, columns: names, rows })
}

/// A file name for a table: letters, digits, `-` and `_`, the rest becomes `_`.
pub fn file_stem(name: &str) -> String {
    let s: String = name.trim().chars().map(|c| if c.is_alphanumeric() || c == '-' || c == '_' { c } else { '_' }).collect();
    if s.is_empty() {
        "table".into()
    } else {
        s
    }
}

impl Table {
    /// A table named `name` from a parsed file.
    pub fn from_parsed(name: &str, source: &str, p: Parsed) -> Table {
        Table { name: name.into(), source: source.into(), file: PathBuf::from("tables").join(format!("{}.csv", file_stem(name))), delimiter: p.delimiter, skip: p.skip, columns: p.columns, rows: Arc::new(p.rows), extract: None }
    }

    /// An extracted table of `fields` on `parts`, at face centres, from the solution at hand.
    pub fn extracted(name: impl Into<String>, parts: Vec<String>, fields: Vec<FieldRef>) -> Table {
        Table {
            name: name.into(),
            source: String::new(),
            file: PathBuf::new(),
            delimiter: comma(),
            skip: 0,
            columns: vec![],
            rows: Arc::new(vec![]),
            extract: Some(Extract { parts, fields, at: ExtractAt::FaceCentres, run: None, step: None }),
        }
    }

    /// The extraction it is made by; None for a table read from a file.
    pub fn extraction(&self) -> Option<&Extract> {
        self.extract.as_ref()
    }

    pub fn extraction_mut(&mut self) -> Option<&mut Extract> {
        self.extract.as_mut()
    }

    /// What kind of table it is, in words: "File table" or "Extracted table".
    pub fn kind_label(&self) -> &'static str {
        if self.extract.is_some() {
            "Extracted table"
        } else {
            "File table"
        }
    }

    /// Follow a derived part (or boundary) renamed from `old` to `new`.
    pub fn rename_part(&mut self, old: &str, new: &str) {
        for p in self.extract.iter_mut().flat_map(|x| x.parts.iter_mut()) {
            if p == old {
                *p = new.to_string();
            }
        }
    }

    /// Follow a field (function) renamed from `old` to `new`.
    pub fn rename_field(&mut self, old: &str, new: &str) {
        for f in self.extract.iter_mut().flat_map(|x| x.fields.iter_mut()) {
            if f.name == old {
                f.name = new.to_string();
            }
        }
    }

    /// Whether a column reads field `name` (an extracted table's).
    pub fn reads_field(&self, name: &str) -> bool {
        self.extract.as_ref().is_some_and(|x| x.fields.iter().any(|f| f.name == name))
    }

    /// The index of column `name`, by its name (not case sensitive).
    pub fn column(&self, name: &str) -> Option<usize> {
        let n = name.trim();
        self.columns.iter().position(|c| c.name == n).or_else(|| self.columns.iter().position(|c| c.name.eq_ignore_ascii_case(n)))
    }

    /// The numbers of column `k`.
    pub fn values(&self, k: usize) -> Vec<f64> {
        self.rows.iter().map(|r| r.get(k).copied().unwrap_or(f64::NAN)).collect()
    }

    /// The table as the CSV the case folder keeps: a header of `name [unit]`, then the rows.
    pub fn to_csv(&self) -> String {
        let head: Vec<String> = self.columns.iter().map(|c| if c.unit.is_empty() { c.name.clone() } else { format!("{} [{}]", c.name, c.unit) }).collect();
        let mut s = head.join(",") + "\n";
        for r in self.rows.iter() {
            let cells: Vec<String> = r.iter().map(|v| if v.is_nan() { String::new() } else { format!("{v}") }).collect();
            s += &(cells.join(",") + "\n");
        }
        s
    }

    /// Write the copy to `<folder>/<file>`.
    pub fn write_copy(&self, folder: &Path) -> std::io::Result<()> {
        let path = folder.join(&self.file);
        if let Some(dir) = path.parent() {
            std::fs::create_dir_all(dir)?;
        }
        crate::restart::write_atomic(&path, self.to_csv().as_bytes())
    }

    /// Read the rows from the copy in `folder` (when the case opens), or from the source when
    /// there is no copy. The columns the case file gave stay (their units may be yours); a
    /// copy with other columns than the case file lists is refused by keeping the file's.
    pub fn read_copy(&mut self, folder: &Path) -> Result<(), String> {
        let path = folder.join(&self.file);
        let text = std::fs::read_to_string(&path).or_else(|e| if self.source.is_empty() { Err(e) } else { std::fs::read_to_string(&self.source) }).map_err(|e| format!("table \"{}\": {}: {e}", self.name, path.display()))?;
        let p = parse(&text, None)?;
        if p.columns.len() != self.columns.len() {
            return Err(format!("table \"{}\": {} has {} columns, the case lists {}", self.name, path.display(), p.columns.len(), self.columns.len()));
        }
        self.rows = Arc::new(p.rows);
        Ok(())
    }

    /// Take the file's rows again: `p` is the file read anew. Columns that keep their name keep the unit
    /// you gave them; the others come from the file.
    pub fn reload(&mut self, p: Parsed) {
        let old = std::mem::take(&mut self.columns);
        self.columns = p
            .columns
            .into_iter()
            .map(|mut c| {
                if let Some(o) = old.iter().find(|o| o.name == c.name).filter(|_| c.unit.is_empty()) {
                    c.unit = o.unit.clone();
                }
                c
            })
            .collect();
        self.delimiter = p.delimiter;
        self.skip = p.skip;
        self.rows = Arc::new(p.rows);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn headers_give_names_and_units() {
        assert_eq!(split_header("X [m]"), ("X".into(), "m".into()));
        assert_eq!(split_header("\"Force (N)\""), ("Force".into(), "N".into()));
        assert_eq!(split_header("Cd"), ("Cd".into(), String::new()));
        assert_eq!(split_header("[m]"), ("[m]".into(), String::new()));
    }

    #[test]
    fn a_csv_is_read_with_its_units() {
        let p = parse("# towing tank\nspeed [m/s],Drag (N)\n1.0,2.5\n2.0,9.8\n", None).unwrap();
        assert_eq!(p.delimiter, ",");
        assert_eq!(p.columns, [TableColumn { name: "speed".into(), unit: "m/s".into() }, TableColumn { name: "Drag".into(), unit: "N".into() }]);
        assert_eq!(p.rows, [[1.0, 2.5], [2.0, 9.8]]);
    }

    #[test]
    fn semicolons_with_decimal_commas_and_headerless_files_work() {
        let p = parse("t [s];F [N]\n0,5;1,5\n1,0;2,5\n", None).unwrap();
        assert_eq!((p.delimiter.as_str(), p.rows[0].clone()), (";", vec![0.5, 1.5]));
        let p = parse("1 2\n3 4\n", None).unwrap();
        assert_eq!((p.delimiter.as_str(), p.columns[1].name.as_str(), p.rows.len()), (" ", "Column 2", 2));
    }

    #[test]
    fn bad_files_say_where() {
        assert!(parse("", None).unwrap_err().contains("no data"));
        assert!(parse("a,b\n1,2\n3\n", None).unwrap_err().contains("line 3"));
        assert!(parse("a,b\n1,x\n", None).unwrap_err().contains("\"x\" is not a number"));
        assert!(parse("a,b\n", None).unwrap_err().contains("no rows"));
    }

    #[test]
    fn the_copy_round_trips_and_reload_keeps_units() {
        let p = parse("x [m],y\n1,2\n,4\n", None).unwrap();
        let mut t = Table::from_parsed("Tank data", "/x/y.csv", p);
        assert_eq!(t.file, PathBuf::from("tables/Tank_data.csv"));
        let again = parse(&t.to_csv(), None).unwrap();
        assert_eq!(again.columns, t.columns);
        assert!(again.rows[1][0].is_nan());
        t.columns[1].unit = "N".into();
        t.reload(parse("x [m],y\n1,2\n", None).unwrap());
        assert_eq!((t.columns[1].unit.as_str(), t.rows.len()), ("N", 1));
        assert_eq!(t.column("X"), Some(0));
    }

    #[test]
    fn a_file_table_reads_back_from_its_toml_without_rows_or_extraction() {
        let t = Table::from_parsed("Tank", "/data/tank.csv", parse("x [m];y\n1;2\n", None).unwrap());
        let text = toml::to_string(&t).unwrap();
        assert!(!text.contains("extract") && text.contains("delimiter = \";\""), "{text}");
        let back: Table = toml::from_str(&text).unwrap();
        assert_eq!((&back.source, &back.file, &back.columns, back.extract.is_none(), back.rows.len()), (&t.source, &t.file, &t.columns, true, 0));
        assert_eq!((t.kind_label(), back.delimiter.as_str()), ("File table", ";"));
        // a comma is the default and is not written
        let c = Table::from_parsed("C", "", parse("a,b\n1,2\n", None).unwrap());
        let ct = toml::to_string(&c).unwrap();
        assert!(!ct.contains("delimiter"), "{ct}");
        assert_eq!(toml::from_str::<Table>(&ct).unwrap().delimiter, ",");
    }

    #[test]
    fn an_extracted_table_reads_back_from_its_toml() {
        let mut t = Table::extracted("Hull values", vec!["Hull".into(), "Plane".into()], vec![FieldRef::new("Pressure"), FieldRef::component("Velocity", crate::scene::Component::X)]);
        t.extraction_mut().unwrap().run = Some(3);
        let text = toml::to_string(&t).unwrap();
        assert!(text.contains("[extract]") && !text.contains("file =") && !text.contains("delimiter"), "{text}");
        let back: Table = toml::from_str(&text).unwrap();
        assert_eq!(back, t);
        assert_eq!(t.kind_label(), "Extracted table");
        // only what is needed: the defaults come back by themselves
        let short: Table = toml::from_str("name = \"T\"\n[extract]\nparts = [\"Hull\"]\n").unwrap();
        let x = short.extraction().unwrap();
        assert_eq!(x.at, ExtractAt::FaceCentres);
        assert!(x.fields.is_empty() && x.run.is_none());
    }

    #[test]
    fn renames_follow_into_the_table() {
        let mut t = Table::extracted("T", vec!["Plane".into()], vec![FieldRef::new("Speed")]);
        t.rename_part("Plane", "Mid plane");
        t.rename_field("Speed", "Speed ratio");
        assert_eq!(t.extraction().unwrap().parts, ["Mid plane"]);
        assert!(t.reads_field("Speed ratio") && !t.reads_field("Speed"));
        // a file table has no fields to follow
        let mut f = Table::from_parsed("F", "", parse("Speed,b\n1,2\n", None).unwrap());
        f.rename_field("Speed", "Other");
        assert!(!f.reads_field("Speed") && f.columns[0].name == "Speed");
    }
}
