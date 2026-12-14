//! VTK XML unstructured-grid output (`.vtu`) for ParaView.
//!
//! Every cell is written as a VTK polyhedron (type 42), so any cell shape works the same way.

use crate::geom::V3;
use crate::PolyMesh;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// A cell field to write alongside the mesh.
pub enum CellField<'a> {
    Scalar(&'a str, &'a [f64]),
    Vector(&'a str, &'a [V3]),
}

pub fn write_vtu(path: &Path, m: &PolyMesh, fields: &[CellField]) -> std::io::Result<()> {
    let mut w = BufWriter::new(File::create(path)?);
    let nc = m.n_cells();
    writeln!(w, "<?xml version=\"1.0\"?>")?;
    writeln!(
        w,
        "<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"LittleEndian\" header_type=\"UInt64\">"
    )?;
    writeln!(w, "<UnstructuredGrid>")?;
    writeln!(
        w,
        "<Piece NumberOfPoints=\"{}\" NumberOfCells=\"{}\">",
        m.n_points(),
        nc
    )?;

    writeln!(
        w,
        "<Points>\n<DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">"
    )?;
    for p in m.points() {
        writeln!(w, "{} {} {}", p[0], p[1], p[2])?;
    }
    writeln!(w, "</DataArray>\n</Points>")?;

    writeln!(w, "<Cells>")?;
    writeln!(w, "<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">")?;
    let mut offsets = Vec::with_capacity(nc);
    let mut total = 0usize;
    for c in 0..nc {
        let pts = m.cell_points(c);
        total += pts.len();
        offsets.push(total);
        write_list(&mut w, &pts)?;
    }
    writeln!(w, "</DataArray>")?;
    writeln!(w, "<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">")?;
    write_list(&mut w, &offsets)?;
    writeln!(w, "</DataArray>")?;
    writeln!(w, "<DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">")?;
    for c in 0..nc {
        write!(w, "42{}", if c % 32 == 31 { "\n" } else { " " })?;
    }
    writeln!(w, "\n</DataArray>")?;
    writeln!(w, "<DataArray type=\"Int64\" Name=\"faces\" format=\"ascii\">")?;
    let mut face_offsets = Vec::with_capacity(nc);
    let mut total = 0usize;
    for c in 0..nc {
        let faces = m.cell_faces(c);
        let mut stream = vec![faces.len()];
        for &f in faces {
            let pts = m.face(f);
            stream.push(pts.len());
            // VTK wants every face pointing out of the cell.
            if m.owner()[f] == c {
                stream.extend_from_slice(pts);
            } else {
                stream.extend(pts.iter().rev());
            }
        }
        total += stream.len();
        face_offsets.push(total);
        write_list(&mut w, &stream)?;
    }
    writeln!(w, "</DataArray>")?;
    writeln!(w, "<DataArray type=\"Int64\" Name=\"faceoffsets\" format=\"ascii\">")?;
    write_list(&mut w, &face_offsets)?;
    writeln!(w, "</DataArray>")?;
    writeln!(w, "</Cells>")?;

    writeln!(w, "<CellData>")?;
    for field in fields {
        match field {
            CellField::Scalar(name, v) => {
                assert_eq!(v.len(), nc, "field {name} has the wrong length");
                writeln!(w, "<DataArray type=\"Float64\" Name=\"{name}\" format=\"ascii\">")?;
                for x in v.iter() {
                    writeln!(w, "{x}")?;
                }
            }
            CellField::Vector(name, v) => {
                assert_eq!(v.len(), nc, "field {name} has the wrong length");
                writeln!(
                    w,
                    "<DataArray type=\"Float64\" Name=\"{name}\" NumberOfComponents=\"3\" format=\"ascii\">"
                )?;
                for x in v.iter() {
                    writeln!(w, "{} {} {}", x[0], x[1], x[2])?;
                }
            }
        }
        writeln!(w, "</DataArray>")?;
    }
    writeln!(w, "</CellData>")?;
    writeln!(w, "</Piece>\n</UnstructuredGrid>\n</VTKFile>")?;
    w.flush()
}

fn write_list(w: &mut impl Write, v: &[usize]) -> std::io::Result<()> {
    for (i, x) in v.iter().enumerate() {
        if i > 0 {
            write!(w, " ")?;
        }
        write!(w, "{x}")?;
    }
    writeln!(w)
}

// ---------------------------------------------------------------- reading

/// A cell array read from a `.vtu` file: its name, values per cell and the values, cell after
/// cell.
#[derive(Clone, Debug, PartialEq)]
pub struct VtuArray {
    pub name: String,
    pub components: usize,
    pub values: Vec<f64>,
}

/// What [`read_vtu`] gives: the points, every cell as its faces (point lists) and the cell
/// arrays.
#[derive(Clone, Debug, Default)]
pub struct Vtu {
    pub points: Vec<V3>,
    pub cells: Vec<Vec<Vec<usize>>>,
    pub cell_data: Vec<VtuArray>,
}

/// Read a VTK XML unstructured grid in ASCII format, as [`write_vtu`] writes it (ParaView's
/// ASCII files of polyhedra, hexahedra, tetrahedra, wedges and pyramids read too). With
/// `cells` false the cells are not read, only the points and the cell arrays (a later time
/// step of a mesh already known).
pub fn read_vtu(path: &Path, cells: bool) -> Result<Vtu, crate::MeshError> {
    let bytes = std::fs::read(path).map_err(|e| crate::MeshError::Io(format!("{}: {e}", path.display())))?;
    let text = std::str::from_utf8(&bytes).map_err(|_| parse("the file is not text: only ASCII .vtu files can be read"))?;
    parse_vtu(text, cells)
}

fn parse(m: &str) -> crate::MeshError {
    crate::MeshError::Parse(m.to_string())
}

/// One `<DataArray …>…</DataArray>`: its attributes and the text of its values.
struct ArrayText<'a> {
    name: String,
    components: usize,
    at: usize,
    body: &'a str,
}

fn attr(tag: &str, key: &str) -> Option<String> {
    let k = format!(" {key}=\"");
    let i = tag.find(&k)? + k.len();
    let j = tag[i..].find('"')? + i;
    Some(tag[i..j].to_string())
}

fn arrays(text: &str) -> Result<Vec<ArrayText<'_>>, crate::MeshError> {
    let mut out = vec![];
    let mut p = 0;
    while let Some(i) = text[p..].find("<DataArray") {
        let start = p + i;
        let close = text[start..].find('>').ok_or_else(|| parse("a DataArray tag is not closed"))? + start;
        let tag = &text[start..close];
        if attr(tag, "format").is_some_and(|f| f != "ascii") {
            return Err(parse("the file has binary or appended data: only ASCII .vtu files can be read (save as ASCII in ParaView)"));
        }
        let end = text[close..].find("</DataArray>").ok_or_else(|| parse("a DataArray is not closed"))? + close;
        out.push(ArrayText {
            name: attr(tag, "Name").unwrap_or_default(),
            components: attr(tag, "NumberOfComponents").and_then(|n| n.parse().ok()).unwrap_or(1),
            at: start,
            body: &text[close + 1..end],
        });
        p = end;
    }
    Ok(out)
}

fn floats(s: &str) -> Result<Vec<f64>, crate::MeshError> {
    s.split_ascii_whitespace().map(|x| x.parse::<f64>().map_err(|_| parse(&format!("\"{x}\" is not a number")))).collect()
}

fn ints(s: &str) -> Result<Vec<usize>, crate::MeshError> {
    s.split_ascii_whitespace().map(|x| x.parse::<usize>().map_err(|_| parse(&format!("\"{x}\" is not a whole number")))).collect()
}

/// The faces of the standard VTK cells, by the cell's local point numbers.
fn standard_faces(kind: usize) -> Option<&'static [&'static [usize]]> {
    Some(match kind {
        10 => &[&[0, 2, 1], &[0, 1, 3], &[1, 2, 3], &[0, 3, 2]],
        12 => &[&[0, 3, 2, 1], &[4, 5, 6, 7], &[0, 1, 5, 4], &[1, 2, 6, 5], &[2, 3, 7, 6], &[3, 0, 4, 7]],
        13 => &[&[0, 1, 2], &[3, 5, 4], &[0, 3, 4, 1], &[1, 4, 5, 2], &[2, 5, 3, 0]],
        14 => &[&[0, 3, 2, 1], &[0, 1, 4], &[1, 2, 4], &[2, 3, 4], &[3, 0, 4]],
        _ => return None,
    })
}

fn parse_vtu(text: &str, want_cells: bool) -> Result<Vtu, crate::MeshError> {
    if !text.contains("type=\"UnstructuredGrid\"") {
        return Err(parse("not a VTK unstructured grid (.vtu)"));
    }
    let section = |tag: &str| text.find(tag);
    let (points_at, cells_at, data_at) = (section("<Points>"), section("<Cells>"), section("<CellData"));
    let data_end = section("</CellData>");
    let all = arrays(text)?;
    let in_section = |a: &ArrayText, from: Option<usize>, to: Option<usize>| from.is_some_and(|f| a.at > f) && to.is_none_or(|t| a.at < t);
    let mut v = Vtu::default();
    let pts = all.iter().find(|a| in_section(a, points_at, cells_at.or(data_at))).ok_or_else(|| parse("no points"))?;
    let xyz = floats(pts.body)?;
    v.points = xyz.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect();
    if want_cells {
        let named = |n: &str| all.iter().find(|a| a.name == n && in_section(a, cells_at, data_at.or(Some(text.len()))));
        let conn = ints(named("connectivity").ok_or_else(|| parse("no cell connectivity"))?.body)?;
        let offsets = ints(named("offsets").ok_or_else(|| parse("no cell offsets"))?.body)?;
        let types = ints(named("types").ok_or_else(|| parse("no cell types"))?.body)?;
        if types.len() != offsets.len() {
            return Err(parse("the cell types and offsets disagree"));
        }
        let faces = named("faces").map(|a| ints(a.body)).transpose()?;
        let face_offsets = named("faceoffsets").map(|a| ints(a.body)).transpose()?;
        v.cells.reserve(types.len());
        let mut start = 0;
        for (c, (&kind, &end)) in types.iter().zip(&offsets).enumerate() {
            let local = conn.get(start..end).ok_or_else(|| parse("the cell offsets run past the connectivity"))?;
            let cell: Vec<Vec<usize>> = if kind == 42 {
                let (f, fo) = faces.as_ref().zip(face_offsets.as_ref()).ok_or_else(|| parse("polyhedra without faces"))?;
                let to = *fo.get(c).ok_or_else(|| parse("too few face offsets"))?;
                let from = if c == 0 { 0 } else { fo[c - 1] };
                let s = f.get(from..to).ok_or_else(|| parse("the face offsets run past the faces"))?;
                let mut out = Vec::with_capacity(s.first().copied().unwrap_or(0));
                let mut k = 1;
                for _ in 0..s.first().copied().unwrap_or(0) {
                    let n = *s.get(k).ok_or_else(|| parse("a polyhedron's faces are cut short"))?;
                    out.push(s.get(k + 1..k + 1 + n).ok_or_else(|| parse("a polyhedron's faces are cut short"))?.to_vec());
                    k += 1 + n;
                }
                out
            } else {
                let table = standard_faces(kind).ok_or_else(|| parse(&format!("cell {c} is of VTK type {kind}, which cannot be read (only 3D cells)")))?;
                table.iter().map(|f| f.iter().map(|&i| local[i]).collect()).collect()
            };
            v.cells.push(cell);
            start = end;
        }
    }
    for a in all.iter().filter(|a| in_section(a, data_at, data_end)) {
        v.cell_data.push(VtuArray { name: a.name.clone(), components: a.components.max(1), values: floats(a.body)? });
    }
    Ok(v)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::block::BlockMesh;

    #[test]
    fn a_written_mesh_reads_back_with_its_fields() {
        let m = BlockMesh::new([3, 2, 2], [0.0; 3], [3.0, 2.0, 2.0]).build().unwrap();
        let n = m.n_cells();
        let p: Vec<f64> = (0..n).map(|c| c as f64 * 0.5).collect();
        let u: Vec<V3> = (0..n).map(|c| [c as f64, 1.0, -2.5e-3]).collect();
        let path = std::env::temp_dir().join(format!("fluidcraft-vtu-read-{}.vtu", std::process::id()));
        write_vtu(&path, &m, &[CellField::Scalar("p", &p), CellField::Vector("U", &u)]).unwrap();
        let v = read_vtu(&path, true).unwrap();
        assert_eq!(v.points, m.points());
        assert_eq!(v.cells.len(), n);
        for c in 0..n {
            let mut a: Vec<usize> = v.cells[c].iter().flatten().copied().collect();
            a.sort_unstable();
            a.dedup();
            assert_eq!(a, m.cell_points(c), "cell {c}");
        }
        assert_eq!(v.cell_data.len(), 2);
        assert_eq!((v.cell_data[0].name.as_str(), v.cell_data[0].components), ("p", 1));
        assert_eq!(v.cell_data[0].values, p);
        assert_eq!(v.cell_data[1].components, 3);
        assert_eq!(v.cell_data[1].values[3..6], [1.0, 1.0, -2.5e-3]);
        let fields_only = read_vtu(&path, false).unwrap();
        assert!(fields_only.cells.is_empty() && fields_only.points == v.points);
        assert_eq!(fields_only.cell_data[1].values, v.cell_data[1].values);
        std::fs::remove_file(&path).unwrap();
        assert!(parse_vtu("<VTKFile type=\"ImageData\">", true).is_err());
    }

    #[test]
    fn standard_cells_read_as_faces() {
        let text = "<VTKFile type=\"UnstructuredGrid\"><UnstructuredGrid><Piece><Points><DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">0 0 0 1 0 0 0 1 0 0 0 1</DataArray></Points><Cells><DataArray Name=\"connectivity\" format=\"ascii\">0 1 2 3</DataArray><DataArray Name=\"offsets\" format=\"ascii\">4</DataArray><DataArray Name=\"types\" format=\"ascii\">10</DataArray></Cells><CellData><DataArray Name=\"T\" format=\"ascii\">300</DataArray></CellData></Piece></UnstructuredGrid></VTKFile>";
        let v = parse_vtu(text, true).unwrap();
        assert_eq!(v.cells, vec![vec![vec![0, 2, 1], vec![0, 1, 3], vec![1, 2, 3], vec![0, 3, 2]]]);
        assert_eq!(v.cell_data[0].values, vec![300.0]);
        assert!(parse_vtu(&text.replace("format=\"ascii\">300", "format=\"binary\">300"), true).is_err());
    }
}
