//! OpenFOAM `polyMesh` directories (ASCII): `points`, `faces`, `owner`, `neighbour`, `boundary`.
//!
//! The format is plain text and documented by the OpenFOAM project; this is an independent
//! reader and writer. FluidCraft uses the same face-based conventions, so no reordering is needed.

use crate::geom::V3;
use crate::{MeshError, Patch, PatchKind, PolyMesh};
use std::fs;
use std::io::Write;
use std::path::Path;

/// Read `<dir>/points`, `faces`, `owner`, `neighbour` and `boundary` (dir is usually
/// `constant/polyMesh`). Gzipped and binary files are not supported. What a file says about
/// itself (how long its lists are) is not taken on trust: a damaged one ends in an error that
/// names the file.
pub fn read(dir: &Path) -> Result<PolyMesh, MeshError> {
    fn load<T>(dir: &Path, name: &str, parse: impl FnOnce(&mut Cursor) -> Result<T, MeshError>) -> Result<T, MeshError> {
        let p = dir.join(name);
        let text = fs::read_to_string(&p).map_err(|e| MeshError::Io(format!("{}: {e}", p.display())))?;
        let t = skip_header(tokenize(&text));
        parse(&mut Cursor { t: &t, i: 0 }).map_err(|e| match e {
            MeshError::Parse(why) => MeshError::Parse(format!("{}: {why}", p.display())),
            e => e,
        })
    }
    let points = load(dir, "points", parse_points)?;
    let faces = load(dir, "faces", parse_faces)?;
    let owner = load(dir, "owner", |c| parse_labels(c, faces.len()))?;
    let neighbour = load(dir, "neighbour", |c| parse_labels(c, faces.len()))?;
    let patches = load(dir, "boundary", parse_boundary)?;
    PolyMesh::new(points, faces, owner, neighbour, patches)
}

/// The entry of a patch that has the name FluidCraft calls it by, where that is no word. OpenFOAM passes over it.
const NAME: &str = "fluidcraftName";

/// `name` as one word: a blank, a slash, a bracket or a quote in it becomes `_`.
fn word(name: &str) -> String {
    name.chars().map(|c| if c.is_alphanumeric() || "_-.:+".contains(c) { c } else { '_' }).collect()
}

/// The names that `names` get in an OpenFOAM file, where a name is one [`word`]: a number tells it from another that is
/// the same then.
pub fn words<'a>(names: impl IntoIterator<Item = &'a str> + Clone) -> Vec<String> {
    // (a name that is a word already keeps it)
    let mut taken: Vec<String> = names.clone().into_iter().filter(|n| word(n) == **n).map(str::to_string).collect();
    names
        .into_iter()
        .map(|n| {
            let w = word(n);
            if w == n {
                return w;
            }
            let free = (1..).map(|i| if i == 1 { w.clone() } else { format!("{w}_{i}") }).find(|x| !taken.contains(x)).unwrap();
            taken.push(free.clone());
            free
        })
        .collect()
}

/// Whether `w` is what [`words`] makes of `name`, and not a name somebody gave the patch in the file.
fn is_word_of(w: &str, name: &str) -> bool {
    let number = |rest: &str| rest.strip_prefix('_').is_some_and(|n| n.parse::<u32>().is_ok());
    w.strip_prefix(word(name).as_str()).is_some_and(|rest| rest.is_empty() || number(rest))
}

/// Write the mesh as an OpenFOAM `polyMesh` directory, its patches by their [`words`]. [`read`] gives them the names they have
/// here again.
pub fn write(dir: &Path, m: &PolyMesh) -> Result<(), MeshError> {
    fs::create_dir_all(dir)?;
    let header = |class: &str, object: &str, note: Option<String>| {
        let note = note.map(|n| format!("    note        \"{n}\";\n")).unwrap_or_default();
        format!(
            "FoamFile\n{{\n    version     2.0;\n    format      ascii;\n    class       {class};\n{note}    location    \"constant/polyMesh\";\n    object      {object};\n}}\n\n"
        )
    };
    let mut s = header("vectorField", "points", None);
    s += &format!("{}\n(\n", m.n_points());
    for p in m.points() {
        s += &format!("({} {} {})\n", p[0], p[1], p[2]);
    }
    s += ")\n";
    fs::write(dir.join("points"), s)?;

    let mut s = header("faceList", "faces", None);
    s += &format!("{}\n(\n", m.n_faces());
    for f in m.faces() {
        let pts: Vec<String> = f.iter().map(|p| p.to_string()).collect();
        s += &format!("{}({})\n", f.len(), pts.join(" "));
    }
    s += ")\n";
    fs::write(dir.join("faces"), s)?;

    let note = Some(format!(
        "nPoints:{}  nCells:{}  nFaces:{}  nInternalFaces:{}",
        m.n_points(),
        m.n_cells(),
        m.n_faces(),
        m.n_internal_faces()
    ));
    for (name, list) in [("owner", m.owner()), ("neighbour", m.neighbour())] {
        let mut s = header("labelList", name, note.clone());
        s += &format!("{}\n(\n", list.len());
        for x in list {
            s += &format!("{x}\n");
        }
        s += ")\n";
        fs::write(dir.join(name), s)?;
    }

    let mut s = header("polyBoundaryMesh", "boundary", None);
    s += &format!("{}\n(\n", m.patches().len());
    for (p, name) in m.patches().iter().zip(words(m.patches().iter().map(|p| p.name.as_str()))) {
        let in_groups = match p.kind {
            PatchKind::Wall => "        inGroups        List<word> 1(wall);\n",
            _ => "",
        };
        let ours = if name == p.name || p.name.contains(['"', '\\', '\n']) { String::new() } else { format!("        {NAME}  \"{}\";\n", p.name) };
        s += &format!(
            "    {name}\n    {{\n        type            {};\n{}{ours}        nFaces          {};\n        startFace       {};\n    }}\n",
            p.kind.foam_name(),
            in_groups,
            p.len,
            p.start
        );
    }
    s += ")\n";
    fs::write(dir.join("boundary"), s)?;
    let mut f = fs::File::create(dir.join("README.fluidcraft"))?;
    writeln!(f, "Written by FluidCraft (fluidcraft-mesh).")?;
    Ok(())
}

#[derive(Clone, Debug, PartialEq)]
enum Tok {
    Word(String),
    Open,
    Close,
    OpenBrace,
    CloseBrace,
    Semi,
}

fn tokenize(text: &str) -> Vec<Tok> {
    let b = text.as_bytes();
    let mut out = Vec::new();
    let mut i = 0;
    while i < b.len() {
        let c = b[i];
        if c.is_ascii_whitespace() {
            i += 1;
        } else if c == b'/' && b.get(i + 1) == Some(&b'/') {
            while i < b.len() && b[i] != b'\n' {
                i += 1;
            }
        } else if c == b'/' && b.get(i + 1) == Some(&b'*') {
            i += 2;
            while i + 1 < b.len() && !(b[i] == b'*' && b[i + 1] == b'/') {
                i += 1;
            }
            i += 2;
        } else if c == b'"' {
            let s = i + 1;
            i += 1;
            while i < b.len() && b[i] != b'"' {
                i += 1;
            }
            out.push(Tok::Word(text[s..i.min(b.len())].to_string()));
            i += 1;
        } else {
            match c {
                b'(' => out.push(Tok::Open),
                b')' => out.push(Tok::Close),
                b'{' => out.push(Tok::OpenBrace),
                b'}' => out.push(Tok::CloseBrace),
                b';' => out.push(Tok::Semi),
                _ => {
                    let s = i;
                    while i < b.len() && !b[i].is_ascii_whitespace() && !b"(){};".contains(&b[i]) {
                        i += 1;
                    }
                    out.push(Tok::Word(text[s..i].to_string()));
                    continue;
                }
            }
            i += 1;
        }
    }
    out
}

/// Drop the `FoamFile { … }` header.
fn skip_header(t: Vec<Tok>) -> Vec<Tok> {
    if t.first() == Some(&Tok::Word("FoamFile".into())) {
        if let Some(end) = t.iter().position(|x| *x == Tok::CloseBrace) {
            return t[end + 1..].to_vec();
        }
    }
    t
}

struct Cursor<'a> {
    t: &'a [Tok],
    i: usize,
}

impl<'a> Cursor<'a> {
    fn next(&mut self) -> Result<&'a Tok, MeshError> {
        let t = self
            .t
            .get(self.i)
            .ok_or_else(|| MeshError::Parse("the file ends inside a list, so it is cut short".into()))?;
        self.i += 1;
        Ok(t)
    }
    fn expect(&mut self, want: Tok) -> Result<(), MeshError> {
        let t = self.next()?;
        if *t == want {
            Ok(())
        } else {
            Err(MeshError::Parse(format!("expected {want:?}, found {t:?}")))
        }
    }
    fn word(&mut self) -> Result<&'a str, MeshError> {
        match self.next()? {
            Tok::Word(w) => Ok(w),
            t => Err(MeshError::Parse(format!("expected a word, found {t:?}"))),
        }
    }
    fn usize(&mut self) -> Result<usize, MeshError> {
        let w = self.word()?;
        w.parse()
            .map_err(|_| MeshError::Parse(format!("expected an integer, found {w}")))
    }
    fn f64(&mut self) -> Result<f64, MeshError> {
        let w = self.word()?;
        w.parse()
            .ok()
            .filter(|x: &f64| x.is_finite())
            .ok_or_else(|| MeshError::Parse(format!("expected a number, found {w}")))
    }
    /// The number of entries of a list whose entries follow, each of at least one word.
    fn list_len(&mut self) -> Result<usize, MeshError> {
        let n = self.usize()?;
        if n > self.t.len() - self.i {
            return Err(MeshError::Parse(format!("a list says it has {n} entries, more than the file has room for")));
        }
        Ok(n)
    }
}

fn parse_points(c: &mut Cursor) -> Result<Vec<V3>, MeshError> {
    let n = c.list_len()?;
    c.expect(Tok::Open)?;
    let mut v = Vec::with_capacity(n);
    for _ in 0..n {
        c.expect(Tok::Open)?;
        let p = [c.f64()?, c.f64()?, c.f64()?];
        c.expect(Tok::Close)?;
        v.push(p);
    }
    c.expect(Tok::Close)?;
    Ok(v)
}

fn parse_faces(c: &mut Cursor) -> Result<Vec<Vec<usize>>, MeshError> {
    let n = c.list_len()?;
    c.expect(Tok::Open)?;
    let mut v = Vec::with_capacity(n);
    for _ in 0..n {
        let k = c.list_len()?;
        c.expect(Tok::Open)?;
        let mut f = Vec::with_capacity(k);
        for _ in 0..k {
            f.push(c.usize()?);
        }
        c.expect(Tok::Close)?;
        v.push(f);
    }
    c.expect(Tok::Close)?;
    Ok(v)
}

/// The cells of the faces: `N ( … )`, or `N{x}` when they are all the same. There are at most
/// `faces` of them.
fn parse_labels(c: &mut Cursor, faces: usize) -> Result<Vec<usize>, MeshError> {
    let n = c.usize()?;
    if n > faces {
        return Err(MeshError::Parse(format!("the list says it has {n} entries, but the mesh has {faces} faces")));
    }
    match c.next()? {
        Tok::Open => {
            let mut v = Vec::with_capacity(n);
            for _ in 0..n {
                v.push(c.usize()?);
            }
            c.expect(Tok::Close)?;
            Ok(v)
        }
        Tok::OpenBrace => {
            let x = c.usize()?;
            c.expect(Tok::CloseBrace)?;
            Ok(vec![x; n])
        }
        t => Err(MeshError::Parse(format!("expected a list, found {t:?}"))),
    }
}

fn parse_boundary(c: &mut Cursor) -> Result<Vec<Patch>, MeshError> {
    let n = c.list_len()?;
    c.expect(Tok::Open)?;
    let mut patches: Vec<Patch> = Vec::with_capacity(n);
    let mut ours: Vec<Option<String>> = Vec::with_capacity(n);
    for _ in 0..n {
        let name = c.word()?.to_string();
        c.expect(Tok::OpenBrace)?;
        let (mut kind, mut start, mut len, mut own) = (PatchKind::Patch, None, None, None);
        loop {
            match c.next()? {
                Tok::CloseBrace => break,
                Tok::Word(key) => {
                    // Collect the entry's value tokens up to ';'.
                    let mut val: Vec<&Tok> = Vec::new();
                    loop {
                        let t = c.next()?;
                        if *t == Tok::Semi {
                            break;
                        }
                        val.push(t);
                    }
                    let first = match val.first() {
                        Some(Tok::Word(w)) => w.as_str(),
                        _ => "",
                    };
                    match key.as_str() {
                        "type" => kind = PatchKind::from_foam(first),
                        "nFaces" => len = first.parse().ok(),
                        "startFace" => start = first.parse().ok(),
                        NAME if is_word_of(&name, first) => own = Some(first.to_string()),
                        _ => {}
                    }
                }
                t => return Err(MeshError::Parse(format!("unexpected {t:?} in patch {name}"))),
            }
        }
        let (Some(start), Some(len)) = (start, len) else {
            return Err(MeshError::Parse(format!("patch {name} lacks nFaces or startFace")));
        };
        patches.push(Patch { name, kind, start, len });
        ours.push(own);
    }
    // (none where a patch was split in the file, and two have the name now)
    let once = |n: &String| ours.iter().flatten().filter(|x| *x == n).count() == 1 && !patches.iter().any(|p| p.name == *n);
    let named: Vec<Option<String>> = ours.iter().map(|n| n.clone().filter(once)).collect();
    for (p, n) in patches.iter_mut().zip(named) {
        if let Some(n) = n {
            p.name = n;
        }
    }
    Ok(patches)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One tetrahedron, as the five files of a polyMesh folder.
    const FILES: [(&str, &str); 5] = [
        ("points", "4\n(\n(0 0 0)\n(1 0 0)\n(0 1 0)\n(0 0 1)\n)\n"),
        ("faces", "4\n(\n3(0 2 1)\n3(0 1 3)\n3(0 3 2)\n3(1 2 3)\n)\n"),
        ("owner", "4{0}\n"),
        ("neighbour", "0\n(\n)\n"),
        ("boundary", "1\n(\n    skin { type wall; nFaces 4; startFace 0; }\n)\n"),
    ];

    /// Lists that are longer than their file, cut short or name cells that cannot be there are
    /// refused, and the message names the file; nothing crashes or takes memory for them.
    #[test]
    fn damaged_folders_are_refused_with_the_file() {
        let d = std::env::temp_dir().join(format!("fluidcraft-foam-damaged-{}", std::process::id()));
        let write = |file: &str, from: &str, to: &str| {
            fs::create_dir_all(&d).unwrap();
            for (name, text) in FILES {
                assert!(name != file || text.contains(from), "{from:?}");
                fs::write(d.join(name), if name == file { text.replacen(from, to, 1) } else { text.into() }).unwrap();
            }
        };
        write("", "", "");
        assert_eq!(read(&d).unwrap().n_cells(), 1);
        for (file, from, to, says) in [
            ("points", "4\n", "18446744073709551615\n", "18446744073709551615 entries, more than the file has room for"),
            ("points", "(1 0 0)", "(1 0 nan)", "expected a number, found nan"),
            ("points", "(1 0 0)", "(1 0)", "expected a word"),
            ("points", "(0 0 1)\n)\n", "(0 0", "cut short"),
            ("faces", "4\n", "4000000000\n", "4000000000 entries"),
            ("faces", "3(1 2 3)", "9000000000000000000(1 2 3)", "9000000000000000000 entries"),
            ("faces", "3(1 2 3)", "3(1 2 7)", "uses point 7"),
            ("owner", "4{0}", "18446744073709551615{0}", "but the mesh has 4 faces"),
            ("owner", "4{0}", "4(0 0 0 4294967295)", "cell 4294967295"),
            ("owner", "4{0}", "4(0 0 0 18446744073709551615)", "cell 18446744073709551615"),
            ("boundary", "1\n", "9999999999999\n", "9999999999999 entries"),
            ("boundary", "nFaces 4", "nFaces 18446744073709551615", "patches cover faces up to 18446744073709551615, but there are 4 faces"),
        ] {
            write(file, from, to);
            let e = read(&d).expect_err(says).to_string();
            assert!(e.contains(says), "{e}\nshould say: {says}");
            assert!(e.starts_with("invalid mesh") || e.contains(&d.join(file).display().to_string()), "{e}");
        }
        fs::remove_dir_all(&d).ok();
    }
}
