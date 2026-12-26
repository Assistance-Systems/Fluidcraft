//! Images (PNG) and VTK export.

use crate::solver::{is_solid, Solver};
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

/// Viridis, sampled at 10 points.
const VIRIDIS: [[u8; 3]; 10] = [
    [68, 1, 84],
    [72, 40, 120],
    [62, 73, 137],
    [49, 104, 142],
    [38, 130, 142],
    [31, 158, 137],
    [53, 183, 121],
    [110, 206, 88],
    [181, 222, 43],
    [253, 231, 37],
];

fn lerp(a: [u8; 3], b: [u8; 3], t: f32) -> [u8; 3] {
    [0, 1, 2].map(|k| (a[k] as f32 + (b[k] as f32 - a[k] as f32) * t).round() as u8)
}

/// Sequential colour map, `t` in [0, 1].
pub fn sequential(t: f32) -> [u8; 3] {
    let t = t.clamp(0.0, 1.0) * (VIRIDIS.len() - 1) as f32;
    let i = (t.floor() as usize).min(VIRIDIS.len() - 2);
    lerp(VIRIDIS[i], VIRIDIS[i + 1], t - i as f32)
}

/// Diverging blue–white–red map, `t` in [-1, 1].
pub fn diverging(t: f32) -> [u8; 3] {
    let t = t.clamp(-1.0, 1.0);
    let white = [247, 247, 247];
    if t < 0.0 {
        lerp(white, [59, 76, 192], -t)
    } else {
        lerp(white, [180, 4, 38], t)
    }
}

pub struct Image {
    pub w: usize,
    pub h: usize,
    pub rgb: Vec<u8>,
}

impl Image {
    /// Render a scalar field given in row-major order with row 0 at the *bottom*.
    pub fn from_field(w: usize, h: usize, value: impl Fn(usize, usize) -> Option<f32>, map: impl Fn(f32) -> [u8; 3], scale: usize) -> Image {
        let (iw, ih) = (w * scale, h * scale);
        let mut rgb = vec![0u8; iw * ih * 3];
        for py in 0..ih {
            for px in 0..iw {
                let (x, y) = (px / scale, h - 1 - py / scale);
                let c = match value(x, y) {
                    Some(v) => map(v),
                    None => [40, 40, 40],
                };
                rgb[(py * iw + px) * 3..(py * iw + px) * 3 + 3].copy_from_slice(&c);
            }
        }
        Image { w: iw, h: ih, rgb }
    }

    pub fn save_png(&self, path: &Path) -> io::Result<()> {
        let file = BufWriter::new(File::create(path)?);
        let mut enc = png::Encoder::new(file, self.w as u32, self.h as u32);
        enc.set_color(png::ColorType::Rgb);
        enc.set_depth(png::BitDepth::Eight);
        let mut writer = enc.write_header().map_err(io::Error::other)?;
        writer.write_image_data(&self.rgb).map_err(io::Error::other)?;
        Ok(())
    }
}

/// Velocity magnitude in the plane z = `k` (x horizontal, y vertical), normalised by `uref`.
pub fn speed_xy(s: &Solver, k: usize, uref: f32, scale: usize) -> Image {
    let g = s.grid;
    Image::from_field(
        g.nx,
        g.ny,
        |x, y| {
            let idx = g.idx(x, y, k);
            (!is_solid(s.flags[idx])).then(|| {
                let u = s.moments(idx).1;
                (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt() / (1.6 * uref)
            })
        },
        sequential,
        scale,
    )
}

/// Velocity magnitude on a plane of `w` × `h` cells read back on their own: `cells` lists
/// them row by row from the bottom (x fastest), `pops` holds their populations (Q per cell).
pub fn speed_picked(s: &Solver, w: usize, h: usize, cells: &[u32], pops: &[f32], uref: f32, scale: usize) -> Image {
    let q = s.lat.q;
    Image::from_field(
        w,
        h,
        |x, y| {
            let k = x + w * y;
            let c = cells[k] as usize;
            (!is_solid(s.flags[c])).then(|| {
                let u = s.moments_of(c, &pops[k * q..(k + 1) * q]).1;
                (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt() / (1.6 * uref)
            })
        },
        sequential,
        scale,
    )
}

/// Vorticity ω_z in the plane z = `k`, normalised by `wref`.
pub fn vorticity_xy(s: &Solver, k: usize, wref: f32, scale: usize) -> Image {
    let g = s.grid;
    let u = |x: usize, y: usize| s.moments(g.idx(x, y, k)).1;
    Image::from_field(
        g.nx,
        g.ny,
        |x, y| {
            let idx = g.idx(x, y, k);
            if is_solid(s.flags[idx]) {
                return None;
            }
            if x == 0 || y == 0 || x + 1 == g.nx || y + 1 == g.ny {
                return Some(0.0);
            }
            let w = 0.5 * (u(x + 1, y)[1] - u(x - 1, y)[1]) - 0.5 * (u(x, y + 1)[0] - u(x, y - 1)[0]);
            Some(w / wref)
        },
        diverging,
        scale,
    )
}

/// Velocity magnitude in the plane y = `j` (x horizontal, z vertical). With `mirror_z` the
/// image is reflected about z = 0 (for symmetry-plane runs) so the whole body is shown.
pub fn speed_xz(s: &Solver, j: usize, uref: f32, mirror_z: bool, scale: usize) -> Image {
    let g = s.grid;
    let h = if mirror_z { 2 * g.nz } else { g.nz };
    Image::from_field(
        g.nx,
        h,
        |x, zz| {
            let z = if mirror_z { if zz < g.nz { g.nz - 1 - zz } else { zz - g.nz } } else { zz };
            let idx = g.idx(x, j, z);
            (!is_solid(s.flags[idx])).then(|| {
                let u = s.moments(idx).1;
                (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt() / (1.6 * uref)
            })
        },
        sequential,
        scale,
    )
}

/// Legacy-VTK structured points (binary): density, velocity (scaled by `u_scale`), solid mask.
pub fn write_vtk(s: &Solver, path: &Path, u_scale: f64) -> io::Result<()> {
    let g = s.grid;
    let (rho, u) = s.fields();
    let mut w = BufWriter::new(File::create(path)?);
    write!(
        w,
        "# vtk DataFile Version 3.0\nfluidcraft\nBINARY\nDATASET STRUCTURED_POINTS\nDIMENSIONS {} {} {}\nORIGIN {} {} {}\nSPACING {} {} {}\nPOINT_DATA {}\n",
        g.nx, g.ny, g.nz, g.origin[0], g.origin[1], g.origin[2], g.dx, g.dx, g.dx, g.n()
    )?;
    writeln!(w, "SCALARS density float 1\nLOOKUP_TABLE default")?;
    for r in &rho {
        w.write_all(&r.to_be_bytes())?;
    }
    writeln!(w, "\nVECTORS velocity float")?;
    for v in &u {
        for c in v {
            w.write_all(&((*c as f64 * u_scale) as f32).to_be_bytes())?;
        }
    }
    writeln!(w, "\nSCALARS solid unsigned_char 1\nLOOKUP_TABLE default")?;
    for f in &s.flags {
        w.write_all(&[is_solid(*f) as u8])?;
    }
    writeln!(w)?;
    Ok(())
}
