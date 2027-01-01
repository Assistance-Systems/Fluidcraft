// SPDX-License-Identifier: AGPL-3.0-or-later
//! Tests of the rasteriser: coverage, depth, lines on surfaces, colours from scales, colour bars
//! and the PNG it writes.

use super::*;
use crate::camera::DEFAULT_FOV_Y;
use crate::font;
use crate::prim::Scale;
use crate::transform;
use fluidcraft_case::scene::Colormap;

/// Looking down −z at the origin, x right and y up; 2 m tall.
fn ortho() -> Camera {
    Camera { eye: [0.0, 0.0, 10.0], target: [0.0; 3], up: [0.0, 1.0, 0.0], fov_y: 0.0, ortho_height: 2.0 }
}

/// A plain picture: no overlays, no supersampling.
fn plain(w: u32, h: u32) -> RenderOptions {
    RenderOptions { width: w, height: h, colour_bars: false, axes: false, supersample: 1, ..RenderOptions::default() }
}

fn surface(positions: Vec<[f32; 3]>, indices: Vec<u32>, color: [f32; 4]) -> TriSurface {
    TriSurface { positions, indices, color, ..TriSurface::default() }
}

/// A square from (x0, y0) to (x1, y1) at height z, as two triangles.
fn square(x0: f32, y0: f32, x1: f32, y1: f32, z: f32, color: [f32; 4]) -> TriSurface {
    surface(vec![[x0, y0, z], [x1, y0, z], [x1, y1, z], [x0, y1, z]], vec![0, 1, 2, 0, 2, 3], color)
}

fn scale(levels: u32) -> Scale {
    Scale {
        title: "Pressure".into(),
        unit: "Pa".into(),
        map: Colormap::BlueRed,
        min: 0.0,
        max: 1.0,
        levels,
        log: false,
        reversed: false,
        labels: 0,
        hidden: false,
        ..Default::default()
    }
}

fn drawing(prims: Vec<Primitive>) -> Drawing {
    let mut d = Drawing { primitives: prims, ..Drawing::default() };
    d.fit_bounds();
    d
}

const WHITE: [u8; 4] = [255, 255, 255, 255];
const RED: [f32; 4] = [1.0, 0.0, 0.0, 1.0];
const BLUE: [f32; 4] = [0.0, 0.0, 1.0, 1.0];

#[test]
fn a_triangle_covers_the_pixels_inside_it_and_shared_edges_once() {
    // corners at pixels (25, 75), (75, 75) and (25, 25): the diagonal runs through pixel
    // centres, which the fill rule gives to only one side
    let t = surface(vec![[-0.5, -0.5, 0.0], [0.5, -0.5, 0.0], [-0.5, 0.5, 0.0]], vec![0, 1, 2], RED);
    let img = render(&drawing(vec![Primitive::Triangles(t)]), &ortho(), &plain(100, 100));
    assert_eq!((img.width, img.height, img.rgba.len()), (100, 100, 40_000));
    let red = [255, 0, 0, 255];
    let covered = (0..100).flat_map(|y| (0..100).map(move |x| (x, y))).filter(|&(x, y)| img.pixel(x, y) == red).count();
    assert_eq!(covered, 1225);
    assert_eq!(img.pixel(30, 70), red);
    assert_eq!(img.pixel(70, 30), WHITE);
    assert_eq!(img.pixel(50, 50), WHITE, "on the diagonal, which belongs to the other side");
    assert_eq!(img.pixel(50, 51), red);
    assert_eq!(img.pixel(24, 50), WHITE);
    assert_eq!(img.pixel(50, 75), WHITE);
    // a half-transparent square of two triangles: every pixel blended exactly once
    let sq = square(-0.5, -0.5, 0.5, 0.5, 0.0, [0.0, 0.0, 0.0, 0.5]);
    let img = render(&drawing(vec![Primitive::Triangles(sq)]), &ortho(), &plain(100, 100));
    let mut shades: Vec<[u8; 4]> = (25..75).flat_map(|y| (25..75).map(move |x| (x, y))).map(|(x, y)| img.pixel(x, y)).collect();
    shades.dedup();
    assert_eq!(shades, vec![[128, 128, 128, 255]]);
}

#[test]
fn a_flat_cut_seen_face_on_keeps_every_triangle() {
    // a section plane seen face on, its points a hair off the plane after round-off (as cell
    // centres on it come out): near and far once collapsed onto the plane and clipped cells away
    let (n, h) = (40, 0.25f32);
    let mut positions = vec![];
    let mut indices = vec![];
    for j in 0..n {
        for i in 0..n {
            let (x, y) = (-5.0 + h * i as f32, -5.0 + h * j as f32);
            let k = positions.len() as u32;
            // the cell's centre a hair off the plane, its corners on it
            let off = if (i + j) % 3 == 0 { -7.7e-19 } else { 4e-11 };
            positions.extend([[x, y, 0.0], [x + h, y, 0.0], [x + h, y + h, 0.0], [x, y + h, 0.0], [x + 0.5 * h, y + 0.5 * h, off]]);
            indices.extend([k, k + 1, k + 4, k + 1, k + 2, k + 4, k + 2, k + 3, k + 4, k + 3, k, k + 4]);
        }
    }
    let d = drawing(vec![Primitive::Triangles(surface(positions, indices, RED))]);
    let cam = Camera { eye: [0.0, 0.0, 13.0], target: [0.0; 3], up: [0.0, 1.0, 0.0], fov_y: DEFAULT_FOV_Y, ortho_height: 0.0 };
    let (near, far) = cam.near_far(bounds_of(&d));
    // many steps of f32 apart at that distance
    assert!(far - near > 100.0 * f32::EPSILON * far, "{near} {far}");
    let img = render(&d, &cam, &plain(300, 300));
    let red = [255, 0, 0, 255];
    let holes = (100..200).flat_map(|y| (100..200).map(move |x| (x, y))).filter(|&(x, y)| img.pixel(x, y) != red).count();
    assert_eq!(holes, 0, "the middle of the cut is red throughout");
}

#[test]
fn annotations_fit_across_the_view_and_read_over_dark_fields() {
    // a dark field filling the view, and a line of text too long for it at its own size
    let dark = square(-3.0, -3.0, 3.0, 3.0, 0.0, [0.05, 0.05, 0.3, 1.0]);
    let mut d = drawing(vec![Primitive::Triangles(dark)]);
    let line = "The air stops at the nose: 635 C there"; // 38 characters: 684 px at size 16
    d.annotations = vec![fluidcraft_case::scene::Annotation::new(line)];
    let img = render(&d, &ortho(), &plain(400, 200));
    let ink: Vec<(u32, u32)> = (0..60).flat_map(|y| (0..400).map(move |x| (x, y))).filter(|&(x, y)| img.pixel(x, y)[..3] == [25, 25, 25]).collect();
    let (left, right) = (ink.iter().map(|p| p.0).min().unwrap(), ink.iter().map(|p| p.0).max().unwrap());
    // made smaller until it fits, and centred
    assert!(right - left < 380 && left > 0 && right < 399, "{left}..{right}");
    assert!((left + right).abs_diff(400) < 12, "{left}..{right}");
    // on a light panel: the field around the letters is lightened, below the text it is not
    let (x, y) = (200, ink.iter().map(|p| p.1).min().unwrap());
    let panel = (x - 10..x + 10).map(|x| img.pixel(x, y.saturating_sub(1))).filter(|p| p[2] > 150 && p[0] > 150).count();
    assert!(panel > 10, "{:?}", img.pixel(x, y - 1));
    assert_eq!(img.pixel(200, 150)[..3], [13, 13, 77]);
}

#[test]
fn a_line_of_text_stays_off_the_colour_bars() {
    let text = |words: &str, x: f32| fluidcraft_case::scene::Annotation { x, ..fluidcraft_case::scene::Annotation::new(words) };
    let opts = RenderOptions { colour_bars: true, ..plain(480, 300) };
    let mut d = drawing(vec![]);
    d.scales = vec![Scale { min: -20.0, max: 35.0, ..scale(8) }];
    let end = overlay::layout(&d, &opts).scene[2];
    assert!(end < 400, "the bar has a column of its own: {end}");
    // which columns of the picture a line of text changes
    let mut over = |a: fluidcraft_case::scene::Annotation| -> (u32, u32) {
        let without = render(&d, &ortho(), &opts);
        d.annotations = vec![a];
        let with = render(&d, &ortho(), &opts);
        d.annotations.clear();
        let changed: Vec<u32> = (0..480).filter(|&x| (0..300).any(|y| with.pixel(x, y) != without.pixel(x, y))).collect();
        (changed[0], *changed.last().unwrap())
    };
    // too long to stand beside the bar at its own size, or where it says
    for (words, x) in [("The air stops at the nose: 635 C there", 0.5), ("The wake of the mirror", 0.7)] {
        let (_, to) = over(text(words, x));
        assert!(to < end, "{words}: to {to} of {end}");
    }
    // one that is clear of it stands where it says, and one that is placed there does too
    let (from, to) = over(text("Wake", 0.3));
    assert!((from + to).abs_diff(2 * 144) < 6, "{from}..{to}");
    assert!(over(text("Pa", 0.95)).1 > end);
}

#[test]
fn a_line_of_text_goes_below_the_title() {
    let opts = RenderOptions { title: Some("Speed: iteration 200".into()), ..plain(400, 200) };
    let text = |words: &str, y: f32| fluidcraft_case::scene::Annotation { y, ..fluidcraft_case::scene::Annotation::new(words) };
    let picture = |texts: &[fluidcraft_case::scene::Annotation], opts: &RenderOptions| {
        let mut d = drawing(vec![]);
        d.annotations = texts.to_vec();
        render(&d, &ortho(), opts)
    };
    let ink = |img: &Image| -> Vec<(u32, u32)> { (0..200).flat_map(|y| (0..400).map(move |x| (x, y))).filter(|&(x, y)| img.pixel(x, y)[..3] == [25, 25, 25]).collect() };
    let rows = |ink: &[(u32, u32)]| (ink.iter().map(|p| p.1).min().unwrap(), ink.iter().map(|p| p.1).max().unwrap());
    let title = ink(&picture(&[], &opts));
    // a line in its usual place, at the top, lay over the title
    let one = ink(&picture(&[text("The wake", 0.05)], &opts));
    assert!(title.iter().all(|p| one.contains(p)), "the whole title still shows");
    let below: Vec<(u32, u32)> = one.iter().filter(|p| !title.contains(p)).copied().collect();
    assert!(rows(&below).0 > rows(&title).1 + 1, "{:?} under {:?}", rows(&below), rows(&title));
    // the next line goes below the one that moved, in the order they had
    let two = ink(&picture(&[text("Time 2 s", 0.12), text("The wake", 0.05)], &opts));
    assert!(one.iter().all(|p| two.contains(p)), "the title and the first line still show");
    let last: Vec<(u32, u32)> = two.iter().filter(|p| !one.contains(p)).copied().collect();
    assert!(rows(&last).0 > rows(&below).1 + 1, "{:?} under {:?}", rows(&last), rows(&below));
    // text that is clear of the title, or in a picture without one, stays where it says
    let clear =
        |opts: &RenderOptions, y: f32| rows(&ink(&picture(&[text("The wake", y)], opts)).into_iter().filter(|p| !title.contains(p) || opts.title.is_none()).collect::<Vec<_>>());
    assert_eq!(clear(&opts, 0.6), clear(&plain(400, 200), 0.6));
    assert!(clear(&plain(400, 200), 0.05).0 < rows(&title).1);
}

#[test]
fn a_nearer_triangle_hides_a_farther_one_in_either_order() {
    let near = square(-0.6, -0.6, 0.2, 0.2, 1.0, BLUE);
    let far = square(-0.2, -0.2, 0.6, 0.6, 0.0, RED);
    for cam in [ortho(), Camera { fov_y: DEFAULT_FOV_Y, ..ortho() }] {
        for prims in [vec![near.clone(), far.clone()], vec![far.clone(), near.clone()]] {
            let d = drawing(prims.into_iter().map(Primitive::Triangles).collect());
            let img = render(&d, &cam, &plain(200, 200));
            // the overlap (0, 0) is blue; red only where the far square sticks out
            let (cx, cy) = (100, 100);
            assert_eq!(img.pixel(cx, cy), [0, 0, 255, 255]);
            // ortho: 100 px a metre; perspective: 37 px a metre at the far square, 41 at the near
            let red_corner = if cam.fov_y > 0.0 { (cx + 15, cy - 15) } else { (cx + 50, cy - 50) };
            assert_eq!(img.pixel(red_corner.0, red_corner.1), [255, 0, 0, 255], "{cam:?}");
        }
    }
}

#[test]
fn what_lies_under_a_floor_stays_hidden_however_small_its_triangles_are() {
    // a floor wider than the eye is far, so the near plane is a hair from the eye, and under it a
    // wall whose triangles are about a pixel each in a small picture
    let floor = square(-150.0, -100.0, 250.0, 100.0, 0.0, [0.0, 1.0, 0.0, 1.0]);
    let (n, h) = (160, 0.125f32);
    let (mut positions, mut indices) = (vec![], vec![]);
    for j in 0..20 {
        for i in 0..n {
            let (x, z) = (h * (i as f32 - 0.5 * n as f32), -0.3 - h * j as f32);
            let k = positions.len() as u32;
            positions.extend([[x, 0.0, z], [x + h, 0.0, z], [x + h, 0.0, z - h], [x, 0.0, z - h]]);
            indices.extend([k, k + 1, k + 2, k, k + 2, k + 3]);
        }
    }
    let cam = Camera { eye: [-35.0, -40.0, 36.0], target: [0.0; 3], up: [0.0, 0.0, 1.0], fov_y: DEFAULT_FOV_Y, ortho_height: 0.0 };
    for opacity in [1.0, 0.5] {
        let wall = surface(positions.clone(), indices.clone(), [1.0, 0.0, 0.0, opacity]);
        let d = drawing(vec![Primitive::Triangles(floor.clone()), Primitive::Triangles(wall)]);
        let img = render(&d, &cam, &plain(300, 200));
        let shows = (0..200).flat_map(|y| (0..300).map(move |x| (x, y))).filter(|&(x, y)| img.pixel(x, y)[0] > 0 && img.pixel(x, y)[1] < 250).count();
        assert_eq!(shows, 0, "the wall under the floor, of opacity {opacity}, shows");
    }
}

#[test]
fn a_line_on_a_surface_shows_and_one_behind_it_does_not() {
    let grey = [0.5, 0.5, 0.5, 1.0];
    let on = LineSet { positions: vec![[-0.8, 0.0, 0.0], [0.8, 0.0, 0.0]], strips: vec![0, 2], color: [0.0, 0.0, 0.0, 1.0], width: 2.0, ..LineSet::default() };
    let behind = LineSet { positions: vec![[0.0, -0.8, -0.3], [0.0, 0.8, -0.3]], strips: vec![0, 2], color: [1.0, 0.0, 0.0, 1.0], width: 3.0, ..LineSet::default() };
    let d = drawing(vec![Primitive::Triangles(square(-1.0, -1.0, 1.0, 1.0, 0.0, grey)), Primitive::Lines(on), Primitive::Lines(behind)]);
    // straight on, and from a slant in perspective
    let slanted = Camera { eye: [0.0, -6.0, 6.0], target: [0.0; 3], up: [0.0, 0.0, 1.0], fov_y: DEFAULT_FOV_Y, ortho_height: 1.0 };
    for cam in [ortho(), slanted] {
        let img = render(&d, &cam, &plain(200, 200));
        // the black line runs across the middle of the picture
        let column: Vec<[u8; 4]> = (90..110).map(|y| img.pixel(80, y)).collect();
        assert!(column.contains(&[0, 0, 0, 255]), "{cam:?}: {column:?}");
        // the red one runs up the middle, under the square (in both views it is behind the
        // square in rows 86..97)
        for y in 86..97 {
            let row: Vec<[u8; 4]> = (95..105).map(|x| img.pixel(x, y)).collect();
            assert!(row.iter().all(|p| p[0] == p[1] && p[1] == p[2] && p[0] > 90), "{cam:?}, row {y}: the line behind shows through: {row:?}");
        }
    }
}

#[test]
fn vertices_without_values_are_grey() {
    let mut t = surface(vec![[-1.0, -1.0, 0.0], [1.0, -1.0, 0.0], [-1.0, 1.0, 0.0]], vec![0, 1, 2], [1.0; 4]);
    t.values = vec![f32::NAN; 3];
    t.scale = Some(0);
    let mut d = drawing(vec![Primitive::Triangles(t.clone())]);
    d.scales = vec![scale(0)];
    let grey = [colormap::NO_VALUE[0], colormap::NO_VALUE[1], colormap::NO_VALUE[2], 255];
    let img = render(&d, &ortho(), &plain(100, 100));
    assert_eq!(img.pixel(30, 70), grey);
    // one vertex without a value: grey near it, coloured near the others (blue near the 0, red
    // near the 1)
    t.values = vec![0.0, f32::NAN, 1.0];
    d.primitives = vec![Primitive::Triangles(t)];
    let img = render(&d, &ortho(), &plain(100, 100));
    assert_eq!(img.pixel(90, 95), grey);
    let (b, r) = (img.pixel(5, 95), img.pixel(5, 10));
    assert!(b[0] == 0 && b[2] == 255, "{b:?}");
    assert!(r[0] == 255 && r[2] == 0, "{r:?}");
}

#[test]
fn a_four_level_scale_gives_four_sharp_colours() {
    let mut sq = square(-0.9, -0.5, 0.9, 0.5, 0.0, [1.0; 4]);
    sq.values = sq.positions.iter().map(|p| (p[0] + 0.9) / 1.8).collect();
    sq.scale = Some(0);
    let mut d = drawing(vec![Primitive::Triangles(sq)]);
    d.scales = vec![scale(4)];
    // 100 px a metre: the square spans columns 10..190, rows 50..150; bands change at 55, 100, 145
    let img = render(&d, &ortho(), &plain(200, 200));
    let mut colours: Vec<[u8; 4]> = (60..140).flat_map(|y| (12..188).map(move |x| (x, y))).map(|(x, y)| img.pixel(x, y)).collect();
    colours.sort();
    colours.dedup();
    assert_eq!(colours.len(), 4, "{colours:?}");
    for (x, t) in [(32, 0.125f32), (77, 0.375), (122, 0.625), (167, 0.875)] {
        let want = colormap::rgb(&Colormap::BlueRed, t);
        let got = img.pixel(x, 100);
        assert!((0..3).all(|k| (got[k] as i32 - want[k] as i32).abs() <= 2), "band at {t}: {got:?} vs {want:?}");
    }
    // the bands' edges are sharp: along a row the colour changes in three single steps
    let row: Vec<[u8; 4]> = (12..188).map(|x| img.pixel(x, 100)).collect();
    assert_eq!(row.windows(2).filter(|w| w[0] != w[1]).count(), 3);
    assert_ne!(img.pixel(54, 100), img.pixel(55, 100));
}

#[test]
fn colour_bars_have_labels_and_take_their_own_column() {
    let mut sq = square(-1.0, -1.0, 1.0, 1.0, 0.0, [1.0; 4]);
    sq.values = sq.positions.iter().map(|p| (p[0] + 1.0) / 2.0).collect();
    sq.scale = Some(0);
    let mut d = drawing(vec![Primitive::Triangles(sq)]);
    d.scales = vec![Scale { min: -20.0, max: 35.0, ..scale(8) }];
    let opts = RenderOptions { width: 640, height: 400, supersample: 1, ..RenderOptions::default() };
    let lay = overlay::layout(&d, &opts);
    let img = render_view(&d, &View::Top, &opts);
    let bar = &lay.bars[0];
    let dark = |x0: i32, y0: i32, x1: i32, y1: i32| {
        (y0..y1).flat_map(|y| (x0..x1).map(move |x| (x, y))).filter(|&(x, y)| img.pixel(x as u32, y as u32)[..3].iter().all(|&c| c < 80)).count()
    };
    let k = lay.k as i32;
    let labelled: Vec<_> = bar.ticks.iter().filter_map(|(row, l)| l.as_ref().map(|l| (*row, l.clone()))).collect();
    assert!(labelled.len() >= 3, "{:?}", bar.ticks);
    for (row, label) in &labelled {
        let w = font::width(label, lay.k) as i32;
        assert!(dark(bar.label_x, row - 4 * k, bar.label_x + w, row + 4 * k) > 10, "label {label} at row {row}");
    }
    // the title is above the bar
    assert!(dark(bar.rect[0], bar.title_y, bar.rect[0] + 60, bar.title_y + 7 * k) > 10);
    // the gradient shows the scale's ends in bands: the first band at the bottom, the last at
    // the top
    let mid = (bar.rect[0] + bar.rect[2]) / 2;
    let band = |t: f32| {
        let c = colormap::rgb(&Colormap::BlueRed, colormap::banded(t, 8));
        [c[0], c[1], c[2], 255]
    };
    assert_eq!(img.pixel(mid as u32, (bar.rect[3] - 2) as u32), band(0.0));
    assert_eq!(img.pixel(mid as u32, (bar.rect[1] + 1) as u32), band(1.0));
    // the scene stays left of the column
    assert!(lay.scene[2] as i32 <= bar.rect[0]);
    // no bars: nothing dark there
    let img2 = render_view(&d, &View::Top, &RenderOptions { colour_bars: false, ..opts });
    let none = (0..400).flat_map(|y| (bar.label_x..640).map(move |x| (x, y))).filter(|&(x, y)| img2.pixel(x as u32, y)[..3].iter().all(|&c| c < 80)).count();
    assert_eq!(none, 0);
}

#[test]
fn png_reads_back_the_same() {
    let mut sq = square(-1.0, -1.0, 1.0, 1.0, 0.0, [0.2, 0.6, 0.3, 0.7]);
    sq.normals = vec![[0.0, 0.0, 1.0]; 4];
    let mut d = drawing(vec![Primitive::Triangles(sq)]);
    d.notes = vec!["a note".into()];
    let img = render_view(&d, &View::Iso, &RenderOptions { width: 160, height: 90, title: Some("PNG".into()), background: [10, 20, 30, 200], ..RenderOptions::default() });
    let bytes = img.to_png();
    let mut reader = png::Decoder::new(std::io::Cursor::new(&bytes)).read_info().expect("PNG header");
    let mut buf = vec![0; reader.output_buffer_size().expect("size")];
    let info = reader.next_frame(&mut buf).expect("PNG data");
    assert_eq!((info.width, info.height, info.color_type, info.bit_depth), (160, 90, png::ColorType::Rgba, png::BitDepth::Eight));
    assert_eq!(&buf[..info.buffer_size()], &img.rgba[..]);
}

#[test]
fn transparent_surfaces_blend_back_to_front_whatever_their_order() {
    let back = square(-0.8, -0.8, 0.8, 0.8, 0.0, BLUE);
    let glass = square(-0.5, -0.5, 0.5, 0.5, 1.0, [1.0, 0.0, 0.0, 0.5]);
    let glass2 = square(-0.3, -0.3, 0.3, 0.3, 2.0, [0.0, 1.0, 0.0, 0.5]);
    let mut seen = Vec::new();
    for prims in [vec![back.clone(), glass.clone(), glass2.clone()], vec![glass2.clone(), glass.clone(), back.clone()], vec![glass.clone(), back.clone(), glass2.clone()]] {
        let d = drawing(prims.into_iter().map(Primitive::Triangles).collect());
        let img = render(&d, &ortho(), &plain(100, 100));
        seen.push((img.pixel(50, 50), img.pixel(50, 28), img.pixel(50, 15)));
    }
    assert!(seen.windows(2).all(|w| w[0] == w[1]), "{seen:?}");
    let (centre, ring, edge) = seen[0];
    // blue under half red under half green; blue under half red; blue
    assert_eq!(centre, [64, 128, 64, 255]);
    assert_eq!(ring, [128, 0, 128, 255]);
    assert_eq!(edge, [0, 0, 255, 255]);
}

#[test]
fn a_see_through_surface_shows_on_one_just_as_near() {
    // a highlight's tint lies exactly on the surface it covers
    let under = square(-0.5, -0.5, 0.5, 0.5, 0.0, BLUE);
    let tint = square(-0.5, -0.5, 0.5, 0.5, 0.0, [1.0, 0.0, 0.0, 0.5]);
    let img = render(&drawing(vec![Primitive::Triangles(under.clone()), Primitive::Triangles(tint)]), &ortho(), &plain(100, 100));
    assert_eq!(img.pixel(50, 50), [128, 0, 128, 255]);
    // the highlight of the surface: tinted in the pick colour, outlined in it where it ends
    let mut d = drawing(vec![Primitive::Triangles(under)]);
    d.sources = vec![crate::prim::Source { values: vec![], surfaces: vec![(0, "Box/top".into())] }];
    assert!(crate::highlight::add(&mut d, &crate::highlight::Highlighted { surfaces: vec!["Box/*".into()], derived: vec![] }));
    let img = render(&d, &ortho(), &plain(100, 100));
    let inside = img.pixel(50, 50);
    assert!(inside[0] > 60 && inside[1] < 60 && inside[2] > 150, "pink over blue: {inside:?}");
    // its edge at X 0.5 m: 50 pixels a metre from the middle
    let [r, g, b] = crate::highlight::PICK;
    assert_eq!(img.pixel(75, 50), [r, g, b, 255]);
}

#[test]
fn lighting_is_a_two_sided_headlight() {
    // a square tipped 60° from the view: cos 60° of the diffuse light, from either side
    let (s, c) = (60f32.to_radians().sin(), 60f32.to_radians().cos());
    let tipped = |flip: bool| {
        let mut t = surface(vec![[-0.5, -0.5 * c, -0.5 * s], [0.5, -0.5 * c, -0.5 * s], [0.5, 0.5 * c, 0.5 * s], [-0.5, 0.5 * c, 0.5 * s]], vec![0, 1, 2, 0, 2, 3], [1.0; 4]);
        if flip {
            t.indices = vec![0, 2, 1, 0, 3, 2];
        }
        t
    };
    let want = (255.0 * (AMBIENT + (1.0 - AMBIENT) * 0.5)).round() as u8;
    for flip in [false, true] {
        let img = render(&drawing(vec![Primitive::Triangles(tipped(flip))]), &ortho(), &plain(100, 100));
        assert_eq!(img.pixel(50, 50), [want, want, want, 255], "flip {flip}");
    }
    // the scene's own light: flat shows the colour itself, a dimmer ambient a darker face
    for (light, want) in [(fluidcraft_case::scene::Lighting::FLAT, 255u8), (fluidcraft_case::scene::Lighting { ambient: 0.1, highlight: 0.0 }, (255.0f32 * 0.55).round() as u8)] {
        let d = Drawing { lighting: Some(light), ..drawing(vec![Primitive::Triangles(tipped(false))]) };
        let img = render(&d, &ortho(), &plain(100, 100));
        assert_eq!(img.pixel(50, 50), [want, want, want, 255], "{light:?}");
    }
}

#[test]
fn the_camera_inside_the_scene_still_draws() {
    // a floor reaching behind the camera: it crosses the near plane and must be clipped
    let floor = square(-50.0, -50.0, 50.0, 50.0, 0.0, [0.3, 0.6, 0.3, 1.0]);
    let wire = LineSet { positions: vec![[-50.0, 1.0, 0.5], [50.0, 1.0, 0.5]], strips: vec![0, 2], color: [0.0, 0.0, 0.0, 1.0], width: 1.0, ..LineSet::default() };
    let d = drawing(vec![Primitive::Triangles(floor), Primitive::Lines(wire)]);
    let cam = Camera { eye: [0.0, 0.0, 1.0], target: [0.0, 10.0, 0.0], up: [0.0, 0.0, 1.0], fov_y: DEFAULT_FOV_Y * 2.0, ortho_height: 1.0 };
    let img = render(&d, &cam, &plain(160, 120));
    assert_ne!(img.pixel(80, 115), WHITE, "the floor in front of the feet");
    assert_eq!(img.pixel(80, 5), WHITE, "the sky");
}

#[test]
fn supersampling_smooths_edges_and_keeps_the_size() {
    let t = surface(vec![[-0.9, -0.7, 0.0], [0.8, -0.5, 0.0], [-0.3, 0.9, 0.0]], vec![0, 1, 2], [0.0, 0.0, 0.0, 1.0]);
    let d = drawing(vec![Primitive::Triangles(t)]);
    let sharp = render(&d, &ortho(), &plain(64, 64));
    let smooth = render(&d, &ortho(), &RenderOptions { supersample: 2, ..plain(64, 64) });
    assert_eq!((smooth.width, smooth.height), (64, 64));
    let greys = |img: &Image| img.rgba.chunks(4).filter(|p| p[0] > 0 && p[0] < 255).count();
    assert_eq!(greys(&sharp), 0);
    assert!(greys(&smooth) > 20);
}

#[test]
fn a_line_of_many_short_segments_looks_like_one_long_one() {
    // streamlines often have points less than a pixel apart: their soft edges must not darken
    let line = |n: usize, width: f32| {
        let positions = (0..=n).map(|i| [-0.8 + 1.6 * i as f32 / n as f32, 0.1 + 0.3 * i as f32 / n as f32, 0.0]).collect();
        LineSet { positions, strips: vec![0, n as u32 + 1], color: [0.0, 0.0, 0.0, 1.0], width, ..LineSet::default() }
    };
    for width in [1.0, 1.5, 3.0] {
        let one = render(&drawing(vec![Primitive::Lines(line(1, width))]), &ortho(), &plain(200, 200));
        let many = render(&drawing(vec![Primitive::Lines(line(400, width))]), &ortho(), &plain(200, 200));
        let ink = |img: &Image| img.rgba.chunks(4).map(|p| 255 - p[0] as u32).sum::<u32>() as f64;
        let worst = one.rgba.iter().zip(&many.rgba).map(|(a, b)| (*a as i32 - *b as i32).abs()).max().unwrap_or(0);
        assert!((ink(&many) / ink(&one) - 1.0).abs() < 0.02 && worst <= 3, "width {width}: ink {} vs {}, worst pixel {worst}", ink(&many), ink(&one));
    }
}

#[test]
fn an_empty_drawing_gives_the_background_and_its_notes() {
    let d = Drawing { notes: vec!["no field \"Q-criterion\" in this solution".into()], ..Drawing::default() };
    let img = render_view(&d, &View::Iso, &RenderOptions { width: 320, height: 200, axes: false, ..RenderOptions::default() });
    let dark = img.rgba.chunks(4).filter(|p| p[0] < 128).count();
    assert!(dark > 50, "the note is written");
    assert_eq!(img.pixel(160, 50), WHITE);
}

/// Speed: 1 M triangles at 1280 × 720. Run with
/// `cargo test -p fluidcraft-post --release -- --ignored --nocapture raster_speed`.
#[test]
#[ignore]
fn raster_speed() {
    let (nu, nv) = (1000usize, 500usize);
    let mut positions = Vec::with_capacity((nu + 1) * (nv + 1));
    let mut values = Vec::new();
    for j in 0..=nv {
        let th = std::f32::consts::PI * j as f32 / nv as f32;
        for i in 0..=nu {
            let ph = 2.0 * std::f32::consts::PI * i as f32 / nu as f32;
            let p = [th.sin() * ph.cos(), th.sin() * ph.sin(), th.cos()];
            positions.push(p);
            values.push(0.5 + 0.5 * p[0]);
        }
    }
    let mut indices = Vec::with_capacity(nu * nv * 6);
    for j in 0..nv {
        for i in 0..nu {
            let a = (j * (nu + 1) + i) as u32;
            let b = a + nu as u32 + 1;
            indices.extend([a, b, a + 1, a + 1, b, b + 1]);
        }
    }
    let normals = positions.clone();
    let s = TriSurface { positions, normals, indices, values, scale: Some(0), color: [1.0; 4] };
    let mut d = drawing(vec![Primitive::Triangles(s)]);
    d.scales = vec![scale(10)];
    println!("{} triangles", d.triangles());
    for ss in [1, 2] {
        let opts = RenderOptions { width: 1280, height: 720, supersample: ss, ..RenderOptions::default() };
        let cam = Camera::fit(&View::Iso, d.bounds.unwrap(), opts.scene_aspect(&d));
        // the picture is right: a disc about half the height across (the box round the
        // sphere fills the view), its middle in the band seen head-on (t = 0.19: 0.1..0.2)
        let img = render(&d, &cam, &opts);
        let [x0, y0, x1, y1] = overlay::layout(&d, &opts).scene;
        let drawn = (y0..y1).flat_map(|y| (x0..x1).map(move |x| (x, y))).filter(|&(x, y)| img.pixel(x, y) != WHITE).count() as f64;
        let disc = std::f64::consts::PI * (0.25 * 720.0f64).powi(2);
        assert!(drawn > 0.7 * disc && drawn < 1.4 * disc, "{drawn} pixels drawn, a disc is {disc}");
        let mid = img.pixel((x0 + x1) / 2, (y0 + y1) / 2);
        let want = colormap::rgb(&Colormap::BlueRed, 0.15);
        assert!((0..3).all(|k| (mid[k] as i32 - want[k] as i32).abs() <= 3), "{mid:?} vs {want:?}");
        let runs = 5;
        let t0 = std::time::Instant::now();
        for _ in 0..runs {
            std::hint::black_box(render(&d, &cam, &opts));
        }
        let dt = t0.elapsed().as_secs_f64() / runs as f64;
        println!("1280 × 720, supersample {ss}: {:.3} s a picture", dt);
        if ss == 1 && !cfg!(debug_assertions) {
            assert!(dt < 0.5, "{dt} s");
        }
    }
}

#[test]
fn a_pixel_of_the_picture_gives_the_ray_to_what_shows_there() {
    // a red square under a blue one half its size, with a colour bar and a title, so the scene
    // has only part of the picture
    let mut blue = square(-0.25, -0.25, 0.25, 0.25, 0.5, BLUE);
    blue.values = vec![0.2; 4];
    blue.scale = Some(0);
    let mut d = drawing(vec![Primitive::Triangles(square(-1.0, -1.0, 1.0, 1.0, 0.0, RED)), Primitive::Triangles(blue)]);
    d.scales = vec![scale(0)];
    let opts = RenderOptions { width: 320, height: 200, title: Some("Probe".into()), supersample: 1, ..RenderOptions::default() };
    let pick = crate::pick::DrawingPick::new(&d);
    for cam in [ortho(), Camera { eye: [0.3, -0.2, 6.0], fov_y: DEFAULT_FOV_Y, ..ortho() }] {
        let img = render(&d, &cam, &opts);
        for (p, want) in [([0.6, -0.6, 0.0], 0), ([0.1, 0.1, 0.5], 1), ([-0.9, 0.9, 0.0], 0)] {
            let at = pixel_of(&d, &cam, &opts, p).unwrap();
            let (o, dir) = pixel_ray(&d, &cam, &opts, at).unwrap();
            let h = pick.hit(&d, o, dir).unwrap();
            assert_eq!(h.prim, want, "{p:?} at {at:?}");
            assert!((0..3).all(|k| (h.point[k] - p[k]).abs() < 1e-3), "{p:?}: met at {:?}", h.point);
            // the picture shows that surface there
            let px = img.pixel(at[0] as u32, at[1] as u32);
            assert!(if want == 0 { px[0] > 200 && px[2] < 60 } else { px[2] > 200 && px[0] < 60 }, "{p:?}: pixel {px:?}");
        }
        // on the colour bar (right) and the title (top): not the scene
        assert!(pixel_ray(&d, &cam, &opts, [318.0, 100.0]).is_none());
        assert!(pixel_ray(&d, &cam, &opts, [100.0, 1.0]).is_none());
    }
}

// ---- live annotations, clip planes, mirrors, picture options

/// A unit sphere as triangles, `n` bands of longitude and latitude, normals pointing out.
fn sphere(n: usize, colour: [f32; 4]) -> TriSurface {
    let (mut positions, mut indices) = (vec![], vec![]);
    for j in 0..=n {
        let phi = std::f32::consts::PI * j as f32 / n as f32;
        for i in 0..=n {
            let th = 2.0 * std::f32::consts::PI * i as f32 / n as f32;
            positions.push([phi.sin() * th.cos(), phi.sin() * th.sin(), phi.cos()]);
        }
    }
    for j in 0..n {
        for i in 0..n {
            let a = (j * (n + 1) + i) as u32;
            let b = a + 1;
            let c = a + (n + 1) as u32;
            let d = c + 1;
            indices.extend([a, c, b, b, c, d]);
        }
    }
    let normals = positions.clone();
    TriSurface { positions, normals, indices, color: colour, ..TriSurface::default() }
}

fn covered(img: &Image) -> usize {
    (0..img.height).flat_map(|y| (0..img.width).map(move |x| (x, y))).filter(|&(x, y)| img.pixel(x, y)[3] > 0 && img.pixel(x, y)[..3] != [255, 255, 255]).count()
}

#[test]
fn an_annotation_with_step_draws_the_step() {
    let mut d = drawing(vec![Primitive::Triangles(square(-1.0, -1.0, 1.0, 1.0, 0.0, [0.9, 0.9, 0.9, 1.0]))]);
    d.live = Some(crate::live::Live { step: Some(42), time: Some(0.5), ..Default::default() });
    d.annotations = vec![fluidcraft_case::scene::Annotation::new("step {step}")];
    let a = render(&d, &ortho(), &plain(300, 150));
    // the same text written out gives the same picture; another step does not
    d.annotations = vec![fluidcraft_case::scene::Annotation::new("step 42")];
    assert_eq!(render(&d, &ortho(), &plain(300, 150)), a);
    d.annotations = vec![fluidcraft_case::scene::Annotation::new("step {step}")];
    d.live.as_mut().unwrap().step = Some(43);
    assert_ne!(render(&d, &ortho(), &plain(300, 150)), a);
    // and the ink is there at all
    assert!((0..300).any(|x| (0..30).any(|y| a.pixel(x, y)[..3] == [25, 25, 25])));
}

#[test]
fn text_scale_and_a_transparent_background() {
    let d = drawing(vec![Primitive::Triangles(sphere(24, RED))]);
    let small = render(&d, &ortho(), &plain(200, 200));
    let see_through = render(&d, &ortho(), &RenderOptions { transparent: true, ..plain(200, 200) });
    assert_eq!(small.pixel(2, 2), WHITE);
    assert_eq!(see_through.pixel(2, 2)[3], 0);
    assert_eq!(see_through.pixel(100, 100)[3], 255);
    // the sphere is the same either way
    assert_eq!(covered(&small), (0..200).flat_map(|y| (0..200).map(move |x| (x, y))).filter(|&(x, y)| see_through.pixel(x, y)[3] > 0).count());
    // text twice as big takes more than twice the ink
    let mut with_text = drawing(vec![]);
    with_text.annotations = vec![fluidcraft_case::scene::Annotation::new("Pressure")];
    let ink = |k: f32| covered(&render(&with_text, &ortho(), &RenderOptions { scale_factor: k, ..plain(400, 200) }));
    let (a, b) = (ink(1.0), ink(2.0));
    assert!(b > 2 * a, "{a} {b}");
}

#[test]
fn a_clip_plane_hides_half_a_sphere_and_a_mirror_doubles_a_half() {
    use fluidcraft_case::scene::{ClipPlane, Mirror, MirrorAxis};
    let whole = Primitive::Triangles(sphere(40, RED));
    let all = covered(&render(&drawing(vec![whole.clone()]), &ortho(), &plain(200, 200)));
    // seen along z the sphere is a disc; hide Y > 0 and half of it is left
    let mut prims = vec![whole.clone()];
    transform::clip_range(&mut prims, &mut [], &[ClipPlane::across(1, 0.0, true)]);
    let mut half = drawing(prims.clone());
    half.bounds = drawing(vec![whole.clone()]).bounds;
    let kept = covered(&render(&half, &ortho(), &plain(200, 200)));
    let ratio = kept as f64 / all as f64;
    assert!((ratio - 0.5).abs() < 0.03, "{ratio}");
    // the half sphere, mirrored about Y = 0, is the whole sphere again
    let Primitive::Triangles(h) = &prims[0] else { panic!() };
    let (m, _) = transform::mirror_triangles(h, None, &Mirror { normal: MirrorAxis::Y, at: 0.0 }, false, None);
    let mut both = half.clone();
    both.primitives.push(Primitive::Triangles(m));
    let doubled = covered(&render(&both, &ortho(), &plain(200, 200)));
    assert!((doubled as f64 / kept as f64 - 2.0).abs() < 0.08, "{kept} -> {doubled}");
    assert!((doubled as f64 / all as f64 - 1.0).abs() < 0.03);
}

#[test]
fn a_vertical_colour_bar_sits_where_its_anchor_says() {
    use fluidcraft_case::scene::{BarOrientation, NumberFormat};
    let mut d = drawing(vec![Primitive::Triangles(square(-1.0, -1.0, 1.0, 1.0, 0.0, [0.9, 0.9, 0.9, 1.0]))]);
    let place = |anchor: [f32; 2], orientation| Scale { anchor: Some(anchor), orientation: Some(orientation), ..scale(0) };
    d.scales = vec![place([0.8, 0.5], BarOrientation::Vertical)];
    let opts = RenderOptions { colour_bars: true, ..plain(400, 300) };
    let img = render(&d, &ortho(), &opts);
    // the bar is made of the map's colours: find the pixels that are not the grey of the square, white, or ink
    let bar: Vec<(u32, u32)> = (0..300)
        .flat_map(|y| (0..400).map(move |x| (x, y)))
        .filter(|&(x, y)| {
            let p = img.pixel(x, y);
            let blue = p[2] > 200 && p[0] < 60;
            let red = p[0] > 200 && p[2] < 60 && p[1] < 60;
            blue || red || (p[1] > 200 && p[0] < 60 && p[2] < 60)
        })
        .collect();
    assert!(!bar.is_empty());
    let (x0, x1) = (bar.iter().map(|p| p.0).min().unwrap(), bar.iter().map(|p| p.0).max().unwrap());
    let (y0, y1) = (bar.iter().map(|p| p.1).min().unwrap(), bar.iter().map(|p| p.1).max().unwrap());
    // taller than wide, its middle at 80 % of the width and 50 % of the height
    assert!(y1 - y0 > 3 * (x1 - x0), "{x0}..{x1} x {y0}..{y1}");
    assert!(((x0 + x1) as f32 / 2.0 - 320.0).abs() < 8.0 && ((y0 + y1) as f32 / 2.0 - 150.0).abs() < 8.0, "{x0}..{x1} x {y0}..{y1}");
    // the smallest value (blue) at the bottom end, the largest (red) at the top
    let mid = (x0 + x1) / 2;
    assert!(img.pixel(mid, y1)[2] > 200 && img.pixel(mid, y0)[0] > 200);
    // the scene keeps the whole width: no column was set aside for it
    assert_eq!(scene_area(&d, &opts)[2], 400);
    // horizontal at its own place: wider than tall, blue at the start
    d.scales = vec![place([0.5, 0.2], BarOrientation::Horizontal)];
    let img = render(&d, &ortho(), &opts);
    let row: Vec<u32> = (0..400).filter(|&x| img.pixel(x, 60)[2] > 200 && img.pixel(x, 60)[0] < 60).collect();
    assert!(!row.is_empty() && (row[0] as i32) < 150, "blue begins at the start of the bar: {row:?}");
    // a number format shows in the numbers: Fixed(1) writes 0.5 where Auto does too, Scientific writes 5.0e-1
    d.scales = vec![Scale { format: NumberFormat::Scientific(1), ..place([0.8, 0.5], BarOrientation::Vertical) }];
    let sci = render(&d, &ortho(), &opts);
    d.scales[0].format = NumberFormat::Auto;
    assert_ne!(sci, render(&d, &ortho(), &opts));
}

#[test]
fn a_custom_colour_map_blends_its_own_colours() {
    use fluidcraft_case::scene::{colormap_from_csv, ColorStop};
    let map = Colormap::Custom(vec![ColorStop { at: 0.0, rgb: [0.0, 0.0, 0.0] }, ColorStop { at: 0.5, rgb: [1.0, 0.0, 0.0] }, ColorStop { at: 1.0, rgb: [1.0, 1.0, 1.0] }]);
    assert_eq!(colormap::rgb(&map, 0.0), [0, 0, 0]);
    assert_eq!(colormap::rgb(&map, 0.5), [255, 0, 0]);
    assert_eq!(colormap::rgb(&map, 1.0), [255, 255, 255]);
    assert_eq!(colormap::rgb(&map, 0.25), [128, 0, 0]);
    assert_eq!(colormap::lut(&map, 3), vec![[0, 0, 0, 255], [255, 0, 0, 255], [255, 255, 255, 255]]);
    // from a CSV, as the editor imports it: values anywhere, colours 0..255
    let stops = colormap_from_csv("value,R,G,B\n10, 0, 0, 255\n20, 255, 255, 255\n").unwrap();
    assert_eq!((stops[0].at, stops[1].at, stops[0].rgb), (0.0, 1.0, [0.0, 0.0, 1.0]));
    assert_eq!(colormap::rgb(&Colormap::Custom(stops), 0.0), [0, 0, 255]);
}
