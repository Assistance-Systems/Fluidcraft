// SPDX-License-Identifier: AGPL-3.0-or-later
//! How much room a body needs around it.
//!
//! The air slows down before a blunt body and makes way for it and for the wake behind it. An inlet
//! close to the body holds the air at full speed, and sides close to it leave it less room to go past.
//! Both raise the drag. The air sees the body and its mirror image in the ground it stands on, twice as
//! much as of one in the free stream, and what is left of that falls with the square of the distance to
//! the inlet and with the share of the flow's way that the body fills (E. C. Maskell, *A theory of the
//! blockage effects on bluff bodies and stalled wings in a closed wind tunnel*, ARC R&M 3400, 1965).
//!
//! [`too_high`] is that, with its two numbers fitted to a cube on a frictionless ground and a disc across a
//! free stream (k-ω SST, automated meshes of 130 000 cells). It is within 3 % of the drag in all these
//! rooms; the two marked *automatic* are the ones an automatic domain gives them. The lengths are from the body's box to the inlet and to the sides, in the size of the body:
//!
//! | Body | Inlet | Sides | C_D | Too high | `too_high` |
//! |------|------:|------:|----:|---------:|-----------:|
//! | Cube | 2 | 2 | 1.427 | 37 % | 37 % |
//! | Cube | 2 | 3.6 | 1.354 | 30 % | 29 % |
//! | Cube | 2 | 5 | 1.339 | 28 % | 27 % |
//! | Cube | 3 | 8 | 1.195 | 14 % | 13 % |
//! | Cube | 5 | 2 | 1.245 | 19 % | 18 % |
//! | Cube | 5 | 5 | 1.104 | 6 % | 8 % |
//! | Cube, automatic | 8 | 4.3 | 1.103 | 6 % | 6 % |
//! | Cube | 8 | 8 | 1.078 | 3 % | 3 % |
//! | Disc | 2 | 2 | 1.321 | 18 % | 20 % |
//! | Disc | 5 | 2 | 1.215 | 8 % | 8 % |
//! | Disc | 3.6 | 3.6 | 1.179 | 5 % | 7 % |
//! | Disc, automatic | 6 | 3.1 | 1.186 | 6 % | 5 % |
//! | Disc | 8 | 8 | 1.160 | 4 % | 1 % |
//!
//! They come from 1.045 and 1.12 in a room without end; Hoerner has 1.05 and 1.17. An outlet 15 sizes
//! behind the cube instead of 6 moves its drag by 0.4 %.

/// The most of the flow's way that a body's box fills in an automatic domain, seen along the flow. The sides
/// raise a blunt body's drag by 4 % then.
pub const MOST_FILLED: f64 = 0.02;

/// How far before the middle of a body the inlet of an automatic domain is at least, in sizes of what the air
/// sees of it ([`seen`]). The inlet raises a blunt body's drag by 2 % then.
pub const INLET_BEFORE: f64 = 6.0;

/// What the air sees of a body with `front` (m²) across the flow: on the ground its mirror image as well.
pub fn seen(front: f64, on_ground: bool) -> f64 {
    if on_ground {
        2.0 * front
    } else {
        front
    }
}

/// How much too high the drag of a blunt body comes out, as a share of its drag, in a room whose inlet is
/// `before` (m) before the middle of the body and whose cross-section is `section` (m²). The body has `front`
/// (m²) across the flow. A streamlined body has a drag that much smaller and is held up that much less.
pub fn too_high(front: f64, on_ground: bool, before: f64, section: f64) -> f64 {
    0.75 * seen(front, on_ground) / (before * before) + 1.9 * front / section
}

/// How much further out than `sides` (the free lengths towards −Y, +Y, −Z and +Z) those sides lie, all by the
/// same length, when the room around a box `across` (its sizes along Y and Z) has a cross-section of at least
/// `section`. A side at the box itself (0) stays there: the ground.
pub fn further_out(across: [f64; 2], sides: [f64; 4], section: f64) -> f64 {
    let moving = |a: usize| [sides[2 * a], sides[2 * a + 1]].iter().filter(|v| **v > 0.0).count() as f64;
    let whole = |a: usize| across[a] + sides[2 * a] + sides[2 * a + 1];
    let (missing, square, line) = (section - whole(0) * whole(1), moving(0) * moving(1), whole(0) * moving(1) + whole(1) * moving(0));
    if missing.is_nan() || missing <= 0.0 || line <= 0.0 {
        return 0.0;
    }
    // (whole of Y + g · its moving sides) (whole of Z + g · its moving sides) = section
    2.0 * missing / (line + (line * line + 4.0 * square * missing).sqrt())
}

/// The free lengths a body of `size` (its box along X, the flow's way, Y and Z) needs, at least `sides` (towards
/// −X, +X, −Y, +Y, −Z and +Z, in the same unit): the inlet [`INLET_BEFORE`] it, and sides so far out that it fills
/// at most [`MOST_FILLED`] of the flow's way. The outlet stays, and so does a ground at the body (0).
pub fn needed(size: [f64; 3], sides: [f64; 6]) -> [f64; 6] {
    let front = size[1] * size[2];
    let inlet = INLET_BEFORE * seen(front, sides[4] == 0.0).sqrt() - 0.5 * size[0];
    let more = further_out([size[1], size[2]], [sides[2], sides[3], sides[4], sides[5]], front / MOST_FILLED);
    std::array::from_fn(|i| match i {
        0 => sides[0].max(inlet),
        1 => sides[1],
        _ if sides[i] > 0.0 => sides[i] + more,
        _ => sides[i],
    })
}

/// Free lengths rounded up to a tenth. A side at the body (0) stays there. (The same digits for the same
/// body, whatever the last ones of its size are and however it was turned to stand as it does.)
pub fn in_tenths(sides: [f64; 6]) -> [f64; 6] {
    sides.map(|v| if v > 0.0 { (10.0 * v - 1e-6).ceil() / 10.0 } else { 0.0 })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The drag of a cube on the ground and of a disc across a free stream in 13 rooms, measured with the
    /// automated mesh at Draft: the table of this file.
    #[test]
    fn the_room_raises_the_drag_as_it_was_measured() {
        let cube = [(2.0, 2.0, 1.427), (2.0, 3.6, 1.354), (2.0, 5.0, 1.339), (3.0, 8.0, 1.195), (5.0, 2.0, 1.245), (5.0, 5.0, 1.104), (8.0, 4.3, 1.103), (8.0, 8.0, 1.078)];
        let disc = [(2.0, 2.0, 1.321), (5.0, 2.0, 1.215), (3.6, 3.6, 1.179), (6.0, 3.1, 1.186), (8.0, 8.0, 1.160)];
        for (inlet, sides, drag) in cube {
            let share = too_high(1.0, true, inlet + 0.5, (1.0 + 2.0 * sides) * (1.0 + sides));
            assert!((drag / 1.045 - 1.0 - share).abs() < 0.03, "a cube with {inlet} before it and {sides} beside it: {share}");
        }
        let front = std::f64::consts::PI / 4.0;
        for (inlet, sides, drag) in disc {
            let share = too_high(front, false, inlet + 0.025, (1.0 + 2.0 * sides) * (1.0 + 2.0 * sides));
            assert!((drag / 1.12 - 1.0 - share).abs() < 0.03, "a disc with {inlet} before it and {sides} beside it: {share}");
        }
    }

    #[test]
    fn sides_move_out_by_the_same_length_until_the_room_is_wide_enough() {
        // on the ground: (1 + 2 (2 + g)) (1 + 2 + g) = 50
        let g = further_out([1.0, 1.0], [2.0, 2.0, 0.0, 2.0], 50.0);
        assert!(((5.0 + 2.0 * g) * (3.0 + g) - 50.0).abs() < 1e-9 && g > 0.0, "{g}");
        // wide enough already, and nothing that can move
        assert_eq!(further_out([1.0, 1.0], [5.0; 4], 50.0), 0.0);
        assert_eq!(further_out([1.0, 1.0], [0.0; 4], 50.0), 0.0);
        // from wall to wall: the room grows over the body only
        assert!((further_out([1.0, 1.0], [0.0, 0.0, 0.0, 2.0], 5.0) - 2.0).abs() < 1e-12);
    }

    #[test]
    fn lengths_are_told_in_tenths() {
        assert_eq!(in_tenths([7.985, 6.0, 4.27, 4.27, 0.0, 4.2000000001]), [8.0, 6.0, 4.3, 4.3, 0.0, 4.2]);
        assert!(in_tenths([0.0; 6]).iter().all(|v| v.is_sign_positive()));
    }

    #[test]
    fn a_blunt_body_with_the_room_it_needs_has_at_most_six_per_cent_more_drag() {
        for size in [[1.0, 1.0, 1.0], [0.05, 1.0, 1.0], [0.2, 10.0, 3.0], [4.0, 1.8, 1.4], [20.0, 20.0, 100.0], [1.0, 6.0, 0.15], [10.0, 12.0, 8.0]] {
            let l = size.iter().cloned().fold(0.0, f64::max);
            for ground in [0.0, 2.0 * l] {
                let least = [2.0 * l, 6.0 * l, 2.0 * l, 2.0 * l, ground, 2.0 * l];
                let s = needed(size, least);
                assert!(s.iter().zip(least).all(|(s, l)| *s >= l) && (s[1], s[4] == 0.0) == (least[1], ground == 0.0), "{size:?}: {s:?}");
                let section = (size[1] + s[2] + s[3]) * (size[2] + s[4] + s[5]);
                let share = too_high(size[1] * size[2], ground == 0.0, s[0] + 0.5 * size[0], section);
                assert!(share < 0.06, "{size:?} on {ground}: {share}");
            }
        }
    }
}
