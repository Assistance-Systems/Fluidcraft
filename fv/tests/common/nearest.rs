// SPDX-License-Identifier: AGPL-3.0-or-later
//! Cells for a set of dots in a plane: each holds all that lies nearer to its dot than to any other. The line between two neighbours is then square to the face that they
//! share.

pub type P = [f64; 2];

pub fn apart(p: P, q: P) -> f64 {
    (p[0] - q[0]).hypot(p[1] - q[1])
}

/// What lies nearer to dot `i` than to any other: its corners in order, each with the dot on the other side of the line that starts there. Only dots within `reach` count.
pub fn nearest(dots: &[P], i: usize, reach: f64) -> Vec<(P, usize)> {
    let p = dots[i];
    let mut others: Vec<(f64, usize)> =
        dots.iter().enumerate().filter(|(j, q)| *j != i && (q[0] - p[0]).abs() < reach).map(|(j, q)| (apart(*q, p), j)).filter(|o| o.0 < reach).collect();
    others.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut cell: Vec<(P, usize)> = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]].map(|c| ([p[0] + reach * c[0], p[1] + reach * c[1]], usize::MAX)).to_vec();
    for (far, j) in others {
        if far > 2.0 * cell.iter().map(|c| apart(c.0, p)).fold(0.0, f64::max) {
            break;
        }
        let past: Vec<f64> = cell.iter().map(|(v, _)| (0..2).map(|d| (v[d] - p[d]) * (dots[j][d] - p[d])).sum::<f64>() - 0.5 * far * far).collect();
        let n = cell.len();
        cell = (0..n)
            .flat_map(|a| {
                let b = (a + 1) % n;
                let cut = || {
                    let t = past[a] / (past[a] - past[b]);
                    [0, 1].map(|d| cell[a].0[d] + t * (cell[b].0[d] - cell[a].0[d]))
                };
                match (past[a] <= 0.0, past[b] <= 0.0) {
                    (true, true) => vec![cell[a]],
                    (true, false) => vec![cell[a], (cut(), j)],
                    (false, true) => vec![(cut(), cell[a].1)],
                    (false, false) => vec![],
                }
            })
            .collect();
    }
    cell
}
