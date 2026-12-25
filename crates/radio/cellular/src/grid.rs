//! The hexagonal grid in axial coordinates `(q, r)`: channel groups of a cluster `(i, j)`, co-channel cells, and an
//! SVG drawing of the reuse pattern.

use std::collections::HashMap;

/// Axial coordinates of a hexagon; neighbours differ by (1, 0), (0, 1), (−1, 1) and their opposites.
pub type Hex = (i32, i32);

/// Squared distance between the centres of two hexagons, in units of the distance between neighbours (`√3·R`).
pub fn dist2((q, r): Hex) -> i32 {
    q * q + q * r + r * r
}

// --8<-- [start:groups]
/// Group (0 to N − 1) of every cell within `rings` of the origin for the cluster `(i, j)`. Co-channel cells form the
/// lattice spanned by `u = (i, j)` and `u` turned by 60°, `v = (−j, i + j)`; its cells per period are exactly
/// `det(u, v) = i² + ij + j² = N`. Each cell is reduced into the parallelogram spanned by `u, v`, and the reduced
/// position names the group. The origin gets group 0.
pub fn reuse_pattern(i: i32, j: i32, rings: i32) -> Vec<(Hex, usize)> {
    let reduce = |h: Hex| coset(i, j, h);
    let mut names: HashMap<(i32, i32), usize> = HashMap::new();
    names.insert(reduce((0, 0)), 0);
    let mut cells = Vec::new();
    for q in -rings..=rings {
        for r in (-rings).max(-q - rings)..=rings.min(-q + rings) {
            let len = names.len();
            let g = *names.entry(reduce((q, r))).or_insert(len);
            cells.push(((q, r), g));
        }
    }
    cells
}

/// Which coset of the co-channel lattice of `(i, j)` the cell is in: solve `(q, r) = a·u + b·v` with Cramer's rule and
/// keep the numerators modulo `N` (the fractional parts of `a` and `b`). Equal keys, same channel group.
pub fn coset(i: i32, j: i32, (q, r): Hex) -> (i32, i32) {
    let n = i * i + i * j + j * j;
    let (u, v) = ((i, j), (-j, i + j));
    ((q * v.1 - r * v.0).rem_euclid(n), (u.0 * r - u.1 * q).rem_euclid(n))
}

/// The six nearest co-channel cells of the origin: `u` turned by multiples of 60°.
pub fn first_tier(i: i32, j: i32) -> Vec<Hex> {
    let rot = |(q, r): Hex| (-r, q + r);
    std::iter::successors(Some((i, j)), |&h| Some(rot(h))).take(6).collect()
}
// --8<-- [end:groups]

/// SVG of the pattern: every cell with its group number, the origin's co-channel cells highlighted, and the
/// reuse distance `D` drawn from the origin to one of them.
pub fn reuse_svg(i: i32, j: i32, rings: i32) -> String {
    let size = 22.0; // hexagon radius in pixels
    let s3 = 3f64.sqrt();
    let centre = |(q, r): Hex| (size * s3 * (q as f64 + r as f64 / 2.0), size * 1.5 * r as f64);
    let cells = reuse_pattern(i, j, rings);
    let span = size * (s3 * rings as f64 + 1.0) + 4.0;
    let mut out = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"{:.1} {:.1} {:.1} {:.1}\" font-family=\"sans-serif\" \
         font-size=\"11\" text-anchor=\"middle\">\n",
        -span,
        -span,
        2.0 * span,
        2.0 * span
    );
    let mut labels = String::new();
    for &(h, g) in &cells {
        let (x, y) = centre(h);
        let corners: Vec<String> = (0..6)
            .map(|k| {
                let a = std::f64::consts::PI / 3.0 * k as f64 + std::f64::consts::PI / 6.0;
                format!("{:.1},{:.1}", x + size * a.cos(), y + size * a.sin())
            })
            .collect();
        let fill = match (h, g) {
            ((0, 0), _) => "#1d4ed8",
            (_, 0) => "#93c5fd",
            _ => "#f8fafc",
        };
        let text = if h == (0, 0) { "#ffffff" } else { "#0f172a" };
        out += &format!(
            "<polygon points=\"{}\" fill=\"{fill}\" stroke=\"#64748b\" stroke-width=\"1\"/>\n",
            corners.join(" ")
        );
        labels += &format!(
            "<text x=\"{x:.1}\" y=\"{:.1}\" fill=\"{text}\">{}</text>\n",
            y + 4.0,
            g + 1
        );
    }
    // The reuse distance under the labels, so it does not hide them.
    let (dx, dy) = centre((i, j));
    out += &format!(
        "<line x1=\"0\" y1=\"0\" x2=\"{dx:.1}\" y2=\"{dy:.1}\" stroke=\"#dc2626\" stroke-width=\"2\"/>\
         <text x=\"{:.1}\" y=\"{:.1}\" fill=\"#dc2626\" font-weight=\"bold\">D</text>\n",
        dx / 2.0 + 8.0,
        dy / 2.0 - 6.0
    );
    out += &labels;
    out += "</svg>\n";
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_cluster_tiles_the_plane() {
        for (n, i, j) in crate::cluster_sizes(21) {
            let (i, j) = (i as i32, j as i32);
            let cells = reuse_pattern(i, j, 8);
            let groups: std::collections::HashSet<usize> = cells.iter().map(|c| c.1).collect();
            assert_eq!(groups.len() as u32, n, "N = {n}");
            // The six first-tier cells share the origin's group, all at distance D = √(3N)·R.
            for h in first_tier(i, j) {
                assert_eq!(dist2(h), n as i32);
                assert!(cells.contains(&(h, 0)));
            }
            // No co-channel cell is closer than D.
            assert!(cells
                .iter()
                .filter(|c| c.1 == 0 && c.0 != (0, 0))
                .all(|c| dist2(c.0) >= n as i32));
        }
    }

    #[test]
    fn svg_has_one_polygon_per_cell() {
        let svg = reuse_svg(2, 1, 4);
        assert_eq!(svg.matches("<polygon").count(), 61); // 1 + 6 + 12 + 18 + 24
        assert!(svg.starts_with("<svg") && svg.ends_with("</svg>\n"));
    }
}
