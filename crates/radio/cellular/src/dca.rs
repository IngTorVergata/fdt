//! Fixed against dynamic channel assignment on a hexagonal grid wrapped into a torus (no edge effects).

use crate::grid::{coset, dist2, Hex};
use fdt_math::Rng;
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap};

/// `l × l` cells on a torus and, for each, the cells closer than the reuse distance of cluster `(i, j)`.
pub fn torus(i: i32, j: i32, l: i32) -> (Vec<Hex>, Vec<Vec<usize>>) {
    let n = i * i + i * j + j * j;
    assert!(l % n == 0, "the torus must hold whole clusters");
    let cells: Vec<Hex> = (0..l).flat_map(|q| (0..l).map(move |r| (q, r))).collect();
    let wrapped = |a: Hex, b: Hex| {
        let shifts = [-l, 0, l];
        shifts
            .iter()
            .flat_map(|&dq| shifts.iter().map(move |&dr| dist2((a.0 - b.0 + dq, a.1 - b.1 + dr))))
            .min()
            .unwrap()
    };
    let near = cells
        .iter()
        .map(|&a| {
            (0..cells.len())
                .filter(|&b| cells[b] != a && wrapped(a, cells[b]) < n)
                .collect()
        })
        .collect();
    (cells, near)
}

// --8<-- [start:dca]
/// `l × l` cells on a torus, `channels` channels in all, Poisson calls of `load` Erlang per cell, exponential holding
/// times. A channel may be used in two cells only if they are at least the reuse distance of cluster `(i, j)` apart.
/// Fixed assignment (FCA) gives each cell the `channels / N` channels of its group; dynamic assignment (DCA) lets a
/// cell take the lowest-numbered channel that neither it nor any interfering cell is using. Returns the blocking.
#[allow(clippy::too_many_arguments)]
pub fn simulate_assignment(
    i: i32,
    j: i32,
    l: i32,
    channels: usize,
    load: f64,
    dynamic: bool,
    calls: usize,
    rng: &mut Rng,
) -> f64 {
    let (cells, near) = torus(i, j, l);
    let mut groups: HashMap<(i32, i32), usize> = HashMap::new();
    let per_cell = channels / (i * i + i * j + j * j) as usize;
    let fixed: Vec<std::ops::Range<usize>> = cells
        .iter()
        .map(|&h| {
            let len = groups.len();
            let g = *groups.entry(coset(i, j, h)).or_insert(len);
            g * per_cell..(g + 1) * per_cell
        })
        .collect();
    let mut busy = vec![vec![false; channels]; cells.len()];
    let mut ends: BinaryHeap<Reverse<(u64, usize, usize)>> = BinaryHeap::new(); // (end time, cell, channel)
    let (mut t, mut blocked) = (0.0f64, 0usize);
    for _ in 0..calls {
        t += rng.exponential(load * cells.len() as f64);
        while let Some(&Reverse((end, c, ch))) = ends.peek() {
            if f64::from_bits(end) > t {
                break;
            }
            ends.pop();
            busy[c][ch] = false;
        }
        let c = rng.below(cells.len() as u64) as usize;
        let pick = if dynamic {
            (0..channels).find(|&ch| !busy[c][ch] && near[c].iter().all(|&o| !busy[o][ch]))
        } else {
            fixed[c].clone().find(|&ch| !busy[c][ch])
        };
        match pick {
            Some(ch) => {
                busy[c][ch] = true;
                ends.push(Reverse(((t + rng.exponential(1.0)).to_bits(), c, ch)));
            }
            None => blocked += 1,
        }
    }
    blocked as f64 / calls as f64
}
// --8<-- [end:dca]

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_fixed_plan_never_interferes() {
        let (cells, near) = torus(2, 1, 14);
        for (a, list) in near.iter().enumerate() {
            assert_eq!(list.len(), 18); // two rings of neighbours
            assert!(list.iter().all(|&b| coset(2, 1, cells[a]) != coset(2, 1, cells[b])));
        }
    }

    #[test]
    fn fixed_is_erlang_b_and_dynamic_wins_at_light_load() {
        let mut rng = Rng::new(9);
        // 70 channels, N = 7: 10 per cell. At 4 Erlang per cell FCA blocks Erlang B(4, 10) = 0.53%.
        let fca = simulate_assignment(2, 1, 7, 70, 4.0, false, 400_000, &mut rng);
        assert!((fca - 0.0053).abs() < 0.0015, "{fca}");
        let dca = simulate_assignment(2, 1, 7, 70, 4.0, true, 400_000, &mut rng);
        assert!(dca < fca, "{dca} vs {fca}");
        // Under heavy load the greedy dynamic choice packs channels badly and loses.
        let (f, d) = (
            simulate_assignment(2, 1, 7, 70, 9.0, false, 200_000, &mut rng),
            simulate_assignment(2, 1, 7, 70, 9.0, true, 200_000, &mut rng),
        );
        assert!(d > f, "{d} vs {f}");
    }
}
