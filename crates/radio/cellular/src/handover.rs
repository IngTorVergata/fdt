//! Handover between two base stations with hysteresis, on a path with spatially correlated shadowing.

use fdt_math::Rng;
use fdt_propagation::correlated_shadowing;

/// What a walk from one base station to the other produced, averaged over many walks.
#[derive(Clone, Copy, Debug)]
pub struct HandoverStats {
    /// Handovers per walk (1 is the ideal; more is ping-pong).
    pub handovers: f64,
    /// Where the first handover happened, as a fraction of the distance between the stations (0.5 = midway).
    pub first_at: f64,
    /// Fraction of the path spent below `min_db` of received power from the serving station.
    pub outage: f64,
}

// --8<-- [start:handover]
/// A mobile walks from station A (at 0) to station B (at `distance_m`), sampling every `step_m`. The power from each
/// station falls as `10·γ·log10(d)` and has its own shadowing, correlated over `decorrelation_m` (Gudmundson). The
/// mobile moves to the other station when it is stronger by more than `hysteresis_db`. Power is in dB relative to
/// the value at 1 m.
#[allow(clippy::too_many_arguments)]
pub fn simulate_handover(
    distance_m: f64,
    step_m: f64,
    gamma: f64,
    sigma_db: f64,
    decorrelation_m: f64,
    hysteresis_db: f64,
    min_db: f64,
    walks: usize,
    rng: &mut Rng,
) -> HandoverStats {
    let samples = (distance_m / step_m) as usize;
    let (mut handovers, mut first_at, mut below) = (0usize, 0.0, 0usize);
    for _ in 0..walks {
        let (sa, sb) = (
            correlated_shadowing(samples, step_m, decorrelation_m, sigma_db, rng),
            correlated_shadowing(samples, step_m, decorrelation_m, sigma_db, rng),
        );
        let (mut serving_b, mut first) = (false, 1.0);
        for k in 0..samples {
            let x = (k as f64 + 0.5) * step_m;
            let pa = -10.0 * gamma * x.log10() + sa[k];
            let pb = -10.0 * gamma * (distance_m - x).log10() + sb[k];
            let (serving, other) = if serving_b { (pb, pa) } else { (pa, pb) };
            if other > serving + hysteresis_db {
                serving_b = !serving_b;
                handovers += 1;
                first = f64::min(first, x / distance_m);
            }
            below += ((if serving_b { pb } else { pa }) < min_db) as usize;
        }
        first_at += first;
    }
    HandoverStats {
        handovers: handovers as f64 / walks as f64,
        first_at: first_at / walks as f64,
        outage: below as f64 / (samples * walks) as f64,
    }
}
// --8<-- [end:handover]

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hysteresis_trades_ping_pong_for_delay() {
        let mut rng = Rng::new(10);
        let run = |h, rng: &mut Rng| simulate_handover(2000.0, 5.0, 3.5, 8.0, 50.0, h, -110.0, 400, rng);
        let (none, some, much) = (run(0.0, &mut rng), run(4.0, &mut rng), run(12.0, &mut rng));
        // Without hysteresis every shadowing wiggle flips the link: more than 20 handovers per walk.
        assert!(
            none.handovers > 20.0 && none.handovers > 2.0 * some.handovers,
            "{none:?} {some:?}"
        );
        assert!(much.handovers < some.handovers / 2.0);
        // More hysteresis, later handovers: the mobile clings to a station that is already weaker.
        assert!(much.first_at > none.first_at + 0.1 && much.outage > none.outage);
    }
}
