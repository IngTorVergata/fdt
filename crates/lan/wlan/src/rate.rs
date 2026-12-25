//! Rate adaptation on 802.11a: the eight rates, their frame error rate from the BER formulas of section 5.3, and
//! three ways of choosing a rate frame by frame (ARF, a Minstrel-like sampler, and an oracle as the upper bound).

use crate::dcf::Phy;
use fdt_math::{from_db, Rng};
use fdt_modulation::{ber_antipodal, ber_qam};

// --8<-- [start:rates]
/// 802.11a: (Mb/s, constellation size, coding gain in dB of the convolutional code at that rate). The asymptotic
/// gains `10·log₁₀(r·d_free)` of the K = 7 code are 7.0, 6.0 and 5.7 dB for r = 1/2, 2/3, 3/4; at error rates of
/// practical interest they are about 2 dB lower.
// shortcut: a coding gain instead of decoding, fine for comparing rates; use fdt-coding's Viterbi for exact curves
pub const RATES_11A: [(f64, u32, f64); 8] = [
    (6.0, 2, 5.0),
    (9.0, 2, 3.7),
    (12.0, 4, 5.0),
    (18.0, 4, 3.7),
    (24.0, 16, 5.0),
    (36.0, 16, 3.7),
    (48.0, 64, 4.0),
    (54.0, 64, 3.7),
];

/// Frame error rate of `bits` bits at rate index `r` with SNR `snr_db` per subcarrier symbol. The code is modelled by
/// its coding gain: the decoded BER is the uncoded BER at `Eb/N0` raised by the gain, with `Eb` the energy per
/// information bit, `Eb/N0 = SNR / (log₂M · code rate)`.
pub fn frame_error_rate(r: usize, snr_db: f64, bits: f64) -> f64 {
    let (mbps, m, gain) = RATES_11A[r];
    let bits_per_symbol = (m as f64).log2();
    let code_rate = mbps / (12.0 * bits_per_symbol); // 48 data subcarriers × 250 k symbols/s = 12 M symbols/s
    let ebn0 = from_db(snr_db + gain) / (bits_per_symbol * code_rate);
    let ber = if m <= 4 { ber_antipodal(ebn0) } else { ber_qam(m, ebn0) };
    1.0 - (1.0 - ber.min(0.5)).powf(bits)
}
// --8<-- [end:rates]

#[derive(Clone, Copy, Debug)]
pub enum Algorithm {
    Fixed(usize),
    /// Auto Rate Fallback: up after 10 successes in a row, down after 2 failures in a row (or 1 after going up).
    Arf,
    /// Keeps a moving average of the success probability of every rate and uses the rate with the best expected
    /// throughput; one frame in ten tries a random faster rate to keep the averages fresh (sampling slower rates
    /// would cost more air time than it could ever reveal).
    Minstrel,
    /// Knows the SNR of the next frame and picks the best rate for it: the upper bound.
    Oracle,
}

// --8<-- [start:adapt]
/// One station alone sends frames of `payload` bits for `duration` µs; a frame sent at time `t` sees SNR `snr_db(t)`,
/// faded by Rayleigh block fading if `fading`. Each attempt costs DIFS, the mean initial backoff, the frame at the
/// chosen rate, SIFS and the ACK (or its time-out). Returns the throughput in Mb/s.
pub fn simulate_rate_adaptation(
    phy: &Phy,
    alg: Algorithm,
    snr_db: impl Fn(f64) -> f64,
    fading: bool,
    duration: f64,
    payload: f64,
    rng: &mut Rng,
) -> f64 {
    let bits = payload + phy.mac_header;
    let backoff = (phy.cw_min as f64 - 1.0) / 2.0 * phy.slot;
    let attempt: Vec<f64> = RATES_11A
        .iter()
        .map(|r| backoff + phy.at_rate(r.0).ts_tc(payload, false).0)
        .collect();
    let (mut rate, mut ok_run, mut fail_run, mut probing) = (0usize, 0u32, 0u32, false);
    let mut p_ok = [1.0f64; 8];
    let (mut time, mut delivered) = (0.0, 0usize);
    while time < duration {
        let snr = snr_db(time)
            + if fading {
                fdt_math::db(rng.exponential(1.0))
            } else {
                0.0
            };
        let best_for =
            |p: &dyn Fn(usize) -> f64| (0..8).max_by(|&a, &b| (p(a) / attempt[a]).total_cmp(&(p(b) / attempt[b])));
        let r = match alg {
            Algorithm::Fixed(r) => r,
            Algorithm::Arf => rate,
            Algorithm::Minstrel => {
                let best = best_for(&|r| p_ok[r]).unwrap();
                if best < 7 && rng.bernoulli(0.1) {
                    best + 1 + rng.below(7 - best as u64) as usize
                } else {
                    best
                }
            }
            Algorithm::Oracle => best_for(&|r| 1.0 - frame_error_rate(r, snr, bits)).unwrap(),
        };
        let ok = !rng.bernoulli(frame_error_rate(r, snr, bits));
        time += attempt[r];
        delivered += ok as usize;
        p_ok[r] = 0.9 * p_ok[r] + 0.1 * ok as u8 as f64;
        if ok {
            (ok_run, fail_run, probing) = (ok_run + 1, 0, false);
            if ok_run >= 10 && rate < 7 {
                (rate, ok_run, probing) = (rate + 1, 0, true);
            }
        } else {
            (ok_run, fail_run) = (0, fail_run + 1);
            if (fail_run >= 2 || probing) && rate > 0 {
                (rate, fail_run, probing) = (rate - 1, 0, false);
            }
        }
    }
    delivered as f64 * payload / time
}
// --8<-- [end:adapt]

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn faster_rates_need_more_snr() {
        // SNR where each rate loses 10% of 1500-byte frames: increasing with the rate.
        let need: Vec<f64> = (0..8)
            .map(|r| {
                (0..400)
                    .map(|i| i as f64 / 10.0)
                    .find(|&s| frame_error_rate(r, s, 12_000.0) < 0.1)
                    .unwrap()
            })
            .collect();
        assert!(need.windows(2).all(|w| w[0] <= w[1]), "{need:?}");
        assert!(need[0] < 6.0 && need[7] > 20.0, "{need:?}");
    }

    #[test]
    fn adaptation_beats_any_fixed_rate_on_a_walk() {
        // SNR falls from 30 dB to 0 dB in 10 s: no fixed rate is right all along.
        let phy = Phy::dot11a();
        let walk = |t: f64| 30.0 - 30.0 * t / 1e7;
        let mut rng = Rng::new(3);
        let mut run = |alg| simulate_rate_adaptation(&phy, alg, walk, false, 1e7, 12_000.0, &mut rng);
        let best_fixed = (0..8).map(|r| run(Algorithm::Fixed(r))).fold(0.0, f64::max);
        let (arf, minstrel, oracle) = (run(Algorithm::Arf), run(Algorithm::Minstrel), run(Algorithm::Oracle));
        assert!(
            arf > best_fixed && minstrel > best_fixed,
            "{arf} {minstrel} {best_fixed}"
        );
        assert!(oracle >= arf.max(minstrel) * 0.99);
    }
}
