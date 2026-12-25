//! Sections 1.3 and 2.1 — multiple access: FDMA/TDMA channel counts, CDMA (Walsh codes, m-sequences and Gold codes,
//! asynchronous users with noise and near-far), ALOHA and slotted ALOHA (formulas and Monte Carlo), CSMA (non-, 1- and
//! p-persistent, with an event simulation), and the CSMA/CD rules of classic Ethernet (minimum frame, network diameter,
//! backoff, simulation).
//!
//! Throughputs are normalized: `G` is the offered load and `S` the successful load, both in frames per frame time.

use fdt_math::Rng;

/// Channels of a hybrid FDMA/TDMA system: `band / carrier spacing` carriers, minus guard carriers, times the slots per
/// carrier (GSM: 25 MHz / 200 kHz = 125, one guard → 124 carriers × 8 slots).
pub fn hybrid_channels(band_hz: f64, carrier_hz: f64, guard_carriers: u32, slots_per_carrier: u32) -> u32 {
    ((band_hz / carrier_hz).floor() as u32 - guard_carriers) * slots_per_carrier
}

// --8<-- [start:cdma]
/// Walsh–Hadamard codes of length `n` (a power of two): rows of the Sylvester matrix `H₂ₙ = [[Hₙ, Hₙ], [Hₙ, −Hₙ]]`.
/// Any two different rows are orthogonal: their chip-by-chip product sums to zero.
pub fn walsh_codes(n: usize) -> Vec<Vec<i32>> {
    assert!(n.is_power_of_two(), "Walsh codes need a power-of-two length");
    let mut h = vec![vec![1]];
    while h.len() < n {
        h = h
            .iter()
            .map(|r| [r.clone(), r.clone()].concat())
            .chain(h.iter().map(|r| [r.clone(), r.iter().map(|c| -c).collect()].concat()))
            .collect();
    }
    h
}

/// CDMA transmission: every user sends its bits (`+1`/`−1`) multiplied chip by chip by its own code, and the channel
/// adds all the signals together.
pub fn cdma_channel(users: &[(&[i32], &[i32])]) -> Vec<i32> {
    let len = users
        .iter()
        .map(|(bits, code)| bits.len() * code.len())
        .max()
        .unwrap_or(0);
    let mut chips = vec![0; len];
    for (bits, code) in users {
        for (i, &b) in bits.iter().enumerate() {
            for (j, &c) in code.iter().enumerate() {
                chips[i * code.len() + j] += b * c;
            }
        }
    }
    chips
}

/// CDMA reception: correlate each symbol period with the wanted code and normalize; orthogonality cancels the others.
pub fn cdma_despread(chips: &[i32], code: &[i32]) -> Vec<f64> {
    chips
        .chunks(code.len())
        .map(|sym| sym.iter().zip(code).map(|(a, b)| a * b).sum::<i32>() as f64 / code.len() as f64)
        .collect()
}
// --8<-- [end:cdma]

// --8<-- [start:mseq]
/// Maximal-length sequence (m-sequence) of a linear feedback shift register, as ±1 chips. `poly` has bit `i` set for
/// each term `xⁱ` of a primitive polynomial of degree `m` (e.g. `0b100101` = x⁵ + x² + 1); the recurrence is
/// `a(n + m) = Σ a(n + i)` (mod 2) over the lower terms. The period is `2^m − 1` and the sequence has one more `−1`
/// (bit 1) than `+1`.
pub fn m_sequence(poly: u32) -> Vec<i32> {
    let m = 31 - poly.leading_zeros() as usize;
    let len = (1 << m) - 1;
    let mut a = vec![0u8; len + m];
    a[0] = 1;
    for n in 0..len {
        a[n + m] = (0..m).filter(|&i| poly >> i & 1 == 1).fold(0, |x, i| x ^ a[n + i]);
    }
    a[..len].iter().map(|&b| 1 - 2 * b as i32).collect()
}

/// Gold codes from a preferred pair of m-sequences: `u`, `v` and `u ⊕ (v shifted by k)` for every `k`. Any two of them,
/// at any relative shift, have a cross-correlation of only three values (−1, −t, t − 2).
pub fn gold_codes(poly_u: u32, poly_v: u32) -> Vec<Vec<i32>> {
    let (u, v) = (m_sequence(poly_u), m_sequence(poly_v));
    let n = u.len();
    let mut codes = vec![u.clone(), v.clone()];
    codes.extend((0..n).map(|k| (0..n).map(|i| u[i] * v[(i + k) % n]).collect()));
    codes
}

/// Periodic correlation of two ±1 sequences of the same length at shift `k`.
pub fn correlation(x: &[i32], y: &[i32], k: usize) -> i32 {
    (0..x.len()).map(|i| x[i] * y[(i + k) % y.len()]).sum()
}
// --8<-- [end:mseq]

// --8<-- [start:cdmaasync]
/// One CDMA user on an asynchronous channel: its code, its delay in chips and its received amplitude.
pub struct CdmaUser<'a> {
    pub code: &'a [i32],
    pub delay: usize,
    pub amplitude: f64,
}

/// Bit error rate of every user when all send `bits` random bits at once, each shifted by its own delay, plus white
/// Gaussian noise of standard deviation `sigma` per chip. The receiver of user `k` knows its code and delay and
/// correlates over one bit. With chip amplitude `A` and `N` chips per bit, `Eb/N0 = A²N / (2σ²)`.
pub fn simulate_cdma(users: &[CdmaUser], sigma: f64, bits: usize, rng: &mut Rng) -> Vec<f64> {
    let n = users[0].code.len();
    assert!(users.iter().all(|u| u.delay < n), "delays are taken within one bit");
    let span = (bits + 1) * n;
    let data: Vec<Vec<i32>> = users
        .iter()
        .map(|_| (0..bits).map(|_| if rng.bernoulli(0.5) { 1 } else { -1 }).collect())
        .collect();
    let mut r: Vec<f64> = (0..span).map(|_| sigma * rng.normal()).collect();
    for (u, d) in users.iter().zip(&data) {
        for (i, &b) in d.iter().enumerate() {
            for (j, &c) in u.code.iter().enumerate() {
                r[u.delay + i * n + j] += u.amplitude * (b * c) as f64;
            }
        }
    }
    users
        .iter()
        .zip(&data)
        .map(|(u, d)| {
            let wrong = (0..bits)
                .filter(|&i| {
                    let z: f64 = (0..n).map(|j| r[u.delay + i * n + j] * u.code[j] as f64).sum();
                    (z > 0.0) != (d[i] > 0)
                })
                .count();
            wrong as f64 / bits as f64
        })
        .collect()
}

/// Gaussian approximation for `k` equal-power users with random-like codes of `n` chips, delayed by whole chips as in
/// [`simulate_cdma`]: every other user adds interference of variance `1/n` relative to the wanted bit, so
/// `BER ≈ Q(1 / √((k − 1)/n + N0/(2Eb)))`. With delays that are not multiples of a chip and rectangular chips the
/// variance drops to `1/(3n)` (Pursley's formula).
pub fn cdma_ber_gaussian(k: u32, n: u32, ebn0: f64) -> f64 {
    fdt_math::q(1.0 / ((k as f64 - 1.0) / n as f64 + 1.0 / (2.0 * ebn0)).sqrt())
}
// --8<-- [end:cdmaasync]

// --8<-- [start:aloha]
/// Pure ALOHA: a frame survives if no other frame starts in a window of two frame times, `S = G·e^(−2G)`.
pub fn pure_aloha(g: f64) -> f64 {
    g * (-2.0 * g).exp()
}

/// Slotted ALOHA: the vulnerable window shrinks to one slot, `S = G·e^(−G)`.
pub fn slotted_aloha(g: f64) -> f64 {
    g * (-g).exp()
}

/// Slotted ALOHA with `n` stations each transmitting with probability `p` per slot: `S = n·p·(1 − p)^(n−1)`.
pub fn slotted_aloha_finite(n: u32, p: f64) -> f64 {
    n as f64 * p * (1.0 - p).powi(n as i32 - 1)
}
// --8<-- [end:aloha]

/// Non-persistent CSMA (Kleinrock–Tobagi), `a` = propagation delay / frame time:
/// `S = G·e^(−aG) / (G(1 + 2a) + e^(−aG))`.
pub fn csma_nonpersistent(g: f64, a: f64) -> f64 {
    g * (-a * g).exp() / (g * (1.0 + 2.0 * a) + (-a * g).exp())
}

/// Slotted non-persistent CSMA: `S = a·G·e^(−aG) / (1 − e^(−aG) + a)`.
pub fn csma_nonpersistent_slotted(g: f64, a: f64) -> f64 {
    a * g * (-a * g).exp() / (1.0 - (-a * g).exp() + a)
}

/// Monte Carlo pure ALOHA: Poisson arrivals at rate `g` per frame time, unit-length frames. Returns the measured `S`.
pub fn simulate_pure_aloha(g: f64, frames: usize, rng: &mut Rng) -> f64 {
    let mut starts = Vec::with_capacity(frames);
    let mut t = 0.0;
    for _ in 0..frames {
        t += rng.exponential(g);
        starts.push(t);
    }
    // A frame is clean when its neighbours start at least one frame time away on both sides.
    let ok = (0..frames)
        .filter(|&i| {
            let before = i == 0 || starts[i] - starts[i - 1] >= 1.0;
            let after = i + 1 == frames || starts[i + 1] - starts[i] >= 1.0;
            before && after
        })
        .count();
    ok as f64 / t
}

/// Monte Carlo slotted ALOHA with Poisson(`g`) attempts per slot. Returns the measured `S`.
pub fn simulate_slotted_aloha(g: f64, slots: usize, rng: &mut Rng) -> f64 {
    let mut ok = 0;
    for _ in 0..slots {
        // Count the Poisson arrivals that fall inside one slot.
        let (mut t, mut k) = (rng.exponential(g), 0);
        while t < 1.0 {
            k += 1;
            t += rng.exponential(g);
        }
        ok += (k == 1) as usize;
    }
    ok as f64 / slots as f64
}

/// 1-persistent CSMA (Kleinrock–Tobagi): `S = G[1 + G + aG(1 + G + aG/2)]e^(−G(1+2a)) /
/// (G(1 + 2a) − (1 − e^(−aG)) + (1 + aG)e^(−G(1+a)))`. With `a = 0` its maximum is about 0.54.
pub fn csma_1_persistent(g: f64, a: f64) -> f64 {
    let num = g * (1.0 + g + a * g * (1.0 + g + a * g / 2.0)) * (-g * (1.0 + 2.0 * a)).exp();
    let den = g * (1.0 + 2.0 * a) - (1.0 - (-a * g).exp()) + (1.0 + a * g) * (-g * (1.0 + a)).exp();
    num / den
}

// --8<-- [start:ppersistent]
/// Slotted p-persistent CSMA (Kleinrock–Tobagi model): mini-slots of `a` frame times, Poisson arrivals at rate `g`. A
/// station with a frame waits for an idle channel, then transmits in each idle mini-slot with probability `p`; if
/// another station takes the channel first it reschedules, i.e. leaves and comes back in the Poisson stream. The number
/// `n` of waiting stations at the start of a mini-slot is a Markov chain: with `j ~ Bin(n, p)` transmitters, `j = 0`
/// costs one idle mini-slot and adds `Poisson(aG)` new stations, `j ≥ 1` a busy period of `1 + a` (a success if
/// `j = 1`) after which only the `Poisson((1 + a)G)` stations arrived meanwhile are waiting. `S` = mean successes /
/// mean duration per step. With `p = 1` this is exactly the slotted 1-persistent formula.
pub fn csma_p_persistent(g: f64, a: f64, p: f64) -> f64 {
    const N: usize = 160; // shortcut: truncated chain (the tail is lumped in the last state); raise if the backlog nears N
    let pois = |m: f64, k: usize| fdt_math::poisson_pmf(m, k as u64);
    let mut rows = vec![vec![0.0; N]; N];
    let (mut success, mut duration) = (vec![0.0; N], vec![0.0; N]);
    for n in 0..N {
        let pj = |j: usize| fdt_math::binomial_pmf(n as u64, j as u64, p);
        success[n] = pj(1);
        duration[n] = a + 1.0 - pj(0);
        for k in 0..N - n {
            rows[n][n + k] += pj(0) * pois(a * g, k);
        }
        for (k, x) in rows[n].iter_mut().enumerate() {
            *x += (1.0 - pj(0)) * pois((1.0 + a) * g, k);
        }
        let lost = 1.0 - rows[n].iter().sum::<f64>();
        rows[n][N - 1] += lost;
    }
    let pi = fdt_markov::Dtmc::new(rows).stationary();
    let dot = |v: &[f64]| pi.iter().zip(v).map(|(x, y)| x * y).sum::<f64>();
    dot(&success) / dot(&duration)
}

/// Monte Carlo of the same protocol, station by station: every waiting station flips its own coin in each idle
/// mini-slot. Runs for `time` frame times and returns the measured `S`.
pub fn simulate_csma_p_persistent(g: f64, a: f64, p: f64, time: f64, rng: &mut Rng) -> f64 {
    let poisson = |m: f64, rng: &mut Rng| {
        let (mut t, mut k) = (rng.exponential(1.0), 0);
        while t < m {
            k += 1;
            t += rng.exponential(1.0);
        }
        k
    };
    let (mut t, mut waiting, mut ok) = (0.0, 0usize, 0usize);
    while t < time {
        let j = (0..waiting).filter(|_| rng.bernoulli(p)).count();
        let d = if j == 0 { a } else { 1.0 + a };
        ok += (j == 1) as usize;
        waiting = if j == 0 { waiting } else { 0 } + poisson(d * g, rng);
        t += d;
    }
    ok as f64 / t
}
// --8<-- [end:ppersistent]

// --8<-- [start:csmasim]
/// Event simulation of unslotted CSMA with an explicit propagation delay `a` between every pair of stations: a
/// station senses a frame that started at `s` from `s + a` to `s + 1 + a`. Attempts arrive as a Poisson process of
/// rate `g` (the Kleinrock–Tobagi assumption). Non-persistent: an attempt that senses the channel busy is dropped (it
/// will come back as part of the Poisson stream). 1-persistent: it waits and transmits the moment the channel is
/// sensed idle, together with all the others that waited. A frame succeeds if no other starts within one frame time.
pub fn simulate_csma(g: f64, a: f64, persistent: bool, attempts: usize, rng: &mut Rng) -> f64 {
    let mut starts: Vec<f64> = Vec::new();
    // When does the channel, sensed at `t`, look idle again? `None` if it is idle now.
    let busy_until = |starts: &[f64], t: f64| {
        starts
            .iter()
            .rev()
            .take_while(|&&s| s > t - 2.0) // loose bound: the exact test is the filter, immune to rounding
            .filter(|&&s| s + a <= t && s + 1.0 + a > t)
            .map(|&s| s + 1.0 + a)
            .reduce(f64::max)
    };
    let (mut next, mut waiting, mut release) = (rng.exponential(g), 0, 0.0);
    for _ in 0..attempts {
        if waiting > 0 && release <= next {
            if let Some(end) = busy_until(&starts, release) {
                release = end; // a frame that started meanwhile keeps the channel busy
                continue;
            }
            starts.extend(std::iter::repeat(release).take(waiting));
            waiting = 0;
            continue;
        }
        let t = next;
        next += rng.exponential(g);
        match busy_until(&starts, t) {
            None => starts.push(t),
            Some(end) if persistent => {
                waiting += 1;
                release = end;
            }
            Some(_) => {}
        }
    }
    let ok = (0..starts.len())
        .filter(|&i| {
            let before = i == 0 || starts[i] - starts[i - 1] >= 1.0;
            let after = i + 1 == starts.len() || starts[i + 1] - starts[i] >= 1.0;
            before && after
        })
        .count();
    ok as f64 / starts.last().copied().unwrap_or(1.0)
}
// --8<-- [end:csmasim]

/// What [`simulate_aloha_backlog`] measured.
#[derive(Clone, Copy, Debug)]
pub struct BacklogStats {
    pub throughput: f64,
    pub mean_backlog: f64,
}

// --8<-- [start:backlog]
/// Slotted ALOHA with `m` stations and real retransmissions: an idle station generates a new frame with probability
/// `q_new` per slot and sends it at once; a backlogged station (whose frame collided) retries with probability
/// `q_retry`. Unlike the Poisson model, the offered load now depends on the backlog: with a large `q_retry` the
/// backlog grows, collisions multiply and the throughput collapses.
pub fn simulate_aloha_backlog(m: usize, q_new: f64, q_retry: f64, slots: usize, rng: &mut Rng) -> BacklogStats {
    let (mut backlog, mut ok, mut acc) = (0usize, 0usize, 0usize);
    for _ in 0..slots {
        let new = (0..m - backlog).filter(|_| rng.bernoulli(q_new)).count();
        let retries = (0..backlog).filter(|_| rng.bernoulli(q_retry)).count();
        match new + retries {
            1 => {
                ok += 1;
                if retries == 1 {
                    backlog -= 1;
                }
            }
            0 => {}
            _ => backlog += new, // the new frames collided: they join the backlog
        }
        acc += backlog;
    }
    BacklogStats {
        throughput: ok as f64 / slots as f64,
        mean_backlog: acc as f64 / slots as f64,
    }
}
// --8<-- [end:backlog]

// --8<-- [start:csmacd_sim]
/// CSMA/CD with `n` always-busy stations, in the slotted model of Metcalfe and Boggs: time is cut into contention
/// slots of `2τ`; in each slot the stations whose backoff counter is zero transmit. One transmitter: its frame takes
/// `T + τ` (that is `1/(2a) + 1/2` slots) and it starts again with counter 0. Two or more: the collision costs one
/// slot, and every colliding station draws a counter in `0..2^min(c,10)` after its `c`-th collision (dropping the
/// frame after 16). Backoff timers run in real time, frames included: after a long frame every station whose timer
/// expired transmits at once (1-persistence), which is where collisions come from. Returns the efficiency (time
/// spent on frames).
pub fn simulate_csma_cd(n: usize, a: f64, frames: usize, rng: &mut Rng) -> f64 {
    simulate_csma_cd_detailed(n, a, frames, rng).efficiency
}

/// What [`simulate_csma_cd_detailed`] measured.
#[derive(Clone, Debug)]
pub struct CsmaCdStats {
    pub efficiency: f64,
    /// Fraction of the frames sent by each station.
    pub share: Vec<f64>,
    /// Mean number of frames a station sends in a row before another one gets the channel.
    pub mean_run: f64,
}

/// Jain's fairness index of a set of shares: `(Σx)² / (n·Σx²)`, 1 when all are equal, `1/n` when one takes everything.
pub fn jain_index(x: &[f64]) -> f64 {
    x.iter().sum::<f64>().powi(2) / (x.len() as f64 * x.iter().map(|v| v * v).sum::<f64>())
}

/// [`simulate_csma_cd`] that also records who sent each frame, to measure fairness and the capture effect.
pub fn simulate_csma_cd_detailed(n: usize, a: f64, frames: usize, rng: &mut Rng) -> CsmaCdStats {
    let frame_slots = 1.0 / (2.0 * a);
    let mut counter = vec![0u64; n];
    let mut collisions = vec![0u32; n];
    let (mut time, mut sent) = (0.0, 0usize);
    let (mut per_station, mut runs, mut last) = (vec![0usize; n], 0usize, usize::MAX);
    while sent < frames {
        let tx: Vec<usize> = (0..n).filter(|&i| counter[i] == 0).collect();
        // Time passes for the stations still waiting, whatever happens on the channel.
        let elapsed = if tx.len() == 1 {
            (frame_slots + 0.5).ceil() as u64
        } else {
            1
        };
        for c in counter.iter_mut().filter(|c| **c > 0) {
            *c = c.saturating_sub(elapsed);
        }
        match tx.len() {
            0 => time += 1.0,
            1 => {
                time += frame_slots + 0.5;
                sent += 1;
                collisions[tx[0]] = 0;
                per_station[tx[0]] += 1;
                runs += (tx[0] != last) as usize;
                last = tx[0];
            }
            _ => {
                time += 1.0;
                for &i in &tx {
                    collisions[i] += 1;
                    if collisions[i] > 16 {
                        collisions[i] = 0; // give up on this frame, start a new one
                    }
                    counter[i] = if collisions[i] == 0 {
                        0
                    } else {
                        rng.below(1 << collisions[i].min(10))
                    };
                }
            }
        }
    }
    CsmaCdStats {
        efficiency: sent as f64 * frame_slots / time,
        share: per_station.iter().map(|&k| k as f64 / sent as f64).collect(),
        mean_run: sent as f64 / runs as f64,
    }
}
// --8<-- [end:csmacd_sim]

// --8<-- [start:csmacd]
/// CSMA/CD: a station must still be transmitting when the collision comes back, so a frame lasts at least one
/// round trip: `L_min = 2·τ·R`, with `τ = diameter / v`.
pub fn min_frame_bits(rate_bps: f64, diameter_m: f64, speed_mps: f64) -> f64 {
    2.0 * diameter_m / speed_mps * rate_bps
}

/// The largest network diameter compatible with a given minimum frame (the inverse of [`min_frame_bits`]).
pub fn max_diameter_m(rate_bps: f64, min_frame_bits: f64, speed_mps: f64) -> f64 {
    min_frame_bits / rate_bps * speed_mps / 2.0
}

/// Approximate CSMA/CD efficiency with many stations, `1 / (1 + 5a)`, `a = τ / T_frame`.
pub fn csma_cd_efficiency(a: f64) -> f64 {
    1.0 / (1.0 + 5.0 * a)
}

/// Truncated binary exponential backoff of IEEE 802.3: after the `n`-th collision wait a uniform number of slot
/// times in `0..2^min(n, 10)`; after 16 attempts the frame is dropped (`None`).
pub fn backoff_slots(collisions: u32, rng: &mut Rng) -> Option<u64> {
    if collisions == 0 || collisions > 16 {
        return None;
    }
    Some(rng.below(1 << collisions.min(10)))
}
// --8<-- [end:csmacd]

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::E;

    #[test]
    fn capture_effect() {
        let mut rng = Rng::new(12);
        // The winner restarts with counter 0 while the losers sit on long backoffs: it keeps the channel for many
        // frames in a row. With fair turns the mean run would be 1/(1 − 1/n) ≈ 1.05.
        let s = simulate_csma_cd_detailed(20, 0.1, 50_000, &mut rng);
        assert!(s.mean_run > 5.0, "{}", s.mean_run);
        assert!((s.share.iter().sum::<f64>() - 1.0).abs() < 1e-9);
        // Over many frames everybody gets a turn: long-term fairness hides the short-term unfairness.
        assert!(jain_index(&s.share) > 0.9);
        assert!((jain_index(&[1.0, 0.0, 0.0, 0.0]) - 0.25).abs() < 1e-12);
    }

    #[test]
    fn m_sequences_and_gold_codes() {
        let u = m_sequence(0b100101); // x^5 + x^2 + 1
        assert_eq!(u.len(), 31);
        assert_eq!(u.iter().sum::<i32>(), -1); // 16 ones (−1) and 15 zeros (+1)
        assert!((1..31).all(|k| correlation(&u, &u, k) == -1)); // ideal autocorrelation
                                                                // Preferred pair x^5 + x^2 + 1 and x^5 + x^4 + x^3 + x^2 + 1: 33 Gold codes, cross-correlation in {−1, −9, 7}.
        let gold = gold_codes(0b100101, 0b111101);
        assert_eq!(gold.len(), 33);
        for (i, x) in gold.iter().enumerate() {
            for y in &gold[i + 1..] {
                assert!((0..31).all(|k| [-1, -9, 7].contains(&correlation(x, y, k))));
            }
        }
    }

    #[test]
    fn asynchronous_cdma() {
        let mut rng = Rng::new(4);
        let walsh = walsh_codes(32);
        let gold = gold_codes(0b100101, 0b111101);
        let user = |code, delay, amplitude| CdmaUser { code, delay, amplitude };
        // Walsh codes: perfect when aligned, useless one chip off (row 2 delayed by one chip is minus row 3).
        assert_eq!(correlation(&walsh[3], &walsh[2], 31), -32);
        let ber = simulate_cdma(&[user(&walsh[3], 0, 1.0), user(&walsh[2], 0, 1.0)], 0.0, 2000, &mut rng);
        assert_eq!(ber, vec![0.0, 0.0]);
        let ber = simulate_cdma(&[user(&walsh[3], 0, 1.0), user(&walsh[2], 1, 1.0)], 0.0, 2000, &mut rng);
        assert!(ber[0] > 0.1, "{ber:?}"); // the interferer cancels the wanted bit whenever its two bits agree
                                          // Gold codes at random delays, 6 users, Eb/N0 = 8 dB: close to the Gaussian approximation.
        let sigma = (31.0 / (2.0 * fdt_math::from_db(8.0))).sqrt();
        let users: Vec<_> = (0..6).map(|k| user(&gold[k], 5 * k + 1, 1.0)).collect();
        let ber = simulate_cdma(&users, sigma, 20_000, &mut rng);
        let mean = ber.iter().sum::<f64>() / 6.0;
        let approx = cdma_ber_gaussian(6, 31, fdt_math::from_db(8.0));
        assert!(mean / approx > 0.5 && mean / approx < 2.0, "{mean} vs {approx}");
        // Near-far: an interferer 20 dB stronger ruins the weak user; equal received power (power control) fixes it.
        let weak = simulate_cdma(
            &[user(&gold[0], 0, 1.0), user(&gold[1], 7, 10.0)],
            sigma,
            20_000,
            &mut rng,
        )[0];
        let fixed = simulate_cdma(
            &[user(&gold[0], 0, 1.0), user(&gold[1], 7, 1.0)],
            sigma,
            20_000,
            &mut rng,
        )[0];
        assert!(weak > 0.1 && fixed < 0.01, "{weak} {fixed}");
    }

    #[test]
    fn p_persistent_chain() {
        // p = 1 reproduces the slotted 1-persistent formula of Kleinrock–Tobagi.
        let (g, a) = (1.0f64, 0.1f64);
        let kt = g * (-g * (1.0 + a)).exp() * (1.0 + a - (-a * g).exp())
            / ((1.0 + a) * (1.0 - (-a * g).exp()) + a * (-g * (1.0 + a)).exp());
        assert!((csma_p_persistent(g, a, 1.0) - kt).abs() < 1e-9);
        // p < 1: the station-by-station Monte Carlo agrees with the chain.
        let mut rng = Rng::new(3);
        for (g, p) in [(1.0, 0.1), (3.0, 0.03)] {
            let (s, sim) = (
                csma_p_persistent(g, 0.1, p),
                simulate_csma_p_persistent(g, 0.1, p, 200_000.0, &mut rng),
            );
            assert!((s - sim).abs() < 0.01, "G={g} p={p}: {s} vs {sim}");
        }
        // A small p avoids the pile-up after each frame and keeps the throughput up at high load.
        assert!(csma_p_persistent(10.0, 0.01, 0.03) > 0.7);
        assert!(csma_p_persistent(10.0, 0.01, 1.0) < 0.1);
    }

    #[test]
    fn event_simulation_matches_kleinrock_tobagi() {
        let mut rng = Rng::new(8);
        for (g, a) in [(0.5, 0.01), (2.0, 0.05), (5.0, 0.1)] {
            let sim = simulate_csma(g, a, false, 400_000, &mut rng);
            assert!(
                (sim - csma_nonpersistent(g, a)).abs() < 0.01,
                "non-persistent G={g}: {sim}"
            );
            let sim = simulate_csma(g, a, true, 400_000, &mut rng);
            assert!(
                (sim - csma_1_persistent(g, a)).abs() < 0.01,
                "1-persistent G={g}: {sim}"
            );
        }
    }

    #[test]
    fn one_persistent_csma() {
        // a = 0: S = G(1 + G)e^(−G)/(G + e^(−G)), maximum ≈ 0.538 near G = 1.03.
        let best = (1..400)
            .map(|i| csma_1_persistent(i as f64 / 100.0, 0.0))
            .fold(0.0, f64::max);
        assert!((best - 0.538).abs() < 0.002, "{best}");
        // Non-persistent wins at high load: waiting a random time avoids the pile-up at the end of each frame.
        assert!(csma_nonpersistent(10.0, 0.01) > csma_1_persistent(10.0, 0.01));
    }

    #[test]
    fn aloha_with_backlog_is_unstable_with_eager_retries() {
        let mut rng = Rng::new(17);
        let calm = simulate_aloha_backlog(50, 0.005, 0.02, 200_000, &mut rng);
        let eager = simulate_aloha_backlog(50, 0.005, 0.3, 200_000, &mut rng);
        assert!(calm.throughput > 0.2 && calm.mean_backlog < 10.0, "{calm:?}");
        assert!(eager.throughput < 0.1 && eager.mean_backlog > 30.0, "{eager:?}");
    }

    #[test]
    fn csma_cd_simulation_follows_the_trend() {
        let mut rng = Rng::new(19);
        let short = simulate_csma_cd(20, 0.01, 50_000, &mut rng);
        let long = simulate_csma_cd(20, 0.2, 50_000, &mut rng);
        assert!(short > 0.9 && long < short - 0.2, "{short} {long}");
        assert!((short - csma_cd_efficiency(0.01)).abs() < 0.05);
    }

    #[test]
    fn gsm_channels() {
        assert_eq!(hybrid_channels(25e6, 200e3, 1, 8), 992);
    }

    #[test]
    fn walsh_codes_are_orthogonal_and_separate_users() {
        let w = walsh_codes(8);
        for (i, a) in w.iter().enumerate() {
            for (j, b) in w.iter().enumerate() {
                let dot: i32 = a.iter().zip(b).map(|(x, y)| x * y).sum();
                assert_eq!(dot, if i == j { 8 } else { 0 });
            }
        }
        let (u1, u2, u3) = ([1, -1, 1], [-1, -1, 1], [1, 1, -1]);
        let chips = cdma_channel(&[(&u1, &w[1]), (&u2, &w[2]), (&u3, &w[5])]);
        assert_eq!(cdma_despread(&chips, &w[1]), vec![1.0, -1.0, 1.0]);
        assert_eq!(cdma_despread(&chips, &w[2]), vec![-1.0, -1.0, 1.0]);
        assert_eq!(cdma_despread(&chips, &w[5]), vec![1.0, 1.0, -1.0]);
        // A code nobody uses sees nothing.
        assert_eq!(cdma_despread(&chips, &w[7]), vec![0.0, 0.0, 0.0]);
    }

    #[test]
    fn aloha_maxima() {
        assert!((pure_aloha(0.5) - 1.0 / (2.0 * E)).abs() < 1e-12);
        assert!((slotted_aloha(1.0) - 1.0 / E).abs() < 1e-12);
        // Finite population, optimal p = 1/n, tends to 1/e.
        assert!((slotted_aloha_finite(1000, 1e-3) - 1.0 / E).abs() < 1e-3);
    }

    #[test]
    fn aloha_monte_carlo_matches_theory() {
        let mut rng = Rng::new(7);
        for g in [0.25, 0.5, 1.0] {
            assert!((simulate_pure_aloha(g, 200_000, &mut rng) - pure_aloha(g)).abs() < 0.01);
            assert!((simulate_slotted_aloha(g, 200_000, &mut rng) - slotted_aloha(g)).abs() < 0.01);
        }
    }

    #[test]
    fn csma_beats_aloha_when_a_is_small() {
        let s = csma_nonpersistent(5.0, 0.01);
        assert!(s > 0.75 && s < 1.0); // ≈ 0.786, against 0.37 for slotted ALOHA
        assert!(csma_nonpersistent_slotted(5.0, 0.01) > 0.8);
        // As a grows carrier sense loses its value.
        assert!(csma_nonpersistent(1.0, 1.0) < slotted_aloha(1.0));
    }

    #[test]
    fn classic_ethernet_numbers() {
        // 10 Mb/s, 512-bit slot: at 2·10⁸ m/s the round trip allows 5.12 km (before repeaters and margins).
        assert!((max_diameter_m(10e6, 512.0, 2e8) - 5120.0).abs() < 1e-9);
        assert!((min_frame_bits(10e6, 5120.0, 2e8) - 512.0).abs() < 1e-9);
        assert!((csma_cd_efficiency(0.0) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn backoff_range() {
        let mut rng = Rng::new(1);
        for n in 1..=16 {
            let max = 1u64 << n.min(10);
            for _ in 0..200 {
                assert!(backoff_slots(n, &mut rng).unwrap() < max);
            }
        }
        assert_eq!(backoff_slots(17, &mut rng), None);
    }
}
