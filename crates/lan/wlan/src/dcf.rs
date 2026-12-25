//! DCF timing and performance. Times are in microseconds, rates in Mb/s (= bits per µs), sizes in bits.

use fdt_math::Rng;

/// PHY/MAC parameters of one 802.11 flavour.
#[derive(Clone, Copy, Debug)]
pub struct Phy {
    pub slot: f64,
    pub sifs: f64,
    pub difs: f64,
    /// Propagation delay δ.
    pub prop: f64,
    /// PHY preamble + header duration, paid by every frame.
    pub plcp: f64,
    /// Data rate.
    pub rate: f64,
    /// Rate of control frames (ACK, RTS, CTS).
    pub basic_rate: f64,
    /// MAC header + FCS.
    pub mac_header: f64,
    pub ack: f64,
    pub rts: f64,
    pub cts: f64,
    /// Minimum contention window `W` and number of doublings `m` (`CW_max = 2^m · W`).
    pub cw_min: u32,
    pub m: u32,
}

impl Phy {
    /// The FHSS parameters of Bianchi's paper (IEEE JSAC, 2000), 1 Mb/s.
    pub fn bianchi_fhss() -> Phy {
        Phy {
            slot: 50.0,
            sifs: 28.0,
            difs: 128.0,
            prop: 1.0,
            plcp: 128.0,
            rate: 1.0,
            basic_rate: 1.0,
            mac_header: 272.0,
            ack: 112.0,
            rts: 160.0,
            cts: 112.0,
            cw_min: 32,
            m: 5,
        }
    }
    /// 802.11b DSSS at 11 Mb/s, long preamble, control frames at 1 Mb/s.
    pub fn dot11b() -> Phy {
        Phy {
            slot: 20.0,
            sifs: 10.0,
            difs: 50.0,
            prop: 1.0,
            plcp: 192.0,
            rate: 11.0,
            basic_rate: 1.0,
            mac_header: 224.0,
            ack: 112.0,
            rts: 160.0,
            cts: 112.0,
            cw_min: 32,
            m: 5,
        }
    }
    /// 802.11a OFDM at 54 Mb/s, control frames at 24 Mb/s. The 20 µs preamble and header is modelled as a fixed
    /// time; the padding of the last OFDM symbol is ignored.
    pub fn dot11a() -> Phy {
        Phy {
            slot: 9.0,
            sifs: 16.0,
            difs: 34.0,
            prop: 1.0,
            plcp: 20.0,
            rate: 54.0,
            basic_rate: 24.0,
            mac_header: 224.0,
            ack: 112.0,
            rts: 160.0,
            cts: 112.0,
            cw_min: 16,
            m: 6,
        }
    }
    /// 802.11n, two spatial streams on 40 MHz with short guard interval (300 Mb/s), control frames at 24 Mb/s, HT
    /// mixed-format preamble of 40 µs. The acknowledgement field holds a compressed Block Ack (32 bytes).
    pub fn dot11n() -> Phy {
        Phy {
            slot: 9.0,
            sifs: 16.0,
            difs: 34.0,
            prop: 1.0,
            plcp: 40.0,
            rate: 300.0,
            basic_rate: 24.0,
            mac_header: 288.0,
            ack: 256.0,
            rts: 160.0,
            cts: 112.0,
            cw_min: 16,
            m: 6,
        }
    }
    /// The same PHY at another data rate (802.11b also offers 1, 2 and 5.5 Mb/s).
    pub fn at_rate(self, rate: f64) -> Phy {
        Phy { rate, ..self }
    }

    pub fn data_time(&self, payload: f64) -> f64 {
        self.plcp + (self.mac_header + payload) / self.rate
    }

    // --8<-- [start:ampdu]
    /// `T_s` and `T_c` of an A-MPDU of `k` frames (802.11n): one preamble for all, each frame with its own 4-byte
    /// delimiter, MAC header and FCS, and one Block Ack for all. `k = 1` is not the same as a plain frame (delimiter
    /// and Block Ack are still there).
    pub fn ampdu_ts_tc(&self, payload: f64, k: u32, rts_cts: bool) -> (f64, f64) {
        // data_time adds one MAC header back: the aggregate is k × (delimiter + header + payload) after the preamble.
        let aggregate = (32.0 + self.mac_header + payload) * k as f64 - self.mac_header;
        self.ts_tc(aggregate, rts_cts)
    }
    // --8<-- [end:ampdu]
    pub fn control_time(&self, bits: f64) -> f64 {
        self.plcp + bits / self.basic_rate
    }

    // --8<-- [start:times]
    /// Duration of a successful transmission `T_s` and of a collision `T_c` (basic access or RTS/CTS).
    pub fn ts_tc(&self, payload: f64, rts_cts: bool) -> (f64, f64) {
        let (sifs, d) = (self.sifs, self.prop);
        let data_ack = self.data_time(payload) + sifs + d + self.control_time(self.ack) + self.difs + d;
        if rts_cts {
            let handshake = self.control_time(self.rts) + sifs + d + self.control_time(self.cts) + sifs + d;
            (handshake + data_ack, self.control_time(self.rts) + self.difs + d)
        } else {
            (data_ack, self.data_time(payload) + self.difs + d)
        }
    }
    // --8<-- [end:times]

    /// Duration field of an RTS: what the other stations put in their NAV (virtual carrier sense).
    pub fn rts_nav(&self, payload: f64) -> f64 {
        3.0 * self.sifs + self.control_time(self.cts) + self.data_time(payload) + self.control_time(self.ack)
    }

    /// One station alone, no collisions: the overhead of DIFS, the average backoff `(W − 1)/2` slots, PHY headers,
    /// SIFS and ACK. Returns the throughput in Mb/s.
    pub fn single_station_throughput(&self, payload: f64) -> f64 {
        let backoff = (self.cw_min as f64 - 1.0) / 2.0 * self.slot;
        let (ts, _) = self.ts_tc(payload, false);
        payload / (backoff + ts)
    }
}

// --8<-- [start:bianchi]
/// Transmission probability of one station given its collision probability `p`, from the stationary distribution of
/// Bianchi's chain: `τ = 2(1 − 2p) / ((1 − 2p)(W + 1) + pW(1 − (2p)^m))`, written without the removable 0/0 at
/// `p = 1/2`.
pub fn tau_given_p(p: f64, w: u32, m: u32) -> f64 {
    let w = w as f64;
    2.0 / (1.0 + w + p * w * (0..m).map(|i| (2.0 * p).powi(i as i32)).sum::<f64>())
}

/// Bianchi's fixed point: `τ` = probability that a station transmits in a slot, `p` = probability that one of its
/// transmissions collides, for `n` saturated stations.
pub fn bianchi_tau_p(n: u32, w: u32, m: u32) -> (f64, f64) {
    let tau = |p: f64| tau_given_p(p, w, m);
    // p = 1 − (1 − τ)^(n−1): f(p) = 1 − (1 − τ(p))^(n−1) − p decreases from ≥ 0 to < 0, so bisect.
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..100 {
        let p = 0.5 * (lo + hi);
        if 1.0 - (1.0 - tau(p)).powi(n as i32 - 1) > p {
            lo = p;
        } else {
            hi = p;
        }
    }
    let p = 0.5 * (lo + hi);
    (tau(p), p)
}

/// Saturation throughput in Mb/s:
/// `S = P_s·P_tr·E[P] / ((1 − P_tr)σ + P_tr·P_s·T_s + P_tr(1 − P_s)T_c)`.
pub fn bianchi_throughput(phy: &Phy, n: u32, payload: f64, rts_cts: bool) -> f64 {
    let (ts, tc) = phy.ts_tc(payload, rts_cts);
    bianchi_with_times(phy, n, payload, ts, tc)
}

/// The same formula for any `T_s`, `T_c` and bits delivered per success (for example an A-MPDU).
pub fn bianchi_with_times(phy: &Phy, n: u32, bits: f64, ts: f64, tc: f64) -> f64 {
    let (tau, _) = bianchi_tau_p(n, phy.cw_min, phy.m);
    let p_tr = 1.0 - (1.0 - tau).powi(n as i32);
    let p_s = n as f64 * tau * (1.0 - tau).powi(n as i32 - 1) / p_tr;
    p_s * p_tr * bits / ((1.0 - p_tr) * phy.slot + p_tr * p_s * ts + p_tr * (1.0 - p_s) * tc)
}
// --8<-- [end:bianchi]

/// Result of [`simulate_dcf`].
#[derive(Clone, Copy, Debug)]
pub struct DcfStats {
    pub tau: f64,
    pub p: f64,
    /// Mb/s
    pub throughput: f64,
}

/// Slot-by-slot simulation of `n` saturated stations running the backoff of the DCF, with the same convention as
/// Bianchi's chain (every station decrements its counter once per virtual slot, idle or busy). It does *not* assume
/// a constant, independent collision probability: comparing it with [`bianchi_tau_p`] tests that approximation.
pub fn simulate_dcf(phy: &Phy, n: usize, payload: f64, rts_cts: bool, slots: usize, rng: &mut Rng) -> DcfStats {
    let w = |stage: u32| (phy.cw_min << stage) as u64;
    let mut stage = vec![0u32; n];
    let mut counter: Vec<u64> = (0..n).map(|_| rng.below(w(0))).collect();
    let (ts, tc) = phy.ts_tc(payload, rts_cts);
    let (mut attempts, mut collisions, mut successes, mut time) = (0u64, 0u64, 0u64, 0.0);
    for _ in 0..slots {
        let tx: Vec<usize> = (0..n).filter(|&i| counter[i] == 0).collect();
        attempts += tx.len() as u64;
        match tx.len() {
            0 => time += phy.slot,
            1 => {
                time += ts;
                successes += 1;
            }
            k => {
                time += tc;
                collisions += k as u64;
            }
        }
        for i in 0..n {
            if counter[i] > 0 {
                counter[i] -= 1;
            } else {
                stage[i] = if tx.len() == 1 { 0 } else { (stage[i] + 1).min(phy.m) };
                counter[i] = rng.below(w(stage[i]));
            }
        }
    }
    DcfStats {
        tau: attempts as f64 / (n * slots) as f64,
        p: collisions as f64 / attempts as f64,
        throughput: successes as f64 * payload / time,
    }
}

// --8<-- [start:standard]
/// The DCF as the standard specifies it, unlike [`simulate_dcf`]: backoff counters are **frozen** while the medium
/// is busy (they only count idle slots), and a frame is dropped after `retry_limit` retransmissions. Comparing it
/// with [`bianchi_throughput`] measures the error of the model.
pub fn simulate_dcf_standard(
    phy: &Phy,
    n: usize,
    payload: f64,
    rts_cts: bool,
    retry_limit: u32,
    slots: usize,
    rng: &mut Rng,
) -> DcfStats {
    let w = |stage: u32| (phy.cw_min << stage.min(phy.m)) as u64;
    let mut stage = vec![0u32; n];
    let mut counter: Vec<u64> = (0..n).map(|_| rng.below(w(0))).collect();
    let (ts, tc) = phy.ts_tc(payload, rts_cts);
    let (mut attempts, mut collisions, mut successes, mut time) = (0u64, 0u64, 0u64, 0.0);
    for _ in 0..slots {
        let tx: Vec<usize> = (0..n).filter(|&i| counter[i] == 0).collect();
        attempts += tx.len() as u64;
        match tx.len() {
            0 => {
                time += phy.slot;
                counter.iter_mut().for_each(|c| *c -= 1); // an idle slot: everyone counts down
            }
            1 => {
                time += ts;
                successes += 1;
            }
            k => {
                time += tc;
                collisions += k as u64;
            }
        }
        // Busy slot: the others stay frozen. The transmitters draw a new counter.
        for &i in &tx {
            stage[i] = if tx.len() == 1 || stage[i] >= retry_limit {
                0
            } else {
                stage[i] + 1
            };
            counter[i] = rng.below(w(stage[i]));
        }
    }
    DcfStats {
        tau: attempts as f64 / (n * slots) as f64,
        p: collisions as f64 / attempts as f64,
        throughput: successes as f64 * payload / time,
    }
}
// --8<-- [end:standard]

/// Performance anomaly (Heusse et al., 2003): stations that take turns sending one frame each all get the same
/// throughput, dragged down by the slowest. Returns the Mb/s of each station, collisions ignored.
pub fn anomaly_per_station(phy: &Phy, payload: f64, rates: &[f64]) -> f64 {
    let round: f64 = rates
        .iter()
        .map(|&r| payload / phy.at_rate(r).single_station_throughput(payload))
        .sum();
    payload / round
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn aggregation_hides_the_overhead() {
        let phy = Phy::dot11n();
        let s = |k: u32, rts: bool| {
            let (ts, tc) = phy.ampdu_ts_tc(12_000.0, k, rts);
            bianchi_with_times(&phy, 10, 12_000.0 * k as f64, ts, tc)
        };
        // One 1500-byte frame per access at 300 Mb/s, 10 stations: a sixth of the rate. 32 frames: two thirds.
        assert!(s(1, false) < 0.2 * 300.0, "{}", s(1, false));
        assert!(s(32, false) > 0.65 * 300.0, "{}", s(32, false));
        assert!(s(4, false) > s(1, false) && s(32, false) > s(4, false));
        // Long aggregates make collisions expensive: RTS/CTS pays off.
        assert!(s(32, true) > s(32, false) && s(1, true) < s(1, false));
    }

    #[test]
    fn single_station_has_no_collisions() {
        let (tau, p) = bianchi_tau_p(1, 32, 5);
        assert!(p.abs() < 1e-9 && (tau - 2.0 / 33.0).abs() < 1e-9);
    }

    #[test]
    fn more_stations_more_collisions() {
        let mut last = 0.0;
        for n in [2, 5, 10, 20, 50] {
            let (_, p) = bianchi_tau_p(n, 32, 5);
            assert!(p > last);
            last = p;
        }
    }

    #[test]
    fn model_matches_simulation() {
        let phy = Phy::bianchi_fhss();
        let mut rng = Rng::new(4);
        for n in [5, 20] {
            let (tau, p) = bianchi_tau_p(n as u32, phy.cw_min, phy.m);
            let sim = simulate_dcf(&phy, n, 8184.0, false, 300_000, &mut rng);
            assert!((sim.p - p).abs() < 0.02, "n={n}: p sim {} model {p}", sim.p);
            assert!((sim.tau - tau).abs() / tau < 0.05);
            let s = bianchi_throughput(&phy, n as u32, 8184.0, false);
            assert!((sim.throughput - s).abs() / s < 0.03);
        }
    }

    #[test]
    fn standard_dcf_against_the_model() {
        // Freezing the counters and dropping after 7 retries: the model stays within a few percent.
        let phy = Phy::bianchi_fhss();
        let mut rng = Rng::new(31);
        for n in [5, 20] {
            let s = bianchi_throughput(&phy, n as u32, 8184.0, false);
            let sim = simulate_dcf_standard(&phy, n, 8184.0, false, 7, 300_000, &mut rng);
            assert!(
                (sim.throughput - s).abs() / s < 0.06,
                "n={n}: sim {} model {s}",
                sim.throughput
            );
        }
    }

    #[test]
    fn bianchi_chain_solved_numerically() {
        // Build the two-dimensional chain (stage i, counter k) for a given p and solve it: τ = Σ_i π(i, 0).
        let (w, m, p) = (8u32, 3u32, 0.3);
        let sizes: Vec<usize> = (0..=m).map(|i| (w << i) as usize).collect();
        let offset: Vec<usize> = sizes
            .iter()
            .scan(0, |acc, &s| {
                let o = *acc;
                *acc += s;
                Some(o)
            })
            .collect();
        let total: usize = sizes.iter().sum();
        let mut t = vec![vec![0.0; total]; total];
        for i in 0..=m as usize {
            for k in 0..sizes[i] {
                let from = offset[i] + k;
                if k > 0 {
                    t[from][from - 1] = 1.0;
                    continue;
                }
                for k2 in 0..sizes[0] {
                    t[from][offset[0] + k2] += (1.0 - p) / sizes[0] as f64;
                }
                let next = (i + 1).min(m as usize);
                for k2 in 0..sizes[next] {
                    t[from][offset[next] + k2] += p / sizes[next] as f64;
                }
            }
        }
        let pi = fdt_markov::Dtmc::new(t).stationary();
        let tau: f64 = (0..=m as usize).map(|i| pi[offset[i]]).sum();
        assert!(
            (tau - tau_given_p(p, w, m)).abs() < 1e-12,
            "{tau} vs {}",
            tau_given_p(p, w, m)
        );
    }

    #[test]
    fn dot11a_is_faster_but_overhead_still_dominates_short_frames() {
        let a = Phy::dot11a();
        let s1500 = a.single_station_throughput(12_000.0);
        assert!(s1500 > 25.0 && s1500 < 54.0 * 0.6, "{s1500}");
        assert!(a.single_station_throughput(512.0) < 54.0 * 0.15);
    }

    #[test]
    fn rts_cts_pays_off_with_many_stations_and_long_frames() {
        let phy = Phy::bianchi_fhss();
        assert!(bianchi_throughput(&phy, 50, 8184.0, true) > bianchi_throughput(&phy, 50, 8184.0, false));
        assert!(bianchi_throughput(&phy, 50, 8184.0, true) < 1.0);
    }

    #[test]
    fn overhead_of_802_11b() {
        // 1500-byte payload at 11 Mb/s: barely over half the nominal rate.
        let s = Phy::dot11b().single_station_throughput(12_000.0);
        assert!(s > 5.5 && s < 7.0, "{s}");
    }

    #[test]
    fn one_slow_station_slows_everyone() {
        let phy = Phy::dot11b();
        let fast = anomaly_per_station(&phy, 12_000.0, &[11.0, 11.0, 11.0, 11.0]);
        let mixed = anomaly_per_station(&phy, 12_000.0, &[11.0, 11.0, 11.0, 1.0]);
        assert!(mixed < 0.5 * fast);
    }

    #[test]
    fn nav_covers_the_whole_exchange() {
        let phy = Phy::dot11b();
        let (ts, _) = phy.ts_tc(12_000.0, true);
        assert!(phy.rts_nav(12_000.0) < ts);
    }
}
