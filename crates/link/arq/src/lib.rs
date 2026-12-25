//! Section 3.2 — Automatic Repeat reQuest: efficiency of Stop & Wait, Go-Back-N and Selective Repeat (formulas and a
//! slot-by-slot simulator), the window needed for continuous transmission, the bandwidth-delay product, HDLC, and
//! network coding on lossy links.

pub mod hdlc;
pub mod netcode;

use fdt_math::Rng;
use std::collections::{BTreeSet, VecDeque};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Protocol {
    StopAndWait,
    GoBackN(usize),
    SelectiveRepeat(usize),
}

/// Probability that a frame of `bits` bits has at least one error, with independent bit errors.
pub fn frame_error_probability(ber: f64, bits: f64) -> f64 {
    1.0 - (1.0 - ber).powf(bits)
}

/// Bandwidth-delay product: the bits "in flight" on a pipe of `rate_bps` and round trip `rtt_s`.
pub fn bandwidth_delay_product(rate_bps: f64, rtt_s: f64) -> f64 {
    rate_bps * rtt_s
}

/// Smallest window (in frames) that keeps the sender busy until the first ACK returns:
/// `W·T_f ≥ T_f + 2τ + T_ack`.
pub fn min_window(t_frame: f64, t_prop: f64, t_ack: f64) -> usize {
    ((t_frame + 2.0 * t_prop + t_ack) / t_frame - 1e-9).ceil() as usize
}

/// A window protocol sends at most one window per round trip: `min(R, W / RTT)` (e.g. TCP without window scaling:
/// 65 535 bytes per RTT).
pub fn window_limited_throughput(window_bits: f64, rtt_s: f64, rate_bps: f64) -> f64 {
    rate_bps.min(window_bits / rtt_s)
}

// --8<-- [start:efficiency]
/// Efficiency (fraction of time spent sending frames that are delivered) with frame error probability `p` and
/// `a = t_prop / t_frame`, ACKs instantaneous and never lost.
///
/// The Selective Repeat formula assumes that a lost frame never stalls the window: true only when the window also
/// covers the retransmission round trip (`W ≳ 2(1 + 2a)`). With smaller windows [`simulate`] gives less.
pub fn efficiency(protocol: Protocol, p: f64, a: f64) -> f64 {
    let k = 1.0 + 2.0 * a; // round trip, in frame times
    match protocol {
        Protocol::StopAndWait => (1.0 - p) / k,
        Protocol::GoBackN(w) => {
            let w = w as f64;
            if w >= k {
                (1.0 - p) / (1.0 + 2.0 * a * p)
            } else {
                w * (1.0 - p) / (k * (1.0 - p + w * p))
            }
        }
        Protocol::SelectiveRepeat(w) => (1.0 - p) * (w as f64 / k).min(1.0),
    }
}
// --8<-- [end:efficiency]

/// Slot-by-slot simulation: one slot per frame time, an ACK/NAK for the frame sent in slot `s` reaches the sender at
/// the start of slot `s + rtt_slots`. Returns the frames delivered in order to the receiver per slot.
pub fn simulate(protocol: Protocol, p: f64, rtt_slots: usize, slots: usize, rng: &mut Rng) -> f64 {
    let w = match protocol {
        Protocol::StopAndWait => 1,
        Protocol::GoBackN(w) | Protocol::SelectiveRepeat(w) => w,
    };
    let selective = matches!(protocol, Protocol::SelectiveRepeat(_));
    let (mut base, mut next, mut expected, mut delivered) = (0usize, 0usize, 0usize, 0usize);
    let mut in_flight: VecDeque<(usize, usize, bool)> = VecDeque::new(); // (seq, slot sent, received correctly)
    let mut acked = BTreeSet::new(); // selective repeat: ACKed above base
    let mut buffered = BTreeSet::new(); // selective repeat: received out of order
    let mut retransmit = VecDeque::new();
    for t in 0..slots {
        while in_flight.front().is_some_and(|&(_, sent, _)| sent + rtt_slots <= t) {
            let (seq, _, ok) = in_flight.pop_front().unwrap();
            if selective {
                if ok {
                    acked.insert(seq);
                } else {
                    retransmit.push_back(seq);
                }
            } else if ok {
                base = base.max(seq + 1); // cumulative ACK
            } else if seq >= base {
                // Go back: everything sent after the lost frame was discarded by the receiver.
                next = base;
                in_flight.clear();
            }
        }
        while acked.remove(&base) {
            base += 1;
        }
        let seq = match retransmit.pop_front() {
            Some(s) => s,
            None if next < base + w => {
                next += 1;
                next - 1
            }
            None => continue, // window full: the sender idles
        };
        let ok = !rng.bernoulli(p);
        // The receiver: Go-Back-N accepts only the frame it expects; Selective Repeat buffers anything correct.
        let accepted = ok && (selective || seq == expected);
        if accepted {
            buffered.insert(seq);
            while buffered.remove(&expected) {
                expected += 1;
                delivered += 1;
            }
        }
        in_flight.push_back((seq, t, accepted));
    }
    delivered as f64 / slots as f64
}

/// TCP throughput with random losses (Mathis et al.): `≈ (MSS/RTT)·√(3/2)/√p`, about `1.22·MSS/(RTT·√p)`.
pub fn tcp_throughput_with_loss(mss_bits: f64, rtt_s: f64, loss: f64) -> f64 {
    mss_bits / rtt_s * (1.5f64).sqrt() / loss.sqrt()
}

/// Parameters of [`simulate_detailed`].
#[derive(Clone, Copy, Debug)]
pub struct ArqConfig {
    pub protocol: Protocol,
    /// Probability that a frame is lost or corrupted.
    pub p_frame: f64,
    /// Probability that its ACK is lost.
    pub p_ack: f64,
    /// Round trip in frame times: the ACK of a frame arrives this many slots after it was sent.
    pub rtt_slots: usize,
    /// Retransmission timer in frame times (at least `rtt_slots`).
    pub timeout_slots: usize,
    /// Bits of the sequence number (`None`: unbounded numbers, no ambiguity).
    pub seq_bits: Option<u32>,
}

/// What [`simulate_detailed`] measured.
#[derive(Clone, Copy, Debug, Default)]
pub struct ArqStats {
    /// Frames delivered in order per slot.
    pub throughput: f64,
    pub transmissions: usize,
    /// Correct frames the receiver had already delivered or buffered (caused by lost ACKs).
    pub duplicates: usize,
    /// Old frames accepted as new because their sequence number, modulo `2^k`, fell in the receive window.
    pub misdeliveries: usize,
}

// --8<-- [start:detailed]
/// Like [`simulate`], with lost ACKs and sequence numbers modulo `2^k`. Every ACK is cumulative (it carries the next
/// number the receiver expects); with Selective Repeat it also names the frame it answers. A frame whose timer expires
/// before an ACK covers it is retransmitted (SR) or makes the sender go back (GBN). The receiver only sees
/// `seq mod 2^k`: if an old, retransmitted frame matches a number it expects as new, it is wrongly accepted, which is
/// what the window limits `2^k − 1` (GBN) and `2^(k−1)` (SR) prevent.
pub fn simulate_detailed(cfg: ArqConfig, slots: usize, rng: &mut Rng) -> ArqStats {
    assert!(
        cfg.timeout_slots >= cfg.rtt_slots,
        "the timer cannot expire before the ACK can arrive"
    );
    let w = match cfg.protocol {
        Protocol::StopAndWait => 1,
        Protocol::GoBackN(w) | Protocol::SelectiveRepeat(w) => w,
    };
    let selective = matches!(cfg.protocol, Protocol::SelectiveRepeat(_));
    let modulus = cfg.seq_bits.map(|k| 1usize << k);
    let mut st = ArqStats::default();
    let (mut base, mut next, mut expected, mut delivered) = (0usize, 0usize, 0usize, 0usize);
    // (seq, slot sent, cumulative ACK that will come back if any, ACK already processed)
    let mut in_flight: VecDeque<(usize, usize, Option<usize>, bool)> = VecDeque::new();
    let (mut acked, mut buffered, mut retransmit) = (BTreeSet::new(), BTreeSet::new(), VecDeque::new());
    for t in 0..slots {
        // ACKs that arrive now.
        for (seq, sent, ack, seen) in in_flight.iter_mut() {
            if let (Some(cum), false) = (*ack, *seen) {
                if *sent + cfg.rtt_slots <= t {
                    *seen = true;
                    base = base.max(cum);
                    if selective {
                        acked.insert(*seq);
                    }
                }
            }
        }
        while acked.remove(&base) {
            base += 1;
        }
        // Timers that expire now, for frames no ACK has covered.
        while in_flight
            .front()
            .is_some_and(|&(_, sent, _, _)| sent + cfg.timeout_slots <= t)
        {
            let (seq, ..) = in_flight.pop_front().unwrap();
            if seq < base || acked.contains(&seq) {
                continue;
            }
            if selective {
                retransmit.push_back(seq);
            } else {
                next = base; // go back
                in_flight.clear();
            }
        }
        let seq = match retransmit.pop_front() {
            Some(s) => s,
            None if next < base + w => {
                next += 1;
                next - 1
            }
            None => continue,
        };
        st.transmissions += 1;
        let mut ack = None;
        if !rng.bernoulli(cfg.p_frame) {
            // The receiver sees only seq mod M: which of the numbers it is waiting for does it match?
            let window = if selective { w } else { 1 };
            let matched = (expected..expected + window)
                .find(|&r| modulus.map_or(r == seq, |m| r % m == seq % m) && !buffered.contains(&r));
            match matched {
                Some(r) if r == seq => {
                    buffered.insert(seq);
                    while buffered.remove(&expected) {
                        expected += 1;
                        delivered += 1;
                    }
                }
                Some(_) => st.misdeliveries += 1, // an old frame taken for a new one
                None => st.duplicates += 1,       // already delivered (or buffered): discard, but ACK it again
            }
            if !rng.bernoulli(cfg.p_ack) {
                ack = Some(expected);
            }
        }
        in_flight.push_back((seq, t, ack, false));
    }
    st.throughput = delivered as f64 / slots as f64;
    st
}
// --8<-- [end:detailed]

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn continuous_transmission_window() {
        // Frame 1 ms, propagation 10 ms, ACK negligible: 21 frames in flight.
        assert_eq!(min_window(1e-3, 10e-3, 0.0), 21);
        assert_eq!(min_window(1.0, 0.0, 0.0), 1);
    }

    #[test]
    fn tcp_without_window_scaling() {
        // 64 KiB per 100 ms is about 5.2 Mb/s, whatever the link speed.
        let s = window_limited_throughput(65_535.0 * 8.0, 0.1, 1e9);
        assert!((s - 5.2428e6).abs() < 1e3);
        assert_eq!(bandwidth_delay_product(1e9, 0.1), 1e8);
    }

    #[test]
    fn frame_errors_from_bit_errors() {
        assert!((frame_error_probability(1e-4, 10_000.0) - 0.632).abs() < 1e-3);
    }

    #[test]
    fn simulation_matches_formulas() {
        let mut rng = Rng::new(11);
        let k = 5; // a = 2
        for p in [0.0, 0.05, 0.2] {
            for proto in [
                Protocol::StopAndWait,
                Protocol::GoBackN(8),
                Protocol::SelectiveRepeat(32),
            ] {
                let sim = simulate(proto, p, k, 400_000, &mut rng);
                let th = efficiency(proto, p, 2.0);
                assert!((sim - th).abs() < 0.01, "{proto:?} p={p}: sim {sim} vs theory {th}");
            }
        }
    }

    #[test]
    fn a_lost_frame_stalls_a_small_selective_repeat_window() {
        let mut rng = Rng::new(2);
        let small = simulate(Protocol::SelectiveRepeat(5), 0.1, 5, 200_000, &mut rng);
        let large = simulate(Protocol::SelectiveRepeat(32), 0.1, 5, 200_000, &mut rng);
        assert!(small < large - 0.05 && (large - 0.9).abs() < 0.01);
    }

    #[test]
    fn lost_acks_cost_throughput_and_create_duplicates() {
        let mut rng = Rng::new(3);
        let base = ArqConfig {
            protocol: Protocol::SelectiveRepeat(32),
            p_frame: 0.1,
            p_ack: 0.0,
            rtt_slots: 5,
            timeout_slots: 5,
            seq_bits: None,
        };
        let clean = simulate_detailed(base, 200_000, &mut rng);
        assert!((clean.throughput - 0.9).abs() < 0.01 && clean.duplicates == 0);
        let lossy = simulate_detailed(ArqConfig { p_ack: 0.2, ..base }, 200_000, &mut rng);
        assert!(lossy.duplicates > 10_000 && lossy.throughput < clean.throughput - 0.1);
        assert_eq!(lossy.misdeliveries, 0);
        // A timer a few slots longer than the round trip lets the next cumulative ACK cover a lost one.
        let patient = simulate_detailed(
            ArqConfig {
                p_ack: 0.2,
                timeout_slots: 8,
                ..base
            },
            200_000,
            &mut rng,
        );
        // Not all: after a lost frame the cumulative number stops, and only the individual ACKs remain.
        assert!(
            patient.duplicates < lossy.duplicates / 2,
            "{} {}",
            patient.duplicates,
            lossy.duplicates
        );
        assert!(patient.throughput > lossy.throughput);
    }

    #[test]
    fn go_back_n_with_a_patient_timer() {
        let mut rng = Rng::new(5);
        let cfg = |timeout_slots| ArqConfig {
            protocol: Protocol::GoBackN(16),
            p_frame: 0.0,
            p_ack: 0.3,
            rtt_slots: 5,
            timeout_slots,
            seq_bits: None,
        };
        // No frame is ever lost, only ACKs: with timeout = RTT every lost ACK makes GBN go back for nothing.
        let hasty = simulate_detailed(cfg(5), 100_000, &mut rng);
        // With 5 more slots a go-back needs 6 lost ACKs in a row (0.3⁶ ≈ 0.07%).
        let patient = simulate_detailed(cfg(10), 100_000, &mut rng);
        assert!(hasty.throughput < 0.6 && hasty.duplicates > 10_000, "{hasty:?}");
        assert!(patient.throughput > 0.97, "{patient:?}");
    }

    #[test]
    fn window_limits_of_the_sequence_numbers() {
        let mut rng = Rng::new(4);
        let run = |protocol, rng: &mut Rng| {
            let cfg = ArqConfig {
                protocol,
                p_frame: 0.2,
                p_ack: 0.3,
                rtt_slots: 9,
                timeout_slots: 9,
                seq_bits: Some(3),
            };
            simulate_detailed(cfg, 100_000, rng).misdeliveries
        };
        assert_eq!(run(Protocol::SelectiveRepeat(4), &mut rng), 0);
        assert!(run(Protocol::SelectiveRepeat(5), &mut rng) > 0);
        assert_eq!(run(Protocol::GoBackN(7), &mut rng), 0);
        assert!(run(Protocol::GoBackN(8), &mut rng) > 0);
    }

    #[test]
    fn tcp_with_losses() {
        // MSS 1460 B, RTT 100 ms, 1% loss: about 1.43 Mb/s, whatever the link.
        let s = tcp_throughput_with_loss(1460.0 * 8.0, 0.1, 0.01);
        assert!((s - 1.43e6).abs() < 0.01e6);
    }

    #[test]
    fn selective_repeat_never_worse_than_go_back_n() {
        for p in [0.01, 0.1, 0.3] {
            assert!(efficiency(Protocol::SelectiveRepeat(7), p, 5.0) >= efficiency(Protocol::GoBackN(7), p, 5.0));
        }
    }
}
