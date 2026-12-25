//! Section 1.2 — transfer modes: TDM framing, circuit vs message vs packet switching (delays, set-up, blocking along a
//! path), statistical multiplexing, label switching (swap tables and MPLS label stacks) and onion routing (Tor).

pub mod onion;
pub use onion::{onion_peel, onion_wrap};

use std::collections::HashMap;

/// Bit rate of one TDM channel that owns `bits_per_slot` bits in every frame of duration `frame_s`.
pub fn tdm_channel_rate(bits_per_slot: u32, frame_s: f64) -> f64 {
    bits_per_slot as f64 / frame_s
}

/// Line rate of a TDM frame with `slots` slots of `bits_per_slot` bits, plus `extra_bits` of framing per frame.
pub fn tdm_line_rate(slots: u32, bits_per_slot: u32, extra_bits: u32, frame_s: f64) -> f64 {
    (slots * bits_per_slot + extra_bits) as f64 / frame_s
}

// --8<-- [start:delays]
/// A path of `hops` identical store-and-forward links of rate `rate_bps` and propagation delay `prop_s` each.
#[derive(Clone, Copy, Debug)]
pub struct Path {
    pub hops: u32,
    pub rate_bps: f64,
    pub prop_s: f64,
}

impl Path {
    /// Circuit switching: set up once, then the message flows at line rate through every node without stopping.
    pub fn circuit_delay(&self, setup_s: f64, message_bits: f64) -> f64 {
        setup_s + message_bits / self.rate_bps + self.hops as f64 * self.prop_s
    }

    /// Message switching: the whole message (plus one header) is stored and retransmitted at every hop.
    pub fn message_delay(&self, message_bits: f64, header_bits: f64) -> f64 {
        self.hops as f64 * ((message_bits + header_bits) / self.rate_bps + self.prop_s)
    }

    /// Packet switching: the message is cut into packets of `payload_bits`, each with its own header. Pipelining
    /// means the last packet leaves the source after `P` transmission times and then crosses `hops − 1` more links.
    pub fn packet_delay(&self, message_bits: f64, payload_bits: f64, header_bits: f64) -> f64 {
        let packets = (message_bits / payload_bits).ceil();
        let t_packet = (payload_bits + header_bits) / self.rate_bps;
        (packets + self.hops as f64 - 1.0) * t_packet + self.hops as f64 * self.prop_s
    }

    /// Payload size that minimizes [`Path::packet_delay`] (continuous approximation): `√(M·h / (H − 1))`.
    pub fn optimal_payload(&self, message_bits: f64, header_bits: f64) -> f64 {
        assert!(
            self.hops > 1,
            "with a single hop there is no pipelining: one packet is optimal"
        );
        (message_bits * header_bits / (self.hops as f64 - 1.0)).sqrt()
    }
}
// --8<-- [end:delays]

/// Statistical multiplexing: probability that more than `capacity` of `users` independent ON/OFF sources (each
/// active with probability `p_active`) are active at once, i.e. that a shared link of `capacity` peak rates overflows.
pub fn overflow_probability(users: u64, p_active: f64, capacity: u64) -> f64 {
    if capacity >= users {
        return 0.0; // an empty f64 sum would be -0.0
    }
    ((capacity + 1)..=users)
        .map(|k| fdt_math::binomial_pmf(users, k, p_active))
        .sum()
}

// --8<-- [start:label]
/// One label switching router: `(in port, in label) → (out port, out label)`.
#[derive(Default, Debug)]
pub struct LabelTable {
    entries: HashMap<(u16, u32), (u16, u32)>,
}

impl LabelTable {
    pub fn insert(&mut self, in_port: u16, in_label: u32, out_port: u16, out_label: u32) {
        self.entries.insert((in_port, in_label), (out_port, out_label));
    }
    /// Swap the label: an exact-match lookup, much simpler than a longest-prefix match on IP addresses.
    pub fn forward(&self, in_port: u16, in_label: u32) -> Option<(u16, u32)> {
        self.entries.get(&(in_port, in_label)).copied()
    }
}

/// Follow a label switched path through `routers` (each reached on the port the previous one chose, as given by
/// `links[i] = (out port of router i) → (in port of router i + 1)`). Returns the label seen on every hop.
pub fn trace_lsp(routers: &[LabelTable], links: &[(u16, u16)], in_port: u16, label: u32) -> Option<Vec<u32>> {
    let (mut port, mut label, mut seen) = (in_port, label, vec![label]);
    for (i, r) in routers.iter().enumerate() {
        let (out_port, out_label) = r.forward(port, label)?;
        label = out_label;
        seen.push(label);
        if let Some(&(from, to)) = links.get(i) {
            if from != out_port {
                return None; // the virtual circuit leaves on a port that does not lead to the next router
            }
            port = to;
        }
    }
    Some(seen)
}
// --8<-- [end:label]

// --8<-- [start:stack]
/// What an LSR does to the label stack.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LabelOp {
    /// Add a label on top (ingress, or entering a tunnel).
    Push(u32),
    /// Replace the top label.
    Swap(u32),
    /// Remove the top label (leaving a tunnel, or the last hop before the egress).
    Pop,
}

/// An MPLS router that works on the whole label stack: the key is the incoming port and the top label (`None` for an
/// unlabelled IP packet at the ingress), the value is the outgoing port and the operations to apply in order.
#[derive(Default, Debug)]
pub struct Lsr {
    entries: HashMap<(u16, Option<u32>), (u16, Vec<LabelOp>)>,
}

impl Lsr {
    pub fn insert(&mut self, in_port: u16, top: Option<u32>, out_port: u16, ops: Vec<LabelOp>) {
        self.entries.insert((in_port, top), (out_port, ops));
    }

    /// Apply the entry for this packet to its stack (top = last element); returns the outgoing port.
    pub fn forward(&self, in_port: u16, stack: &mut Vec<u32>) -> Option<u16> {
        let (out, ops) = self.entries.get(&(in_port, stack.last().copied()))?;
        for op in ops {
            match *op {
                LabelOp::Push(l) => stack.push(l),
                LabelOp::Swap(l) => *stack.last_mut()? = l,
                LabelOp::Pop => {
                    stack.pop()?;
                }
            }
        }
        Some(*out)
    }
}
// --8<-- [end:stack]

/// Blocking of a circuit that needs a free slot on every one of `links`, each blocked independently with its own
/// probability (e.g. Erlang B of each trunk group): `1 − Π(1 − B_i)`.
pub fn path_blocking(per_link: &[f64]) -> f64 {
    1.0 - per_link.iter().map(|b| 1.0 - b).product::<f64>()
}

// --8<-- [start:pathsim]
/// Blocking measured on a chain of `links` trunk groups of `circuits` each. Through calls (`through` Erlang) need a
/// circuit on every link; local calls (`local` Erlang per link) on one link only. Holding times are exponential with
/// mean 1. Returns the blocking of through calls and the blocking each link shows to its local calls.
pub fn simulate_path(
    links: usize,
    circuits: u32,
    through: f64,
    local: f64,
    calls: usize,
    rng: &mut fdt_math::Rng,
) -> (f64, Vec<f64>) {
    use std::cmp::Reverse;
    use std::collections::BinaryHeap;
    let mut busy = vec![0u32; links];
    // (end time, link used or `links` for a through call); positive f64 bits sort like the numbers.
    let mut ends: BinaryHeap<Reverse<(u64, usize)>> = BinaryHeap::new();
    let total = through + local * links as f64;
    let (mut t, mut offered, mut lost) = (0.0, vec![0u64; links + 1], vec![0u64; links + 1]);
    for _ in 0..calls {
        t += rng.exponential(total);
        while let Some(&Reverse((end, which))) = ends.peek() {
            if f64::from_bits(end) > t {
                break;
            }
            ends.pop();
            let used = if which == links { 0..links } else { which..which + 1 };
            busy[used].iter_mut().for_each(|b| *b -= 1);
        }
        let u = rng.uniform() * total;
        let which = if u < through {
            links
        } else {
            ((u - through) / local) as usize % links
        };
        let used = if which == links { 0..links } else { which..which + 1 };
        offered[which] += 1;
        if busy[used.clone()].iter().all(|&b| b < circuits) {
            busy[used].iter_mut().for_each(|b| *b += 1);
            ends.push(Reverse(((t + rng.exponential(1.0)).to_bits(), which)));
        } else {
            lost[which] += 1;
        }
    }
    let ratio = |i: usize| lost[i] as f64 / offered[i].max(1) as f64;
    (ratio(links), (0..links).map(ratio).collect())
}
// --8<-- [end:pathsim]

/// Set-up time of a circuit over `hops` switches: the SETUP crosses every hop (processing + propagation) and the
/// CONNECT comes back the same way.
pub fn setup_time(hops: u32, processing_s: f64, propagation_s: f64) -> f64 {
    2.0 * hops as f64 * (processing_s + propagation_s)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn label_stack_for_a_vpn() {
        // PE1 pushes the VPN label 100 and the transport label 17; P swaps 17 → 22; the penultimate hop pops the
        // transport label; PE2 sees only the VPN label, pops it and knows which customer the packet belongs to.
        let mut pe1 = Lsr::default();
        pe1.insert(1, None, 2, vec![LabelOp::Push(100), LabelOp::Push(17)]);
        let mut p = Lsr::default();
        p.insert(1, Some(17), 2, vec![LabelOp::Swap(22)]);
        let mut php = Lsr::default();
        php.insert(1, Some(22), 2, vec![LabelOp::Pop]);
        let mut pe2 = Lsr::default();
        pe2.insert(1, Some(100), 7, vec![LabelOp::Pop]);
        let mut stack = vec![];
        assert_eq!(pe1.forward(1, &mut stack), Some(2));
        assert_eq!(stack, vec![100, 17]);
        p.forward(1, &mut stack);
        assert_eq!(stack, vec![100, 22]);
        php.forward(1, &mut stack);
        assert_eq!(stack, vec![100]);
        assert_eq!(pe2.forward(1, &mut stack), Some(7));
        assert!(stack.is_empty());
        assert_eq!(p.forward(1, &mut vec![99]), None);
    }

    #[test]
    fn circuits_over_many_hops() {
        // Three trunk groups at 2% each: about 5.9% of the calls fail.
        assert!((path_blocking(&[0.02, 0.02, 0.02]) - 0.058808).abs() < 1e-6);
        assert!((setup_time(4, 5e-3, 1e-3) - 0.048).abs() < 1e-12);
    }

    #[test]
    fn links_carrying_the_same_calls_are_correlated() {
        let mut rng = fdt_math::Rng::new(5);
        // Only through traffic: the three links are always equally busy, so a path blocks exactly when one link does.
        let (b, per_link) = simulate_path(3, 10, 6.0, 0.0, 400_000, &mut rng);
        assert!((b - 0.0431).abs() < 0.004, "{b}"); // Erlang B(6, 10) = 0.0431
        assert!(per_link.iter().all(|&x| x == 0.0)); // no local calls were offered
        assert!(path_blocking(&[b; 3]) > 2.5 * b); // the product formula would say 12%
                                                   // Mostly local traffic: the links are nearly independent and the formula is close.
        let (b, per_link) = simulate_path(3, 10, 0.5, 5.5, 400_000, &mut rng);
        assert!((b / path_blocking(&per_link) - 1.0).abs() < 0.15, "{b} {per_link:?}");
    }

    #[test]
    fn e1_and_t1_frames() {
        // E1: 32 slots × 8 bit every 125 µs; T1: 24 × 8 + 1 framing bit.
        assert_eq!(tdm_line_rate(32, 8, 0, 125e-6), 2_048_000.0);
        assert!((tdm_line_rate(24, 8, 1, 125e-6) - 1_544_000.0).abs() < 1e-6);
        assert_eq!(tdm_channel_rate(8, 125e-6), 64_000.0);
    }

    #[test]
    fn packet_switching_pipelines() {
        let p = Path {
            hops: 3,
            rate_bps: 1e6,
            prop_s: 0.0,
        };
        let m = 1e6;
        // Message switching pays the full message on each of the 3 hops.
        assert!((p.message_delay(m, 0.0) - 3.0).abs() < 1e-12);
        // 1000 packets of 1000 bits: (1000 + 2) packet times.
        assert!((p.packet_delay(m, 1000.0, 0.0) - 1.002).abs() < 1e-12);
        // The optimum beats its neighbours.
        let h = 400.0;
        let best = p.optimal_payload(m, h);
        let d = |x: f64| p.packet_delay(m, x, h);
        assert!(d(best) <= d(best * 0.5) && d(best) <= d(best * 2.0));
    }

    #[test]
    fn statistical_multiplexing_classic_example() {
        // 35 users, each active 10% of the time, on a link that fits 10 at once.
        let p = overflow_probability(35, 0.1, 10);
        assert!((p - 4.243e-4).abs() < 1e-6);
    }

    #[test]
    fn lsp_swaps_labels_hop_by_hop() {
        let mut a = LabelTable::default();
        a.insert(1, 17, 2, 22);
        let mut b = LabelTable::default();
        b.insert(1, 22, 3, 5);
        let routers = [a, b];
        assert_eq!(trace_lsp(&routers, &[(2, 1)], 1, 17), Some(vec![17, 22, 5]));
        assert_eq!(trace_lsp(&routers, &[(2, 1)], 1, 99), None);
        assert_eq!(trace_lsp(&routers, &[(7, 1)], 1, 17), None);
    }
}
