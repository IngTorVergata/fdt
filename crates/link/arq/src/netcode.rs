//! Network coding on lossy links: the two-way relay (one XOR broadcast instead of two forwards), and random linear
//! network coding over GF(2) for a broadcast to many receivers, against plain retransmission.

use fdt_math::Rng;

/// Attempts until a transmission with loss probability `p` gets through.
fn attempts(p: f64, rng: &mut Rng) -> usize {
    (1..).find(|_| !rng.bernoulli(p)).unwrap()
}

// --8<-- [start:relay]
/// A and B exchange one packet each through relay R; every link loses a packet with probability `p` and the sender
/// repeats until it gets through. Without coding R forwards the two packets separately; with coding it broadcasts
/// `a ⊕ b` until both have it, and each end XORs out its own packet. Returns the mean transmissions per exchange.
pub fn relay_exchange(p: f64, coding: bool, exchanges: usize, rng: &mut Rng) -> f64 {
    let mut total = 0;
    for _ in 0..exchanges {
        total += attempts(p, rng) + attempts(p, rng); // A → R, B → R
        total += if coding {
            attempts(p, rng).max(attempts(p, rng)) // one broadcast heard by both: the slower decides
        } else {
            attempts(p, rng) + attempts(p, rng) // R → B, R → A
        };
    }
    total as f64 / exchanges as f64
}
// --8<-- [end:relay]

// --8<-- [start:rlnc]
/// A source sends `k ≤ 64` packets to `receivers` nodes, each losing every transmission independently with
/// probability `p`; feedback is perfect. Without coding each packet is repeated until all receivers have it. With
/// coding every transmission is a random combination (XOR of a random subset) of the `k` packets, and a receiver is
/// done when it has `k` independent combinations. Returns transmissions per packet.
pub fn broadcast_cost(k: usize, receivers: usize, p: f64, coding: bool, rng: &mut Rng) -> f64 {
    assert!((1..=64).contains(&k));
    if !coding {
        let total: usize = (0..k)
            .map(|_| (0..receivers).map(|_| attempts(p, rng)).max().unwrap())
            .sum();
        return total as f64 / k as f64;
    }
    // Each receiver keeps a basis of the coefficient vectors it has, reduced on their highest bit.
    let mut basis = vec![[0u64; 64]; receivers];
    let mut rank = vec![0usize; receivers];
    let mut sent = 0;
    while rank.iter().any(|&r| r < k) {
        let mask = if k == 64 { u64::MAX } else { (1 << k) - 1 };
        let coeffs = rng.next_u64() & mask;
        sent += 1;
        for r in 0..receivers {
            if rank[r] == k || rng.bernoulli(p) {
                continue;
            }
            let mut v = coeffs;
            while v != 0 {
                let top = 63 - v.leading_zeros() as usize;
                if basis[r][top] == 0 {
                    basis[r][top] = v; // independent of what it had: one more degree of freedom
                    rank[r] += 1;
                    break;
                }
                v ^= basis[r][top];
            }
        }
    }
    sent as f64 / k as f64
}
// --8<-- [end:rlnc]

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn relay_saves_a_quarter_without_losses_and_less_with_them() {
        let mut rng = Rng::new(1);
        assert_eq!(relay_exchange(0.0, false, 100, &mut rng), 4.0);
        assert_eq!(relay_exchange(0.0, true, 100, &mut rng), 3.0);
        // With p = 0.2: 4/(1−p) = 5 against 2/(1−p) + E[max of two geometrics] = 2.5 + 2/(1−p) − 1/(1−p²) = 3.958.
        let (plain, coded) = (
            relay_exchange(0.2, false, 200_000, &mut rng),
            relay_exchange(0.2, true, 200_000, &mut rng),
        );
        assert!(
            (plain - 5.0).abs() < 0.02 && (coded - 3.958).abs() < 0.02,
            "{plain} {coded}"
        );
    }

    #[test]
    fn coding_pays_more_with_more_receivers() {
        let mut rng = Rng::new(2);
        let gain = |n, rng: &mut Rng| {
            let plain: f64 = (0..200).map(|_| broadcast_cost(32, n, 0.1, false, rng)).sum::<f64>() / 200.0;
            let coded: f64 = (0..200).map(|_| broadcast_cost(32, n, 0.1, true, rng)).sum::<f64>() / 200.0;
            plain / coded
        };
        let (one, many) = (gain(1, &mut rng), gain(20, &mut rng));
        assert!(one < 1.0, "{one}"); // one receiver: coding only adds the GF(2) overhead
        assert!(many > 1.3, "{many}");
    }
}
