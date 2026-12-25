//! Turbo codes: two recursive systematic convolutional (RSC) encoders, the second fed through an interleaver, and
//! iterative decoding with two BCJR (log-MAP) decoders that exchange extrinsic information.

use fdt_math::Rng;

// --8<-- [start:rsc]
/// The RSC of UMTS: memory 3, feedback `1 + D² + D³`, parity `1 + D + D³`. State bits: `a(k−1), a(k−2), a(k−3)`.
/// Returns `(parity bit, next state)` for input `u` in state `s`.
fn rsc_step(s: usize, u: u8) -> (u8, usize) {
    let a = u ^ (s >> 1 & 1) as u8 ^ (s >> 2 & 1) as u8;
    let p = a ^ (s & 1) as u8 ^ (s >> 2 & 1) as u8;
    (p, (a as usize | s << 1) & 7)
}

fn rsc_encode(u: &[u8]) -> Vec<u8> {
    let mut s = 0;
    u.iter()
        .map(|&b| {
            let (p, next) = rsc_step(s, b);
            s = next;
            p
        })
        .collect()
}

/// A rate-1/3 turbo code of block length `k` with a random interleaver.
pub struct Turbo {
    pub perm: Vec<usize>,
}

impl Turbo {
    pub fn new(k: usize, rng: &mut Rng) -> Self {
        let mut perm: Vec<usize> = (0..k).collect();
        for i in (1..k).rev() {
            perm.swap(i, rng.below(i as u64 + 1) as usize);
        }
        Turbo { perm }
    }

    /// Systematic bits, parity of the first encoder, parity of the second (on the interleaved bits).
    pub fn encode(&self, u: &[u8]) -> (Vec<u8>, Vec<u8>, Vec<u8>) {
        let interleaved: Vec<u8> = self.perm.iter().map(|&i| u[i]).collect();
        (u.to_vec(), rsc_encode(u), rsc_encode(&interleaved))
    }
}
// --8<-- [end:rsc]

// --8<-- [start:bcjr]
/// `ln(eᵃ + eᵇ)` computed safely: the Jacobian logarithm of log-MAP.
fn max_star(a: f64, b: f64) -> f64 {
    if a == f64::NEG_INFINITY || b == f64::NEG_INFINITY {
        return a.max(b); // −∞ − (−∞) would be NaN
    }
    a.max(b) + (-(a - b).abs()).exp().ln_1p()
}

/// BCJR in the log domain for one RSC. Inputs are LLRs `ln P(0)/P(1)` of the systematic bits, of the parity bits and
/// a priori information on the message bits. Forward metrics `α`, backward metrics `β` (the trellis is not
/// terminated, so every final state is equally likely), and for each bit the a posteriori LLR. Returns the
/// extrinsic part: what this decoder learned beyond its own inputs.
fn bcjr(sys: &[f64], par: &[f64], apriori: &[f64]) -> Vec<f64> {
    let k = sys.len();
    let neg = f64::NEG_INFINITY;
    // γ for input u from state s: half the LLRs, signed +1 for bit 0 and −1 for bit 1.
    let gamma = |t: usize, s: usize, u: u8| {
        let (p, next) = rsc_step(s, u);
        let sign = |b: u8| 1.0 - 2.0 * b as f64;
        (0.5 * (sign(u) * (sys[t] + apriori[t]) + sign(p) * par[t]), next)
    };
    let mut alpha = vec![[neg; 8]; k + 1];
    alpha[0][0] = 0.0;
    for t in 0..k {
        for s in 0..8 {
            for u in 0..2 {
                let (g, next) = gamma(t, s, u);
                alpha[t + 1][next] = max_star(alpha[t + 1][next], alpha[t][s] + g);
            }
        }
        let m = alpha[t + 1].iter().cloned().fold(neg, f64::max); // normalize to avoid drifting
        alpha[t + 1].iter_mut().for_each(|a| *a -= m);
    }
    let mut beta = vec![[0.0; 8]; k + 1];
    for t in (0..k).rev() {
        let mut b = [neg; 8];
        for (s, bs) in b.iter_mut().enumerate() {
            for u in 0..2 {
                let (g, next) = gamma(t, s, u);
                *bs = max_star(*bs, g + beta[t + 1][next]);
            }
        }
        let m = b.iter().cloned().fold(neg, f64::max);
        beta[t] = b.map(|x| x - m);
    }
    (0..k)
        .map(|t| {
            let mut l = [neg; 2];
            for (s, &a) in alpha[t].iter().enumerate() {
                for u in 0..2 {
                    let (g, next) = gamma(t, s, u);
                    l[u as usize] = max_star(l[u as usize], a + g + beta[t + 1][next]);
                }
            }
            l[0] - l[1] - sys[t] - apriori[t]
        })
        .collect()
}

impl Turbo {
    /// Iterative decoding: decoder 1 passes its extrinsic LLRs, interleaved, as a priori information to decoder 2,
    /// which passes its own back, deinterleaved. Inputs are channel LLRs; returns the decided message bits.
    pub fn decode(&self, sys: &[f64], par1: &[f64], par2: &[f64], iterations: usize) -> Vec<u8> {
        let k = sys.len();
        let sys2: Vec<f64> = self.perm.iter().map(|&i| sys[i]).collect();
        let mut ext2 = vec![0.0; k]; // in natural order
        let mut ext1 = vec![0.0; k];
        for _ in 0..iterations {
            ext1 = bcjr(sys, par1, &ext2);
            let a2: Vec<f64> = self.perm.iter().map(|&i| ext1[i]).collect();
            let e2 = bcjr(&sys2, par2, &a2);
            for (j, &i) in self.perm.iter().enumerate() {
                ext2[i] = e2[j];
            }
        }
        (0..k).map(|i| (sys[i] + ext1[i] + ext2[i] < 0.0) as u8).collect()
    }
}
// --8<-- [end:bcjr]

/// Bit error rate over BPSK on AWGN at `ebn0` (linear, per information bit) with rate 1/3.
pub fn turbo_ber(code: &Turbo, ebn0: f64, blocks: usize, iterations: usize, rng: &mut Rng) -> f64 {
    let k = code.perm.len();
    let sigma2 = 1.0 / (2.0 / 3.0 * ebn0);
    let mut errors = 0;
    for _ in 0..blocks {
        let u: Vec<u8> = (0..k).map(|_| rng.below(2) as u8).collect();
        let (s, p1, p2) = code.encode(&u);
        let mut llr = |bits: &[u8]| -> Vec<f64> {
            bits.iter()
                .map(|&b| 2.0 * (1.0 - 2.0 * b as f64 + sigma2.sqrt() * rng.normal()) / sigma2)
                .collect()
        };
        let (ls, l1, l2) = (llr(&s), llr(&p1), llr(&p2));
        errors += code
            .decode(&ls, &l1, &l2, iterations)
            .iter()
            .zip(&u)
            .filter(|(a, b)| a != b)
            .count();
    }
    errors as f64 / (blocks * k) as f64
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn noiseless_round_trip() {
        let mut rng = Rng::new(1);
        let code = Turbo::new(64, &mut rng);
        let u: Vec<u8> = (0..64).map(|_| rng.below(2) as u8).collect();
        let (s, p1, p2) = code.encode(&u);
        let llr = |b: &[u8]| b.iter().map(|&x| 4.0 * (1.0 - 2.0 * x as f64)).collect::<Vec<_>>();
        assert_eq!(code.decode(&llr(&s), &llr(&p1), &llr(&p2), 2), u);
    }

    #[test]
    fn iterations_help() {
        let mut rng = Rng::new(2);
        let code = Turbo::new(1024, &mut rng);
        // At 1 dB (rate 1/3), one iteration leaves errors that eight iterations clean up.
        let one = turbo_ber(&code, fdt_math::from_db(1.0), 10, 1, &mut Rng::new(3));
        let eight = turbo_ber(&code, fdt_math::from_db(1.0), 10, 8, &mut Rng::new(3));
        assert!(eight < one / 10.0, "{one} {eight}");
        assert!(eight < 1e-3, "{eight}");
    }
}
