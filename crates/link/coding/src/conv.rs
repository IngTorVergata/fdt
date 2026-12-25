//! Feed-forward convolutional codes of rate `1/n` and the Viterbi decoder (hard and soft decision).
//!
//! The shift register holds the current input in bit 0 and the input `i` steps ago in bit `i`; generator `g`
//! (written in octal as usual) taps the register, and each output bit is the parity of `register & g`.

/// A rate-`1/gens.len()` code with constraint length `k` (register of `k` bits, `2^(k−1)` states).
#[derive(Clone, Debug)]
pub struct ConvCode {
    pub k: u32,
    pub gens: Vec<u32>,
}

impl ConvCode {
    /// The textbook code `(7, 5)₈`, `K = 3`, rate 1/2, free distance 5.
    pub fn k3() -> Self {
        ConvCode {
            k: 3,
            gens: vec![0o7, 0o5],
        }
    }
    /// The NASA/802.11 code `(171, 133)₈`, `K = 7`, rate 1/2, free distance 10.
    pub fn k7() -> Self {
        ConvCode {
            k: 7,
            gens: vec![0o171, 0o133],
        }
    }

    fn states(&self) -> usize {
        1 << (self.k - 1)
    }
    /// Output bits and next state for `input` leaving `state`.
    fn step(&self, state: usize, input: u8) -> (Vec<u8>, usize) {
        let reg = ((state as u32) << 1) | input as u32;
        let out = self.gens.iter().map(|g| ((reg & g).count_ones() % 2) as u8).collect();
        (out, (reg as usize) & (self.states() - 1))
    }

    /// Encode and append `k − 1` zero tail bits so the trellis ends in state 0.
    pub fn encode(&self, bits: &[u8]) -> Vec<u8> {
        let mut state = 0;
        let mut out = Vec::with_capacity((bits.len() + self.k as usize - 1) * self.gens.len());
        for &b in bits.iter().chain(std::iter::repeat(&0).take(self.k as usize - 1)) {
            let (o, next) = self.step(state, b);
            out.extend(o);
            state = next;
        }
        out
    }

    // --8<-- [start:viterbi]
    /// Soft-decision Viterbi: `rx` holds one real sample per coded bit (bit 0 sent as +1, bit 1 as −1, plus noise);
    /// the branch metric is the squared Euclidean distance. Returns the `msg_len` most likely information bits.
    pub fn decode_soft(&self, rx: &[f64], msg_len: usize) -> Vec<u8> {
        let n = self.gens.len();
        let steps = rx.len() / n;
        let mut metric = vec![f64::INFINITY; self.states()];
        metric[0] = 0.0;
        // survivors[t][s] = (previous state, input bit) of the best path into s at step t + 1.
        let mut survivors = vec![vec![(0usize, 0u8); self.states()]; steps];
        for (t, chunk) in rx.chunks_exact(n).enumerate() {
            let mut next = vec![f64::INFINITY; self.states()];
            for s in (0..self.states()).filter(|&s| metric[s].is_finite()) {
                for bit in 0..2 {
                    let (out, ns) = self.step(s, bit);
                    let bm: f64 = out
                        .iter()
                        .zip(chunk)
                        .map(|(&o, &r)| (r - (1.0 - 2.0 * o as f64)).powi(2))
                        .sum();
                    if metric[s] + bm < next[ns] {
                        next[ns] = metric[s] + bm;
                        survivors[t][ns] = (s, bit);
                    }
                }
            }
            metric = next;
        }
        // The tail forced the encoder back to state 0: trace back from there.
        let mut bits = vec![0u8; steps];
        let mut s = 0;
        for t in (0..steps).rev() {
            let (prev, bit) = survivors[t][s];
            bits[t] = bit;
            s = prev;
        }
        bits.truncate(msg_len);
        bits
    }
    // --8<-- [end:viterbi]

    /// Hard-decision Viterbi: with ±1 inputs the Euclidean metric counts mismatches, i.e. the Hamming distance.
    pub fn decode_hard(&self, bits: &[u8], msg_len: usize) -> Vec<u8> {
        let rx: Vec<f64> = bits.iter().map(|&b| 1.0 - 2.0 * b as f64).collect();
        self.decode_soft(&rx, msg_len)
    }

    /// Free distance: the lightest path that leaves state 0 and comes back (Dijkstra on the state diagram).
    pub fn free_distance(&self) -> u32 {
        let weight = |o: Vec<u8>| o.iter().map(|&b| b as u32).sum::<u32>();
        let (first, s0) = self.step(0, 1);
        let mut dist = vec![u32::MAX; self.states()];
        let mut done = vec![false; self.states()];
        dist[s0] = weight(first);
        loop {
            let u = (0..self.states())
                .filter(|&s| !done[s])
                .min_by_key(|&s| dist[s])
                .unwrap();
            if u == 0 {
                return dist[0];
            }
            done[u] = true;
            for bit in 0..2 {
                let (o, v) = self.step(u, bit);
                dist[v] = dist[v].min(dist[u] + weight(o));
            }
        }
    }
}

/// Asymptotic coding gain on the AWGN channel: `R·d_free` with soft decisions, about half of it (in linear terms)
/// with hard decisions. In dB.
pub fn asymptotic_gain_db(rate: f64, d_free: u32, soft: bool) -> f64 {
    let g = rate * d_free as f64;
    fdt_math::db(if soft { g } else { g / 2.0 })
}

#[cfg(test)]
mod tests {
    use super::*;
    use fdt_math::Rng;

    #[test]
    fn known_free_distances() {
        assert_eq!(ConvCode::k3().free_distance(), 5);
        assert_eq!(ConvCode::k7().free_distance(), 10);
        assert!((asymptotic_gain_db(0.5, 5, true) - 3.98).abs() < 0.01);
    }

    #[test]
    fn impulse_response_of_7_5() {
        // A single 1 produces 11 10 11, then zeros.
        assert_eq!(ConvCode::k3().encode(&[1]), vec![1, 1, 1, 0, 1, 1]);
    }

    #[test]
    fn hard_viterbi_corrects_spread_errors() {
        let code = ConvCode::k3();
        let mut rng = Rng::new(9);
        let msg: Vec<u8> = (0..100).map(|_| rng.below(2) as u8).collect();
        let mut coded = code.encode(&msg);
        for p in [5, 40, 90, 150] {
            coded[p] ^= 1;
        }
        assert_eq!(code.decode_hard(&coded, msg.len()), msg);
    }

    #[test]
    fn soft_viterbi_on_noisy_samples() {
        let code = ConvCode::k7();
        let mut rng = Rng::new(5);
        let msg: Vec<u8> = (0..200).map(|_| rng.below(2) as u8).collect();
        let rx: Vec<f64> = code
            .encode(&msg)
            .iter()
            .map(|&b| 1.0 - 2.0 * b as f64 + 0.5 * rng.normal())
            .collect();
        assert_eq!(code.decode_soft(&rx, msg.len()), msg);
    }
}
