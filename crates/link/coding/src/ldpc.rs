//! Low-density parity-check codes: Gallager's regular construction, encoding through Gaussian elimination of `H`, and
//! iterative decoding with belief propagation (sum-product) on the Tanner graph.

use fdt_math::Rng;

/// An LDPC code given by the checks of its sparse parity-check matrix.
pub struct Ldpc {
    pub n: usize,
    pub k: usize,
    /// For each check, the variables (bit positions) it involves.
    checks: Vec<Vec<usize>>,
    /// For each variable, `(check, position of the variable in that check's list)`.
    vars: Vec<Vec<(usize, usize)>>,
    /// Positions that carry the message.
    info: Vec<usize>,
    /// For each pivot position, the message positions whose XOR gives it.
    parity: Vec<(usize, Vec<usize>)>,
}

// --8<-- [start:gallager]
impl Ldpc {
    /// Gallager's regular `(wc, wr)` code of length `n`: every bit is in `wc` checks, every check has `wr` bits. The
    /// first band of checks takes consecutive bits, every other band a random permutation of them.
    pub fn gallager(n: usize, wc: usize, wr: usize, rng: &mut Rng) -> Ldpc {
        assert!(n % wr == 0, "n must be a multiple of wr");
        let mut checks = Vec::new();
        for band in 0..wc {
            let mut perm: Vec<usize> = (0..n).collect();
            if band > 0 {
                for i in (1..n).rev() {
                    perm.swap(i, rng.below(i as u64 + 1) as usize);
                }
            }
            checks.extend(perm.chunks(wr).map(|c| c.to_vec()));
        }
        Ldpc::from_checks(n, checks)
    }

    /// Build the code from the rows of `H`. Gauss–Jordan elimination over GF(2) finds `rank` pivot positions; the
    /// other `k = n − rank` positions carry the message and each pivot bit is the XOR of some of them.
    pub fn from_checks(n: usize, checks: Vec<Vec<usize>>) -> Ldpc {
        let words = n.div_ceil(64);
        let mut rows: Vec<Vec<u64>> = checks
            .iter()
            .map(|c| {
                let mut r = vec![0u64; words];
                c.iter().for_each(|&v| r[v / 64] ^= 1 << (v % 64));
                r
            })
            .collect();
        let bit = |r: &[u64], j: usize| r[j / 64] >> (j % 64) & 1 == 1;
        let mut pivots = Vec::new();
        for col in 0..n {
            let rank = pivots.len();
            let Some(p) = (rank..rows.len()).find(|&r| bit(&rows[r], col)) else {
                continue;
            };
            rows.swap(rank, p);
            let pivot_row = rows[rank].clone();
            for (r, row) in rows.iter_mut().enumerate() {
                if r != rank && bit(row, col) {
                    row.iter_mut().zip(&pivot_row).for_each(|(a, b)| *a ^= b);
                }
            }
            pivots.push(col);
        }
        let is_pivot: Vec<bool> = (0..n).map(|j| pivots.contains(&j)).collect();
        let info: Vec<usize> = (0..n).filter(|&j| !is_pivot[j]).collect();
        let parity = pivots
            .iter()
            .enumerate()
            .map(|(r, &p)| (p, info.iter().copied().filter(|&j| bit(&rows[r], j)).collect()))
            .collect();
        let mut vars = vec![Vec::new(); n];
        for (c, vs) in checks.iter().enumerate() {
            for (i, &v) in vs.iter().enumerate() {
                vars[v].push((c, i));
            }
        }
        Ldpc {
            n,
            k: info.len(),
            checks,
            vars,
            info,
            parity,
        }
    }

    pub fn encode(&self, msg: &[u8]) -> Vec<u8> {
        let mut c = vec![0u8; self.n];
        for (&pos, &m) in self.info.iter().zip(msg) {
            c[pos] = m;
        }
        for (p, deps) in &self.parity {
            c[*p] = deps.iter().fold(0, |acc, &j| acc ^ c[j]);
        }
        c
    }

    /// The message bits of a codeword.
    pub fn message(&self, c: &[u8]) -> Vec<u8> {
        self.info.iter().map(|&j| c[j]).collect()
    }

    pub fn is_codeword(&self, c: &[u8]) -> bool {
        self.checks
            .iter()
            .all(|vs| vs.iter().fold(0, |acc, &v| acc ^ c[v]) == 0)
    }
}
// --8<-- [end:gallager]

// --8<-- [start:bp]
impl Ldpc {
    /// Sum-product decoding. `llr[v] = ln P(bit v = 0) / P(bit v = 1)` from the channel. Each iteration every check
    /// tells each of its bits what the other bits imply (`tanh` rule), and every bit adds up the opinions of its
    /// other checks. Stops as soon as the hard decisions satisfy all the checks. Returns the decisions and the number
    /// of iterations used.
    pub fn decode(&self, llr: &[f64], max_iter: usize) -> (Vec<u8>, usize) {
        // Variable-to-check messages q and check-to-variable messages r, one per edge, indexed like `checks`.
        let mut q: Vec<Vec<f64>> = self
            .checks
            .iter()
            .map(|vs| vs.iter().map(|&v| llr[v]).collect())
            .collect();
        let mut r: Vec<Vec<f64>> = self.checks.iter().map(|vs| vec![0.0; vs.len()]).collect();
        let mut hard = vec![0u8; self.n];
        for iter in 1..=max_iter {
            for (qc, rc) in q.iter().zip(r.iter_mut()) {
                let t: Vec<f64> = qc.iter().map(|&x| (x / 2.0).tanh()).collect();
                for (i, out) in rc.iter_mut().enumerate() {
                    let prod: f64 = t.iter().enumerate().filter(|&(j, _)| j != i).map(|(_, x)| x).product();
                    *out = 2.0 * prod.clamp(-0.999_999_999_999, 0.999_999_999_999).atanh();
                }
            }
            for v in 0..self.n {
                let total = llr[v] + self.vars[v].iter().map(|&(c, i)| r[c][i]).sum::<f64>();
                hard[v] = (total < 0.0) as u8;
                for &(c, i) in &self.vars[v] {
                    q[c][i] = total - r[c][i];
                }
            }
            if self.is_codeword(&hard) {
                return (hard, iter);
            }
        }
        (hard, max_iter)
    }
}
// --8<-- [end:bp]

/// Bit error rate of the message bits over BPSK on AWGN at `ebn0` (linear, per information bit), from `blocks`
/// random codewords.
pub fn ldpc_ber(code: &Ldpc, ebn0: f64, blocks: usize, max_iter: usize, rng: &mut Rng) -> f64 {
    let rate = code.k as f64 / code.n as f64;
    let sigma2 = 1.0 / (2.0 * rate * ebn0);
    let mut errors = 0;
    for _ in 0..blocks {
        let msg: Vec<u8> = (0..code.k).map(|_| rng.below(2) as u8).collect();
        let llr: Vec<f64> = code
            .encode(&msg)
            .iter()
            .map(|&c| 2.0 * (1.0 - 2.0 * c as f64 + sigma2.sqrt() * rng.normal()) / sigma2)
            .collect();
        let (hard, _) = code.decode(&llr, max_iter);
        errors += code.message(&hard).iter().zip(&msg).filter(|(a, b)| a != b).count();
    }
    errors as f64 / (blocks * code.k) as f64
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn encoding_satisfies_every_check() {
        let mut rng = Rng::new(1);
        let code = Ldpc::gallager(96, 3, 6, &mut rng);
        assert!(code.k >= 48); // rank ≤ 48 rows; dependent rows only add message bits
        for _ in 0..20 {
            let msg: Vec<u8> = (0..code.k).map(|_| rng.below(2) as u8).collect();
            let c = code.encode(&msg);
            assert!(code.is_codeword(&c));
            assert_eq!(code.message(&c), msg);
        }
    }

    #[test]
    fn belief_propagation_corrects_noise() {
        let mut rng = Rng::new(2);
        let code = Ldpc::gallager(504, 3, 6, &mut rng);
        // Rate 1/2 at 2.5 dB: uncoded BPSK would make 1.4% errors; the LDPC code almost none.
        let ber = ldpc_ber(&code, fdt_math::from_db(2.5), 40, 50, &mut rng);
        assert!(ber < 1e-3, "{ber}");
        // At 0 dB, below what the code can handle, it fails.
        assert!(ldpc_ber(&code, 1.0, 10, 50, &mut rng) > 0.01);
    }
}
