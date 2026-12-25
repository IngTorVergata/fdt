//! Linear block codes given by a generator matrix (bits as `0`/`1`), and the block interleaver.

use std::collections::HashMap;

/// A binary linear `(n, k)` code in systematic form: `G = [I_k | P]`, `H = [Pᵀ | I_(n−k)]`.
#[derive(Clone, Debug)]
pub struct LinearCode {
    pub n: usize,
    pub k: usize,
    pub g: Vec<Vec<u8>>,
    pub h: Vec<Vec<u8>>,
}

// --8<-- [start:linear]
impl LinearCode {
    /// Bring any generator matrix (rows = a basis of the code) to systematic form with Gauss–Jordan elimination over
    /// GF(2), then build `H`. Row operations do not change the code, only which message maps to which codeword.
    /// Fails if the first `k` columns are not independent (a column permutation would be needed).
    pub fn from_generator(mut g: Vec<Vec<u8>>) -> Result<Self, String> {
        let (k, n) = (g.len(), g[0].len());
        for col in 0..k {
            let pivot = (col..k)
                .find(|&r| g[r][col] == 1)
                .ok_or(format!("column {col} has no pivot"))?;
            g.swap(col, pivot);
            for r in 0..k {
                if r != col && g[r][col] == 1 {
                    let row = g[col].clone();
                    for (x, y) in g[r].iter_mut().zip(row) {
                        *x ^= y;
                    }
                }
            }
        }
        // H = [Pᵀ | I]: row i of H has P's column i, then a single 1.
        let h = (0..n - k)
            .map(|i| {
                (0..n)
                    .map(|j| if j < k { g[j][k + i] } else { (j - k == i) as u8 })
                    .collect()
            })
            .collect();
        Ok(LinearCode { n, k, g, h })
    }

    /// Codeword `c = m·G` (the message appears in the first `k` bits).
    pub fn encode(&self, msg: &[u8]) -> Vec<u8> {
        (0..self.n)
            .map(|j| msg.iter().zip(&self.g).fold(0, |acc, (&m, row)| acc ^ (m & row[j])))
            .collect()
    }

    /// Syndrome `s = r·Hᵀ`: all zeros exactly for codewords.
    pub fn syndrome(&self, r: &[u8]) -> Vec<u8> {
        self.h
            .iter()
            .map(|row| r.iter().zip(row).fold(0, |acc, (&a, &b)| acc ^ (a & b)))
            .collect()
    }

    pub fn min_distance(&self) -> usize {
        (1..1u32 << self.k)
            .map(|m| {
                let msg: Vec<u8> = (0..self.k).map(|i| ((m >> i) & 1) as u8).collect();
                self.encode(&msg).iter().filter(|&&b| b == 1).count()
            })
            .min()
            .unwrap()
    }

    /// Syndrome → coset leader, for every error pattern of weight `≤ t` (the lightest wins).
    pub fn syndrome_table(&self, t: usize) -> HashMap<Vec<u8>, Vec<u8>> {
        let mut table = HashMap::from([(vec![0; self.n - self.k], vec![0; self.n])]);
        let mut patterns: Vec<Vec<usize>> = vec![vec![]];
        for _ in 0..t {
            patterns = patterns
                .iter()
                .flat_map(|p| (p.last().map_or(0, |&l| l + 1)..self.n).map(move |i| [p.clone(), vec![i]].concat()))
                .collect();
            for p in &patterns {
                let mut e = vec![0; self.n];
                for &i in p {
                    e[i] = 1;
                }
                table.entry(self.syndrome(&e)).or_insert(e);
            }
        }
        table
    }

    /// Correct with the table and return the message, or `None` if the syndrome is not in the table.
    pub fn decode(&self, table: &HashMap<Vec<u8>, Vec<u8>>, r: &[u8]) -> Option<Vec<u8>> {
        let e = table.get(&self.syndrome(r))?;
        Some(r.iter().zip(e).take(self.k).map(|(a, b)| a ^ b).collect())
    }
}
// --8<-- [end:linear]

// --8<-- [start:soft]
impl LinearCode {
    /// Soft-decision maximum likelihood decoding of the BPSK samples `y` (bit 0 sent as +1, bit 1 as −1): on AWGN the
    /// most likely codeword is the one with the largest correlation `Σ yⱼ·(1 − 2cⱼ)`, i.e. the nearest in Euclidean
    /// distance. It tries all `2^k` codewords, so it is only for short codes.
    pub fn decode_soft(&self, y: &[f64]) -> Vec<u8> {
        let msg = |m: u32| (0..self.k).map(|i| ((m >> i) & 1) as u8).collect::<Vec<u8>>();
        let corr = |m: u32| -> f64 {
            self.encode(&msg(m))
                .iter()
                .zip(y)
                .map(|(&c, &v)| if c == 0 { v } else { -v })
                .sum()
        };
        let best = (0..1u32 << self.k)
            .max_by(|&a, &b| corr(a).total_cmp(&corr(b)))
            .unwrap();
        msg(best)
    }
}
// --8<-- [end:soft]

// --8<-- [start:interleave]
/// Block interleaver: write `rows × cols` bits row by row, read them column by column. A burst of up to `rows`
/// consecutive errors on the channel lands in different rows, i.e. in different codewords, after deinterleaving.
pub fn interleave(bits: &[u8], rows: usize, cols: usize) -> Vec<u8> {
    assert_eq!(bits.len(), rows * cols);
    (0..cols)
        .flat_map(|c| (0..rows).map(move |r| bits[r * cols + c]))
        .collect()
}

pub fn deinterleave(bits: &[u8], rows: usize, cols: usize) -> Vec<u8> {
    interleave(bits, cols, rows)
}
// --8<-- [end:interleave]

#[cfg(test)]
mod tests {
    use super::*;

    fn rows(s: &[&str]) -> Vec<Vec<u8>> {
        s.iter().map(|r| r.bytes().map(|b| b - b'0').collect()).collect()
    }

    #[test]
    fn hamming_from_a_textbook_generator() {
        let code = LinearCode::from_generator(rows(&["1000110", "0100011", "0010111", "0001101"])).unwrap();
        assert_eq!(code.min_distance(), 3);
        assert_eq!(code.h, rows(&["1011100", "1110010", "0111001"]));
        let table = code.syndrome_table(1);
        let msg = vec![1, 0, 1, 1];
        let c = code.encode(&msg);
        assert!(code.syndrome(&c).iter().all(|&b| b == 0));
        for i in 0..7 {
            let mut r = c.clone();
            r[i] ^= 1;
            assert_eq!(code.decode(&table, &r), Some(msg.clone()));
        }
    }

    #[test]
    fn non_systematic_generator_is_reduced() {
        // The same (6, 3) code given by a mixed basis: a + b, b + c, a + b + c of the systematic rows a, b, c.
        let mixed = LinearCode::from_generator(rows(&["110101", "011110", "111000"])).unwrap();
        let plain = LinearCode::from_generator(rows(&["100110", "010011", "001101"])).unwrap();
        assert_eq!(mixed.g, plain.g);
        assert_eq!(mixed.min_distance(), 3);
        assert!(LinearCode::from_generator(rows(&["0110", "0011"])).is_err());
    }

    #[test]
    fn soft_decisions_gain_about_two_db() {
        let code = LinearCode::from_generator(rows(&["1000110", "0100011", "0010111", "0001101"])).unwrap();
        let table = code.syndrome_table(1);
        let mut rng = fdt_math::Rng::new(5);
        let (rate, ebn0) = (4.0 / 7.0, fdt_math::from_db(6.0));
        let sigma = (1.0 / (2.0 * rate * ebn0)).sqrt();
        let (mut hard, mut soft) = (0, 0);
        for _ in 0..20_000 {
            let msg: Vec<u8> = (0..4).map(|_| rng.below(2) as u8).collect();
            let y: Vec<f64> = code
                .encode(&msg)
                .iter()
                .map(|&c| 1.0 - 2.0 * c as f64 + sigma * rng.normal())
                .collect();
            let r: Vec<u8> = y.iter().map(|&v| (v < 0.0) as u8).collect();
            let count = |m: Vec<u8>| m.iter().zip(&msg).filter(|(a, b)| a != b).count();
            hard += count(code.decode(&table, &r).unwrap());
            soft += count(code.decode_soft(&y));
        }
        // At 6 dB soft decisions make about ten times fewer errors.
        assert!(soft * 5 < hard, "soft {soft} hard {hard}");
    }

    #[test]
    fn interleaving_spreads_a_burst() {
        let (r, c) = (7, 4);
        let data: Vec<u8> = (0..r * c).map(|i| (i % 2) as u8).collect();
        let mut line = interleave(&data, r, c);
        for b in &mut line[5..12] {
            *b ^= 1; // a burst of 7 errors
        }
        let back = deinterleave(&line, r, c);
        // Each row of 4 bits (one codeword) has at most one error.
        for row in 0..r {
            let errors = (0..c).filter(|&j| back[row * c + j] != data[row * c + j]).count();
            assert!(errors <= 1);
        }
        assert_eq!(deinterleave(&interleave(&data, r, c), r, c), data);
    }
}
