//! Binary cyclic block codes `(n, k)` with `n ≤ 31`, stored as bit masks (bit `i` = coefficient of `xⁱ`).
//! Systematic encoding by polynomial division, decoding with a syndrome table of correctable error patterns.

use std::collections::HashMap;

/// Number of positions in which two words differ.
pub fn hamming_distance(a: u32, b: u32) -> u32 {
    (a ^ b).count_ones()
}

/// Remainder of `a(x) / g(x)` over GF(2).
pub fn poly_mod(mut a: u32, g: u32) -> u32 {
    let dg = 31 - g.leading_zeros();
    while a != 0 && 31 - a.leading_zeros() >= dg {
        a ^= g << (31 - a.leading_zeros() - dg);
    }
    a
}

/// A cyclic code defined by its generator polynomial `g(x)` of degree `n − k`.
#[derive(Clone, Debug)]
pub struct CyclicCode {
    pub n: u32,
    pub k: u32,
    pub g: u32,
}

/// Hamming (7, 4), `g = x³ + x + 1`: d_min = 3, corrects 1 error.
pub const HAMMING_7_4: CyclicCode = CyclicCode { n: 7, k: 4, g: 0b1011 };
/// BCH (15, 7), `g = x⁸ + x⁷ + x⁶ + x⁴ + 1`: d_min = 5, corrects 2 errors.
pub const BCH_15_7: CyclicCode = CyclicCode {
    n: 15,
    k: 7,
    g: 0b1_1101_0001,
};
/// BCH (15, 5), `g = x¹⁰ + x⁸ + x⁵ + x⁴ + x² + x + 1`: d_min = 7, corrects 3 errors.
pub const BCH_15_5: CyclicCode = CyclicCode {
    n: 15,
    k: 5,
    g: 0b101_0011_0111,
};
/// Binary Golay (23, 12): d_min = 7, corrects 3 errors, and it is *perfect*.
pub const GOLAY_23_12: CyclicCode = CyclicCode {
    n: 23,
    k: 12,
    g: 0b1010_1110_0011,
};

// --8<-- [start:cyclic]
impl CyclicCode {
    /// Systematic codeword: the message in the high `k` positions, the remainder of `m(x)·x^(n−k) / g(x)` below.
    pub fn encode(&self, message: u32) -> u32 {
        assert!(message < 1 << self.k, "message wider than k bits");
        let shifted = message << (self.n - self.k);
        shifted | poly_mod(shifted, self.g)
    }

    /// Syndrome `r(x) mod g(x)`: zero exactly for codewords.
    pub fn syndrome(&self, received: u32) -> u32 {
        poly_mod(received, self.g)
    }

    /// Smallest weight of a nonzero codeword, which for a linear code is the minimum distance.
    pub fn min_distance(&self) -> u32 {
        (1..1u32 << self.k).map(|m| self.encode(m).count_ones()).min().unwrap()
    }

    /// Syndrome table: one entry for each error pattern of weight `≤ t` (the lightest pattern wins a syndrome).
    pub fn syndrome_table(&self, t: u32) -> HashMap<u32, u32> {
        let mut table = HashMap::from([(0, 0)]);
        let mut patterns = vec![0u32];
        for _ in 0..t {
            // Grow every pattern by one more error to the left of its highest error, so each set appears once.
            patterns = patterns
                .iter()
                .flat_map(|&e| {
                    let from = if e == 0 { 0 } else { 32 - e.leading_zeros() };
                    (from..self.n).map(move |i| e | 1 << i)
                })
                .collect();
            for &e in &patterns {
                table.entry(self.syndrome(e)).or_insert(e);
            }
        }
        table
    }

    /// Decode with a syndrome table: `None` when the syndrome matches no correctable pattern (error detected).
    pub fn decode(&self, table: &HashMap<u32, u32>, received: u32) -> Option<u32> {
        let error = table.get(&self.syndrome(received))?;
        Some((received ^ error) >> (self.n - self.k))
    }
}
// --8<-- [end:cyclic]

/// GF(2^m) built from a primitive polynomial (bit `i` = coefficient of `xⁱ`), with log/antilog tables.
struct Gf {
    exp: Vec<u32>,
    log: Vec<u32>,
    order: u32,
}

impl Gf {
    fn new(prim: u32) -> Gf {
        let m = 31 - prim.leading_zeros();
        let order = (1 << m) - 1;
        let (mut exp, mut log) = (vec![0; 2 * order as usize], vec![0; order as usize + 1]);
        let mut x = 1u32;
        for i in 0..order {
            exp[i as usize] = x;
            exp[(i + order) as usize] = x;
            log[x as usize] = i;
            x <<= 1;
            if x >> m != 0 {
                x ^= prim;
            }
        }
        Gf { exp, log, order }
    }
    fn mul(&self, a: u32, b: u32) -> u32 {
        if a == 0 || b == 0 {
            0
        } else {
            self.exp[(self.log[a as usize] + self.log[b as usize]) as usize]
        }
    }
    fn div(&self, a: u32, b: u32) -> u32 {
        if a == 0 {
            0
        } else {
            self.exp[(self.log[a as usize] + self.order - self.log[b as usize]) as usize]
        }
    }
    fn alpha(&self, i: u32) -> u32 {
        self.exp[(i % self.order) as usize]
    }
}

// --8<-- [start:bch]
impl CyclicCode {
    /// Algebraic decoding of a binary BCH code designed for `t` errors, with roots `α … α^(2t)` of the primitive
    /// polynomial `prim` (`x⁴ + x + 1 = 0b10011` for n = 15): syndromes, Berlekamp–Massey, Chien search. Binary
    /// codes need no Forney step: an error is always a 1. Returns the corrected codeword.
    pub fn bch_decode(&self, prim: u32, t: usize, received: u32) -> Option<u32> {
        let gf = Gf::new(prim);
        // S_j = r(α^j): the XOR of α^(j·i) over the positions i where r has a 1.
        let s: Vec<u32> = (1..=2 * t as u32)
            .map(|j| {
                (0..self.n)
                    .filter(|&i| received >> i & 1 == 1)
                    .fold(0, |acc, i| acc ^ gf.alpha(j * i))
            })
            .collect();
        if s.iter().all(|&x| x == 0) {
            return Some(received);
        }
        let (mut lambda, mut prev, mut l, mut m, mut b) = (vec![1u32], vec![1u32], 0usize, 1usize, 1u32);
        for n in 0..2 * t {
            let d = (1..=l).fold(s[n], |d, i| d ^ gf.mul(*lambda.get(i).unwrap_or(&0), s[n - i]));
            if d == 0 {
                m += 1;
                continue;
            }
            let old = lambda.clone();
            lambda.resize(lambda.len().max(prev.len() + m), 0);
            let coef = gf.div(d, b);
            for (i, &p) in prev.iter().enumerate() {
                lambda[i + m] ^= gf.mul(coef, p);
            }
            if 2 * l <= n {
                (l, prev, b, m) = (n + 1 - l, old, d, 1);
            } else {
                m += 1;
            }
        }
        // Chien search: position i is wrong when Λ(α^(−i)) = 0.
        let eval = |x: u32| lambda.iter().rev().fold(0, |acc, &c| gf.mul(acc, x) ^ c);
        let errors: Vec<u32> = (0..self.n)
            .filter(|&i| eval(gf.alpha(gf.order - i % gf.order)) == 0)
            .collect();
        if errors.len() != l {
            return None;
        }
        Some(errors.iter().fold(received, |r, &i| r ^ 1 << i))
    }
}
// --8<-- [end:bch]

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn minimum_distances() {
        assert_eq!(HAMMING_7_4.min_distance(), 3);
        assert_eq!(BCH_15_7.min_distance(), 5);
        assert_eq!(BCH_15_5.min_distance(), 7);
        assert_eq!(GOLAY_23_12.min_distance(), 7);
        assert_eq!(hamming_distance(0b1011, 0b0010), 2);
    }

    #[test]
    fn every_codeword_is_a_multiple_of_g() {
        for m in 0..16 {
            assert_eq!(HAMMING_7_4.syndrome(HAMMING_7_4.encode(m)), 0);
        }
    }

    #[test]
    fn corrects_up_to_t_errors() {
        for (code, t) in [(HAMMING_7_4, 1), (BCH_15_7, 2), (BCH_15_5, 3)] {
            let table = code.syndrome_table(t);
            let errors: Vec<u32> = table.values().copied().collect();
            for m in 0..1 << code.k {
                let c = code.encode(m);
                for &e in &errors {
                    assert_eq!(code.decode(&table, c ^ e), Some(m), "{code:?} m={m} e={e:b}");
                }
            }
        }
    }

    #[test]
    fn algebraic_bch_decoding_matches_the_table() {
        // BCH(15, 7): g = (x⁴ + x + 1)(x⁴ + x³ + x² + x + 1), roots α … α⁴ of x⁴ + x + 1.
        let code = BCH_15_7;
        let table = code.syndrome_table(2);
        for m in [0b0000000, 0b1011001, 0b1111111, 0b0100110] {
            let c = code.encode(m);
            for &e in table.values() {
                assert_eq!(code.bch_decode(0b10011, 2, c ^ e), Some(c), "m={m:b} e={e:b}");
            }
        }
        // Hamming (7, 4) is the BCH code with t = 1 over GF(8), x³ + x + 1.
        let c = HAMMING_7_4.encode(0b1101);
        assert_eq!(HAMMING_7_4.bch_decode(0b1011, 1, c ^ 0b100000), Some(c));
    }

    #[test]
    fn golay_is_perfect() {
        // 1 + 23 + 253 + 1771 = 2048 = 2^(23 − 12): the spheres of radius 3 tile the whole space.
        assert_eq!(GOLAY_23_12.syndrome_table(3).len(), 2048);
    }

    #[test]
    fn hamming_detects_double_errors_it_cannot_correct() {
        // Two errors in Hamming (7, 4) always give a nonzero syndrome, but the decoder picks the wrong codeword.
        let table = HAMMING_7_4.syndrome_table(1);
        let c = HAMMING_7_4.encode(0b1010);
        assert_ne!(HAMMING_7_4.syndrome(c ^ 0b11), 0);
        assert_ne!(HAMMING_7_4.decode(&table, c ^ 0b11), Some(0b1010));
    }
}
