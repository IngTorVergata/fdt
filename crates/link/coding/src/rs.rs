//! Reed–Solomon codes over GF(2⁸) (primitive polynomial `x⁸ + x⁴ + x³ + x² + 1`, roots `α¹ … α^(2t)`).
//! Decoding: syndromes → Berlekamp–Massey (error locator) → Chien search (positions) → Forney (values).
//!
//! Polynomials and codewords are little-endian: index `i` holds the coefficient of `xⁱ`. A codeword is the parity
//! (positions `0..2t`) followed by the message.

const fn tables() -> ([u8; 512], [u8; 256]) {
    let (mut exp, mut log) = ([0u8; 512], [0u8; 256]);
    let (mut x, mut i) = (1u16, 0);
    while i < 255 {
        exp[i] = x as u8;
        log[x as usize] = i as u8;
        x <<= 1;
        if x & 0x100 != 0 {
            x ^= 0x11D;
        }
        i += 1;
    }
    while i < 512 {
        exp[i] = exp[i - 255];
        i += 1;
    }
    (exp, log)
}
const EXP_LOG: ([u8; 512], [u8; 256]) = tables();

/// `αⁱ` in GF(256).
pub fn alpha(i: usize) -> u8 {
    EXP_LOG.0[i % 255]
}
/// Product in GF(256), through logarithms.
pub fn mul(a: u8, b: u8) -> u8 {
    if a == 0 || b == 0 {
        0
    } else {
        EXP_LOG.0[EXP_LOG.1[a as usize] as usize + EXP_LOG.1[b as usize] as usize]
    }
}
/// Quotient in GF(256).
pub fn div(a: u8, b: u8) -> u8 {
    assert!(b != 0, "division by zero in GF(256)");
    if a == 0 {
        0
    } else {
        EXP_LOG.0[EXP_LOG.1[a as usize] as usize + 255 - EXP_LOG.1[b as usize] as usize]
    }
}
/// `p(x)` by Horner's rule (addition in GF(2⁸) is XOR).
pub fn eval(p: &[u8], x: u8) -> u8 {
    p.iter().rev().fold(0, |acc, &c| mul(acc, x) ^ c)
}
fn poly_mul(a: &[u8], b: &[u8]) -> Vec<u8> {
    let mut out = vec![0; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            out[i + j] ^= mul(x, y);
        }
    }
    out
}

#[derive(Debug, PartialEq, Eq)]
pub enum RsError {
    /// More than `t` symbol errors: detected but not correctable.
    TooManyErrors,
}

/// An RS code with `2t` parity symbols; any `k` with `k + 2t ≤ 255` (shorter codes are shortened RS codes).
#[derive(Clone, Debug)]
pub struct ReedSolomon {
    parity: usize,
    generator: Vec<u8>,
}

impl ReedSolomon {
    /// A code that corrects `t` symbol errors: `g(x) = (x − α)(x − α²)…(x − α^(2t))`.
    pub fn new(t: usize) -> Self {
        let generator = (1..=2 * t).fold(vec![1], |g, j| poly_mul(&g, &[alpha(j), 1]));
        ReedSolomon {
            parity: 2 * t,
            generator,
        }
    }

    pub fn encode(&self, message: &[u8]) -> Vec<u8> {
        assert!(message.len() + self.parity <= 255, "n = k + 2t must be at most 255");
        let mut r: Vec<u8> = vec![0; self.parity];
        r.extend_from_slice(message);
        // Long division by the monic g(x), from the top coefficient down; what is left below 2t is the remainder.
        for i in (self.parity..r.len()).rev() {
            let c = r[i];
            if c != 0 {
                for (j, &g) in self.generator.iter().enumerate() {
                    r[i - self.parity + j] ^= mul(c, g);
                }
            }
        }
        r.truncate(self.parity);
        r.extend_from_slice(message);
        r
    }

    fn syndromes(&self, word: &[u8]) -> Vec<u8> {
        (1..=self.parity).map(|j| eval(word, alpha(j))).collect()
    }

    // --8<-- [start:decode]
    /// Correct `word` in place; returns the number of symbols fixed.
    pub fn decode(&self, word: &mut [u8]) -> Result<usize, RsError> {
        let s = self.syndromes(word);
        if s.iter().all(|&x| x == 0) {
            return Ok(0);
        }
        // Berlekamp–Massey: the shortest LFSR Λ(x) that generates the syndrome sequence.
        let (mut lambda, mut prev, mut l, mut m, mut b) = (vec![1u8], vec![1u8], 0, 1, 1u8);
        for n in 0..self.parity {
            let d = (1..=l).fold(s[n], |d, i| d ^ mul(*lambda.get(i).unwrap_or(&0), s[n - i]));
            if d == 0 {
                m += 1;
                continue;
            }
            let old = lambda.clone();
            lambda.resize(lambda.len().max(prev.len() + m), 0);
            let coef = div(d, b);
            for (i, &p) in prev.iter().enumerate() {
                lambda[i + m] ^= mul(coef, p);
            }
            if 2 * l <= n {
                (l, prev, b, m) = (n + 1 - l, old, d, 1);
            } else {
                m += 1;
            }
        }
        while lambda.last() == Some(&0) {
            lambda.pop();
        }
        if lambda.len() - 1 != l {
            return Err(RsError::TooManyErrors);
        }
        // Chien search: position p is wrong when Λ(α^(−p)) = 0.
        let positions: Vec<usize> = (0..word.len())
            .filter(|&p| eval(&lambda, alpha(255 - p % 255)) == 0)
            .collect();
        if positions.len() != l {
            return Err(RsError::TooManyErrors);
        }
        // Forney: e = Ω(X⁻¹) / Λ'(X⁻¹), with Ω = S·Λ mod x^(2t); the formal derivative keeps the odd terms.
        let mut omega = poly_mul(&s, &lambda);
        omega.truncate(self.parity);
        let deriv: Vec<u8> = lambda
            .iter()
            .enumerate()
            .skip(1)
            .map(|(i, &c)| if i % 2 == 1 { c } else { 0 })
            .collect();
        for &p in &positions {
            let x_inv = alpha(255 - p % 255);
            word[p] ^= div(eval(&omega, x_inv), eval(&deriv, x_inv));
        }
        if self.syndromes(word).iter().any(|&x| x != 0) {
            return Err(RsError::TooManyErrors);
        }
        Ok(l)
    }
    // --8<-- [end:decode]
}

#[cfg(test)]
mod tests {
    use super::*;
    use fdt_math::Rng;

    #[test]
    fn field_axioms() {
        for a in 1..=255u8 {
            assert_eq!(mul(a, div(1, a)), 1);
        }
        assert_eq!(alpha(255), 1);
        assert_eq!(alpha(8), 0x1D); // α⁸ = α⁴ + α³ + α² + 1
    }

    #[test]
    fn codewords_have_zero_syndromes() {
        let rs = ReedSolomon::new(4);
        let cw = rs.encode(b"Fondamenti di TLC");
        assert_eq!(&cw[8..], b"Fondamenti di TLC");
        assert!(rs.syndromes(&cw).iter().all(|&x| x == 0));
    }

    #[test]
    fn corrects_t_errors_rs_255_223() {
        let rs = ReedSolomon::new(16);
        let mut rng = Rng::new(3);
        for trial in 0..20 {
            let msg: Vec<u8> = (0..223).map(|_| rng.below(256) as u8).collect();
            let cw = rs.encode(&msg);
            let mut rx = cw.clone();
            let errors = 1 + trial % 16;
            let mut hit = std::collections::BTreeSet::new();
            while hit.len() < errors {
                hit.insert(rng.below(255) as usize);
            }
            for &p in &hit {
                rx[p] ^= 1 + rng.below(255) as u8;
            }
            assert_eq!(rs.decode(&mut rx), Ok(errors));
            assert_eq!(rx, cw);
        }
    }

    #[test]
    fn too_many_errors_are_not_silently_accepted_here() {
        let rs = ReedSolomon::new(2);
        let cw = rs.encode(&[1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]);
        let mut rx = cw.clone();
        for p in [0, 3, 6] {
            rx[p] ^= 0x55;
        }
        // Three errors with t = 2: either detected, or "corrected" into a different codeword, never into cw.
        let r = rs.decode(&mut rx);
        assert!(r.is_err() || rx != cw);
    }
}
