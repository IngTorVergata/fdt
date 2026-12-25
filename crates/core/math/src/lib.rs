//! Shared numerics for the course: `erf`/`erfc`, the Gaussian tail `Q`, decibels, complex numbers, discrete
//! distributions and a small deterministic random generator. Standard library only.

use std::f64::consts::{PI, SQRT_2};
use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub};

/// Speed of light in vacuum, m/s.
pub const C: f64 = 299_792_458.0;

// --8<-- [start:erfc]
/// Complementary error function, `erfc(x) = 2/√π ∫ₓ^∞ e^(−t²) dt`.
///
/// Chebyshev fit with relative error below 1.2·10⁻⁷ everywhere, so the tail stays accurate even for the tiny
/// probabilities (10⁻⁶ BER, 1% outage) that the exercises need.
pub fn erfc(x: f64) -> f64 {
    let z = x.abs();
    let t = 1.0 / (1.0 + 0.5 * z);
    let poly = -z * z - 1.265_512_23
        + t * (1.000_023_68
            + t * (0.374_091_96
                + t * (0.096_784_18
                    + t * (-0.186_288_06
                        + t * (0.278_868_07
                            + t * (-1.135_203_98 + t * (1.488_515_87 + t * (-0.822_152_23 + t * 0.170_872_77))))))));
    let r = t * poly.exp();
    if x >= 0.0 {
        r
    } else {
        2.0 - r
    }
}

/// Error function, `erf(x) = 1 − erfc(x)`.
pub fn erf(x: f64) -> f64 {
    1.0 - erfc(x)
}

/// Gaussian tail `Q(x) = P(N(0,1) > x) = ½ erfc(x/√2)`.
pub fn q(x: f64) -> f64 {
    0.5 * erfc(x / SQRT_2)
}
// --8<-- [end:erfc]

/// Inverse of [`q`]: the `x` with `Q(x) = p`, for `0 < p < 1` (bisection, ~1e-12 accurate).
pub fn q_inv(p: f64) -> f64 {
    assert!(p > 0.0 && p < 1.0, "q_inv needs 0 < p < 1, got {p}");
    let (mut lo, mut hi) = (-40.0, 40.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        // Q is decreasing: too much tail means x is too small.
        if q(mid) > p {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Linear power ratio → decibel.
pub fn db(x: f64) -> f64 {
    10.0 * x.log10()
}

/// Decibel → linear power ratio.
pub fn from_db(x_db: f64) -> f64 {
    10f64.powf(x_db / 10.0)
}

/// `ln n!`, exact sum (fine for the n ≤ 10⁴ used here).
pub fn ln_factorial(n: u64) -> f64 {
    (2..=n).map(|i| (i as f64).ln()).sum()
}

/// Binomial coefficient `C(n, k)` as `f64`.
pub fn choose(n: u64, k: u64) -> f64 {
    if k > n {
        return 0.0;
    }
    let k = k.min(n - k);
    (1..=k).fold(1.0, |acc, i| acc * (n - k + i) as f64 / i as f64)
}

/// `P(X = k)` for `X ~ Binomial(n, p)`.
pub fn binomial_pmf(n: u64, k: u64, p: f64) -> f64 {
    if k > n {
        return 0.0;
    }
    choose(n, k) * p.powi(k as i32) * (1.0 - p).powi((n - k) as i32)
}

/// `P(X = k)` for `X ~ Poisson(mean)`.
pub fn poisson_pmf(mean: f64, k: u64) -> f64 {
    if mean == 0.0 {
        return if k == 0 { 1.0 } else { 0.0 };
    }
    (k as f64 * mean.ln() - mean - ln_factorial(k)).exp()
}

/// `sinc(x) = sin(πx)/(πx)`, with `sinc(0) = 1` (the normalized sinc used in telecommunications).
pub fn sinc(x: f64) -> f64 {
    if x.abs() < 1e-12 {
        1.0
    } else {
        (PI * x).sin() / (PI * x)
    }
}

/// A complex number, for phasors, spectra and constellations.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Complex {
    pub re: f64,
    pub im: f64,
}

impl Complex {
    pub const ZERO: Complex = Complex { re: 0.0, im: 0.0 };
    pub const fn new(re: f64, im: f64) -> Self {
        Complex { re, im }
    }
    /// `r·e^(jθ)`.
    pub fn from_polar(r: f64, theta: f64) -> Self {
        Complex::new(r * theta.cos(), r * theta.sin())
    }
    pub fn conj(self) -> Self {
        Complex::new(self.re, -self.im)
    }
    pub fn norm_sqr(self) -> f64 {
        self.re * self.re + self.im * self.im
    }
    pub fn abs(self) -> f64 {
        self.norm_sqr().sqrt()
    }
    pub fn arg(self) -> f64 {
        self.im.atan2(self.re)
    }
}

impl Add for Complex {
    type Output = Complex;
    fn add(self, o: Complex) -> Complex {
        Complex::new(self.re + o.re, self.im + o.im)
    }
}
impl AddAssign for Complex {
    fn add_assign(&mut self, o: Complex) {
        *self = *self + o;
    }
}
impl Sub for Complex {
    type Output = Complex;
    fn sub(self, o: Complex) -> Complex {
        Complex::new(self.re - o.re, self.im - o.im)
    }
}
impl Neg for Complex {
    type Output = Complex;
    fn neg(self) -> Complex {
        Complex::new(-self.re, -self.im)
    }
}
impl Mul for Complex {
    type Output = Complex;
    fn mul(self, o: Complex) -> Complex {
        Complex::new(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    }
}
impl Mul<f64> for Complex {
    type Output = Complex;
    fn mul(self, k: f64) -> Complex {
        Complex::new(self.re * k, self.im * k)
    }
}
impl Div<f64> for Complex {
    type Output = Complex;
    fn div(self, k: f64) -> Complex {
        Complex::new(self.re / k, self.im / k)
    }
}

/// Deterministic pseudo-random generator (SplitMix64): the same seed gives the same simulation on every machine.
/// Not cryptographic.
#[derive(Clone, Debug)]
pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Self {
        Rng(seed)
    }
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    /// Uniform in the open interval (0, 1): never 0, so `ln` is always safe.
    pub fn uniform(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }
    /// Uniform integer in `0..n`.
    pub fn below(&mut self, n: u64) -> u64 {
        (self.uniform() * n as f64) as u64 % n
    }
    /// `true` with probability `p`.
    pub fn bernoulli(&mut self, p: f64) -> bool {
        self.uniform() < p
    }
    /// Negative exponential with the given rate (mean `1/rate`), by inversion.
    pub fn exponential(&mut self, rate: f64) -> f64 {
        -self.uniform().ln() / rate
    }
    /// Standard normal N(0, 1), Box–Muller.
    pub fn normal(&mut self) -> f64 {
        (-2.0 * self.uniform().ln()).sqrt() * (2.0 * PI * self.uniform()).cos()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64, rel: f64) -> bool {
        (a - b).abs() <= rel * b.abs().max(1e-300)
    }

    #[test]
    fn erfc_reference_values() {
        assert!(close(erfc(0.0), 1.0, 1e-7));
        assert!(close(erfc(1.0), 0.157_299_207_050_285, 1e-6));
        assert!(close(erfc(3.0), 2.209_049_699_858_544e-5, 1e-6));
        assert!(close(erfc(-1.0), 1.842_700_792_949_715, 1e-6));
        assert!(close(erf(0.5), 0.520_499_877_813_047, 1e-6));
    }

    #[test]
    fn q_and_inverse() {
        assert!(close(q(0.0), 0.5, 1e-7));
        assert!(close(q(3.0), 1.349_898_031_630_094_6e-3, 1e-6));
        assert!(close(q(4.753_424_308_822_899), 1e-6, 1e-5));
        for x in [-2.0, 0.3, 1.281_551_565_544_6, 5.0] {
            assert!((q_inv(q(x)) - x).abs() < 1e-6);
        }
    }

    #[test]
    fn decibels() {
        assert!(close(db(2.0), 3.010_299_956_639_812, 1e-12));
        assert!(close(from_db(db(123.0)), 123.0, 1e-12));
    }

    #[test]
    fn distributions_sum_to_one() {
        let b: f64 = (0..=20).map(|k| binomial_pmf(20, k, 0.3)).sum();
        let p: f64 = (0..=100).map(|k| poisson_pmf(7.5, k)).sum();
        assert!(close(b, 1.0, 1e-12) && close(p, 1.0, 1e-12));
        assert_eq!(choose(35, 10), 183_579_396.0);
    }

    #[test]
    fn complex_algebra() {
        let j = Complex::new(0.0, 1.0);
        assert_eq!(j * j, Complex::new(-1.0, 0.0));
        assert!(close(Complex::from_polar(2.0, 0.3).abs(), 2.0, 1e-12));
    }

    #[test]
    fn rng_moments() {
        let mut r = Rng::new(1);
        let n = 200_000;
        let (mut su, mut sn, mut sn2, mut se) = (0.0, 0.0, 0.0, 0.0);
        for _ in 0..n {
            su += r.uniform();
            let g = r.normal();
            sn += g;
            sn2 += g * g;
            se += r.exponential(4.0);
        }
        let n = n as f64;
        assert!((su / n - 0.5).abs() < 0.005);
        assert!((sn / n).abs() < 0.01 && (sn2 / n - 1.0).abs() < 0.02);
        assert!((se / n - 0.25).abs() < 0.005);
    }
}
