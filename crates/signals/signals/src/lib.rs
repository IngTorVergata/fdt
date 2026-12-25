//! Sections 5.1 and 5.2 — signals as sampled sequences: elementary signals, energy and power, convolution and
//! correlation (also to find a preamble), orthogonality, the DFT and FFT, Fourier series and transform, sampling and
//! sinc reconstruction, sample and hold, aliasing, uniform and companded (A/μ-law) quantization, the analytic signal,
//! power spectral density, thermal noise (figure and temperature), and power transfer between two-ports.
//!
//! A continuous signal `x(t)` is approximated by samples `x[n] = x(t₀ + n·dt)`; integrals become sums times `dt`.

use fdt_math::Rng;
pub use fdt_math::{sinc, Complex};
use std::f64::consts::PI;

/// `rect(t)`: 1 for `|t| < ½`, ½ on the edges, 0 elsewhere.
pub fn rect(t: f64) -> f64 {
    let a = t.abs();
    if a < 0.5 {
        1.0
    } else if a == 0.5 {
        0.5
    } else {
        0.0
    }
}
/// Triangle `tri(t) = max(0, 1 − |t|)` (= rect ∗ rect).
pub fn tri(t: f64) -> f64 {
    (1.0 - t.abs()).max(0.0)
}
/// Unit step `u(t)`.
pub fn step(t: f64) -> f64 {
    if t > 0.0 {
        1.0
    } else if t == 0.0 {
        0.5
    } else {
        0.0
    }
}
/// Sign `sgn(t)`.
pub fn sign(t: f64) -> f64 {
    2.0 * step(t) - 1.0
}

/// Samples of `f` at `t₀ + n·dt`, `n = 0..len`.
pub fn sample(f: impl Fn(f64) -> f64, t0: f64, dt: f64, len: usize) -> Vec<f64> {
    (0..len).map(|n| f(t0 + n as f64 * dt)).collect()
}

/// Energy `E = ∫|x|² dt`.
pub fn energy(x: &[f64], dt: f64) -> f64 {
    x.iter().map(|v| v * v).sum::<f64>() * dt
}
/// Mean power over the observation window, `P = (1/T) ∫|x|² dt`.
pub fn power(x: &[f64]) -> f64 {
    x.iter().map(|v| v * v).sum::<f64>() / x.len() as f64
}
/// Mutual energy (inner product) `⟨x, y⟩ = ∫ x·y dt`: zero for orthogonal signals.
pub fn inner(x: &[f64], y: &[f64], dt: f64) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum::<f64>() * dt
}

// --8<-- [start:conv]
/// Convolution `(x ∗ h)(t) = ∫ x(τ)·h(t − τ) dτ`: the output of an LTI system with impulse response `h`.
/// If `x` starts at `t_x` and `h` at `t_h`, the result starts at `t_x + t_h`.
pub fn convolve(x: &[f64], h: &[f64], dt: f64) -> Vec<f64> {
    let mut y = vec![0.0; x.len() + h.len() - 1];
    for (i, &a) in x.iter().enumerate() {
        for (j, &b) in h.iter().enumerate() {
            y[i + j] += a * b * dt;
        }
    }
    y
}

/// Cross-correlation `R_xy(τ) = ∫ x(t + τ)·y(t) dt`, for lags `τ = (k − (len(y) − 1))·dt`, `k = 0..`.
pub fn cross_correlation(x: &[f64], y: &[f64], dt: f64) -> Vec<f64> {
    let reversed: Vec<f64> = y.iter().rev().copied().collect();
    convolve(x, &reversed, dt)
}
// --8<-- [end:conv]

/// Autocorrelation: even, maximum at `τ = 0` where it equals the energy.
pub fn autocorrelation(x: &[f64], dt: f64) -> Vec<f64> {
    cross_correlation(x, x, dt)
}

// --8<-- [start:dft]
/// Discrete Fourier transform `X[k] = Σ x[n]·e^(−j2πkn/N)` (direct O(N²) sum: clear, and fast enough here).
pub fn dft(x: &[Complex]) -> Vec<Complex> {
    let n = x.len();
    (0..n)
        .map(|k| {
            x.iter().enumerate().fold(Complex::ZERO, |acc, (i, &v)| {
                acc + v * Complex::from_polar(1.0, -2.0 * PI * (k * i % n) as f64 / n as f64)
            })
        })
        .collect()
}

/// Inverse DFT `x[n] = (1/N) Σ X[k]·e^(+j2πkn/N)`.
pub fn idft(x: &[Complex]) -> Vec<Complex> {
    let conj: Vec<Complex> = x.iter().map(|v| v.conj()).collect();
    dft(&conj).into_iter().map(|v| v.conj() / x.len() as f64).collect()
}

/// Fourier series coefficients `c_k = (1/T) ∫_T x(t)·e^(−j2πkt/T) dt` for `k = −K..=K`, from one period of samples.
pub fn fourier_series(period: &[f64], harmonics: i64) -> Vec<(i64, Complex)> {
    let n = period.len() as f64;
    (-harmonics..=harmonics)
        .map(|k| {
            let c = period.iter().enumerate().fold(Complex::ZERO, |acc, (i, &v)| {
                acc + Complex::from_polar(v, -2.0 * PI * k as f64 * i as f64 / n)
            });
            (k, c / n)
        })
        .collect()
}

/// Fourier transform `X(f) = ∫ x(t)·e^(−j2πft) dt` evaluated at one frequency, for samples starting at `t₀`.
pub fn fourier_transform(x: &[f64], t0: f64, dt: f64, f: f64) -> Complex {
    x.iter().enumerate().fold(Complex::ZERO, |acc, (n, &v)| {
        acc + Complex::from_polar(v * dt, -2.0 * PI * f * (t0 + n as f64 * dt))
    })
}
// --8<-- [end:dft]

// --8<-- [start:sampling]
/// Apparent frequency of a tone at `f` sampled at `fs`: it folds into `[0, fs/2]`.
pub fn alias_frequency(f: f64, fs: f64) -> f64 {
    (f - fs * (f / fs).round()).abs()
}

/// Ideal reconstruction (Shannon): `x(t) = Σ x[n]·sinc((t − t₀ − nT_s)/T_s)`. Exact for a band-limited signal with
/// `f_max < 1/(2T_s)` and infinitely many samples; with finitely many it is exact on the samples, close nearby.
pub fn reconstruct(samples: &[f64], t0: f64, ts: f64, t: f64) -> f64 {
    samples
        .iter()
        .enumerate()
        .map(|(n, &v)| v * sinc((t - t0 - n as f64 * ts) / ts))
        .sum()
}
// --8<-- [end:sampling]

/// Analytic signal `x_a = x + j·x̂` (x̂ the Hilbert transform): the spectrum of `x` with the negative frequencies
/// removed and the positive ones doubled. `|x_a|` is the envelope.
pub fn analytic_signal(x: &[f64]) -> Vec<Complex> {
    let n = x.len();
    let z: Vec<Complex> = x.iter().map(|&v| Complex::new(v, 0.0)).collect();
    let fast = n.is_power_of_two();
    let mut spec = if fast { fft(&z) } else { dft(&z) };
    for (k, v) in spec.iter_mut().enumerate() {
        let factor = if k == 0 || (n % 2 == 0 && k == n / 2) {
            1.0
        } else if k < n.div_ceil(2) {
            2.0
        } else {
            0.0
        };
        *v = *v * factor;
    }
    if fast {
        ifft(&spec)
    } else {
        idft(&spec)
    }
}

/// Inverse FFT through the forward one: `x = conj(FFT(conj(X))) / N`.
pub fn ifft(spec: &[Complex]) -> Vec<Complex> {
    let n = spec.len() as f64;
    fft(&spec.iter().map(|v| v.conj()).collect::<Vec<_>>())
        .iter()
        .map(|v| v.conj() / n)
        .collect()
}

// --8<-- [start:fft]
/// Radix-2 FFT (Cooley–Tukey, iterative): the same result as [`dft`] in `O(N log N)`, for `N` a power of two.
pub fn fft(x: &[Complex]) -> Vec<Complex> {
    let n = x.len();
    assert!(n.is_power_of_two(), "radix-2 FFT needs a power-of-two length");
    let bits = n.trailing_zeros();
    // Bit-reversed order, then log₂N stages of butterflies.
    let mut a: Vec<Complex> = (0..n)
        .map(|i| {
            x[if bits == 0 {
                0
            } else {
                i.reverse_bits() >> (usize::BITS - bits)
            }]
        })
        .collect();
    let mut len = 2;
    while len <= n {
        let w = Complex::from_polar(1.0, -2.0 * PI / len as f64);
        for start in (0..n).step_by(len) {
            let mut wk = Complex::new(1.0, 0.0);
            for k in 0..len / 2 {
                let (u, v) = (a[start + k], a[start + k + len / 2] * wk);
                a[start + k] = u + v;
                a[start + k + len / 2] = u - v;
                wk = wk * w;
            }
        }
        len *= 2;
    }
    a
}
// --8<-- [end:fft]

/// Hann window `w[n] = ½(1 − cos(2πn/(N − 1)))`: tapering the edges reduces spectral leakage.
pub fn hann(n: usize) -> Vec<f64> {
    (0..n)
        .map(|i| 0.5 * (1.0 - (2.0 * PI * i as f64 / (n as f64 - 1.0)).cos()))
        .collect()
}

// --8<-- [start:bandwidth]
/// Energy bandwidth of a real pulse: the smallest `B` such that `∫_{−B}^{B} |X(f)|² df` holds `fraction` of the
/// energy. `x` is sampled from `t₀` with step `dt`; the spectrum is evaluated on a grid of step `df` up to `f_max`.
pub fn energy_bandwidth(x: &[f64], t0: f64, dt: f64, fraction: f64, df: f64, f_max: f64) -> f64 {
    let total = energy(x, dt);
    let mut acc = 0.0;
    let mut f = 0.0;
    while f < f_max {
        // Both signs of f at once: |X(−f)| = |X(f)| for a real signal.
        let x_f = fourier_transform(x, t0, dt, f + df / 2.0).norm_sqr();
        acc += 2.0 * x_f * df;
        f += df;
        if acc >= fraction * total {
            return f;
        }
    }
    f_max
}
// --8<-- [end:bandwidth]

/// Uniform quantizer with `bits` bits over `[−full_scale, full_scale)`: returns the reconstructed values (mid-rise).
pub fn quantize(x: &[f64], bits: u32, full_scale: f64) -> Vec<f64> {
    let levels = (1u64 << bits) as f64;
    let step = 2.0 * full_scale / levels;
    x.iter()
        .map(|&v| {
            let k = ((v + full_scale) / step).floor().clamp(0.0, levels - 1.0);
            -full_scale + (k + 0.5) * step
        })
        .collect()
}

/// Signal-to-quantization-noise ratio of a full-scale sine: `6.02·b + 1.76` dB.
pub fn sqnr_sine_db(bits: u32) -> f64 {
    6.02 * bits as f64 + 1.76
}

// --8<-- [start:noise]
/// Boltzmann constant, J/K.
pub const BOLTZMANN: f64 = 1.380_649e-23;

/// Thermal noise power `kTB` in dBm (−174 dBm/Hz at 290 K).
pub fn thermal_noise_dbm(temperature_k: f64, bandwidth_hz: f64) -> f64 {
    fdt_math::db(BOLTZMANN * temperature_k * bandwidth_hz) + 30.0
}

/// Friis formula for the noise figure of two-ports in cascade, `F = F₁ + (F₂ − 1)/G₁ + (F₃ − 1)/(G₁G₂) + …`.
/// Each stage is `(noise figure dB, gain dB)`; returns the total noise figure in dB.
pub fn cascade_noise_figure_db(stages: &[(f64, f64)]) -> f64 {
    let (mut f, mut g) = (0.0, 1.0);
    for (i, &(nf_db, gain_db)) in stages.iter().enumerate() {
        let fi = fdt_math::from_db(nf_db);
        f += if i == 0 { fi } else { (fi - 1.0) / g };
        g *= fdt_math::from_db(gain_db);
    }
    fdt_math::db(f)
}
// --8<-- [end:noise]

// --8<-- [start:temperature]
/// Reference temperature of noise figures, 290 K.
pub const T0: f64 = 290.0;

/// Equivalent noise temperature of a two-port with noise figure `nf_db`: `T_e = T₀(F − 1)`.
pub fn noise_temperature(nf_db: f64) -> f64 {
    T0 * (fdt_math::from_db(nf_db) - 1.0)
}

pub fn noise_figure_db(temperature_k: f64) -> f64 {
    fdt_math::db(1.0 + temperature_k / T0)
}

/// System noise temperature referred to the antenna terminals: `T_sys = T_A + T₁ + T₂/G₁ + T₃/(G₁G₂) + …`, with
/// each stage given as `(noise temperature K, gain dB)`. The noise power is then `k·T_sys·B`.
pub fn system_temperature(antenna_k: f64, stages: &[(f64, f64)]) -> f64 {
    let (mut t, mut g) = (antenna_k, 1.0);
    for &(te, gain_db) in stages {
        t += te / g;
        g *= fdt_math::from_db(gain_db);
    }
    t
}
// --8<-- [end:temperature]

// --8<-- [start:sync]
/// Barker sequence of length 13: its aperiodic autocorrelation is 13 at zero shift and at most 1 elsewhere.
pub const BARKER_13: [f64; 13] = [1., 1., 1., 1., 1., -1., -1., 1., 1., -1., 1., -1., 1.];
pub const BARKER_4: [f64; 4] = [1., 1., -1., 1.];

/// Nested code: `inner` repeated once per symbol of `outer`, with its sign. Barker 4 ⊗ Barker 13 is a 52-symbol
/// preamble whose correlation peak is 4 times higher than that of Barker 13.
pub fn kronecker(outer: &[f64], inner: &[f64]) -> Vec<f64> {
    outer.iter().flat_map(|a| inner.iter().map(move |b| a * b)).collect()
}

/// Where does `pattern` start in `signal`? Slide it along and return the shift with the largest correlation, with
/// that correlation.
pub fn find_pattern(signal: &[f64], pattern: &[f64]) -> (usize, f64) {
    signal
        .windows(pattern.len())
        .map(|w| w.iter().zip(pattern).map(|(a, b)| a * b).sum::<f64>())
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(&b.1))
        .unwrap()
}

/// Frames of `len` random ±1 symbols with `pattern` hidden at a random position, plus Gaussian noise for a given SNR
/// per symbol. Returns the fraction of frames where [`find_pattern`] finds the right position.
pub fn sync_success(pattern: &[f64], len: usize, snr_db: f64, trials: usize, rng: &mut Rng) -> f64 {
    let sigma = (1.0 / fdt_math::from_db(snr_db)).sqrt();
    let found = (0..trials)
        .filter(|_| {
            let at = rng.below((len - pattern.len()) as u64) as usize;
            let mut x: Vec<f64> = (0..len).map(|_| if rng.bernoulli(0.5) { 1.0 } else { -1.0 }).collect();
            x[at..at + pattern.len()].copy_from_slice(pattern);
            x.iter_mut().for_each(|v| *v += sigma * rng.normal());
            find_pattern(&x, pattern).0 == at
        })
        .count();
    found as f64 / trials as f64
}
// --8<-- [end:sync]

// --8<-- [start:hold]
/// Flat-top sampling (sample and hold): each sample is held for `tau` seconds, then the output is 0 until the next
/// sample (`tau = ts` is the zero-order hold of a DAC). Output sampled every `dt`.
pub fn sample_and_hold(x: impl Fn(f64) -> f64, ts: f64, tau: f64, duration: f64, dt: f64) -> Vec<f64> {
    (0..(duration / dt) as usize)
        .map(|k| {
            let t = k as f64 * dt;
            let n = (t / ts).floor();
            if t - n * ts < tau {
                x(n * ts)
            } else {
                0.0
            }
        })
        .collect()
}

/// Holding multiplies the spectrum by `τ·sinc(fτ)`: relative to the ideal samples, a component at `f` loses
/// `−20·log₁₀|sinc(fτ)|` dB (the aperture effect). A filter with gain `1/sinc(fτ)` compensates it.
pub fn aperture_loss_db(f: f64, tau: f64) -> f64 {
    -20.0 * fdt_math::sinc(f * tau).abs().log10()
}
// --8<-- [end:hold]

// --8<-- [start:companding]
/// Companding laws of telephony (G.711), on inputs normalized to `[−1, 1]`.
#[derive(Clone, Copy, Debug)]
pub enum Law {
    Uniform,
    /// North America and Japan, `μ = 255`.
    Mu(f64),
    /// Europe, `A = 87.6`.
    A(f64),
}

impl Law {
    pub fn compress(self, x: f64) -> f64 {
        let (s, a) = (x.signum(), x.abs().min(1.0));
        s * match self {
            Law::Uniform => a,
            Law::Mu(mu) => (1.0 + mu * a).ln() / (1.0 + mu).ln(),
            Law::A(k) if a < 1.0 / k => k * a / (1.0 + k.ln()),
            Law::A(k) => (1.0 + (k * a).ln()) / (1.0 + k.ln()),
        }
    }

    pub fn expand(self, y: f64) -> f64 {
        let (s, b) = (y.signum(), y.abs().min(1.0));
        s * match self {
            Law::Uniform => b,
            Law::Mu(mu) => ((1.0 + mu).powf(b) - 1.0) / mu,
            Law::A(k) if b < 1.0 / (1.0 + k.ln()) => b * (1.0 + k.ln()) / k,
            Law::A(k) => (b * (1.0 + k.ln()) - 1.0).exp() / k,
        }
    }
}

/// Compress, quantize uniformly with `bits` bits, expand: small signals get small steps, large ones large steps.
pub fn quantize_companded(x: &[f64], bits: u32, law: Law) -> Vec<f64> {
    let y: Vec<f64> = x.iter().map(|&v| law.compress(v)).collect();
    quantize(&y, bits, 1.0).into_iter().map(|v| law.expand(v)).collect()
}

/// SQNR in dB of a sine of amplitude `level_db` relative to full scale, quantized with `law`.
pub fn sqnr_db(level_db: f64, bits: u32, law: Law) -> f64 {
    let a = fdt_math::from_db(level_db / 2.0); // amplitude from a power ratio
    let x: Vec<f64> = (0..20_000)
        .map(|n| a * (2.0 * PI * 0.012_345 * n as f64).sin())
        .collect();
    let q = quantize_companded(&x, bits, law);
    let noise: f64 = x.iter().zip(&q).map(|(a, b)| (a - b).powi(2)).sum();
    fdt_math::db(x.iter().map(|v| v * v).sum::<f64>() / noise)
}
// --8<-- [end:companding]

// --8<-- [start:psd]
/// Power spectral density by Welch's method: cut `x` (sampled every `dt`) into segments of `nfft` samples (a power
/// of two) overlapping by half, window each with Hann, average the squared FFTs. Returns `(f, S(f))` for
/// `0 ≤ f < 1/(2dt)`, one-sided (W/Hz for a signal in volts on 1 Ω), so that `Σ S·Δf` is the power.
pub fn psd_welch(x: &[f64], dt: f64, nfft: usize) -> Vec<(f64, f64)> {
    let w = hann(nfft);
    let norm = w.iter().map(|v| v * v).sum::<f64>();
    let mut acc = vec![0.0; nfft / 2];
    let mut segments = 0;
    for start in (0..=x.len().saturating_sub(nfft)).step_by(nfft / 2) {
        let seg: Vec<Complex> = (0..nfft).map(|k| Complex::new(x[start + k] * w[k], 0.0)).collect();
        for (a, v) in acc.iter_mut().zip(fft(&seg)) {
            *a += v.norm_sqr();
        }
        segments += 1;
    }
    let df = 1.0 / (nfft as f64 * dt);
    acc.iter()
        .enumerate()
        .map(|(k, &a)| {
            let one_sided = if k == 0 { 1.0 } else { 2.0 };
            (k as f64 * df, one_sided * a * dt / (norm * segments as f64))
        })
        .collect()
}

/// Smallest band `[0, B]` (or, with `centre`, `[f_c − B/2, f_c + B/2]`) holding `fraction` of the power.
pub fn occupied_bandwidth(psd: &[(f64, f64)], fraction: f64, centre: f64) -> f64 {
    let total: f64 = psd.iter().map(|p| p.1).sum();
    let mut by_distance: Vec<(f64, f64)> = psd.iter().map(|&(f, s)| ((f - centre).abs(), s)).collect();
    by_distance.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut acc = 0.0;
    for (d, s) in by_distance {
        acc += s;
        if acc >= fraction * total {
            return if centre == 0.0 { d } else { 2.0 * d };
        }
    }
    f64::INFINITY
}
// --8<-- [end:psd]

/// Power delivered to a load `Z_L` by a source of RMS voltage `V` and internal impedance `Z_S`:
/// `P = V²·R_L / |Z_S + Z_L|²`. Maximal (`V²/4R_S`, available power) when `Z_L = Z_S*` (conjugate matching).
pub fn load_power(v_rms: f64, zs: Complex, zl: Complex) -> f64 {
    v_rms * v_rms * zl.re / (zs + zl).norm_sqr()
}

#[cfg(test)]
mod tests {
    use super::*;

    const DT: f64 = 1e-3;

    #[test]
    fn noise_temperatures() {
        // 3 dB of noise figure is about 290 K; a 0.5 dB LNA is 35 K.
        assert!((noise_temperature(3.0103) - 290.0).abs() < 0.1);
        assert!((noise_temperature(0.5) - 35.4).abs() < 0.1);
        assert!((noise_figure_db(noise_temperature(2.0)) - 2.0).abs() < 1e-12);
        // The cascade in temperatures agrees with Friis in noise figures when the antenna is at T0.
        let stages = [(1.0, 20.0), (6.0, 10.0), (10.0, 0.0)];
        let temps: Vec<(f64, f64)> = stages.iter().map(|&(nf, g)| (noise_temperature(nf), g)).collect();
        let f = cascade_noise_figure_db(&stages);
        assert!((noise_figure_db(system_temperature(0.0, &temps)) - f).abs() < 1e-9);
    }

    #[test]
    fn barker_finds_the_preamble() {
        // Autocorrelation sidelobes of at most 1.
        for k in 1..13 {
            let side: f64 = (0..13 - k).map(|i| BARKER_13[i] * BARKER_13[i + k]).sum();
            assert!(side.abs() <= 1.0);
        }
        let mut rng = Rng::new(3);
        // Inside 200 random data symbols at 10 dB, Barker 13 is found 95% of the time, 13 ones only half the time.
        assert!(sync_success(&BARKER_13, 200, 10.0, 2000, &mut rng) > 0.9);
        assert!(sync_success(&[1.0; 13], 200, 10.0, 2000, &mut rng) < 0.6);
        // At 0 dB 13 symbols are not enough; 52 are.
        assert!(sync_success(&BARKER_13, 200, 0.0, 2000, &mut rng) < 0.6);
        assert!(sync_success(&kronecker(&BARKER_4, &BARKER_13), 200, 0.0, 2000, &mut rng) > 0.98);
    }

    #[test]
    fn holding_filters_with_a_sinc() {
        // Zero-order hold of a 4 kHz tone sampled at 10 kHz: the fundamental loses 20·log10(1/sinc(0.4)) = 2.42 dB.
        let (fs, f0, dt) = (10_000.0, 4_000.0, 1e-6);
        let held = sample_and_hold(|t| (2.0 * PI * f0 * t).sin(), 1.0 / fs, 1.0 / fs, 0.1, dt);
        let x_f = fourier_transform(&held, 0.0, dt, f0).abs() * 2.0 / 0.1;
        assert!(
            (fdt_math::db(x_f * x_f) + aperture_loss_db(f0, 1.0 / fs)).abs() < 0.05,
            "{x_f}"
        );
        assert!((aperture_loss_db(f0, 1.0 / fs) - 2.42).abs() < 0.01);
        // Short pulses (τ = Ts/10) barely filter: flat-top sampling then only scales by τ/Ts.
        assert!(aperture_loss_db(f0, 1e-5) < 0.03);
    }

    #[test]
    fn companding_keeps_the_sqnr_over_a_wide_range() {
        for law in [Law::Mu(255.0), Law::A(87.6)] {
            for x in [-0.9, -0.01, 0.001, 0.3, 1.0] {
                assert!((law.expand(law.compress(x)) - x).abs() < 1e-12);
            }
        }
        // 8 bits: uniform falls 6 dB per 6 dB of level, μ-law stays near 38 dB down to −40 dBFS.
        let (u0, u40) = (sqnr_db(0.0, 8, Law::Uniform), sqnr_db(-40.0, 8, Law::Uniform));
        let (m0, m40) = (sqnr_db(0.0, 8, Law::Mu(255.0)), sqnr_db(-40.0, 8, Law::Mu(255.0)));
        assert!(u0 > 49.0 && u40 < 12.0, "{u0} {u40}");
        assert!(m0 > 36.0 && m40 > 28.0 && m0 < u0, "{m0} {m40}");
    }

    #[test]
    fn welch_psd_integrates_to_the_power() {
        let mut rng = Rng::new(4);
        let dt = 1e-3;
        let x: Vec<f64> = (0..65_536)
            .map(|n| (2.0 * PI * 100.0 * n as f64 * dt).sin() + 0.1 * rng.normal())
            .collect();
        let psd = psd_welch(&x, dt, 1024);
        let df = psd[1].0;
        let total: f64 = psd.iter().map(|p| p.1 * df).sum();
        assert!((total - (0.5 + 0.01)).abs() < 0.02, "{total}");
        let peak = psd.iter().max_by(|a, b| a.1.total_cmp(&b.1)).unwrap().0;
        assert!((peak - 100.0).abs() <= df);
        // 98% of the power sits right around the tone.
        assert!(occupied_bandwidth(&psd, 0.95, 100.0) < 10.0);
    }

    #[test]
    fn energy_of_rect_and_power_of_a_sine() {
        let x = sample(rect, -1.0, DT, 2001);
        assert!((energy(&x, DT) - 1.0).abs() < 2e-3);
        let s = sample(|t| (2.0 * PI * 5.0 * t).sin(), 0.0, DT, 1000);
        assert!((power(&s) - 0.5).abs() < 1e-9);
    }

    #[test]
    fn rect_convolved_with_rect_is_tri() {
        let r = sample(rect, -0.5 + DT / 2.0, DT, 1000);
        let y = convolve(&r, &r, DT);
        // r starts at −½, so y starts at −1; y(0) is at index 999.5 → check the middle and a quarter.
        assert!((y[999] - 1.0).abs() < 2e-3);
        assert!((y[1499] - tri(0.5)).abs() < 2e-3);
    }

    #[test]
    fn autocorrelation_peaks_at_zero_with_the_energy() {
        let x = sample(|t| (-t * t).exp(), -4.0, 0.01, 801);
        let r = autocorrelation(&x, 0.01);
        let mid = x.len() - 1;
        assert!((r[mid] - energy(&x, 0.01)).abs() < 1e-12);
        assert!(r.iter().all(|&v| v <= r[mid] + 1e-12));
        assert!((r[mid - 50] - r[mid + 50]).abs() < 1e-12);
    }

    #[test]
    fn sine_and_cosine_are_orthogonal() {
        let s = sample(|t| (2.0 * PI * t).sin(), 0.0, DT, 1000);
        let c = sample(|t| (2.0 * PI * t).cos(), 0.0, DT, 1000);
        assert!(inner(&s, &c, DT).abs() < 1e-9);
        assert!((inner(&s, &s, DT) - 0.5).abs() < 1e-9);
    }

    #[test]
    fn dft_roundtrip_and_parseval() {
        let x: Vec<Complex> = (0..64)
            .map(|n| Complex::new((n as f64 * 0.37).sin(), (n as f64 * 0.11).cos()))
            .collect();
        let back = idft(&dft(&x));
        assert!(x.iter().zip(&back).all(|(a, b)| (*a - *b).abs() < 1e-9));
        let et: f64 = x.iter().map(|v| v.norm_sqr()).sum();
        let ef: f64 = dft(&x).iter().map(|v| v.norm_sqr()).sum::<f64>() / 64.0;
        assert!((et - ef).abs() < 1e-9);
    }

    #[test]
    fn square_wave_series() {
        // Duty cycle ½: c_k = ½·sinc(k/2), even harmonics vanish.
        let period: Vec<f64> = (0..1000)
            .map(|n| rect(2.0 * ((n as f64 / 1000.0 + 0.5).rem_euclid(1.0) - 0.5)))
            .collect();
        for (k, c) in fourier_series(&period, 5) {
            assert!((c.abs() - (0.5 * sinc(k as f64 / 2.0)).abs()).abs() < 2e-3, "k={k}");
        }
    }

    #[test]
    fn transform_of_rect_is_sinc() {
        let x = sample(rect, -0.5 + DT / 2.0, DT, 1000);
        for f in [0.0, 0.5, 1.0, 2.3] {
            let v = fourier_transform(&x, -0.5 + DT / 2.0, DT, f);
            assert!((v.re - sinc(f)).abs() < 1e-4 && v.im.abs() < 1e-9, "f={f}");
        }
    }

    #[test]
    fn aliasing_and_reconstruction() {
        assert_eq!(alias_frequency(7e3, 10e3), 3e3);
        assert_eq!(alias_frequency(3e3, 10e3), 3e3);
        let ts = 0.1; // 10 Hz sampling a 1 Hz cosine
        let samples = sample(|t| (2.0 * PI * t).cos(), -50.0, ts, 1001);
        for t in [0.05, 0.33, 1.27] {
            assert!((reconstruct(&samples, -50.0, ts, t) - (2.0 * PI * t).cos()).abs() < 0.01);
        }
    }

    #[test]
    fn envelope_from_the_analytic_signal() {
        let x = sample(|t| (2.0 * PI * 50.0 * t).cos(), 0.0, DT, 1000);
        assert!(analytic_signal(&x).iter().all(|v| (v.abs() - 1.0).abs() < 1e-6));
    }

    #[test]
    fn fft_equals_dft() {
        let x: Vec<Complex> = (0..256)
            .map(|n| Complex::new((n as f64 * 0.21).cos(), (n as f64 * 0.05).sin()))
            .collect();
        let (a, b) = (fft(&x), dft(&x));
        assert!(a.iter().zip(&b).all(|(p, q)| (*p - *q).abs() < 1e-8));
        assert_eq!(fft(&[Complex::new(3.0, 0.0)]), vec![Complex::new(3.0, 0.0)]);
    }

    #[test]
    fn hann_window_reduces_leakage() {
        // A tone between two bins leaks; far from it the windowed spectrum is much lower.
        let n = 256;
        let tone: Vec<f64> = (0..n).map(|i| (2.0 * PI * 20.5 * i as f64 / n as f64).cos()).collect();
        let w = hann(n);
        let spec = |x: Vec<f64>| fft(&x.iter().map(|&v| Complex::new(v, 0.0)).collect::<Vec<_>>());
        let raw = spec(tone.clone());
        let win = spec(tone.iter().zip(&w).map(|(a, b)| a * b).collect());
        assert!(win[60].abs() / win[20].abs() < raw[60].abs() / raw[20].abs() / 10.0);
    }

    #[test]
    fn energy_bandwidth_of_rect() {
        // rect(t): 90% of the energy within 0.85, 99% within about 10 (the sinc tail is slow).
        let x = sample(rect, -0.5 + DT / 2.0, DT, 1000);
        let b90 = energy_bandwidth(&x, -0.5 + DT / 2.0, DT, 0.9, 0.005, 5.0);
        assert!((b90 - 0.85).abs() < 0.01, "{b90}");
    }

    #[test]
    fn quantization_noise() {
        let x = sample(|t| 0.999 * (2.0 * PI * 3.0 * t).sin(), 0.0, 1e-4, 10_000);
        for bits in [6, 8, 10] {
            let q = quantize(&x, bits, 1.0);
            let noise: Vec<f64> = x.iter().zip(&q).map(|(a, b)| a - b).collect();
            let sqnr = fdt_math::db(power(&x) / power(&noise));
            assert!((sqnr - sqnr_sine_db(bits)).abs() < 0.5, "{bits} bit: {sqnr}");
        }
    }

    #[test]
    fn thermal_noise_and_friis() {
        assert!((thermal_noise_dbm(290.0, 1.0) - (-173.98)).abs() < 0.01);
        assert!((thermal_noise_dbm(290.0, 200e3) - (-120.97)).abs() < 0.01);
        // LNA first: NF 1 dB, gain 20 dB, then a mixer with NF 10 dB: 1.259 + 9/100 = 1.349, i.e. 1.30 dB. Swapped: ≈ 10 dB.
        let good = cascade_noise_figure_db(&[(1.0, 20.0), (10.0, 10.0)]);
        let bad = cascade_noise_figure_db(&[(10.0, 10.0), (1.0, 20.0)]);
        assert!((good - 1.30).abs() < 0.01 && bad > 10.0, "{good} {bad}");
    }

    #[test]
    fn wiener_khinchin() {
        // The DFT of the (circular) autocorrelation is the energy spectrum |X|².
        let x: Vec<f64> = (0..64).map(|n| ((n * 7 % 11) as f64 - 5.0) / 5.0).collect();
        let n = x.len();
        let r: Vec<Complex> = (0..n)
            .map(|k| Complex::new((0..n).map(|i| x[(i + k) % n] * x[i]).sum::<f64>(), 0.0))
            .collect();
        let sx = dft(&x.iter().map(|&v| Complex::new(v, 0.0)).collect::<Vec<_>>());
        let sr = dft(&r);
        assert!(sx
            .iter()
            .zip(&sr)
            .all(|(a, b)| (a.norm_sqr() - b.re).abs() < 1e-9 && b.im.abs() < 1e-9));
    }

    #[test]
    fn conjugate_matching_maximizes_power() {
        let zs = Complex::new(50.0, 20.0);
        let best = load_power(1.0, zs, zs.conj());
        assert!((best - 1.0 / 200.0).abs() < 1e-12);
        for zl in [
            Complex::new(50.0, 0.0),
            Complex::new(75.0, -20.0),
            Complex::new(25.0, -20.0),
        ] {
            assert!(load_power(1.0, zs, zl) < best);
        }
    }
}
