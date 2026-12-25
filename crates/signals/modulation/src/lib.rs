//! Section 5.3 — transmission: minimum (Nyquist) bandwidth, binary baseband signalling, error probability against
//! `E_b/N₀`, digital modulations (BPSK, QPSK, square QAM with Gray mapping) over AWGN with Monte Carlo BER, and
//! analog AM/DSB-SC/SSB/FM/PM. The [`eye`] module follows a baseband link sample by sample.

pub mod eye;

use fdt_math::{from_db, q, Complex, Rng};
use std::f64::consts::PI;

/// Nyquist: `R_s` symbols per second need at least `R_s/2` Hz in baseband; a raised-cosine pulse with roll-off `α`
/// takes `(1 + α)·R_s/2` (twice that around a carrier).
pub fn baseband_bandwidth(symbol_rate: f64, roll_off: f64) -> f64 {
    (1.0 + roll_off) * symbol_rate / 2.0
}

/// `E_b/N₀ = SNR · B / R_b` (linear values).
pub fn ebn0_from_snr(snr: f64, bandwidth_hz: f64, bit_rate: f64) -> f64 {
    snr * bandwidth_hz / bit_rate
}

// --8<-- [start:theory]
/// Antipodal binary signalling (polar NRZ, BPSK, and QPSK per bit): `P_b = Q(√(2E_b/N₀))`.
pub fn ber_antipodal(ebn0: f64) -> f64 {
    q((2.0 * ebn0).sqrt())
}

/// Orthogonal or on-off binary signalling at the same average energy: `P_b = Q(√(E_b/N₀))`, 3 dB worse.
pub fn ber_orthogonal(ebn0: f64) -> f64 {
    q(ebn0.sqrt())
}

/// Square M-QAM with Gray mapping (nearest-neighbour approximation):
/// `P_b ≈ (4/k)(1 − 1/√M)·Q(√(3k·E_b/N₀ / (M − 1)))`, `k = log₂M`.
pub fn ber_qam(m: u32, ebn0: f64) -> f64 {
    let (mf, k) = (m as f64, (m as f64).log2());
    4.0 / k * (1.0 - 1.0 / mf.sqrt()) * q((3.0 * k * ebn0 / (mf - 1.0)).sqrt())
}
// --8<-- [end:theory]

/// M-PSK with Gray mapping (nearest neighbours): `P_s ≈ 2Q(√(2kE_b/N₀)·sin(π/M))`, `P_b ≈ P_s/k`.
pub fn ber_psk(m: u32, ebn0: f64) -> f64 {
    let k = (m as f64).log2();
    2.0 * q((2.0 * k * ebn0).sqrt() * (PI / m as f64).sin()) / k
}

/// Binary FSK with non-coherent (envelope) detection: `P_b = ½·e^(−E_b/2N₀)`.
pub fn ber_fsk_noncoherent(ebn0: f64) -> f64 {
    0.5 * (-ebn0 / 2.0).exp()
}

// --8<-- [start:shannon]
/// Shannon capacity of an AWGN channel: `C = B·log₂(1 + SNR)` bit/s.
pub fn shannon_capacity(bandwidth_hz: f64, snr: f64) -> f64 {
    bandwidth_hz * (1.0 + snr).log2()
}

/// Smallest `E_b/N₀` (linear) for reliable transmission at spectral efficiency `η = R/B`: `(2^η − 1)/η`.
/// As `η → 0` it tends to `ln 2`, i.e. −1.59 dB: below that no code can work.
pub fn min_ebn0(spectral_efficiency: f64) -> f64 {
    (2f64.powf(spectral_efficiency) - 1.0) / spectral_efficiency
}
// --8<-- [end:shannon]

// --8<-- [start:raised]
/// Raised-cosine pulse with symbol time `ts` and roll-off `alpha`: zero at every other sampling instant.
pub fn raised_cosine(t: f64, ts: f64, alpha: f64) -> f64 {
    let x = t / ts;
    let den = 1.0 - (2.0 * alpha * x).powi(2);
    if den.abs() < 1e-9 {
        // The removable singularity at |t| = T/(2α).
        return PI / 4.0 * fdt_math::sinc(1.0 / (2.0 * alpha));
    }
    fdt_math::sinc(x) * (PI * alpha * x).cos() / den
}

/// Worst-case intersymbol interference when sampling `offset` symbol times away from the ideal instant: the sum of
/// the neighbouring pulses' magnitudes relative to the wanted one, `Σ_(k≠0) |p(τ + kT)| / |p(τ)|`. Above 1 the eye
/// closes.
pub fn worst_case_isi(alpha: f64, offset: f64) -> f64 {
    let p = |k: i32| raised_cosine(offset + k as f64, 1.0, alpha).abs();
    (1..=200).map(|k| p(k) + p(-k)).sum::<f64>() / p(0)
}
// --8<-- [end:raised]

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Modulation {
    Bpsk,
    Qpsk,
    Qam16,
    Qam64,
    Psk8,
}

impl Modulation {
    pub fn bits_per_symbol(self) -> usize {
        match self {
            Modulation::Bpsk => 1,
            Modulation::Qpsk => 2,
            Modulation::Qam16 => 4,
            Modulation::Qam64 => 6,
            Modulation::Psk8 => 3,
        }
    }

    // --8<-- [start:constellation]
    /// Constellation with unit average energy; entry `l` is the symbol for the bit label `l` (first bit = MSB).
    /// Square QAM is two Gray-coded PAMs, one per axis, so neighbours differ in exactly one bit.
    pub fn constellation(self) -> Vec<Complex> {
        if self == Modulation::Bpsk {
            return vec![Complex::new(1.0, 0.0), Complex::new(-1.0, 0.0)]; // bit 0 → +1
        }
        if self == Modulation::Psk8 {
            // Gray around the circle: the point at angle 2πi/8 carries the label i ⊕ (i >> 1).
            let mut c = vec![Complex::ZERO; 8];
            for i in 0..8 {
                c[i ^ (i >> 1)] = Complex::from_polar(1.0, 2.0 * PI * i as f64 / 8.0);
            }
            return c;
        }
        let half = self.bits_per_symbol() / 2;
        let levels = 1usize << half;
        let gray_to_index = |g: usize| (0..levels).find(|&i| i ^ (i >> 1) == g).unwrap();
        let level = |g: usize| 2.0 * gray_to_index(g) as f64 - (levels as f64 - 1.0);
        let m = (levels * levels) as f64;
        let norm = (2.0 * (m - 1.0) / 3.0).sqrt();
        (0..levels * levels)
            .map(|l| Complex::new(level(l >> half), level(l & (levels - 1))) / norm)
            .collect()
    }
    // --8<-- [end:constellation]

    pub fn modulate(self, bits: &[u8]) -> Vec<Complex> {
        let c = self.constellation();
        bits.chunks(self.bits_per_symbol())
            .map(|b| c[b.iter().fold(0, |acc, &x| acc << 1 | x as usize)])
            .collect()
    }

    /// Maximum likelihood hard decision on AWGN: the nearest constellation point.
    pub fn demodulate(self, symbols: &[Complex]) -> Vec<u8> {
        let c = self.constellation();
        let k = self.bits_per_symbol();
        symbols
            .iter()
            .flat_map(|&s| {
                let l = (0..c.len())
                    .min_by(|&a, &b| (s - c[a]).norm_sqr().total_cmp(&(s - c[b]).norm_sqr()))
                    .unwrap();
                (0..k).rev().map(move |i| ((l >> i) & 1) as u8)
            })
            .collect()
    }

    /// Theoretical bit error probability at the given `E_b/N₀` (linear).
    pub fn ber(self, ebn0: f64) -> f64 {
        match self {
            Modulation::Bpsk | Modulation::Qpsk => ber_antipodal(ebn0),
            Modulation::Qam16 => ber_qam(16, ebn0),
            Modulation::Qam64 => ber_qam(64, ebn0),
            Modulation::Psk8 => ber_psk(8, ebn0),
        }
    }
}

/// Add complex white Gaussian noise for the given `E_b/N₀` in dB (symbols have `E_s = 1`, so
/// `N₀ = 1/(k·E_b/N₀)` and each dimension gets variance `N₀/2`).
pub fn awgn(symbols: &[Complex], bits_per_symbol: usize, ebn0_db: f64, rng: &mut Rng) -> Vec<Complex> {
    let n0 = 1.0 / (bits_per_symbol as f64 * from_db(ebn0_db));
    let sigma = (n0 / 2.0).sqrt();
    symbols
        .iter()
        .map(|&s| s + Complex::new(sigma * rng.normal(), sigma * rng.normal()))
        .collect()
}

/// Monte Carlo bit error rate over `bits` random bits.
pub fn simulate_ber(m: Modulation, ebn0_db: f64, bits: usize, rng: &mut Rng) -> f64 {
    let k = m.bits_per_symbol();
    let tx: Vec<u8> = (0..bits / k * k).map(|_| rng.below(2) as u8).collect();
    let rx = m.demodulate(&awgn(&m.modulate(&tx), k, ebn0_db, rng));
    tx.iter().zip(&rx).filter(|(a, b)| a != b).count() as f64 / tx.len() as f64
}

// --8<-- [start:analog]
/// AM with carrier: `s(t) = (1 + m·x(t))·cos(2πf_c t)`, `|x| ≤ 1`, modulation index `m ≤ 1` for envelope detection.
pub fn am(x: &[f64], m: f64, fc: f64, dt: f64) -> Vec<f64> {
    x.iter()
        .enumerate()
        .map(|(n, &v)| (1.0 + m * v) * (2.0 * PI * fc * n as f64 * dt).cos())
        .collect()
}

/// PM: `s(t) = cos(2πf_c t + k_p·x(t))`.
pub fn pm(x: &[f64], kp: f64, fc: f64, dt: f64) -> Vec<f64> {
    x.iter()
        .enumerate()
        .map(|(n, &v)| (2.0 * PI * fc * n as f64 * dt + kp * v).cos())
        .collect()
}

/// FM: the instantaneous frequency is `f_c + k_f·x(t)`, so the phase is `2π k_f ∫x`.
pub fn fm(x: &[f64], kf: f64, fc: f64, dt: f64) -> Vec<f64> {
    let mut phase = 0.0;
    x.iter()
        .enumerate()
        .map(|(n, &v)| {
            phase += 2.0 * PI * kf * v * dt;
            (2.0 * PI * fc * n as f64 * dt + phase).cos()
        })
        .collect()
}

/// Carson's rule: an FM signal with peak deviation `Δf` and message bandwidth `f_m` takes about `2(Δf + f_m)`.
pub fn carson_bandwidth(peak_deviation: f64, message_bandwidth: f64) -> f64 {
    2.0 * (peak_deviation + message_bandwidth)
}

// --8<-- [start:demod]
/// FM discriminator: the instantaneous frequency is the derivative of the phase of the analytic signal,
/// `x̂ = (f_inst − f_c)/k_f`.
pub fn fm_demodulate(s: &[f64], kf: f64, fc: f64, dt: f64) -> Vec<f64> {
    let phase: Vec<f64> = fdt_signals::analytic_signal(s).iter().map(|v| v.arg()).collect();
    phase
        .windows(2)
        .map(|w| {
            // Unwrap the jump of 2π between consecutive samples.
            let d = (w[1] - w[0] + PI).rem_euclid(2.0 * PI) - PI;
            (d / (2.0 * PI * dt) - fc) / kf
        })
        .collect()
}

/// DSB-SC: `x(t)·cos(2πf_c t)`, no carrier.
pub fn dsb_sc(x: &[f64], fc: f64, dt: f64) -> Vec<f64> {
    x.iter()
        .enumerate()
        .map(|(n, &v)| v * (2.0 * PI * fc * n as f64 * dt).cos())
        .collect()
}

/// Coherent demodulation: multiply by `2cos(2πf_c t)` (the spectrum goes back to baseband, plus a copy at `2f_c`)
/// and remove the copy with a moving average over one carrier period.
pub fn coherent_demodulate(s: &[f64], fc: f64, dt: f64) -> Vec<f64> {
    let mixed: Vec<f64> = s
        .iter()
        .enumerate()
        .map(|(n, &v)| 2.0 * v * (2.0 * PI * fc * n as f64 * dt).cos())
        .collect();
    let w = (1.0 / (fc * dt)).round() as usize;
    mixed.windows(w).map(|win| win.iter().sum::<f64>() / w as f64).collect()
}
// --8<-- [end:demod]

// --8<-- [start:ssb]
/// Single sideband: `x(t)cos(2πf_c t) ∓ x̂(t)sin(2πf_c t)`, i.e. `Re{(x ± jx̂)·e^(j2πf_c t)}` with the Hilbert transform
/// `x̂` from the analytic signal. Only the upper (or lower) copy of the spectrum is sent: half the bandwidth of
/// DSB. Coherent demodulation works as for DSB-SC.
pub fn ssb(x: &[f64], fc: f64, dt: f64, upper: bool) -> Vec<f64> {
    let side = if upper { 1.0 } else { -1.0 };
    fdt_signals::analytic_signal(x)
        .iter()
        .enumerate()
        .map(|(n, a)| {
            let w = 2.0 * PI * fc * n as f64 * dt;
            a.re * w.cos() - side * a.im * w.sin()
        })
        .collect()
}
// --8<-- [end:ssb]

/// Envelope detector: the magnitude of the analytic signal.
pub fn envelope(s: &[f64]) -> Vec<f64> {
    fdt_signals::analytic_signal(s).iter().map(|v| v.abs()).collect()
}
// --8<-- [end:analog]

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ssb_keeps_one_sideband() {
        // A 1 kHz tone on a 10 kHz carrier: upper sideband at 11 kHz only, lower at 9 kHz only.
        let dt = 1e-5;
        let x: Vec<f64> = (0..4096).map(|n| (2.0 * PI * 1000.0 * n as f64 * dt).cos()).collect();
        let level = |s: &[f64], f: f64| fdt_signals::fourier_transform(s, 0.0, dt, f).abs();
        let (usb, lsb) = (ssb(&x, 10_000.0, dt, true), ssb(&x, 10_000.0, dt, false));
        assert!(level(&usb, 11_000.0) > 100.0 * level(&usb, 9_000.0));
        assert!(level(&lsb, 9_000.0) > 100.0 * level(&lsb, 11_000.0));
        // Coherent demodulation gives the tone back: 2cos(ωt) brings x down to baseband, x̂ only to 2ω.
        let back = coherent_demodulate(&usb, 10_000.0, dt);
        let peak = back[500..3000].iter().fold(0.0f64, |m, v| m.max(v.abs()));
        assert!((peak - 1.0).abs() < 0.05, "{peak}");
    }

    #[test]
    fn unit_energy_gray_constellations() {
        for m in [
            Modulation::Bpsk,
            Modulation::Qpsk,
            Modulation::Qam16,
            Modulation::Qam64,
            Modulation::Psk8,
        ] {
            let c = m.constellation();
            let es = c.iter().map(|p| p.norm_sqr()).sum::<f64>() / c.len() as f64;
            assert!((es - 1.0).abs() < 1e-12, "{m:?}");
            // Gray: the nearest neighbours of every point differ from it in one bit.
            let dmin = c
                .iter()
                .flat_map(|a| c.iter().map(move |b| (*a - *b).abs()))
                .filter(|&d| d > 1e-9)
                .fold(f64::MAX, f64::min);
            for (i, a) in c.iter().enumerate() {
                for (j, b) in c.iter().enumerate() {
                    if ((*a - *b).abs() - dmin).abs() < 1e-9 {
                        assert_eq!((i ^ j).count_ones(), 1, "{m:?} {i} {j}");
                    }
                }
            }
        }
    }

    #[test]
    fn noiseless_roundtrip() {
        let bits: Vec<u8> = (0..120).map(|i| ((i * 7 + 3) % 5 % 2) as u8).collect();
        for m in [Modulation::Bpsk, Modulation::Qpsk, Modulation::Qam16, Modulation::Qam64] {
            assert_eq!(m.demodulate(&m.modulate(&bits)), bits);
        }
    }

    #[test]
    fn monte_carlo_matches_theory() {
        let mut rng = Rng::new(8);
        assert!((ber_antipodal(from_db(4.0)) - 0.012_500_8).abs() < 1e-6);
        for (m, ebn0_db) in [
            (Modulation::Bpsk, 4.0),
            (Modulation::Qpsk, 4.0),
            (Modulation::Qam16, 8.0),
            (Modulation::Psk8, 8.0),
        ] {
            let sim = simulate_ber(m, ebn0_db, 400_000, &mut rng);
            let th = m.ber(from_db(ebn0_db));
            assert!((sim - th).abs() / th < 0.1, "{m:?}: sim {sim} theory {th}");
        }
    }

    #[test]
    fn orthogonal_costs_3_db() {
        let g = from_db(9.0);
        assert!((ber_orthogonal(2.0 * g) - ber_antipodal(g)).abs() < 1e-15);
    }

    #[test]
    fn shannon_limit() {
        assert!((shannon_capacity(1e6, 1023.0) - 10e6).abs() < 1e-6);
        assert!((fdt_math::db(min_ebn0(1e-6)) - (-1.59)).abs() < 0.01);
        assert!((fdt_math::db(min_ebn0(2.0)) - 1.76).abs() < 0.01);
    }

    #[test]
    fn fsk_is_worse_than_psk() {
        let g = from_db(10.0);
        assert!(ber_fsk_noncoherent(g) > ber_orthogonal(g) && ber_orthogonal(g) > ber_antipodal(g));
        assert!((ber_fsk_noncoherent(g) - 0.5 * (-5.0f64).exp()).abs() < 1e-15);
    }

    #[test]
    fn raised_cosine_has_no_isi_at_the_right_instants() {
        for alpha in [0.0, 0.25, 0.5, 1.0] {
            assert!((raised_cosine(0.0, 1.0, alpha) - 1.0).abs() < 1e-12);
            for k in 1..10 {
                assert!(raised_cosine(k as f64, 1.0, alpha).abs() < 1e-9, "alpha {alpha} k {k}");
            }
            assert!(worst_case_isi(alpha, 0.0) < 1e-6);
        }
        // With a timing error, a larger roll-off (faster tails) keeps the eye more open.
        assert!(worst_case_isi(1.0, 0.2) < worst_case_isi(0.25, 0.2));
        assert!(worst_case_isi(0.0, 0.25) > 1.0); // the ideal sinc: eye closed by a quarter-symbol error
    }

    #[test]
    fn fm_and_dsb_sc_demodulation() {
        let dt = 1e-4;
        let x: Vec<f64> = (0..2000).map(|n| (2.0 * PI * 10.0 * n as f64 * dt).sin()).collect();
        let back = fm_demodulate(&fm(&x, 200.0, 1000.0, dt), 200.0, 1000.0, dt);
        for n in (300..1700).step_by(100) {
            assert!((back[n] - x[n]).abs() < 0.05, "fm n={n}: {} vs {}", back[n], x[n]);
        }
        let y = coherent_demodulate(&dsb_sc(&x, 1000.0, dt), 1000.0, dt);
        // The moving average delays by half a window (5 samples).
        for n in (300..1700).step_by(100) {
            assert!((y[n] - x[n + 5]).abs() < 0.02, "dsb n={n}");
        }
    }

    #[test]
    fn bandwidths() {
        assert_eq!(baseband_bandwidth(1e6, 0.0), 5e5);
        assert_eq!(baseband_bandwidth(1e6, 0.25), 625e3);
        // Broadcast FM: 75 kHz deviation, 15 kHz audio → 180 kHz.
        assert_eq!(carson_bandwidth(75e3, 15e3), 180e3);
    }

    #[test]
    fn am_envelope_recovers_the_message() {
        let dt = 1e-4;
        let x: Vec<f64> = (0..1000).map(|n| (2.0 * PI * 10.0 * n as f64 * dt).sin()).collect();
        let env = envelope(&am(&x, 0.5, 1000.0, dt));
        for n in (100..900).step_by(50) {
            assert!((env[n] - (1.0 + 0.5 * x[n])).abs() < 0.01);
        }
    }

    #[test]
    fn angle_modulations_keep_constant_envelope() {
        let dt = 1e-4;
        let x: Vec<f64> = (0..1000).map(|n| (2.0 * PI * 10.0 * n as f64 * dt).sin()).collect();
        for s in [fm(&x, 100.0, 1000.0, dt), pm(&x, 1.0, 1000.0, dt)] {
            assert!(envelope(&s)[100..900].iter().all(|&e| (e - 1.0).abs() < 0.02));
        }
    }
}
