//! Section 4.1 — propagation and the radio channel: free space (Friis), two-ray ground reflection (approximate and
//! exact), the log-distance model, Okumura–Hata and COST-231, lognormal shadowing (independent and correlated), fade
//! margin, outage, cell coverage (Jakes, and its Monte Carlo check), Rayleigh and Rice fading (Clarke's model), level
//! crossing rate and average fade duration, diversity with selection and maximal ratio combining.
//!
//! Powers are in dBm/dBW or dB, distances in metres unless a function says otherwise.

use fdt_math::{db, erf, q, q_inv, Complex, Rng, C};
use std::f64::consts::{E, PI, SQRT_2};

// --8<-- [start:friis]
/// Free-space path loss `(4πd/λ)²`, in dB.
pub fn free_space_loss_db(distance_m: f64, freq_hz: f64) -> f64 {
    20.0 * (4.0 * PI * distance_m * freq_hz / C).log10()
}

/// Friis: `P_r = P_t + G_t + G_r − L_fs` (dB units).
pub fn friis_dbm(pt_dbm: f64, gt_dbi: f64, gr_dbi: f64, distance_m: f64, freq_hz: f64) -> f64 {
    pt_dbm + gt_dbi + gr_dbi - free_space_loss_db(distance_m, freq_hz)
}
// --8<-- [end:friis]

/// Two-ray model far from the antennas: `P_r = P_t·G_t·G_r·h_t²·h_r² / d⁴`, independent of frequency. Loss in dB.
pub fn two_ray_loss_db(distance_m: f64, ht_m: f64, hr_m: f64) -> f64 {
    40.0 * distance_m.log10() - 20.0 * (ht_m * hr_m).log10()
}

/// Beyond this distance the two-ray model (slope 40 dB/decade) replaces free space (20 dB/decade): `4π·h_t·h_r/λ`.
pub fn two_ray_crossover_m(ht_m: f64, hr_m: f64, freq_hz: f64) -> f64 {
    4.0 * PI * ht_m * hr_m * freq_hz / C
}

/// Log-distance model: `L(d) = L(d₀) + 10·n·log₁₀(d/d₀)`, `n` the path loss exponent (2 free space, 3–5 urban).
pub fn log_distance_loss_db(loss_d0_db: f64, d0_m: f64, n: f64, distance_m: f64) -> f64 {
    loss_d0_db + 10.0 * n * (distance_m / d0_m).log10()
}

/// The distance where the log-distance loss reaches `max_loss_db` (inverse of [`log_distance_loss_db`]).
pub fn log_distance_range_m(loss_d0_db: f64, d0_m: f64, n: f64, max_loss_db: f64) -> f64 {
    d0_m * 10f64.powf((max_loss_db - loss_d0_db) / (10.0 * n))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Area {
    /// Small or medium city.
    MediumCity,
    LargeCity,
    Suburban,
    Open,
}

// --8<-- [start:hata]
/// Okumura–Hata median path loss in dB. `f` in MHz (150–1500), base station height 30–200 m, mobile 1–10 m,
/// distance in **km** (1–20).
pub fn hata_loss_db(area: Area, f_mhz: f64, hb_m: f64, hm_m: f64, d_km: f64) -> f64 {
    let lf = f_mhz.log10();
    let a_hm = match area {
        Area::LargeCity if f_mhz >= 300.0 => 3.2 * (11.75 * hm_m).log10().powi(2) - 4.97,
        Area::LargeCity => 8.29 * (1.54 * hm_m).log10().powi(2) - 1.1,
        _ => (1.1 * lf - 0.7) * hm_m - (1.56 * lf - 0.8),
    };
    let urban = 69.55 + 26.16 * lf - 13.82 * hb_m.log10() - a_hm + (44.9 - 6.55 * hb_m.log10()) * d_km.log10();
    match area {
        Area::MediumCity | Area::LargeCity => urban,
        Area::Suburban => urban - 2.0 * (f_mhz / 28.0).log10().powi(2) - 5.4,
        Area::Open => urban - 4.78 * lf * lf + 18.33 * lf - 40.94,
    }
}
// --8<-- [end:hata]

/// The distance in km where the Hata loss reaches `max_loss_db` (the loss is linear in `log d`).
pub fn hata_range_km(area: Area, f_mhz: f64, hb_m: f64, hm_m: f64, max_loss_db: f64) -> f64 {
    let at_1km = hata_loss_db(area, f_mhz, hb_m, hm_m, 1.0);
    let slope = 44.9 - 6.55 * hb_m.log10();
    10f64.powf((max_loss_db - at_1km) / slope)
}

// --8<-- [start:shadowing]
/// Lognormal shadowing: the received power in dB is Gaussian around its median with standard deviation `σ`.
/// Outage = `P(P_r < P_min) = Q(M/σ)`, where `M = median − P_min` is the fade margin.
pub fn shadowing_outage(margin_db: f64, sigma_db: f64) -> f64 {
    q(margin_db / sigma_db)
}

/// Fade margin that keeps the outage at `outage`: `M = σ·Q⁻¹(outage)`.
pub fn fade_margin_db(outage: f64, sigma_db: f64) -> f64 {
    sigma_db * q_inv(outage)
}
// --8<-- [end:shadowing]

/// Rayleigh fading (no line of sight): the power is exponential, so `P(P_r < P_min) = 1 − e^(−1/M)`, `M` linear.
pub fn rayleigh_outage(margin_db: f64) -> f64 {
    1.0 - (-1.0 / fdt_math::from_db(margin_db)).exp()
}

/// Jakes: fraction of a circular cell's *area* where the power exceeds `P_min`, given the margin at the cell edge,
/// the shadowing `σ` and the path loss exponent `n`. Always larger than the coverage probability at the edge.
pub fn cell_area_coverage(edge_margin_db: f64, sigma_db: f64, n: f64) -> f64 {
    let a = -edge_margin_db / (sigma_db * SQRT_2);
    let b = 10.0 * n * E.log10() / (sigma_db * SQRT_2);
    0.5 * (1.0 - erf(a) + ((1.0 - 2.0 * a * b) / (b * b)).exp() * (1.0 - erf((1.0 - a * b) / b)))
}

/// Link budget: the largest path loss allowed by the margin, `L_max = P_t + G_t + G_r − P_min − M`.
pub fn max_path_loss_db(pt_dbm: f64, gt_dbi: f64, gr_dbi: f64, sensitivity_dbm: f64, margin_db: f64) -> f64 {
    pt_dbm + gt_dbi + gr_dbi - sensitivity_dbm - margin_db
}

/// Watts ↔ dBm.
pub fn dbm(watts: f64) -> f64 {
    db(watts) + 30.0
}

// --8<-- [start:tworay_exact]
/// Two-ray model without approximations: the direct ray and the ground reflection (coefficient −1) summed as
/// phasors, isotropic antennas. Returns the path loss in dB. Close to the transmitter the two rays alternate between
/// adding up (up to 6 dB better than free space) and cancelling; far away it tends to `40 log d − 20 log(h_t h_r)`.
pub fn two_ray_exact_loss_db(distance_m: f64, ht_m: f64, hr_m: f64, freq_hz: f64) -> f64 {
    let lambda = C / freq_hz;
    let d1 = distance_m.hypot(ht_m - hr_m);
    let d2 = distance_m.hypot(ht_m + hr_m);
    let k = 2.0 * PI / lambda;
    let field = Complex::from_polar(1.0 / d1, -k * d1) - Complex::from_polar(1.0 / d2, -k * d2);
    -db((lambda / (4.0 * PI)).powi(2) * field.norm_sqr())
}
// --8<-- [end:tworay_exact]

/// COST-231 extension of Hata for 1500–2000 MHz (same ranges for heights and distance): the constant terms change and
/// metropolitan centres get 3 dB more.
pub fn cost231_loss_db(f_mhz: f64, hb_m: f64, hm_m: f64, d_km: f64, metropolitan: bool) -> f64 {
    let lf = f_mhz.log10();
    let a_hm = (1.1 * lf - 0.7) * hm_m - (1.56 * lf - 0.8);
    let c = if metropolitan { 3.0 } else { 0.0 };
    46.3 + 33.9 * lf - 13.82 * hb_m.log10() - a_hm + (44.9 - 6.55 * hb_m.log10()) * d_km.log10() + c
}

/// Monte Carlo check of [`cell_area_coverage`]: points uniform in the cell, mean power falling as `10n log(r/R)`
/// from the edge, independent lognormal shadowing at each point.
pub fn simulate_area_coverage(edge_margin_db: f64, sigma_db: f64, n: f64, points: usize, rng: &mut Rng) -> f64 {
    let covered = (0..points)
        .filter(|_| {
            let r = rng.uniform().sqrt(); // uniform over the disc of radius 1
            let margin = edge_margin_db - 10.0 * n * r.log10();
            sigma_db * rng.normal() > -margin
        })
        .count();
    covered as f64 / points as f64
}

// --8<-- [start:correlated]
/// Shadowing along a path, correlated in space (Gudmundson): samples every `step_m` metres, correlation
/// `ρ = e^(−Δd/d_corr)` between neighbours, standard deviation `σ`. An AR(1) process:
/// `X_(k+1) = ρX_k + √(1 − ρ²)·σ·N(0, 1)`.
pub fn correlated_shadowing(
    samples: usize,
    step_m: f64,
    decorrelation_m: f64,
    sigma_db: f64,
    rng: &mut Rng,
) -> Vec<f64> {
    let rho = (-step_m / decorrelation_m).exp();
    let mut x = sigma_db * rng.normal();
    (0..samples)
        .map(|_| {
            let v = x;
            x = rho * x + (1.0 - rho * rho).sqrt() * sigma_db * rng.normal();
            v
        })
        .collect()
}
// --8<-- [end:correlated]

// --8<-- [start:rayleigh]
/// Rayleigh fading by Clarke's model: `paths` rays of equal power arriving from random directions, each with a
/// Doppler shift `f_d·cos α` and a random phase. The sum is a complex Gaussian process: `|h|` is Rayleigh and the
/// power `|h|²` exponential with mean 1. Samples every `dt` seconds.
pub fn rayleigh_fading(samples: usize, dt: f64, doppler_hz: f64, paths: usize, rng: &mut Rng) -> Vec<Complex> {
    let rays: Vec<(f64, f64)> = (0..paths)
        .map(|_| {
            (
                2.0 * PI * doppler_hz * (2.0 * PI * rng.uniform()).cos(),
                2.0 * PI * rng.uniform(),
            )
        })
        .collect();
    let norm = 1.0 / (paths as f64).sqrt();
    (0..samples)
        .map(|i| {
            let t = i as f64 * dt;
            rays.iter().fold(Complex::ZERO, |acc, &(w, phi)| {
                acc + Complex::from_polar(norm, w * t + phi)
            })
        })
        .collect()
}
// --8<-- [end:rayleigh]

// --8<-- [start:rice]
/// Rice fading: a line-of-sight ray carrying `K/(K + 1)` of the power (with its own Doppler shift, arriving at
/// angle `θ₀`) plus Rayleigh scattering carrying `1/(K + 1)`. `K = 0` is Rayleigh; large `K` tends to no fading.
pub fn rice_fading(
    samples: usize,
    dt: f64,
    doppler_hz: f64,
    k_factor: f64,
    paths: usize,
    rng: &mut Rng,
) -> Vec<Complex> {
    let (los, scatter) = ((k_factor / (k_factor + 1.0)).sqrt(), (1.0 / (k_factor + 1.0)).sqrt());
    let (w0, phi0) = (
        2.0 * PI * doppler_hz * (2.0 * PI * rng.uniform()).cos(),
        2.0 * PI * rng.uniform(),
    );
    rayleigh_fading(samples, dt, doppler_hz, paths, rng)
        .into_iter()
        .enumerate()
        .map(|(i, h)| Complex::from_polar(los, w0 * i as f64 * dt + phi0) + h * scatter)
        .collect()
}

/// `P(X ≤ y)` for `X ~ Gamma(m, 1)` with integer `m`: `1 − e^(−y) Σ_{i<m} yⁱ/i!`.
fn gamma_cdf(m: u64, y: f64) -> f64 {
    let (mut term, mut sum) = (1.0, 0.0);
    for i in 0..m {
        if i > 0 {
            term *= y / i as f64;
        }
        sum += term;
    }
    (1.0 - (-y).exp() * sum).max(0.0)
}

/// Outage with Rice fading of factor `K` and margin `M` (power normalized to mean 1): `P(|h|² < 1/M)`. The power is
/// a noncentral χ² with 2 degrees of freedom, i.e. a Poisson(K) mixture of Gamma(j + 1) variables scaled by
/// `1/(K + 1)`.
pub fn rice_outage(margin_db: f64, k_factor: f64) -> f64 {
    let y = (k_factor + 1.0) / fdt_math::from_db(margin_db);
    let terms = (k_factor + 10.0 * k_factor.sqrt() + 30.0) as u64;
    (0..terms)
        .map(|j| fdt_math::poisson_pmf(k_factor, j) * gamma_cdf(j + 1, y))
        .sum()
}
// --8<-- [end:rice]

// --8<-- [start:lcr]
/// Rayleigh fading, level `ρ` = threshold / RMS amplitude: the envelope crosses it downwards
/// `N = √(2π)·f_d·ρ·e^(−ρ²)` times per second, and stays below it on average `τ = (e^(ρ²) − 1) / (ρ·f_d·√(2π))`.
pub fn level_crossing_rate(rho: f64, doppler_hz: f64) -> f64 {
    (2.0 * PI).sqrt() * doppler_hz * rho * (-rho * rho).exp()
}

pub fn average_fade_duration(rho: f64, doppler_hz: f64) -> f64 {
    ((rho * rho).exp() - 1.0) / (rho * doppler_hz * (2.0 * PI).sqrt())
}

/// Measure both on samples `h` taken every `dt`: downward crossings of `ρ·RMS` per second, and the mean length of
/// the fades.
pub fn measure_fades(h: &[Complex], dt: f64, rho: f64) -> (f64, f64) {
    let rms = (h.iter().map(|x| x.norm_sqr()).sum::<f64>() / h.len() as f64).sqrt();
    let below: Vec<bool> = h.iter().map(|x| x.abs() < rho * rms).collect();
    let crossings = below.windows(2).filter(|w| !w[0] && w[1]).count();
    let time_below = below.iter().filter(|&&b| b).count() as f64 * dt;
    let duration = h.len() as f64 * dt;
    (crossings as f64 / duration, time_below / crossings.max(1) as f64)
}
// --8<-- [end:lcr]

// --8<-- [start:diversity]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Combining {
    /// Use the strongest branch.
    Selection,
    /// Maximal ratio combining: weight each branch by its conjugate gain; the SNRs add up.
    MaximalRatio,
}

/// Outage with `branches` independent Rayleigh branches of equal mean power and margin `M`. Selection fails only if
/// every branch fails: `(1 − e^(−1/M))^L`. With maximal ratio combining the SNR is a sum of `L` exponentials, i.e.
/// Gamma(L).
pub fn diversity_outage(margin_db: f64, branches: u32, combining: Combining) -> f64 {
    let x = 1.0 / fdt_math::from_db(margin_db);
    match combining {
        Combining::Selection => rayleigh_outage(margin_db).powi(branches as i32),
        Combining::MaximalRatio => gamma_cdf(branches as u64, x),
    }
}

/// Monte Carlo check: independent complex Gaussian gains per branch, combined as asked.
pub fn simulate_diversity(margin_db: f64, branches: u32, combining: Combining, trials: usize, rng: &mut Rng) -> f64 {
    let x = 1.0 / fdt_math::from_db(margin_db);
    let fails = (0..trials)
        .filter(|_| {
            let powers = (0..branches).map(|_| {
                let (a, b) = (rng.normal(), rng.normal());
                (a * a + b * b) / 2.0
            });
            let snr = match combining {
                Combining::Selection => powers.fold(0.0, f64::max),
                Combining::MaximalRatio => powers.sum(),
            };
            snr < x
        })
        .count();
    fails as f64 / trials as f64
}
// --8<-- [end:diversity]

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rice_between_rayleigh_and_no_fading() {
        // K = 0 is Rayleigh; a strong line of sight makes deep fades rare.
        assert!((rice_outage(10.0, 0.0) - rayleigh_outage(10.0)).abs() < 1e-12);
        assert!(rice_outage(10.0, 10.0) < rayleigh_outage(10.0) / 100.0);
        // The generator agrees with the formula.
        let mut rng = Rng::new(5);
        let mut below = 0;
        for _ in 0..200 {
            let h = rice_fading(100, 1e-3, 10.0, 3.0, 32, &mut rng);
            below += h.iter().filter(|x| x.norm_sqr() < 0.1).count();
        }
        let p = below as f64 / 20_000.0;
        assert!(
            (p - rice_outage(10.0, 3.0)).abs() < 0.01,
            "{p} vs {}",
            rice_outage(10.0, 3.0)
        );
    }

    #[test]
    fn fades_are_short_and_frequent() {
        // f_d = 100 Hz, threshold 10 dB under the RMS (ρ = 0.316): about 72 fades per second of about 1.3 ms.
        let (n, t) = (level_crossing_rate(0.316, 100.0), average_fade_duration(0.316, 100.0));
        assert!((n - 71.6).abs() < 0.5 && (t - 1.33e-3).abs() < 0.02e-3, "{n} {t}");
        let mut rng = Rng::new(6);
        let (mut rate, mut dur) = (0.0, 0.0);
        for _ in 0..10 {
            let h = rayleigh_fading(100_000, 1e-5, 100.0, 32, &mut rng);
            let (r, d) = measure_fades(&h, 1e-5, 0.316);
            rate += r / 10.0;
            dur += d / 10.0;
        }
        assert!(
            (rate / n - 1.0).abs() < 0.15 && (dur / t - 1.0).abs() < 0.15,
            "{rate} {dur}"
        );
    }

    #[test]
    fn two_antennas_square_the_outage() {
        // 10 dB margin: one antenna fails 9.5% of the time, two with selection 0.9%, two with MRC 0.47%.
        let p = rayleigh_outage(10.0);
        assert!((diversity_outage(10.0, 2, Combining::Selection) - p * p).abs() < 1e-12);
        assert!(diversity_outage(10.0, 2, Combining::MaximalRatio) < p * p);
        assert!((diversity_outage(10.0, 1, Combining::MaximalRatio) - p).abs() < 1e-12);
        let mut rng = Rng::new(7);
        for c in [Combining::Selection, Combining::MaximalRatio] {
            let sim = simulate_diversity(10.0, 2, c, 400_000, &mut rng);
            assert!((sim - diversity_outage(10.0, 2, c)).abs() < 0.001, "{c:?} {sim}");
        }
    }

    #[test]
    fn exact_two_ray() {
        // Far away: the d⁴ approximation.
        let far = two_ray_exact_loss_db(20_000.0, 30.0, 1.5, 9e8);
        assert!((far - two_ray_loss_db(20_000.0, 30.0, 1.5)).abs() < 0.5, "{far}");
        // Closer: somewhere the two rays add up, beating free space by up to 6 dB.
        let best = (100..1500)
            .map(|d| free_space_loss_db(d as f64, 9e8) - two_ray_exact_loss_db(d as f64, 30.0, 1.5, 9e8))
            .fold(f64::MIN, f64::max);
        assert!(best > 5.5 && best <= 6.03, "{best}");
    }

    #[test]
    fn cost231_reference_point() {
        assert!((cost231_loss_db(1800.0, 30.0, 1.5, 1.0, false) - 136.20).abs() < 0.01);
        assert_eq!(
            cost231_loss_db(1800.0, 30.0, 1.5, 1.0, true) - cost231_loss_db(1800.0, 30.0, 1.5, 1.0, false),
            3.0
        );
    }

    #[test]
    fn jakes_formula_matches_monte_carlo() {
        let mut rng = Rng::new(23);
        for (m, s, n) in [(0.0, 8.0, 4.0), (10.25, 8.0, 3.5), (5.0, 6.0, 3.0)] {
            let sim = simulate_area_coverage(m, s, n, 300_000, &mut rng);
            assert!((sim - cell_area_coverage(m, s, n)).abs() < 0.005, "{m} {s} {n}: {sim}");
        }
    }

    #[test]
    fn shadowing_correlation() {
        let x = correlated_shadowing(200_000, 10.0, 50.0, 8.0, &mut Rng::new(29));
        let mean = x.iter().sum::<f64>() / x.len() as f64;
        let var = x.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / x.len() as f64;
        let lag1 = x.windows(2).map(|w| (w[0] - mean) * (w[1] - mean)).sum::<f64>() / (x.len() - 1) as f64 / var;
        assert!(
            (var.sqrt() - 8.0).abs() < 0.2 && (lag1 - (-0.2f64).exp()).abs() < 0.01,
            "{} {lag1}",
            var.sqrt()
        );
    }

    #[test]
    fn clarke_model_is_rayleigh() {
        // Over many independent channels, the power at one instant is exponential with mean 1.
        let mut rng = Rng::new(37);
        let powers: Vec<f64> = (0..20_000)
            .map(|_| rayleigh_fading(1, 1e-3, 100.0, 32, &mut rng)[0].norm_sqr())
            .collect();
        let mean = powers.iter().sum::<f64>() / powers.len() as f64;
        let deep = powers.iter().filter(|&&p| p < 0.1).count() as f64 / powers.len() as f64;
        assert!(
            (mean - 1.0).abs() < 0.03 && (deep - rayleigh_outage(10.0)).abs() < 0.01,
            "{mean} {deep}"
        );
    }

    #[test]
    fn free_space() {
        assert!((free_space_loss_db(1000.0, 2.4e9) - 100.05).abs() < 0.01);
        // Doubling the distance costs 6 dB.
        assert!((free_space_loss_db(2000.0, 9e8) - free_space_loss_db(1000.0, 9e8) - 6.02).abs() < 0.01);
        assert!((friis_dbm(dbm(1.0), 0.0, 0.0, 1000.0, 2.4e9) - (30.0 - 100.05)).abs() < 0.01);
    }

    #[test]
    fn two_ray_slope() {
        assert!((two_ray_loss_db(10_000.0, 30.0, 1.5) - two_ray_loss_db(1000.0, 30.0, 1.5) - 40.0).abs() < 1e-9);
        assert!((two_ray_crossover_m(30.0, 1.5, 9e8) - 1697.6).abs() < 1.0);
    }

    #[test]
    fn hata_reference_point() {
        // 900 MHz, 30 m base station, 1.5 m mobile, 1 km, medium city.
        let l = hata_loss_db(Area::MediumCity, 900.0, 30.0, 1.5, 1.0);
        assert!((l - 126.40).abs() < 0.01);
        assert!(hata_loss_db(Area::Suburban, 900.0, 30.0, 1.5, 1.0) < l);
        assert!(hata_loss_db(Area::Open, 900.0, 30.0, 1.5, 1.0) < hata_loss_db(Area::Suburban, 900.0, 30.0, 1.5, 1.0));
        let r = hata_range_km(Area::MediumCity, 900.0, 30.0, 1.5, 140.0);
        assert!((hata_loss_db(Area::MediumCity, 900.0, 30.0, 1.5, r) - 140.0).abs() < 1e-9);
    }

    #[test]
    fn margins_and_outage() {
        // σ = 8 dB, 10% outage → 10.25 dB of margin.
        assert!((fade_margin_db(0.1, 8.0) - 10.25).abs() < 0.01);
        assert!((shadowing_outage(fade_margin_db(0.05, 6.0), 6.0) - 0.05).abs() < 1e-9);
        assert!((shadowing_outage(0.0, 8.0) - 0.5).abs() < 1e-7);
        // Rayleigh is much harsher: 10 dB of margin still leaves ~10% outage.
        assert!((rayleigh_outage(10.0) - 0.0952).abs() < 1e-3);
    }

    #[test]
    fn jakes_curve() {
        // σ/n = 2, 50% coverage at the edge → about 77% of the area.
        assert!((cell_area_coverage(0.0, 8.0, 4.0) - 0.7728).abs() < 1e-3);
        assert!(cell_area_coverage(10.0, 8.0, 4.0) > 0.95);
    }

    #[test]
    fn log_distance_inverse() {
        let d = log_distance_range_m(40.0, 1.0, 3.5, 140.0);
        assert!((log_distance_loss_db(40.0, 1.0, 3.5, d) - 140.0).abs() < 1e-9);
        assert_eq!(max_path_loss_db(43.0, 15.0, 0.0, -104.0, 10.0), 152.0);
    }
}
