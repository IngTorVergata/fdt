//! Section 4.2 — frequency reuse: cluster sizes `N = i² + ij + j²`, reuse ratio `D/R = √(3N)`, co-channel
//! interference with omnidirectional, 120° and 60° antennas (textbook approximation and exact hexagonal geometry),
//! the smallest cluster that meets a SIR target, the SIR outage with lognormal shadowing (Fenton–Wilkinson and
//! Schwartz–Yeh), the drawing of the hexagonal grid, dynamic channel assignment and handover with hysteresis.

pub mod dca;
pub mod grid;
pub mod handover;

use std::f64::consts::PI;

/// Valid cluster sizes up to `max`, with the `(i, j)` that generates each (`i ≥ j ≥ 0`, `i ≥ 1`).
pub fn cluster_sizes(max: u32) -> Vec<(u32, u32, u32)> {
    let mut v: Vec<(u32, u32, u32)> = (1..=max)
        .flat_map(|i| (0..=i).map(move |j| (i * i + i * j + j * j, i, j)))
        .filter(|&(n, _, _)| n <= max)
        .collect();
    v.sort();
    v.dedup_by_key(|x| x.0);
    v
}

/// Co-channel reuse ratio `q = D/R = √(3N)`.
pub fn reuse_ratio(n: u32) -> f64 {
    (3.0 * n as f64).sqrt()
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Antenna {
    Omni,
    Sector120,
    Sector60,
}

impl Antenna {
    /// First-tier co-channel cells that can hit a mobile: 6, 2 or 1.
    pub fn interferers(self) -> u32 {
        match self {
            Antenna::Omni => 6,
            Antenna::Sector120 => 2,
            Antenna::Sector60 => 1,
        }
    }
    fn width(self) -> f64 {
        match self {
            Antenna::Omni => 2.0 * PI,
            Antenna::Sector120 => 2.0 * PI / 3.0,
            Antenna::Sector60 => PI / 3.0,
        }
    }
}

// --8<-- [start:sir]
/// Textbook SIR: mobile at the cell edge (distance `R`), `i₀` interferers all at distance `D`:
/// `S/I = (D/R)^γ / i₀ = (√(3N))^γ / i₀`. In dB.
pub fn sir_db(n: u32, gamma: f64, antenna: Antenna) -> f64 {
    fdt_math::db(reuse_ratio(n).powf(gamma) / antenna.interferers() as f64)
}

/// Smallest valid cluster whose [`sir_db`] reaches `target_db`.
pub fn min_cluster(target_db: f64, gamma: f64, antenna: Antenna) -> u32 {
    (1..)
        .flat_map(|max| cluster_sizes(max).into_iter().map(|c| c.0))
        .find(|&n| sir_db(n, gamma, antenna) >= target_db)
        .unwrap()
}
// --8<-- [end:sir]

type P = (f64, f64);

/// Co-channel base stations of the first `tiers` rings for cluster `(i, j)`, cell radius 1 (distance between
/// neighbouring centres `√3`). The serving cell is at the origin.
fn co_channel_sites(i: u32, j: u32, tiers: i32) -> Vec<P> {
    let s3 = 3f64.sqrt();
    let w1 = (s3 * (i as f64 + j as f64 / 2.0), s3 * j as f64 * s3 / 2.0);
    let rot = |(x, y): P, a: f64| (x * a.cos() - y * a.sin(), x * a.sin() + y * a.cos());
    let w2 = rot(w1, PI / 3.0);
    let mut v = Vec::new();
    for a in -2 * tiers..=2 * tiers {
        for b in -2 * tiers..=2 * tiers {
            let p = (a as f64 * w1.0 + b as f64 * w2.0, a as f64 * w1.1 + b as f64 * w2.1);
            let ring = (p.0.hypot(p.1) / w1.0.hypot(w1.1)).round() as i32;
            if (a, b) != (0, 0) && ring <= tiers {
                v.push(p);
            }
        }
    }
    v
}

fn in_sector(dir: f64, antenna: Antenna) -> bool {
    // Every site uses the same sector orientation, centred on angle 0.
    let d = (dir + PI).rem_euclid(2.0 * PI) - PI;
    d.abs() <= antenna.width() / 2.0 + 1e-9
}

/// SIR in dB at a mobile in position `m` (cell radius 1), served by the sector of the origin site that points at
/// angle 0; every co-channel site of the first `tiers` rings with an antenna facing `m` interferes.
pub fn sir_db_at(i: u32, j: u32, gamma: f64, antenna: Antenna, m: P, tiers: i32) -> f64 {
    let s = m.0.hypot(m.1).powf(-gamma);
    let interference: f64 = co_channel_sites(i, j, tiers)
        .into_iter()
        .filter(|&(x, y)| in_sector((m.1 - y).atan2(m.0 - x), antenna))
        .map(|(x, y)| (m.0 - x).hypot(m.1 - y).powf(-gamma))
        .sum();
    fdt_math::db(s / interference)
}

/// Worst SIR over the edge of the serving hexagon (or of its sector), first two tiers of interferers.
pub fn worst_case_sir_db(i: u32, j: u32, gamma: f64, antenna: Antenna) -> f64 {
    let half = antenna.width() / 2.0;
    (0..=720)
        .map(|k| -half + 2.0 * half * k as f64 / 720.0)
        .map(|phi| {
            // Hexagon with flat sides facing the neighbours (normals every 60°, apothem √3/2).
            let off = (phi + PI / 6.0).rem_euclid(PI / 3.0) - PI / 6.0;
            let r = 3f64.sqrt() / 2.0 / off.cos() * 0.999;
            sir_db_at(i, j, gamma, antenna, (r * phi.cos(), r * phi.sin()), 2)
        })
        .fold(f64::INFINITY, f64::min)
}

// --8<-- [start:sir_shadowing]
/// SIR outage at the cell edge with lognormal shadowing: wanted signal at distance `R`, `i₀` interferers at `D`, each
/// with independent shadowing of standard deviation `σ` dB. The sum of the interferers is a sum of lognormals,
/// approximated by a single lognormal with the same mean and variance (Fenton–Wilkinson; a few points too optimistic
/// with σ of 6–8 dB, see [`simulate_sir_outage`]); then
/// `P(SIR < target) = Q((μ_S − μ_I − target)/√(σ² + σ_I²))` in natural-log units.
pub fn sir_outage(n: u32, gamma: f64, sigma_db: f64, target_db: f64, antenna: Antenna) -> f64 {
    let l = std::f64::consts::LN_10 / 10.0; // dB → nepers of power
    let s = l * sigma_db;
    let i0 = antenna.interferers() as f64;
    // With R = 1: wanted mean 0 dB, each interferer −10γ log q dB.
    let mu_i1 = -l * 10.0 * gamma * reuse_ratio(n).log10();
    let mean = i0 * (mu_i1 + s * s / 2.0).exp();
    let second = i0 * (2.0 * mu_i1 + 2.0 * s * s).exp() + i0 * (i0 - 1.0) * (2.0 * mu_i1 + s * s).exp();
    let s_i2 = (second / (mean * mean)).ln();
    let mu_i = mean.ln() - s_i2 / 2.0;
    fdt_math::q((0.0 - mu_i - l * target_db) / (s * s + s_i2).sqrt())
}

// --8<-- [start:schwartz_yeh]
/// Mean and variance of `ln(e^X + e^Y)` for independent normal `X`, `Y` (natural-log units), by numerical
/// integration over both Gaussian densities.
fn ln_sum_moments(m1: f64, s1: f64, m2: f64, s2: f64) -> (f64, f64) {
    const K: usize = 160; // midpoints over ±8σ in each dimension
    let z = |k: usize| -8.0 + 16.0 * (k as f64 + 0.5) / K as f64;
    let w = |x: f64| (-x * x / 2.0).exp() * 16.0 / K as f64 / (2.0 * PI).sqrt();
    let (mut mean, mut second) = (0.0, 0.0);
    for a in 0..K {
        for b in 0..K {
            let (x, y) = (m1 + s1 * z(a), m2 + s2 * z(b));
            let l = x.max(y) + (-(x - y).abs()).exp().ln_1p();
            let p = w(z(a)) * w(z(b));
            mean += p * l;
            second += p * l * l;
        }
    }
    (mean, second - mean * mean)
}

/// Schwartz–Yeh: the sum of lognormals is taken as lognormal with the **exact** mean and variance of its logarithm,
/// computed two terms at a time (the partial sum is assumed lognormal at each step). Fenton–Wilkinson matches the
/// moments of the power instead, which the tail of the distribution dominates.
pub fn schwartz_yeh(terms: &[(f64, f64)]) -> (f64, f64) {
    let (mut m, mut v) = (terms[0].0, terms[0].1 * terms[0].1);
    for &(mi, si) in &terms[1..] {
        (m, v) = ln_sum_moments(m, v.sqrt(), mi, si);
    }
    (m, v)
}

/// [`sir_outage`] with the interference approximated by Schwartz–Yeh.
pub fn sir_outage_schwartz_yeh(n: u32, gamma: f64, sigma_db: f64, target_db: f64, antenna: Antenna) -> f64 {
    let l = std::f64::consts::LN_10 / 10.0;
    let s = l * sigma_db;
    let mu_i1 = -l * 10.0 * gamma * reuse_ratio(n).log10();
    let (mu_i, s_i2) = schwartz_yeh(&vec![(mu_i1, s); antenna.interferers() as usize]);
    fdt_math::q((0.0 - mu_i - l * target_db) / (s * s + s_i2).sqrt())
}
// --8<-- [end:schwartz_yeh]

/// Monte Carlo version of [`sir_outage`].
pub fn simulate_sir_outage(
    n: u32,
    gamma: f64,
    sigma_db: f64,
    target_db: f64,
    antenna: Antenna,
    samples: usize,
    rng: &mut fdt_math::Rng,
) -> f64 {
    let d_db = -10.0 * gamma * reuse_ratio(n).log10();
    let below = (0..samples)
        .filter(|_| {
            let s = sigma_db * rng.normal();
            let i: f64 = (0..antenna.interferers())
                .map(|_| fdt_math::from_db(d_db + sigma_db * rng.normal()))
                .sum();
            s - fdt_math::db(i) < target_db
        })
        .count();
    below as f64 / samples as f64
}
// --8<-- [end:sir_shadowing]

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sir_outage_with_shadowing() {
        let mut rng = fdt_math::Rng::new(41);
        for (n, sigma, antenna) in [
            (7, 6.0, Antenna::Omni),
            (7, 8.0, Antenna::Sector120),
            (12, 8.0, Antenna::Omni),
        ] {
            let fw = sir_outage(n, 4.0, sigma, 18.0, antenna);
            let mc = simulate_sir_outage(n, 4.0, sigma, 18.0, antenna, 200_000, &mut rng);
            // Fenton–Wilkinson is an approximation that degrades as σ grows: about 2 points off at 6 dB, up to 5 at
            // 8 dB (it underestimates the outage). The simulation is the reference.
            assert!((fw - mc).abs() < 0.06, "N={n} σ={sigma} {antenna:?}: FW {fw} MC {mc}");
            // Schwartz–Yeh matches the logarithm of the sum exactly in mean and variance: much closer.
            let sy = sir_outage_schwartz_yeh(n, 4.0, sigma, 18.0, antenna);

            assert!(
                (sy - mc).abs() < (fw - mc).abs() / 2.0,
                "N={n} σ={sigma} {antenna:?}: SY {sy} MC {mc}"
            );
        }
        // With a single term Schwartz–Yeh is exact.
        let (m, v) = schwartz_yeh(&[(1.0, 2.0)]);
        assert_eq!((m, v), (1.0, 4.0));
        // Without shadowing the textbook value decides: 18.66 dB > 18 dB, so no outage.
        assert!(sir_outage(7, 4.0, 0.01, 18.0, Antenna::Omni) < 1e-6);
        // With 8 dB of shadowing, N = 7 omni fails often: shadowing calls for a larger cluster or sectors.
        assert!(sir_outage(7, 4.0, 8.0, 18.0, Antenna::Omni) > 0.3);
    }

    #[test]
    fn valid_cluster_sizes() {
        let n: Vec<u32> = cluster_sizes(21).iter().map(|c| c.0).collect();
        assert_eq!(n, vec![1, 3, 4, 7, 9, 12, 13, 16, 19, 21]);
        assert!((reuse_ratio(7) - 4.583).abs() < 1e-3);
    }

    #[test]
    fn textbook_dimensioning() {
        // 18 dB with γ = 4: N = 7 omni, N = 4 with three sectors, N = 3 with six.
        assert!((sir_db(7, 4.0, Antenna::Omni) - 18.66).abs() < 0.01);
        assert_eq!(min_cluster(18.0, 4.0, Antenna::Omni), 7);
        assert_eq!(min_cluster(18.0, 4.0, Antenna::Sector120), 4);
        assert_eq!(min_cluster(18.0, 4.0, Antenna::Sector60), 3);
    }

    #[test]
    fn first_tier_geometry() {
        let sites = co_channel_sites(2, 1, 1);
        assert_eq!(sites.len(), 6);
        for (x, y) in sites {
            assert!((x.hypot(y) - reuse_ratio(7)).abs() < 1e-9);
        }
    }

    #[test]
    fn exact_geometry_versus_the_approximation() {
        // Omni: the mobile at a vertex is closer to some interferers than D, so the textbook value is optimistic
        // (Rappaport's worst case gives about 17.3 dB for N = 7, γ = 4).
        let omni = worst_case_sir_db(2, 1, 4.0, Antenna::Omni);
        assert!(omni < sir_db(7, 4.0, Antenna::Omni) && omni > 16.5, "{omni}");
        // Sectors: the interferers that face the mobile are behind it, farther than D, so the textbook value is
        // conservative (Rappaport: 1 / (q^−γ + (q + 0.7)^−γ) ≈ 24.5 dB for 120°).
        let s120 = worst_case_sir_db(2, 1, 4.0, Antenna::Sector120);
        assert!(
            s120 > sir_db(7, 4.0, Antenna::Sector120) && (s120 - 24.5).abs() < 1.0,
            "{s120}"
        );
        // Sectoring always helps.
        assert!(worst_case_sir_db(2, 1, 4.0, Antenna::Sector60) > worst_case_sir_db(2, 1, 4.0, Antenna::Sector120));
        assert!(worst_case_sir_db(2, 1, 4.0, Antenna::Sector120) > worst_case_sir_db(2, 1, 4.0, Antenna::Omni));
    }
}
