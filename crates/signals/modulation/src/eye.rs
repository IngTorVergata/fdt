//! A baseband link sample by sample: BPSK symbols, pulse shaping with a root raised cosine, white Gaussian noise, a
//! receive filter, sampling once per symbol. The eye diagram is what the receiver sees before deciding.

use fdt_math::Rng;
use std::f64::consts::PI;

// --8<-- [start:rrc]
/// Root raised cosine taps: `sps` samples per symbol, roll-off `alpha`, `span` symbols on each side, normalized to
/// unit energy. Two of them in cascade make a raised cosine, which has no ISI at the symbol instants.
pub fn rrc_taps(alpha: f64, sps: usize, span: usize) -> Vec<f64> {
    let h: Vec<f64> = (0..=2 * span * sps)
        .map(|k| {
            let t = (k as f64 - (span * sps) as f64) / sps as f64; // in symbol periods
            if t == 0.0 {
                1.0 - alpha + 4.0 * alpha / PI
            } else if alpha > 0.0 && (4.0 * alpha * t).abs() == 1.0 {
                let a = PI / (4.0 * alpha);
                alpha / 2f64.sqrt() * ((1.0 + 2.0 / PI) * a.sin() + (1.0 - 2.0 / PI) * a.cos())
            } else {
                ((PI * t * (1.0 - alpha)).sin() + 4.0 * alpha * t * (PI * t * (1.0 + alpha)).cos())
                    / (PI * t * (1.0 - (4.0 * alpha * t).powi(2)))
            }
        })
        .collect();
    let norm = h.iter().map(|v| v * v).sum::<f64>().sqrt();
    h.iter().map(|v| v / norm).collect()
}

/// Full convolution of `x` with the taps `h`.
pub fn fir(x: &[f64], h: &[f64]) -> Vec<f64> {
    let mut y = vec![0.0; x.len() + h.len() - 1];
    for (i, &a) in x.iter().enumerate() {
        if a != 0.0 {
            for (j, &b) in h.iter().enumerate() {
                y[i + j] += a * b;
            }
        }
    }
    y
}
// --8<-- [end:rrc]

/// What the receiver applies before sampling.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Receiver {
    /// The same root raised cosine as the transmitter: the matched filter.
    Matched,
    /// Average over one symbol period (integrate and dump), matched only to rectangular pulses.
    Boxcar,
}

// --8<-- [start:link]
/// The received waveform after the receive filter, and the symbols sent. Symbol `k` is best sampled at index
/// `delay + k·sps`, where `delay` (the third value) accounts for both filters. Noise: variance `N₀/2` per sample
/// with `E_s = E_b = 1`, so that the matched filter reaches `2E_b/N₀`.
pub fn baseband_link(
    symbols: usize,
    alpha: f64,
    sps: usize,
    ebn0_db: f64,
    receiver: Receiver,
    rng: &mut Rng,
) -> (Vec<f64>, Vec<f64>, usize) {
    let span = 8;
    let tx = rrc_taps(alpha, sps, span);
    let a: Vec<f64> = (0..symbols)
        .map(|_| if rng.bernoulli(0.5) { 1.0 } else { -1.0 })
        .collect();
    let mut up = vec![0.0; symbols * sps];
    for (k, &s) in a.iter().enumerate() {
        up[k * sps] = s;
    }
    let sigma = if ebn0_db.is_finite() {
        (0.5 / fdt_math::from_db(ebn0_db)).sqrt()
    } else {
        0.0
    };
    let r: Vec<f64> = fir(&up, &tx).into_iter().map(|v| v + sigma * rng.normal()).collect();
    let (rx, delay) = match receiver {
        Receiver::Matched => (tx.clone(), 2 * span * sps),
        // Centred on the pulse peak; scaled to unit energy like the matched filter.
        Receiver::Boxcar => (vec![1.0 / (sps as f64).sqrt(); sps], span * sps + sps / 2),
    };
    (fir(&r, &rx), a, delay)
}

/// Bit error rate of the link: sign decisions at `delay + k·sps + offset`.
pub fn link_ber(y: &[f64], symbols: &[f64], sps: usize, delay: usize, offset: isize) -> f64 {
    let wrong = symbols
        .iter()
        .enumerate()
        .filter(|&(k, &s)| y[sample(delay, k, sps, offset)] * s < 0.0)
        .count();
    wrong as f64 / symbols.len() as f64
}

fn sample(delay: usize, k: usize, sps: usize, offset: isize) -> usize {
    (delay as isize + (k * sps) as isize + offset) as usize
}

/// Vertical eye opening at sampling offset `offset`: (lowest sample of the +1 symbols − highest of the −1 symbols)
/// / 2, relative to the mean sample amplitude. 1 is a wide open eye, 0 or less a closed one.
pub fn eye_opening(y: &[f64], symbols: &[f64], sps: usize, delay: usize, offset: isize) -> f64 {
    let at = |k: usize| y[sample(delay, k, sps, offset)];
    let edge = 10; // skip the start and the end, where the filters are not full
    let ks = edge..symbols.len() - edge;
    let low_one = ks
        .clone()
        .filter(|&k| symbols[k] > 0.0)
        .map(at)
        .fold(f64::INFINITY, f64::min);
    let high_zero = ks
        .clone()
        .filter(|&k| symbols[k] < 0.0)
        .map(at)
        .fold(f64::NEG_INFINITY, f64::max);
    let mean = ks.clone().map(|k| at(k).abs()).sum::<f64>() / ks.len() as f64;
    (low_one - high_zero) / 2.0 / mean
}
// --8<-- [end:link]

/// SVG eye diagram: `traces` stretches of two symbol periods of `y`, overlaid, centred on the sampling instant.
pub fn eye_svg(y: &[f64], sps: usize, delay: usize, traces: usize, title: &str) -> String {
    let (w, h) = (320.0, 200.0);
    let peak = y[delay..delay + traces * sps]
        .iter()
        .fold(0.0f64, |m, v| m.max(v.abs()))
        * 1.1;
    let mut out = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {w} {}\" font-family=\"sans-serif\" font-size=\"12\">\n\
         <rect width=\"{w}\" height=\"{}\" fill=\"#ffffff\"/>\n<text x=\"{}\" y=\"16\" text-anchor=\"middle\">{title}</text>\n",
        h + 30.0,
        h + 30.0,
        w / 2.0
    );
    out += &format!(
        "<line x1=\"{0}\" y1=\"24\" x2=\"{0}\" y2=\"{1}\" stroke=\"#dc2626\" stroke-dasharray=\"4\"/>\n",
        w / 2.0,
        h + 24.0
    );
    for k in 10..10 + traces {
        let start = delay + k * sps - sps;
        let points: Vec<String> = (0..=2 * sps)
            .map(|i| {
                let x = i as f64 / (2 * sps) as f64 * w;
                let v = 24.0 + h / 2.0 - y[start + i] / peak * h / 2.0;
                format!("{x:.1},{v:.1}")
            })
            .collect();
        out += &format!(
            "<polyline points=\"{}\" fill=\"none\" stroke=\"#1d4ed8\" stroke-opacity=\"0.25\"/>\n",
            points.join(" ")
        );
    }
    out + "</svg>\n"
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn two_root_raised_cosines_have_no_isi() {
        let h = rrc_taps(0.35, 8, 8);
        let rc = fir(&h, &h);
        let centre = rc.len() / 2;
        assert!((rc[centre] - 1.0).abs() < 1e-9);
        for k in 1..8 {
            assert!(rc[centre + 8 * k].abs() < 0.01, "k={k}: {}", rc[centre + 8 * k]);
        }
    }

    #[test]
    fn the_matched_filter_reaches_the_theory() {
        let mut rng = Rng::new(1);
        let (y, a, d) = baseband_link(100_000, 0.35, 8, 4.0, Receiver::Matched, &mut rng);
        let ber = link_ber(&y, &a, 8, d, 0);
        let theory = crate::ber_antipodal(fdt_math::from_db(4.0));
        assert!((ber / theory - 1.0).abs() < 0.08, "{ber} {theory}");
        // The boxcar is not matched to the RRC pulse: it loses SNR and lets ISI through.
        let (y, a, d) = baseband_link(100_000, 0.35, 8, 4.0, Receiver::Boxcar, &mut rng);
        assert!(link_ber(&y, &a, 8, d, 0) > 1.3 * theory);
    }

    #[test]
    fn the_eye_closes_away_from_the_centre() {
        let mut rng = Rng::new(2);
        let (y, a, d) = baseband_link(2000, 0.35, 8, f64::INFINITY, Receiver::Matched, &mut rng);
        assert!(eye_opening(&y, &a, 8, d, 0) > 0.98);
        assert!(eye_opening(&y, &a, 8, d, 2) < 0.9);
        // A small roll-off rings longer: the eye is narrower in time.
        let (y, a, d) = baseband_link(2000, 0.1, 8, f64::INFINITY, Receiver::Matched, &mut rng);
        assert!(eye_opening(&y, &a, 8, d, 2) < 0.7);
        assert!(eye_svg(&y, 8, d, 50, "eye").matches("<polyline").count() == 50);
    }
}
