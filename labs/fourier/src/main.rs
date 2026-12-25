//! Lab 5.1 / 5.2 — signals and Fourier: rect ↔ sinc, the series of a square wave, convolution, sampling,
//! aliasing and reconstruction, noise figure and temperature, finding a preamble by correlation, sample and hold,
//! companded quantization.

use fdt_signals::*;
use std::f64::consts::PI;

fn main() {
    let dt = 1e-3;
    let x = sample(rect, -0.5 + dt / 2.0, dt, 1000);
    println!("rect(t): energy {:.4}", energy(&x, dt));
    println!("   f     |X(f)| numeric   sinc(f)");
    for f in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0] {
        println!(
            "{f:5.1}   {:13.5}   {:8.5}",
            fourier_transform(&x, -0.5 + dt / 2.0, dt, f).abs(),
            sinc(f).abs()
        );
    }

    // --8<-- [start:series]
    let duty = 0.25;
    let period: Vec<f64> = (0..1000)
        .map(|n| if (n as f64) / 1000.0 < duty { 1.0 } else { 0.0 })
        .collect();
    println!("\nSquare wave, duty cycle {duty}: |c_k| = d·|sinc(k d)|");
    for (k, c) in fourier_series(&period, 8).into_iter().filter(|(k, _)| *k >= 0) {
        println!("  k={k:2}  {:.4}  ({:.4})", c.abs(), duty * sinc(k as f64 * duty).abs());
    }
    // --8<-- [end:series]

    let y = convolve(&x, &x, dt);
    println!(
        "\nrect * rect = tri: at t = 0 -> {:.3}, at t = 0.5 -> {:.3}",
        y[999], y[1499]
    );

    // --8<-- [start:sampling]
    println!("\nA 7 kHz tone sampled at fs:");
    for fs in [20e3, 14e3, 10e3, 8e3] {
        println!(
            "  fs = {:4.0} kHz -> appears at {:.1} kHz",
            fs / 1e3,
            alias_frequency(7e3, fs) / 1e3
        );
    }
    let f0 = 3.0;
    for fs in [8.0, 12.0, 40.0] {
        let ts = 1.0 / fs;
        let s = sample(|t| (2.0 * PI * f0 * t).sin(), -20.0, ts, (40.0 * fs) as usize + 1);
        let err = (0..200)
            .map(|i| i as f64 * 0.005)
            .map(|t| (reconstruct(&s, -20.0, ts, t) - (2.0 * PI * f0 * t).sin()).abs())
            .fold(0.0, f64::max);
        println!("  3 Hz sine at fs = {fs:4} Hz: max reconstruction error {err:.4}");
    }
    // --8<-- [end:sampling]

    // --8<-- [start:fft]
    let big: Vec<Complex> = (0..4096).map(|n| Complex::new((n as f64 * 0.01).sin(), 0.0)).collect();
    let t = std::time::Instant::now();
    let a = dft(&big);
    let t_dft = t.elapsed();
    let t = std::time::Instant::now();
    let b = fft(&big);
    let t_fft = t.elapsed();
    let diff = a.iter().zip(&b).map(|(x, y)| (*x - *y).abs()).fold(0.0, f64::max);
    println!("\nN = 4096: DFT {t_dft:?}, FFT {t_fft:?}, same result within {diff:.1e}");
    // --8<-- [end:fft]

    let n = 256;
    let tone: Vec<f64> = (0..n).map(|i| (2.0 * PI * 20.5 * i as f64 / n as f64).cos()).collect();
    let w = hann(n);
    let mag = |x: &[f64], k: usize| fft(&x.iter().map(|&v| Complex::new(v, 0.0)).collect::<Vec<_>>())[k].abs();
    let windowed: Vec<f64> = tone.iter().zip(&w).map(|(a, b)| a * b).collect();
    println!(
        "Leakage of a tone between bins 20 and 21, 40 bins away: {:.1} dB without window, {:.1} dB with Hann",
        20.0 * (mag(&tone, 60) / mag(&tone, 20)).log10(),
        20.0 * (mag(&windowed, 60) / mag(&windowed, 20)).log10()
    );

    let r = sample(rect, -0.5 + dt / 2.0, dt, 1000);
    println!(
        "\nEnergy bandwidth of rect(t): 90% within {:.2}, 99% within {:.1}",
        energy_bandwidth(&r, -0.5 + dt / 2.0, dt, 0.90, 0.005, 20.0),
        energy_bandwidth(&r, -0.5 + dt / 2.0, dt, 0.99, 0.01, 20.0)
    );

    // --8<-- [start:quant]
    let x = sample(|t| 0.999 * (2.0 * PI * 3.0 * t).sin(), 0.0, 1e-4, 10_000);
    println!("\nQuantizing a full-scale sine:");
    for bits in [4, 8, 12, 16] {
        let q = quantize(&x, bits, 1.0);
        let noise: Vec<f64> = x.iter().zip(&q).map(|(a, b)| a - b).collect();
        println!(
            "  {bits:2} bit: SQNR {:5.1} dB (6.02 b + 1.76 = {:5.1})",
            fdt_math::db(power(&x) / power(&noise)),
            sqnr_sine_db(bits)
        );
    }
    // --8<-- [end:quant]

    // --8<-- [start:noise]
    println!(
        "\nThermal noise at 290 K: {:.1} dBm/Hz, {:.1} dBm in 200 kHz (GSM), {:.1} dBm in 20 MHz (Wi-Fi)",
        thermal_noise_dbm(290.0, 1.0),
        thermal_noise_dbm(290.0, 200e3),
        thermal_noise_dbm(290.0, 20e6)
    );
    println!("Receiver chain: cable (NF 2 dB, −2 dB), LNA (NF 1 dB, +20 dB), mixer (NF 10 dB, +10 dB):");
    println!(
        "  cable first: total NF {:.2} dB",
        cascade_noise_figure_db(&[(2.0, -2.0), (1.0, 20.0), (10.0, 10.0)])
    );
    println!(
        "  LNA at the antenna: total NF {:.2} dB",
        cascade_noise_figure_db(&[(1.0, 20.0), (2.0, -2.0), (10.0, 10.0)])
    );
    // --8<-- [end:noise]

    // --8<-- [start:temperature]
    println!(
        "\nNoise temperature: a 0.5 dB LNA is {:.0} K, a 3 dB amplifier {:.0} K",
        noise_temperature(0.5),
        noise_temperature(3.0)
    );
    println!("  receiver: LNA 0.5 dB / 30 dB, cable 2 dB loss, mixer 8 dB / 10 dB; bandwidth 36 MHz");
    let receiver = [
        (noise_temperature(0.5), 30.0),
        (noise_temperature(2.0), -2.0),
        (noise_temperature(8.0), 10.0),
    ];
    for (label, antenna) in [("antenna on the cold sky", 30.0), ("antenna on the ground", 290.0)] {
        let t = system_temperature(antenna, &receiver);
        println!(
            "  {label:24} T_A = {antenna:3.0} K: T_sys = {t:5.1} K, noise {:.1} dBm",
            thermal_noise_dbm(t, 36e6)
        );
    }
    // --8<-- [end:temperature]

    // --8<-- [start:sync]
    let mut rng = fdt_math::Rng::new(5);
    let nested = kronecker(&BARKER_4, &BARKER_13);
    println!("\nFinding a preamble inside 200 random symbols (2000 frames per point):");
    println!("  SNR dB   13 ones   Barker 13   Barker 4 x 13 (52)");
    for snr in [-6.0, -3.0, 0.0, 3.0, 6.0, 10.0] {
        println!(
            "  {snr:6.0}   {:7.3}   {:9.3}   {:18.3}",
            sync_success(&[1.0; 13], 200, snr, 2000, &mut rng),
            sync_success(&BARKER_13, 200, snr, 2000, &mut rng),
            sync_success(&nested, 200, snr, 2000, &mut rng)
        );
    }
    // --8<-- [end:sync]

    // --8<-- [start:hold]
    let (fs, dt) = (10_000.0, 1e-6);
    println!("\nZero-order hold at 10 kHz: level of the held tone, measured and from the sinc (dB):");
    for f0 in [500.0, 2000.0, 4000.0, 4900.0] {
        let held = sample_and_hold(|t| (2.0 * PI * f0 * t).sin(), 1.0 / fs, 1.0 / fs, 0.1, dt);
        let a = fourier_transform(&held, 0.0, dt, f0).abs() * 2.0 / 0.1;
        println!(
            "  {f0:6.0} Hz: {:6.2}  {:6.2}",
            fdt_math::db(a * a),
            -aperture_loss_db(f0, 1.0 / fs)
        );
    }
    // --8<-- [end:hold]

    // --8<-- [start:companding]
    println!("\nSQNR of a sine with 8 bits (dB) against its level below full scale:");
    println!("  level dBFS   uniform   mu-law   A-law");
    for level in [0.0, -10.0, -20.0, -30.0, -40.0, -50.0] {
        println!(
            "  {level:10.0}   {:7.1}   {:6.1}   {:5.1}",
            sqnr_db(level, 8, Law::Uniform),
            sqnr_db(level, 8, Law::Mu(255.0)),
            sqnr_db(level, 8, Law::A(87.6))
        );
    }
    // --8<-- [end:companding]
}
