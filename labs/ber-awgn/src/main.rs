//! Lab 5.3 — digital modulations on AWGN: theoretical and simulated bit error rate against Eb/N0, the bandwidth each
//! one needs, a baseband link sample by sample with its eye diagram, measured spectra, and SSB.

use fdt_math::{from_db, Rng};
use fdt_modulation::{
    baseband_bandwidth, ber_fsk_noncoherent, ber_orthogonal, coherent_demodulate, dsb_sc, fm, fm_demodulate, min_ebn0,
    simulate_ber, worst_case_isi, Modulation,
};
use std::f64::consts::PI;

fn main() {
    let mut rng = Rng::new(42);
    let mods = [Modulation::Bpsk, Modulation::Qpsk, Modulation::Qam16, Modulation::Qam64];
    // --8<-- [start:table]
    println!("Eb/N0   on-off      BPSK th/sim           QPSK th/sim           16-QAM th/sim         64-QAM th/sim");
    for ebn0_db in [0.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0] {
        print!("{ebn0_db:5.1}   {:.2e}", ber_orthogonal(from_db(ebn0_db)));
        for m in mods {
            let th = m.ber(from_db(ebn0_db));
            // Enough bits for ~100 errors, capped to keep the lab quick.
            let bits = ((100.0 / th) as usize).clamp(20_000, 2_000_000);
            print!("   {th:.2e} / {:.2e}", simulate_ber(m, ebn0_db, bits, &mut rng));
        }
        println!();
    }
    // --8<-- [end:table]
    println!("\nOn 1 MHz of passband channel with roll-off 0.25 (symbol rate = 1 MHz / 1.25):");
    let rs = 1e6 / (2.0 * baseband_bandwidth(1.0, 0.25));
    for m in mods {
        println!("  {m:?}: {:.1} Mb/s", rs * m.bits_per_symbol() as f64 / 1e6);
    }

    println!("\n8-PSK and binary FSK (non-coherent), theory / simulation:");
    println!("Eb/N0   8-PSK                   FSK non-coherent (theory)");
    for ebn0_db in [6.0, 8.0, 10.0, 12.0] {
        let th = Modulation::Psk8.ber(from_db(ebn0_db));
        let sim = simulate_ber(
            Modulation::Psk8,
            ebn0_db,
            ((100.0 / th) as usize).clamp(30_000, 2_000_000),
            &mut rng,
        );
        println!(
            "{ebn0_db:5.1}   {th:.2e} / {sim:.2e}      {:.2e}",
            ber_fsk_noncoherent(from_db(ebn0_db))
        );
    }

    // --8<-- [start:shannon]
    println!("\nShannon limit: minimum Eb/N0 for a given spectral efficiency η = R/B");
    for eta in [0.001, 0.5, 1.0, 2.0, 4.0, 6.0] {
        println!(
            "  η = {eta:5.3} bit/s/Hz  →  Eb/N0 ≥ {:6.2} dB",
            fdt_math::db(min_ebn0(eta))
        );
    }
    println!("  (QPSK at BER 1e-5 needs 9.6 dB for η = 2: 7.8 dB from the limit, the room that coding recovers)");
    // --8<-- [end:shannon]

    // --8<-- [start:isi]
    println!("\nRaised cosine: worst-case ISI (sum of the neighbours / wanted pulse) for a timing error:");
    println!("  roll-off   0.05 T   0.10 T   0.20 T   0.30 T");
    for alpha in [0.0, 0.25, 0.5, 1.0] {
        print!("  {alpha:8.2}");
        for off in [0.05, 0.1, 0.2, 0.3] {
            print!("  {:7.3}", worst_case_isi(alpha, off));
        }
        println!();
    }
    println!("  (above 1 the eye is closed: a binary decision can fail even without noise)");
    // --8<-- [end:isi]

    let dt = 1e-4;
    let msg: Vec<f64> = (0..2000)
        .map(|n| (2.0 * std::f64::consts::PI * 10.0 * n as f64 * dt).sin())
        .collect();
    let fm_back = fm_demodulate(&fm(&msg, 200.0, 1000.0, dt), 200.0, 1000.0, dt);
    let dsb_back = coherent_demodulate(&dsb_sc(&msg, 1000.0, dt), 1000.0, dt);
    let err = |y: &[f64], shift: usize| (300..1700).map(|n| (y[n] - msg[n + shift]).abs()).fold(0.0, f64::max);
    println!(
        "\nDemodulation of a 10 Hz tone: FM discriminator max error {:.3}, coherent DSB-SC max error {:.3}",
        err(&fm_back, 0),
        err(&dsb_back, 5)
    );

    // --8<-- [start:chain]
    use fdt_modulation::eye::{baseband_link, eye_opening, eye_svg, link_ber, Receiver};
    println!("\nBPSK sample by sample: root raised cosine (8 samples per symbol), noise, receive filter, sampling");
    println!("  Eb/N0 dB  theory    matched (RRC)  boxcar");
    for ebn0_db in [0.0, 2.0, 4.0, 6.0, 8.0] {
        let mut ber = |rx| {
            let (y, a, d) = baseband_link(200_000, 0.35, 8, ebn0_db, rx, &mut rng);
            link_ber(&y, &a, 8, d, 0)
        };
        let (m, b) = (ber(Receiver::Matched), ber(Receiver::Boxcar));
        println!(
            "  {ebn0_db:8.0}  {:.2e}  {m:13.2e}  {b:.2e}",
            fdt_modulation::ber_antipodal(from_db(ebn0_db))
        );
    }
    println!("\nEye opening without noise (1 = fully open) against the sampling offset in samples (1/8 of a symbol):");
    println!("  roll-off   offset 0   1      2      3");
    for alpha in [1.0, 0.5, 0.35, 0.1] {
        let (y, a, d) = baseband_link(4000, alpha, 8, f64::INFINITY, Receiver::Matched, &mut rng);
        let row: Vec<String> = (0..4)
            .map(|o| format!("{:5.2}", eye_opening(&y, &a, 8, d, o)))
            .collect();
        println!("  {alpha:8.2}   {}", row.join("  "));
    }
    // `cargo run -p fdt-lab-ber-awgn -- --svg docs/content/corso/img` redraws the eye diagrams of section 5.3.
    let args: Vec<String> = std::env::args().collect();
    if let Some(dir) = args.iter().position(|a| a == "--svg").and_then(|i| args.get(i + 1)) {
        for (name, alpha, ebn0, title) in [
            ("eye-035", 0.35, f64::INFINITY, "α = 0.35, no noise"),
            ("eye-010", 0.1, f64::INFINITY, "α = 0.1, no noise"),
            ("eye-035-10db", 0.35, 10.0, "α = 0.35, Eb/N0 = 10 dB"),
        ] {
            let (y, _, d) = baseband_link(400, alpha, 8, ebn0, Receiver::Matched, &mut rng);
            let path = format!("{dir}/{name}.svg");
            std::fs::write(&path, eye_svg(&y, 8, d, 300, title)).expect("write the SVG");
            println!("  wrote {path}");
        }
    }
    // --8<-- [end:chain]

    // --8<-- [start:psd]
    use fdt_signals::{occupied_bandwidth, psd_welch};
    println!("\nMeasured spectra (Welch, 1 symbol/s): bandwidth holding 90% and 99% of the power");
    let symbols: Vec<f64> = (0..20_000)
        .map(|_| if rng.bernoulli(0.5) { 1.0 } else { -1.0 })
        .collect();
    // Rectangular pulses spread far: 128 samples per symbol, so that the spectrum up to 64 Hz is not aliased.
    let nrz: Vec<f64> = symbols.iter().flat_map(|&s| [s; 128]).collect();
    // The transmitted waveform: the same symbols, one impulse every 8 samples, through one RRC.
    let mut up = vec![0.0; symbols.len() * 8];
    symbols.iter().enumerate().for_each(|(k, &s)| up[k * 8] = s);
    let rrc = fdt_modulation::eye::fir(&up, &fdt_modulation::eye::rrc_taps(0.35, 8, 8));
    for (label, x, dt) in [
        ("rectangular pulses (NRZ)", &nrz, 1.0 / 128.0),
        ("root raised cosine 0.35", &rrc, 1.0 / 8.0),
    ] {
        let psd = psd_welch(x, dt, 4096);
        println!(
            "  {label:25} 90%: {:.2} Hz   99%: {:.2} Hz",
            occupied_bandwidth(&psd, 0.90, 0.0),
            occupied_bandwidth(&psd, 0.99, 0.0)
        );
    }
    println!("  (Nyquist minimum 0.50 Hz; raised cosine 0.35 ends at (1 + 0.35)/2 = 0.675 Hz)");
    let dt = 1e-4;
    let tone: Vec<f64> = (0..200_000).map(|n| (2.0 * PI * 100.0 * n as f64 * dt).sin()).collect();
    for beta in [1.0, 5.0] {
        let s = fm(&tone, beta * 100.0, 2000.0, dt);
        let psd = psd_welch(&s, dt, 8192);
        println!(
            "  FM, 100 Hz tone, β = {beta}: 98% of the power in {:.0} Hz, Carson {:.0} Hz",
            occupied_bandwidth(&psd, 0.98, 2000.0),
            fdt_modulation::carson_bandwidth(beta * 100.0, 100.0)
        );
    }
    // --8<-- [end:psd]

    // --8<-- [start:ssb]
    let speech: Vec<f64> = (0..1 << 15)
        .map(|n| (2.0 * PI * 300.0 * n as f64 * dt).sin() + 0.5 * (2.0 * PI * 700.0 * n as f64 * dt).sin())
        .collect();
    for (label, s) in [
        ("DSB-SC", dsb_sc(&speech, 2000.0, dt)),
        ("SSB, upper sideband", fdt_modulation::ssb(&speech, 2000.0, dt, true)),
    ] {
        let psd = psd_welch(&s, dt, 8192);
        let band: Vec<f64> = psd
            .iter()
            .filter(|p| p.1 > 1e-3 * psd.iter().map(|q| q.1).fold(0.0, f64::max))
            .map(|p| p.0)
            .collect();
        println!(
            "  {label:20} 300 + 700 Hz on a 2 kHz carrier: occupies {:.0} to {:.0} Hz",
            band.first().unwrap(),
            band.last().unwrap()
        );
    }
    // --8<-- [end:ssb]
}
