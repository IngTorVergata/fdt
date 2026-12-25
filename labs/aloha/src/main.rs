//! Lab 1.3 / 2.1 — random access: ALOHA and slotted ALOHA (theory against Monte Carlo), CSMA (formulas against an
//! event simulation, p-persistent), CSMA/CD limits, synchronous and asynchronous CDMA.

use fdt_mac::*;
use fdt_math::Rng;

fn main() {
    let mut rng = Rng::new(42);
    // --8<-- [start:table]
    println!("    G   pure theory  pure sim   slotted theory  slotted sim   CSMA a=0.01  CSMA a=0.1");
    for g in [0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0] {
        println!(
            "{g:5.2}   {:9.4}  {:9.4}   {:12.4}  {:11.4}   {:10.4}  {:10.4}",
            pure_aloha(g),
            simulate_pure_aloha(g, 200_000, &mut rng),
            slotted_aloha(g),
            simulate_slotted_aloha(g, 200_000, &mut rng),
            csma_nonpersistent(g, 0.01),
            csma_nonpersistent(g, 0.1),
        );
    }
    // --8<-- [end:table]
    println!(
        "\nMaxima: pure 1/(2e) = {:.4} at G = 0.5, slotted 1/e = {:.4} at G = 1",
        pure_aloha(0.5),
        slotted_aloha(1.0)
    );

    println!("\nCSMA/CD with a 512-bit minimum frame, signal at 2e8 m/s:");
    for rate in [10e6, 100e6, 1e9] {
        println!(
            "  {:>5} Mb/s  max diameter {:8.1} m",
            rate / 1e6,
            max_diameter_m(rate, 512.0, 2e8)
        );
    }
    println!(
        "  (Gigabit Ethernet extends the slot to 4096 bits: {:.0} m)",
        max_diameter_m(1e9, 4096.0, 2e8)
    );
    println!(
        "  efficiency 1/(1+5a): a=0.01 -> {:.3}, a=0.1 -> {:.3}",
        csma_cd_efficiency(0.01),
        csma_cd_efficiency(0.1)
    );
    println!(
        "\nGSM: {} channels in 25 MHz (124 carriers x 8 slots)",
        hybrid_channels(25e6, 200e3, 1, 8)
    );

    // --8<-- [start:cdma]
    let w = walsh_codes(4);
    let (a, b) = ([1, -1, -1], [1, 1, -1]);
    let chips = cdma_channel(&[(&a, &w[1]), (&b, &w[2])]);
    println!("\nCDMA, Walsh codes of 4 chips: A uses {:?}, B uses {:?}", w[1], w[2]);
    println!("  A sends {a:?}, B sends {b:?}; the channel carries the sum {chips:?}");
    println!("  despread with A's code:       {:?}", cdma_despread(&chips, &w[1]));
    println!("  despread with B's code:       {:?}", cdma_despread(&chips, &w[2]));
    println!("  despread with an unused code: {:?}", cdma_despread(&chips, &w[3]));
    // --8<-- [end:cdma]

    println!("\nCSMA, a = 0.01: non-persistent against 1-persistent");
    println!("    G   non-persistent  1-persistent");
    for g in [0.5, 1.0, 2.0, 5.0, 10.0] {
        println!(
            "{g:5.1}   {:13.4}  {:12.4}",
            csma_nonpersistent(g, 0.01),
            csma_1_persistent(g, 0.01)
        );
    }

    // --8<-- [start:backlog]
    println!("\nSlotted ALOHA with 50 stations and real retransmissions (new frames 0.005 per idle station per slot):");
    println!("  q_retry  throughput  mean backlog");
    for qr in [0.01, 0.02, 0.05, 0.1, 0.2, 0.3] {
        let s = simulate_aloha_backlog(50, 0.005, qr, 200_000, &mut rng);
        println!("  {qr:7.2}  {:10.3}  {:12.1}", s.throughput, s.mean_backlog);
    }
    // --8<-- [end:backlog]

    println!("\nCSMA/CD, 20 saturated stations, binary exponential backoff (simulation) against 1/(1+5a):");
    println!("      a   simulated  1/(1+5a)");
    for a in [0.005, 0.01, 0.05, 0.1, 0.2] {
        println!(
            "  {a:5.3}   {:9.3}  {:8.3}",
            simulate_csma_cd(20, a, 50_000, &mut rng),
            csma_cd_efficiency(a)
        );
    }

    // --8<-- [start:capture]
    println!("\nCSMA/CD capture effect, 20 saturated stations:");
    println!("      a   efficiency  frames in a row  Jain index (whole run)");
    for a in [0.005, 0.05, 0.1, 0.2] {
        let s = simulate_csma_cd_detailed(20, a, 50_000, &mut rng);
        println!(
            "  {a:5.3}   {:10.3}  {:15.1}  {:22.3}",
            s.efficiency,
            s.mean_run,
            jain_index(&s.share)
        );
    }
    // --8<-- [end:capture]

    // --8<-- [start:csmasim]
    println!("\nCSMA with explicit propagation delay a = 0.05: event simulation against Kleinrock-Tobagi");
    println!("    G   non-pers. sim  formula   1-pers. sim  formula");
    for g in [0.5, 1.0, 2.0, 5.0, 10.0] {
        println!(
            "{g:5.1}   {:13.4}  {:7.4}   {:11.4}  {:7.4}",
            simulate_csma(g, 0.05, false, 300_000, &mut rng),
            csma_nonpersistent(g, 0.05),
            simulate_csma(g, 0.05, true, 300_000, &mut rng),
            csma_1_persistent(g, 0.05)
        );
    }
    // --8<-- [end:csmasim]

    // --8<-- [start:ppersistent]
    println!("\nSlotted p-persistent CSMA, a = 0.01 (Markov chain; Monte Carlo at G = 1 in brackets)");
    println!("    G     p=1     p=0.5    p=0.1    p=0.03   p=0.01");
    for g in [0.5, 1.0, 2.0, 5.0, 10.0, 50.0] {
        let row: Vec<String> = [1.0, 0.5, 0.1, 0.03, 0.01]
            .iter()
            .map(|&p| format!("{:7.4}", csma_p_persistent(g, 0.01, p)))
            .collect();
        println!("{g:5.1}  {}", row.join("  "));
    }
    let mc: Vec<String> = [1.0, 0.5, 0.1, 0.03, 0.01]
        .iter()
        .map(|&p| format!("{:7.4}", simulate_csma_p_persistent(1.0, 0.01, p, 100_000.0, &mut rng)))
        .collect();
    println!("  (1)  {}", mc.join("  "));
    // --8<-- [end:ppersistent]

    // --8<-- [start:async]
    let gold = gold_codes(0b100101, 0b111101);
    let walsh = walsh_codes(32);
    let user = |code, delay, amplitude| CdmaUser { code, delay, amplitude };
    let ebn0 = fdt_math::from_db(8.0);
    let sigma = (31.0 / (2.0 * ebn0)).sqrt();
    println!(
        "\nAsynchronous CDMA, 31-chip Gold codes, Eb/N0 = 8 dB (single user: {:.1e})",
        fdt_math::q((2.0 * ebn0).sqrt())
    );
    println!(
        "  Walsh 3 and Walsh 2, no noise: aligned BER {:?}, one chip apart {:?}",
        simulate_cdma(
            &[user(&walsh[3], 0, 1.0), user(&walsh[2], 0, 1.0)],
            0.0,
            20_000,
            &mut rng
        )[0],
        simulate_cdma(
            &[user(&walsh[3], 0, 1.0), user(&walsh[2], 1, 1.0)],
            0.0,
            20_000,
            &mut rng
        )[0]
    );
    println!("  users  BER (simulated)  Gaussian approximation");
    for k in [1, 2, 4, 8, 12] {
        let users: Vec<_> = (0..k).map(|i| user(&gold[i], (5 * i + 1) % 31, 1.0)).collect();
        let ber = simulate_cdma(&users, sigma, 50_000, &mut rng);
        println!(
            "  {k:5}  {:15.2e}  {:22.2e}",
            ber.iter().sum::<f64>() / k as f64,
            cdma_ber_gaussian(k as u32, 31, ebn0)
        );
    }
    println!("  near-far, one interferer received 20 dB stronger:");
    for (label, amp) in [("no power control", 10.0), ("power control", 1.0)] {
        let ber = simulate_cdma(
            &[user(&gold[0], 0, 1.0), user(&gold[1], 7, amp)],
            sigma,
            50_000,
            &mut rng,
        );
        println!("    {label:17} weak user BER {:.2e}", ber[0]);
    }
    // --8<-- [end:async]
}
