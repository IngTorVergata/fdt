//! Lab 2.3 — the 802.11 DCF: Bianchi's model against simulation, basic access vs RTS/CTS, the MAC overhead of
//! 802.11b, the performance anomaly, hidden terminals, A-MPDU aggregation and rate adaptation.

use fdt_math::Rng;
use fdt_wlan::dcf::{anomaly_per_station, bianchi_tau_p, bianchi_throughput, simulate_dcf, simulate_dcf_standard};
use fdt_wlan::Phy;

fn main() {
    let phy = Phy::bianchi_fhss();
    let payload = 8184.0;
    let mut rng = Rng::new(42);
    // --8<-- [start:table]
    println!("FHSS 1 Mb/s, W = 32, m = 5, payload 8184 bit (Bianchi, JSAC 2000)");
    println!("  n   tau model  tau sim   p model  p sim    S basic  S sim    S RTS/CTS");
    for n in [1, 2, 5, 10, 20, 30, 50] {
        let (tau, p) = bianchi_tau_p(n, phy.cw_min, phy.m);
        let sim = simulate_dcf(&phy, n as usize, payload, false, 200_000, &mut rng);
        println!(
            "{n:3}   {tau:8.4}  {:7.4}   {p:6.4}  {:6.4}   {:6.4}   {:6.4}   {:6.4}",
            sim.tau,
            sim.p,
            bianchi_throughput(&phy, n, payload, false),
            sim.throughput,
            bianchi_throughput(&phy, n, payload, true),
        );
    }
    // --8<-- [end:table]

    let b = Phy::dot11b();
    println!("\n802.11b at 11 Mb/s, one station, no collisions:");
    for bytes in [64.0, 256.0, 576.0, 1500.0, 2304.0] {
        let s = b.single_station_throughput(bytes * 8.0);
        println!("  {bytes:6} B payload  {s:5.2} Mb/s  ({:4.1}% of 11)", s / 11.0 * 100.0);
    }
    println!("\nPerformance anomaly, 4 stations, 1500 B frames:");
    for rates in [[11.0, 11.0, 11.0, 11.0], [11.0, 11.0, 11.0, 1.0], [1.0, 1.0, 1.0, 1.0]] {
        println!(
            "  rates {rates:?} -> {:.2} Mb/s each",
            anomaly_per_station(&b, 12_000.0, &rates)
        );
    }

    // --8<-- [start:standard]
    println!("\nThe standard DCF (counters frozen while busy, 7 retries) against the model, basic access:");
    println!("  n   S model  S standard  difference");
    for n in [5, 10, 20, 50] {
        let model = bianchi_throughput(&phy, n, payload, false);
        let std = simulate_dcf_standard(&phy, n as usize, payload, false, 7, 200_000, &mut rng).throughput;
        println!(
            "{n:3}   {model:7.4}  {std:10.4}  {:+9.1}%",
            100.0 * (std - model) / model
        );
    }
    // --8<-- [end:standard]

    let a = Phy::dot11a();
    println!("\n802.11a at 54 Mb/s, one station:");
    for bytes in [64.0, 576.0, 1500.0] {
        let s = a.single_station_throughput(bytes * 8.0);
        println!("  {bytes:6} B payload  {s:5.1} Mb/s  ({:4.1}% of 54)", s / 54.0 * 100.0);
    }

    // --8<-- [start:hidden]
    use fdt_wlan::hidden::{simulate_hidden, two_groups};
    let b = Phy::dot11b();
    println!("\nHidden terminals: two groups of 5 stations around an AP, 802.11b at 11 Mb/s, 1500 B (Mb/s):");
    println!("                 all hear each other   groups hidden");
    for (label, rts) in [("basic access", false), ("RTS/CTS", true)] {
        println!(
            "  {label:12}   {:19.3}   {:13.3}",
            simulate_hidden(&b, &two_groups(5, false), 12_000.0, rts, 1_000_000, &mut rng),
            simulate_hidden(&b, &two_groups(5, true), 12_000.0, rts, 1_000_000, &mut rng)
        );
    }
    // --8<-- [end:hidden]

    // --8<-- [start:ampdu]
    use fdt_wlan::dcf::bianchi_with_times;
    let n11 = Phy::dot11n();
    println!("\n802.11n at 300 Mb/s, 10 saturated stations, A-MPDU of k frames of 1500 B (Mb/s):");
    println!("    k   basic   RTS/CTS   one station");
    for k in [1, 2, 4, 8, 16, 32, 42] {
        let s = |n: u32, rts: bool| {
            let (ts, tc) = n11.ampdu_ts_tc(12_000.0, k, rts);
            bianchi_with_times(&n11, n, 12_000.0 * k as f64, ts, tc)
        };
        println!(
            "  {k:3}  {:6.1}  {:8.1}  {:12.1}",
            s(10, false),
            s(10, true),
            s(1, false)
        );
    }
    // --8<-- [end:ampdu]

    // --8<-- [start:rate]
    use fdt_wlan::rate::{simulate_rate_adaptation, Algorithm, RATES_11A};
    println!("\nRate adaptation, 802.11a, one station walking away (SNR from 30 to 0 dB in 10 s), 1500 B (Mb/s):");
    println!("  algorithm     steady   Rayleigh fading");
    let walk = |t: f64| 30.0 - 30.0 * t / 1e7;
    let mut algs: Vec<(String, Algorithm)> = (0..8)
        .map(|r| (format!("fixed {:>2}", RATES_11A[r].0), Algorithm::Fixed(r)))
        .collect();
    algs.extend([
        ("ARF".to_string(), Algorithm::Arf),
        ("Minstrel-like".to_string(), Algorithm::Minstrel),
        ("oracle".to_string(), Algorithm::Oracle),
    ]);
    for (label, alg) in algs {
        println!(
            "  {label:13}  {:6.2}   {:15.2}",
            simulate_rate_adaptation(&a, alg, walk, false, 1e7, 12_000.0, &mut rng),
            simulate_rate_adaptation(&a, alg, walk, true, 1e7, 12_000.0, &mut rng)
        );
    }
    // --8<-- [end:rate]
}
