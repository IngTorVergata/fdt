//! Lab 4.1 / 4.2 / 6.1 — planning a cellular system: link budget and Hata range, shadowing margin, cell coverage,
//! cluster size from the SIR, channels per cell and the traffic they carry; Rayleigh and Rice fading, fade rate and
//! duration, diversity; the hexagonal grid, Schwartz–Yeh, dynamic channel assignment and handover.

use fdt_cellular::{min_cluster, simulate_sir_outage, sir_db, sir_outage, worst_case_sir_db, Antenna};
use fdt_propagation::*;
use fdt_queueing::traffic_for;

fn main() {
    // --8<-- [start:budget]
    // 900 MHz, 43 dBm BTS, 15 dBi antenna, mobile -102 dBm sensitivity, 0 dBi, sigma 8 dB, 90% at the edge.
    let sigma = 8.0;
    let margin = fade_margin_db(0.1, sigma);
    let lmax = max_path_loss_db(43.0, 15.0, 0.0, -102.0, margin);
    let r = hata_range_km(Area::MediumCity, 900.0, 30.0, 1.5, lmax);
    println!("Link budget: fade margin {margin:.2} dB (sigma {sigma} dB, 10% edge outage), max path loss {lmax:.1} dB");
    for area in [Area::LargeCity, Area::MediumCity, Area::Suburban, Area::Open] {
        println!(
            "  Hata {area:?}: cell radius {:.2} km",
            hata_range_km(area, 900.0, 30.0, 1.5, lmax)
        );
    }
    println!(
        "  without the margin the medium-city radius would be {:.2} km",
        hata_range_km(Area::MediumCity, 900.0, 30.0, 1.5, lmax + margin)
    );
    println!(
        "  area coverage (Jakes, n = 3.5): {:.1}%",
        100.0 * cell_area_coverage(margin, sigma, 3.5)
    );
    // --8<-- [end:budget]

    // --8<-- [start:reuse]
    let channels = 395; // e.g. 2 x 9.9 MHz in 25 kHz channels, minus control
    let r_km = r;
    println!("\nReuse with SIR >= 18 dB, gamma = 4, {channels} channels, cell radius {r_km:.2} km:");
    println!("  antenna      N   SIR approx  SIR worst   ch/sector  A at 2% per cell");
    for antenna in [Antenna::Omni, Antenna::Sector120, Antenna::Sector60] {
        let n = min_cluster(18.0, 4.0, antenna);
        let sectors = match antenna {
            Antenna::Omni => 1,
            Antenna::Sector120 => 3,
            Antenna::Sector60 => 6,
        };
        let (i, j) = fdt_cellular::cluster_sizes(n)
            .into_iter()
            .find(|c| c.0 == n)
            .map(|c| (c.1, c.2))
            .unwrap();
        let per_sector = channels / n / sectors;
        let erlang = sectors as f64 * traffic_for(per_sector, 0.02);
        println!(
            "  {:10} {n:3}   {:8.2}   {:8.2}   {per_sector:9}  {erlang:8.1} E",
            format!("{antenna:?}"),
            sir_db(n, 4.0, antenna),
            worst_case_sir_db(i, j, 4.0, antenna)
        );
    }
    // --8<-- [end:reuse]
    println!(
        "Sectoring allows a tighter reuse, but splits the channels of a cell into smaller groups (trunking loss)."
    );

    println!(
        "\nCOST-231 Hata at 1800 MHz (h_b = 30 m, h_m = 1.5 m), 1 km: {:.1} dB (medium city), {:.1} dB (metropolitan)",
        cost231_loss_db(1800.0, 30.0, 1.5, 1.0, false),
        cost231_loss_db(1800.0, 30.0, 1.5, 1.0, true)
    );

    // --8<-- [start:sir_outage]
    let mut rng = fdt_math::Rng::new(42);
    println!("\nSIR below 18 dB at the cell edge, γ = 4, with lognormal shadowing (Fenton–Wilkinson / Monte Carlo):");
    println!("  antenna      N          σ = 0 dB          σ = 6 dB          σ = 8 dB");
    for (antenna, n) in [
        (Antenna::Omni, 7),
        (Antenna::Omni, 12),
        (Antenna::Sector120, 7),
        (Antenna::Sector60, 7),
    ] {
        print!("  {:10} {n:3}", format!("{antenna:?}"));
        for sigma in [0.01, 6.0, 8.0] {
            let fw = sir_outage(n, 4.0, sigma, 18.0, antenna);
            let mc = simulate_sir_outage(n, 4.0, sigma, 18.0, antenna, 100_000, &mut rng);
            print!("   {:5.1}% / {:5.1}%", 100.0 * fw, 100.0 * mc);
        }
        println!();
    }
    // --8<-- [end:sir_outage]

    println!(
        "\nArea coverage, σ = 8 dB, n = 3.5, 10.25 dB of margin at the edge: Jakes {:.3}, Monte Carlo {:.3}",
        cell_area_coverage(10.25, 8.0, 3.5),
        simulate_area_coverage(10.25, 8.0, 3.5, 200_000, &mut rng)
    );

    // --8<-- [start:fading]
    let h = rayleigh_fading(100_000, 1e-4, 50.0, 32, &mut rng);
    let mean = h.iter().map(|x| x.norm_sqr()).sum::<f64>() / h.len() as f64;
    println!("\nRayleigh fading, Doppler 50 Hz (a pedestrian at 900 MHz runs ~5 Hz, a car ~60 Hz), 10 s:");
    for depth_db in [10.0, 20.0, 30.0] {
        let below = h
            .iter()
            .filter(|x| x.norm_sqr() / mean < fdt_math::from_db(-depth_db))
            .count() as f64
            / h.len() as f64;
        println!(
            "  time more than {depth_db:2.0} dB below the mean: {:6.3}%  (theory {:6.3}%)",
            100.0 * below,
            100.0 * rayleigh_outage(depth_db)
        );
    }
    // --8<-- [end:fading]

    // --8<-- [start:rice]
    println!("\nRice fading: outage with a 10 dB margin against K (power of the direct ray / scattered power):");
    for k in [0.0, 1.0, 3.0, 10.0, 30.0] {
        let below: usize = (0..20)
            .map(|_| {
                rice_fading(10_000, 1e-3, 50.0, k, 32, &mut rng)
                    .iter()
                    .filter(|x| x.norm_sqr() < 0.1)
                    .count()
            })
            .sum();
        println!(
            "  K = {k:2}: formula {:.4}, generator {:.4}",
            rice_outage(10.0, k),
            below as f64 / 200_000.0
        );
    }
    // --8<-- [end:rice]

    // --8<-- [start:lcr]
    println!("\nFades of a car at 900 MHz and 60 km/h (Doppler 50 Hz), threshold under the RMS level:");
    println!("  threshold  crossings/s (formula, measured)  mean fade ms (formula, measured)");
    let h = rayleigh_fading(1_000_000, 1e-5, 50.0, 64, &mut rng);
    for depth_db in [3.0, 10.0, 20.0] {
        let rho = fdt_math::from_db(-depth_db / 2.0); // amplitude ratio
        let (n, t) = measure_fades(&h, 1e-5, rho);
        println!(
            "  {:>6} dB  {:12.1}  {:8.1}  {:22.2}  {:8.2}",
            -depth_db,
            level_crossing_rate(rho, 50.0),
            n,
            1e3 * average_fade_duration(rho, 50.0),
            1e3 * t
        );
    }
    // --8<-- [end:lcr]

    // --8<-- [start:diversity]
    println!("\nDiversity against Rayleigh fading, outage with a 10 dB margin:");
    println!("  antennas   selection (formula, sim)   maximal ratio (formula, sim)");
    for l in [1, 2, 3, 4] {
        let (s, m) = (Combining::Selection, Combining::MaximalRatio);
        println!(
            "  {l:8}   {:.2e}  {:.2e}         {:.2e}  {:.2e}",
            diversity_outage(10.0, l, s),
            simulate_diversity(10.0, l, s, 400_000, &mut rng),
            diversity_outage(10.0, l, m),
            simulate_diversity(10.0, l, m, 400_000, &mut rng)
        );
    }
    // --8<-- [end:diversity]

    // --8<-- [start:schwartz_yeh]
    println!("\nSIR outage at 18 dB, γ = 4: Fenton–Wilkinson, Schwartz–Yeh, simulation");
    for (n, sigma, antenna) in [
        (7, 6.0, Antenna::Omni),
        (7, 8.0, Antenna::Sector120),
        (12, 8.0, Antenna::Omni),
    ] {
        println!(
            "  N = {n:2}, σ = {sigma} dB, {antenna:?}: {:.4}  {:.4}  {:.4}",
            sir_outage(n, 4.0, sigma, 18.0, antenna),
            fdt_cellular::sir_outage_schwartz_yeh(n, 4.0, sigma, 18.0, antenna),
            simulate_sir_outage(n, 4.0, sigma, 18.0, antenna, 400_000, &mut rng)
        );
    }
    // --8<-- [end:schwartz_yeh]

    // --8<-- [start:grid]
    use fdt_cellular::grid::{first_tier, reuse_pattern, reuse_svg};
    println!("\nCluster N = 7 (i = 2, j = 1): groups of the cells around the origin, and its first tier");
    let cells = reuse_pattern(2, 1, 1);
    println!(
        "  origin and its 6 neighbours: groups {:?}",
        cells.iter().map(|c| c.1 + 1).collect::<Vec<_>>()
    );
    println!(
        "  co-channel cells at distance D (axial coordinates): {:?}",
        first_tier(2, 1)
    );
    // `cargo run -p fdt-lab-cell-planning -- --svg docs/content/corso/img` redraws the figures of section 4.2.
    let args: Vec<String> = std::env::args().collect();
    if let Some(dir) = args.iter().position(|a| a == "--svg").and_then(|i| args.get(i + 1)) {
        for (i, j) in [(1, 1), (2, 1), (2, 2)] {
            let n = i * i + i * j + j * j;
            let path = format!("{dir}/reuse-{n}.svg");
            std::fs::write(&path, reuse_svg(i, j, 4)).expect("write the SVG");
            println!("  wrote {path}");
        }
    }
    // --8<-- [end:grid]

    // --8<-- [start:dca]
    use fdt_cellular::dca::simulate_assignment;
    println!("\nFixed against dynamic channel assignment: 49 cells, 70 channels, N = 7 (FCA: 10 per cell)");
    println!("  Erlang/cell   FCA       Erlang B(A, 10)   DCA");
    for load in [2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0] {
        println!(
            "  {load:11.1}   {:.4}    {:.4}            {:.4}",
            simulate_assignment(2, 1, 7, 70, load, false, 300_000, &mut rng),
            fdt_queueing::erlang_b(load, 10),
            simulate_assignment(2, 1, 7, 70, load, true, 300_000, &mut rng)
        );
    }
    // --8<-- [end:dca]

    // --8<-- [start:handover]
    use fdt_cellular::handover::simulate_handover;
    println!("\nHandover on a 2 km walk between two stations: γ = 3.5, σ = 8 dB, decorrelation 50 m");
    println!("  hysteresis  handovers/walk  first handover at  time below -110 dB");
    for h in [0.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 15.0] {
        let st = simulate_handover(2000.0, 5.0, 3.5, 8.0, 50.0, h, -110.0, 400, &mut rng);
        println!(
            "  {h:7.0} dB  {:14.2}  {:16.0}%  {:17.2}%",
            st.handovers,
            100.0 * st.first_at,
            100.0 * st.outage
        );
    }
    // --8<-- [end:handover]
}
