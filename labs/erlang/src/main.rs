//! Lab 6.1 / 6.3 — traffic engineering: Erlang B dimensioning, the economy of scale of large trunk groups,
//! overflow traffic, Engset vs Erlang, Erlang C, Erlang B for a real number of circuits, and the busy hour.

use fdt_queueing::*;

fn main() {
    // --8<-- [start:table]
    println!("Circuits needed and efficiency at 1% blocking:");
    println!("  A (Erl)  circuits  carried/circuit");
    for a in [1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0] {
        let n = circuits_for(a, 0.01);
        let (_, _, eff) = carried_lost_efficiency(a, n);
        println!("  {a:7.0}  {n:8}  {eff:8.3}");
    }
    // --8<-- [end:table]
    println!("Large groups are more efficient: statistical multiplexing of many sources.");

    println!("\nOne 20-circuit group or two 10-circuit groups for 2 x 5 Erl?");
    println!("  one group:  B = {:.4}", erlang_b(10.0, 20));
    println!("  two groups: B = {:.4}", erlang_b(5.0, 10));

    let (m, v) = overflow_moments(10.0, 10);
    println!(
        "\nOverflow of 10 Erl from 10 circuits: mean {m:.3}, variance {v:.3}, peakedness {:.3} (> 1: bursty)",
        v / m
    );

    println!("\nFinite sources, 3 circuits, total offered while idle 2 Erl:");
    println!(
        "  sources  Engset call congestion   (Erlang B: {:.4})",
        erlang_b(2.0, 3)
    );
    for k in [4u64, 6, 10, 30, 100, 1000] {
        println!("  {k:7}  {:.4}", engset_call_congestion(k, 3, 2.0 / k as f64));
    }

    println!("\nErlang C, 4 Erl on c servers: probability of waiting");
    for c in 5..=9 {
        println!("  c={c}  {:.4}", erlang_c(4.0, c));
    }

    // --8<-- [start:ert]
    println!("\nOverflow of 10 Erl from 10 circuits offered to a second group: blocking of the overflow traffic");
    println!("  extra circuits   simulation   equivalent random   Poisson assumption");
    let (m, v) = overflow_moments(10.0, 10);
    let mut rng = fdt_math::Rng::new(42);
    for n2 in [2, 4, 6, 8] {
        let (_, lost) = simulate_overflow(10.0, 10, n2 as usize, 300_000, &mut rng);
        println!(
            "  {n2:14}   {lost:10.3}   {:17.3}   {:18.3}",
            overflow_blocking(m, v, n2),
            erlang_b(m, n2)
        );
    }
    let (a_eq, n_eq) = equivalent_random(m, v);
    println!("  (equivalent random: A* = {a_eq:.2} Erl on N* = {n_eq:.2} circuits)");
    // --8<-- [end:ert]

    println!(
        "\nInsensitivity: 8 Erl on 10 circuits, Erlang B = {:.4}",
        erlang_b(8.0, 10)
    );
    println!(
        "  exponential holding {:.4}, constant {:.4}, 0.2 or 1.8 with equal probability {:.4}",
        simulate_loss(8.0, 10, 300_000, &mut rng),
        simulate_loss_with(8.0, 10, 300_000, &mut rng, |_| 1.0),
        simulate_loss_with(8.0, 10, 300_000, &mut rng, |r| if r.bernoulli(0.5) { 0.2 } else { 1.8 })
    );

    // --8<-- [start:continuous]
    println!("\nErlang B with a non-integer number of circuits (A = 5 Erl): exact against linear interpolation");
    for n in [7.0, 7.25, 7.5, 7.75, 8.0] {
        let lo = erlang_b(5.0, 7);
        let hi = erlang_b(5.0, 8);
        println!(
            "  N = {n:4.2}: exact {:.5}, interpolated {:.5}",
            erlang_b_real(5.0, n),
            lo + (n - 7.0) * (hi - lo)
        );
    }
    // --8<-- [end:continuous]

    // --8<-- [start:busyhour]
    // Five working days measured every 15 minutes: a night floor, a morning and an afternoon peak, and day-to-day
    // variation (each day's peaks shift by up to half an hour and change in height).
    println!("\nBusy hour from five days of 15-minute measurements:");
    let days: Vec<Vec<f64>> = (0..5)
        .map(|_| {
            let (shift, scale) = (rng.uniform() - 0.5, 0.85 + 0.3 * rng.uniform());
            (0..96)
                .map(|q| {
                    let h = q as f64 / 4.0 + shift;
                    let peak = |c: f64, w: f64, a: f64| a * (-((h - c) / w).powi(2)).exp();
                    let mean = 2.0 + scale * (peak(10.5, 1.5, 40.0) + peak(17.0, 1.2, 33.0));
                    mean * (1.0 + 0.1 * rng.normal())
                })
                .collect()
        })
        .collect();
    let clock = |q: usize| format!("{:02}:{:02}", q / 4, 15 * (q % 4));
    for (d, day) in days.iter().enumerate() {
        let (q, a) = busy_hour(day);
        let mean = day.iter().sum::<f64>() / 96.0;
        println!(
            "  day {}: busy hour {} with {a:5.1} Erl (daily mean {mean:4.1} Erl)",
            d + 1,
            clock(q)
        );
    }
    let mean_of_peaks = days.iter().map(|d| busy_hour(d).1).sum::<f64>() / 5.0;
    let (q, tcbh) = time_consistent_busy_hour(&days);
    let daily_mean = days.iter().flatten().sum::<f64>() / (5.0 * 96.0);
    println!(
        "  time-consistent busy hour {} with {tcbh:.1} Erl; mean of the daily peaks {mean_of_peaks:.1} Erl",
        clock(q)
    );
    println!(
        "  circuits for 1% blocking: on the daily mean {}, on the busy hour {}, on the mean of the peaks {}",
        circuits_for(daily_mean, 0.01),
        circuits_for(tcbh, 0.01),
        circuits_for(mean_of_peaks, 0.01)
    );
    println!(
        "  dimensioned on the daily mean, the busy hour would see {:.1}% blocking",
        100.0 * erlang_b(tcbh, circuits_for(daily_mean, 0.01))
    );
    // --8<-- [end:busyhour]
}
