//! Lab 6.2 / 6.3 — queues by simulation: M/M/1 against the formulas and Little's law, the multiplexing gain of a
//! shared queue, a Markov chain simulated and solved, its embedded jump chain, the residual-life paradox, priorities
//! and processor sharing, and a Jackson network.

use fdt_markov::{simulate_residual_life, Ctmc, Dtmc};
use fdt_math::Rng;
use fdt_queueing::{mg1_wait, simulate_queue, simulate_queue_with, Mm1, Mm1k, Mmc};

fn main() {
    let mut rng = Rng::new(42);
    // --8<-- [start:mm1]
    println!("M/M/1, mu = 1:");
    println!("  rho   W theory  W sim     L sim    lambda*W sim (Little)");
    for rho in [0.1, 0.3, 0.5, 0.7, 0.8, 0.9, 0.95] {
        let q = Mm1 { lambda: rho, mu: 1.0 };
        let s = simulate_queue(rho, 1.0, 1, 500_000, &mut rng);
        println!(
            "  {rho:4.2}  {:8.3}  {:8.3}  {:7.3}  {:7.3}",
            q.w(),
            s.mean_system_time,
            s.mean_in_system,
            s.lambda * s.mean_system_time
        );
    }
    // --8<-- [end:mm1]

    // --8<-- [start:gain]
    println!("\nMultiplexing gain, 4 servers' worth of capacity, total load 3.2 (rho = 0.8):");
    let separate = Mm1 { lambda: 0.8, mu: 1.0 }.w();
    let shared = Mmc {
        lambda: 3.2,
        mu: 1.0,
        c: 4,
    }
    .w();
    let fast = Mm1 { lambda: 3.2, mu: 4.0 }.w();
    println!("  4 x M/M/1 (separate queues)  W = {separate:.3}");
    println!("  M/M/4 (one shared queue)     W = {shared:.3}");
    println!("  M/M/1 with a 4x faster server W = {fast:.3}");
    // --8<-- [end:gain]

    let chain = Ctmc::from_rates(vec![vec![0.0, 2.0, 1.0], vec![1.0, 0.0, 1.0], vec![2.0, 2.0, 0.0]]);
    println!("\nThree-state chain: stationary {:.4?}", chain.stationary());
    println!(
        "                   simulated  {:.4?}",
        chain.simulate(0, 100_000.0, &mut rng)
    );
    println!(
        "                   p(t=0.5) from state 0 {:.4?}",
        chain.transient(&[1.0, 0.0, 0.0], 0.5)
    );

    println!("\nBuses every 10 minutes on average; a passenger arrives at a random time and waits:");
    let (_, w, seen) = simulate_residual_life(|r| r.exponential(0.1), 200_000, &mut rng);
    println!("  exponential gaps: waits {w:.2} min, and the gap it falls in lasts {seen:.2} min on average");
    let (_, w, _) = simulate_residual_life(|_| 10.0, 200_000, &mut rng);
    println!("  regular gaps:     waits {w:.2} min");

    // --8<-- [start:mm1k]
    println!("\nM/M/1/K, ρ = 0.8: loss and delay against the buffer size");
    println!("    K   loss      W (accepted)");
    for k in [1, 2, 5, 10, 20, 50] {
        let q = Mm1k {
            lambda: 0.8,
            mu: 1.0,
            k,
        };
        println!("  {k:3}   {:7.4}   {:6.3}", q.loss(), q.w());
    }
    println!("  (M/M/1: no loss, W = 5.000)");
    // --8<-- [end:mm1k]

    // --8<-- [start:md1]
    println!("\nM/G/1 at ρ = 0.8, μ = 1: Pollaczek–Khinchine against simulation, mean wait in queue");
    for (name, second, service) in [
        ("exponential (M/M/1)", 2.0, 0usize),
        ("constant (M/D/1)", 1.0, 1),
        ("two values, 0.2 or 1.8", 0.5 * 0.04 + 0.5 * 3.24, 2),
    ] {
        let sim = simulate_queue_with(0.8, 1, 400_000, &mut rng, |r| match service {
            0 => r.exponential(1.0),
            1 => 1.0,
            _ => {
                if r.bernoulli(0.5) {
                    0.2
                } else {
                    1.8
                }
            }
        });
        println!(
            "  {name:24} P-K {:6.3}   simulated {:6.3}",
            mg1_wait(0.8, 1.0, second),
            sim.mean_wait
        );
    }
    // --8<-- [end:md1]

    // --8<-- [start:dtmc]
    let weather = Dtmc::new(vec![vec![0.9, 0.1], vec![0.5, 0.5]]);
    println!(
        "\nDiscrete-time chain (sunny/rainy): stationary {:.4?}, after 3 days from rain {:.4?}",
        weather.stationary(),
        weather.after(&[0.0, 1.0], 3)
    );
    let machines = Ctmc::from_rates(vec![vec![0.0, 2.0, 0.0], vec![10.0, 0.0, 1.0], vec![0.0, 0.0, 0.0]]);
    println!(
        "Two machines failing at rate 1 each, one repairman at rate 10: mean time to both down {:.2}",
        machines.mean_time_to(&[2])[0]
    );
    // --8<-- [end:dtmc]

    // --8<-- [start:embedded]
    let chain = Ctmc::from_rates(vec![vec![0.0, 2.0, 1.0], vec![1.0, 0.0, 1.0], vec![2.0, 2.0, 0.0]]);
    let jumps = chain.embedded();
    println!("\nThe embedded jump chain of a 3-state CTMC (rates out of the states: 3, 2, 4):");
    for (i, row) in jumps.p.iter().enumerate() {
        println!(
            "  from {i}: {:?}",
            row.iter().map(|p| format!("{p:.3}")).collect::<Vec<_>>()
        );
    }
    println!(
        "  share of the jumps {:?}, share of the time {:?}",
        jumps.stationary().iter().map(|p| format!("{p:.3}")).collect::<Vec<_>>(),
        chain
            .stationary_from_embedded()
            .iter()
            .map(|p| format!("{p:.3}"))
            .collect::<Vec<_>>()
    );
    // --8<-- [end:embedded]

    // --8<-- [start:discipline]
    use fdt_queueing::discipline::*;
    let exp1 = |r: &mut Rng| r.exponential(1.0);
    let classes = [
        Class {
            lambda: 0.4,
            service: &exp1,
        },
        Class {
            lambda: 0.4,
            service: &exp1,
        },
    ];
    let params = [(0.4, 1.0, 2.0), (0.4, 1.0, 2.0)];
    let w = priority_wait(&params);
    let p = preemptive_sojourn(&params);
    println!("\nTwo classes at 0.4 Erlang each, exponential service of mean 1 (ρ = 0.8): mean time in system");
    println!("  discipline              class 1 (sim, formula)   class 2 (sim, formula)");
    for (label, d, formula) in [
        ("FIFO", Discipline::Fifo, [5.0, 5.0]),
        ("priority", Discipline::NonPreemptivePriority, [w[0] + 1.0, w[1] + 1.0]),
        ("preemptive priority", Discipline::PreemptivePriority, [p[0], p[1]]),
        ("processor sharing", Discipline::ProcessorSharing, [5.0, 5.0]),
    ] {
        let (t, _) = simulate_discipline(&classes, d, 300_000, &mut rng);
        println!(
            "  {label:20}    {:6.2}  {:6.2}           {:6.2}  {:6.2}",
            t[0], formula[0], t[1], formula[1]
        );
    }
    let two = |r: &mut Rng| if r.bernoulli(0.9) { 0.1 } else { 9.1 };
    let one = [Class {
        lambda: 0.5,
        service: &two,
    }];
    println!("\nOne class, service 0.1 (90%) or 9.1 (10%), ρ = 0.5: FIFO against processor sharing");
    for d in [Discipline::Fifo, Discipline::ProcessorSharing] {
        let (t, jobs) = simulate_discipline(&one, d, 300_000, &mut rng);
        let mean_of = |long: bool| {
            let v: Vec<f64> = jobs.iter().filter(|j| (j.0 > 1.0) == long).map(|j| j.1).collect();
            v.iter().sum::<f64>() / v.len() as f64
        };
        println!(
            "  {d:?}: mean {:.2}, short jobs {:.2}, long jobs {:.2}",
            t[0],
            mean_of(false),
            mean_of(true)
        );
    }
    // --8<-- [end:discipline]

    // --8<-- [start:jackson]
    use fdt_queueing::jackson::{jackson, simulate_jackson, traffic_equations};
    let routing = vec![vec![0.0, 0.6], vec![1.0, 0.0]];
    let (gamma, mu) = ([0.2, 0.0], [1.0, 0.5]);
    let lambda = traffic_equations(&gamma, &routing);
    let (l, t) = jackson(&gamma, &routing, &mu);
    let (sim_l, sim_t) = simulate_jackson(&gamma, &routing, &mu, 400_000.0, &mut rng);
    println!(
        "\nJackson network: CPU (μ = 1) and disk (μ = 0.5); 0.2 jobs/s arrive, 60% of the CPU bursts go to the disk"
    );
    println!(
        "  arrival rates λ = {:?}",
        lambda.iter().map(|x| format!("{x:.2}")).collect::<Vec<_>>()
    );
    println!(
        "  mean jobs at CPU {:.3} (sim {:.3}), at disk {:.3} (sim {:.3})",
        l[0], sim_l[0], l[1], sim_l[1]
    );
    println!("  mean time in the system {t:.3} s (sim {sim_t:.3} s)");
    // --8<-- [end:jackson]
}
