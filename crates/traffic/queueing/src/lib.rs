//! Sections 6.1 and 6.3 — traffic engineering and queueing: Erlang B (pure loss, M/M/N/N) and its inverses for
//! dimensioning, carried/lost/overflow traffic, Erlang C (M/M/C with waiting), Engset (finite sources, M/M/C/C/K),
//! M/M/1, and an event-driven simulator that checks the formulas and Little's law.
//!
//! Traffic `A = λ/μ` is in Erlang: the mean number of busy servers it would keep busy if none were refused.

pub mod discipline;
pub mod jackson;

use fdt_math::{choose, Rng};

// --8<-- [start:erlangb]
/// Erlang B: probability that a call finds all `n` circuits busy when `a` Erlang are offered.
/// Stable recursion: `B(0) = 1`, `B(k) = a·B(k−1) / (k + a·B(k−1))`.
pub fn erlang_b(a: f64, n: u32) -> f64 {
    (1..=n).fold(1.0, |b, k| a * b / (k as f64 + a * b))
}

/// Fewest circuits that keep the blocking at or below `target`.
pub fn circuits_for(a: f64, target: f64) -> u32 {
    (0..).find(|&n| erlang_b(a, n) <= target).unwrap()
}

/// Most traffic that `n` circuits carry with blocking at most `target` (bisection; B grows with `a`).
pub fn traffic_for(n: u32, target: f64) -> f64 {
    let (mut lo, mut hi) = (0.0, n as f64 * 10.0 + 10.0);
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if erlang_b(mid, n) > target {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    lo
}
// --8<-- [end:erlangb]

// --8<-- [start:busyhour]
/// Offered traffic in Erlang from `calls` of mean holding time `mean_holding_s` in a period of `period_s`:
/// `A = calls·h / T`, the mean number of calls in progress.
pub fn offered_traffic(calls: f64, mean_holding_s: f64, period_s: f64) -> f64 {
    calls * mean_holding_s / period_s
}

/// Busy hour of one day measured every quarter of an hour (`quarters[i]` in Erlang): the four consecutive quarters
/// with the highest mean. Returns the first quarter and the busy-hour traffic.
pub fn busy_hour(quarters: &[f64]) -> (usize, f64) {
    quarters
        .windows(4)
        .map(|w| w.iter().sum::<f64>() / 4.0)
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(&b.1))
        .unwrap()
}

/// Time-consistent busy hour over several days: the hour (same clock time every day) whose traffic, averaged over
/// the days, is highest. Lower than the average of each day's own peak, which picks the luckiest hour of every day.
pub fn time_consistent_busy_hour(days: &[Vec<f64>]) -> (usize, f64) {
    let quarters = days[0].len();
    let mean: Vec<f64> = (0..quarters)
        .map(|q| days.iter().map(|d| d[q]).sum::<f64>() / days.len() as f64)
        .collect();
    busy_hour(&mean)
}
// --8<-- [end:busyhour]

/// Distribution of the busy circuits in a loss system: Poisson truncated at `n` (`P(n)` is the blocking).
pub fn busy_distribution(a: f64, n: u32) -> Vec<f64> {
    let mut p = vec![1.0];
    for k in 1..=n as usize {
        p.push(p[k - 1] * a / k as f64);
    }
    let total: f64 = p.iter().sum();
    p.iter().map(|x| x / total).collect()
}

/// Carried traffic `A_s = A(1 − B)`, lost traffic `A_p = A·B`, and the efficiency (mean occupancy of a circuit)
/// `A_s / n`.
pub fn carried_lost_efficiency(a: f64, n: u32) -> (f64, f64, f64) {
    let b = erlang_b(a, n);
    (a * (1.0 - b), a * b, a * (1.0 - b) / n as f64)
}

/// Mean and variance of the traffic that overflows `n` circuits (Riordan): `m = A·B`,
/// `v = m(1 − m + A/(n + 1 − A + m))`. Its peakedness `v/m > 1`: overflow traffic is burstier than Poisson.
pub fn overflow_moments(a: f64, n: u32) -> (f64, f64) {
    let m = a * erlang_b(a, n);
    (m, m * (1.0 - m + a / (n as f64 + 1.0 - a + m)))
}

// --8<-- [start:erlangc]
/// Erlang C: probability that an arrival has to wait in an M/M/C queue (`a < c`), from Erlang B:
/// `C = c·B / (c − a(1 − B))`.
pub fn erlang_c(a: f64, c: u32) -> f64 {
    assert!(a < c as f64, "unstable: offered traffic {a} ≥ {c} servers");
    let b = erlang_b(a, c);
    c as f64 * b / (c as f64 - a * (1.0 - b))
}
// --8<-- [end:erlangc]

/// Engset, time congestion: probability that all `c` servers are busy, with `k` sources each offering `beta`
/// Erlang while idle (`β = λ/μ` per idle source). M/M/C/C/K.
pub fn engset_time_congestion(k: u64, c: u64, beta: f64) -> f64 {
    let term = |i: u64| choose(k, i) * beta.powi(i as i32);
    term(c) / (0..=c).map(term).sum::<f64>()
}

/// Engset, call congestion: the blocking seen by an arriving request. A source that asks is not busy, so it sees the
/// other `k − 1`: the time congestion of a system with one source fewer.
pub fn engset_call_congestion(k: u64, c: u64, beta: f64) -> f64 {
    assert!(
        k > c,
        "Engset needs more sources ({k}) than servers ({c}), or nobody is ever blocked"
    );
    engset_time_congestion(k - 1, c, beta)
}

// --8<-- [start:mm1]
/// The M/M/1 queue: Poisson arrivals at `λ`, exponential service at `μ`, one server, infinite FIFO buffer.
#[derive(Clone, Copy, Debug)]
pub struct Mm1 {
    pub lambda: f64,
    pub mu: f64,
}

impl Mm1 {
    pub fn rho(&self) -> f64 {
        self.lambda / self.mu
    }
    /// `P(n in system) = (1 − ρ)ρⁿ`.
    pub fn p(&self, n: u32) -> f64 {
        (1.0 - self.rho()) * self.rho().powi(n as i32)
    }
    /// Mean number in the system `L = ρ/(1 − ρ)`.
    pub fn l(&self) -> f64 {
        self.rho() / (1.0 - self.rho())
    }
    /// Mean number waiting `L_q = ρ²/(1 − ρ)`.
    pub fn lq(&self) -> f64 {
        self.rho() * self.l()
    }
    /// Mean time in the system `W = 1/(μ − λ)` (Little: `L = λW`).
    pub fn w(&self) -> f64 {
        1.0 / (self.mu - self.lambda)
    }
    /// Mean wait before service `W_q = ρ/(μ − λ)`.
    pub fn wq(&self) -> f64 {
        self.rho() * self.w()
    }
}
// --8<-- [end:mm1]

/// The M/M/C queue: `c` servers of rate `μ` share one FIFO queue.
#[derive(Clone, Copy, Debug)]
pub struct Mmc {
    pub lambda: f64,
    pub mu: f64,
    pub c: u32,
}

impl Mmc {
    pub fn wq(&self) -> f64 {
        erlang_c(self.lambda / self.mu, self.c) / (self.c as f64 * self.mu - self.lambda)
    }
    pub fn w(&self) -> f64 {
        self.wq() + 1.0 / self.mu
    }
    pub fn l(&self) -> f64 {
        self.lambda * self.w()
    }
}

/// What [`simulate_queue`] measured.
#[derive(Clone, Copy, Debug)]
pub struct QueueStats {
    pub mean_wait: f64,
    pub mean_system_time: f64,
    /// Time average of the number in the system, measured independently of the times above.
    pub mean_in_system: f64,
    pub prob_wait: f64,
    /// Arrival rate actually generated (for Little's law).
    pub lambda: f64,
}

/// Event-driven M/M/C FIFO: `customers` arrivals, the first 10% discarded as warm-up.
pub fn simulate_queue(lambda: f64, mu: f64, c: usize, customers: usize, rng: &mut Rng) -> QueueStats {
    simulate_queue_with(lambda, c, customers, rng, |r| r.exponential(mu))
}

/// Event-driven M/G/C FIFO: Poisson arrivals, service times drawn by `service`.
pub fn simulate_queue_with(
    lambda: f64,
    c: usize,
    customers: usize,
    rng: &mut Rng,
    mut service: impl FnMut(&mut Rng) -> f64,
) -> QueueStats {
    let mut free_at = vec![0.0f64; c];
    let (mut t, mut events) = (0.0, Vec::with_capacity(2 * customers));
    let warm = customers / 10;
    let (mut wait, mut sys, mut waited, mut start) = (0.0, 0.0, 0usize, 0.0);
    for i in 0..customers {
        t += rng.exponential(lambda);
        // FIFO with c servers: the next customer takes the server that frees up first.
        let s = (0..c).min_by(|&a, &b| free_at[a].total_cmp(&free_at[b])).unwrap();
        let begin = free_at[s].max(t);
        let end = begin + service(rng);
        free_at[s] = end;
        if i == warm {
            start = t;
        }
        if i >= warm {
            wait += begin - t;
            sys += end - t;
            waited += (begin > t) as usize;
            events.push((t, 1.0));
            events.push((end, -1.0));
        }
    }
    // Integrate the number in the system over [start, last arrival].
    events.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (mut area, mut n, mut last) = (0.0, 0.0, start);
    for &(when, delta) in events.iter().take_while(|e| e.0 <= t) {
        area += n * (when - last);
        n += delta;
        last = when;
    }
    let m = (customers - warm) as f64;
    QueueStats {
        mean_wait: wait / m,
        mean_system_time: sys / m,
        mean_in_system: area / (t - start),
        prob_wait: waited as f64 / m,
        lambda: m / (t - start),
    }
}

/// Simulate a loss system (M/M/N/N): returns the fraction of blocked calls.
pub fn simulate_loss(a: f64, n: usize, calls: usize, rng: &mut Rng) -> f64 {
    simulate_loss_with(a, n, calls, rng, |r| r.exponential(1.0))
}

/// Simulate M/G/N/N: Poisson calls at rate `a`, holding times with **mean 1** drawn by `holding`.
pub fn simulate_loss_with(
    a: f64,
    n: usize,
    calls: usize,
    rng: &mut Rng,
    mut holding: impl FnMut(&mut Rng) -> f64,
) -> f64 {
    let mut busy_until: Vec<f64> = Vec::with_capacity(n);
    let (mut t, mut blocked) = (0.0, 0);
    for _ in 0..calls {
        t += rng.exponential(a); // unit mean holding time, so λ = A
        busy_until.retain(|&end| end > t);
        if busy_until.len() < n {
            busy_until.push(t + holding(rng));
        } else {
            blocked += 1;
        }
    }
    blocked as f64 / calls as f64
}

// --8<-- [start:mm1k]
/// M/M/1/K: one server, room for `k` customers in total (one in service, `k − 1` waiting); arrivals that find it full
/// are lost. A birth–death chain truncated at `k`: `π_n ∝ ρⁿ`.
#[derive(Clone, Copy, Debug)]
pub struct Mm1k {
    pub lambda: f64,
    pub mu: f64,
    pub k: u32,
}

impl Mm1k {
    pub fn p(&self, n: u32) -> f64 {
        let rho = self.lambda / self.mu;
        if (rho - 1.0).abs() < 1e-12 {
            return 1.0 / (self.k as f64 + 1.0);
        }
        (1.0 - rho) * rho.powi(n as i32) / (1.0 - rho.powi(self.k as i32 + 1))
    }
    /// Loss probability: an arrival finds the system full (PASTA).
    pub fn loss(&self) -> f64 {
        self.p(self.k)
    }
    pub fn l(&self) -> f64 {
        (0..=self.k).map(|n| n as f64 * self.p(n)).sum()
    }
    /// Mean time in the system of the customers that get in: Little with the accepted rate `λ(1 − P_K)`.
    pub fn w(&self) -> f64 {
        self.l() / (self.lambda * (1.0 - self.loss()))
    }
}
// --8<-- [end:mm1k]

// --8<-- [start:mg1]
/// Pollaczek–Khinchine: mean wait in an M/G/1 queue with service time `S`,
/// `W_q = λ·E[S²] / (2(1 − ρ))`, `ρ = λ·E[S]`. Only the first two moments of the service matter.
pub fn mg1_wait(lambda: f64, mean_s: f64, second_moment_s: f64) -> f64 {
    let rho = lambda * mean_s;
    assert!(rho < 1.0, "unstable: ρ = {rho}");
    lambda * second_moment_s / (2.0 * (1.0 - rho))
}
// --8<-- [end:mg1]

// --8<-- [start:ert]
/// Equivalent random method (Wilkinson, with Rapp's approximation): the overflow with mean `m` and variance `v` is
/// treated as the overflow of a fictitious Poisson traffic `A*` from `N*` circuits.
pub fn equivalent_random(m: f64, v: f64) -> (f64, f64) {
    let z = v / m;
    let a = v + 3.0 * z * (z - 1.0);
    let n = a * (m + z) / (m + z - 1.0) - m - 1.0;
    (a, n)
}

/// Erlang B for any real number of circuits `n ≥ 0`, from the integral form (the incomplete gamma function)
/// `1/B(A, N) = ∫₀^∞ e^(−y)·(1 + y/A)^N dy`, which equals the recursion for integer `N`. The integrand is evaluated
/// relative to its peak at `y = max(N − A, 0)`, so that nothing overflows, with Simpson's rule.
pub fn erlang_b_real(a: f64, n: f64) -> f64 {
    let log_f = |y: f64| -y + n * (y / a).ln_1p();
    let peak = (n - a).max(0.0);
    let top = log_f(peak);
    let end = peak + 60.0 + 20.0 * (n + 1.0).sqrt() * (1.0 + n / a).sqrt();
    let steps = 20_000;
    let h = end / steps as f64;
    let integral: f64 = (0..=steps)
        .map(|k| {
            let w = if k == 0 || k == steps {
                1.0
            } else if k % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * (log_f(k as f64 * h) - top).exp()
        })
        .sum::<f64>()
        * h
        / 3.0;
    (-top).exp() / integral
}

/// Blocking seen by overflow traffic `(m, v)` offered to `n2` secondary circuits: `A*·B(A*, N* + n2) / m`.
pub fn overflow_blocking(m: f64, v: f64, n2: u32) -> f64 {
    let (a, n) = equivalent_random(m, v);
    a * erlang_b_real(a, n + n2 as f64) / m
}
// --8<-- [end:ert]

/// Two-stage simulation: Poisson traffic `a` (unit mean holding) on `n1` primary circuits, overflow to `n2` secondary
/// ones. Returns `(fraction of calls that overflow, fraction of the overflow lost at the secondary group)`.
pub fn simulate_overflow(a: f64, n1: usize, n2: usize, calls: usize, rng: &mut Rng) -> (f64, f64) {
    let (mut primary, mut secondary): (Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new());
    let (mut t, mut over, mut lost) = (0.0, 0usize, 0usize);
    for _ in 0..calls {
        t += rng.exponential(a);
        primary.retain(|&e| e > t);
        secondary.retain(|&e| e > t);
        let end = t + rng.exponential(1.0);
        if primary.len() < n1 {
            primary.push(end);
        } else {
            over += 1;
            if secondary.len() < n2 {
                secondary.push(end);
            } else {
                lost += 1;
            }
        }
    }
    (over as f64 / calls as f64, lost as f64 / over.max(1) as f64)
}

#[cfg(test)]
mod tests {
    use super::*;
    use fdt_markov::birth_death_stationary;

    #[test]
    fn erlang_b_table_values() {
        assert!((erlang_b(10.0, 10) - 0.214_582).abs() < 1e-6);
        assert!((erlang_b(5.0, 10) - 0.018_385).abs() < 1e-6);
        assert_eq!(circuits_for(10.0, 0.02), 17);
        assert!((traffic_for(17, 0.02) - 10.656).abs() < 1e-3);
        assert_eq!(erlang_b(3.0, 0), 1.0);
    }

    #[test]
    fn erlang_b_is_the_birth_death_chain() {
        // M/M/N/N: births at λ, deaths at kμ; blocking = P(N busy).
        let (a, n) = (7.0, 9);
        let pi = birth_death_stationary(|_| a, |k| k as f64, n);
        assert!((pi[n] - erlang_b(a, n as u32)).abs() < 1e-12);
        assert!((busy_distribution(a, n as u32)[n] - erlang_b(a, n as u32)).abs() < 1e-12);
    }

    #[test]
    fn traffic_accounting() {
        let (carried, lost, eff) = carried_lost_efficiency(10.0, 17);
        assert!((carried + lost - 10.0).abs() < 1e-12 && eff < 1.0);
        let (m, v) = overflow_moments(10.0, 10);
        assert!((m - 2.1458).abs() < 1e-3 && v / m > 1.0);
    }

    #[test]
    fn erlang_c_and_mmc() {
        assert!((erlang_c(4.0, 5) - 0.554_113).abs() < 1e-6);
        // With one server Erlang C is ρ and M/M/C reduces to M/M/1.
        assert!((erlang_c(0.6, 1) - 0.6).abs() < 1e-12);
        let one = Mmc {
            lambda: 3.0,
            mu: 5.0,
            c: 1,
        };
        let mm1 = Mm1 { lambda: 3.0, mu: 5.0 };
        assert!((one.w() - mm1.w()).abs() < 1e-12 && (one.l() - mm1.l()).abs() < 1e-12);
    }

    #[test]
    fn engset_is_the_finite_source_chain() {
        assert!((engset_time_congestion(10, 3, 0.2) - 1.0 / 6.0).abs() < 1e-12);
        assert!((engset_call_congestion(10, 3, 0.2) - 0.136_808).abs() < 1e-6);
        // M/M/C/C/K: births (K − k)λ, deaths kμ.
        let pi = birth_death_stationary(|k| (10 - k) as f64 * 0.2, |k| k as f64, 3);
        assert!((pi[3] - engset_time_congestion(10, 3, 0.2)).abs() < 1e-12);
        // Many sources each offering little → Erlang B.
        assert!((engset_time_congestion(10_000, 5, 3.0 / 10_000.0) - erlang_b(3.0, 5)).abs() < 1e-3);
    }

    #[test]
    fn mm1_formulas_and_little() {
        let q = Mm1 { lambda: 8.0, mu: 10.0 };
        assert!((q.l() - 4.0).abs() < 1e-12 && (q.w() - 0.5).abs() < 1e-12);
        assert!((q.l() - q.lambda * q.w()).abs() < 1e-12 && (q.lq() - q.lambda * q.wq()).abs() < 1e-12);
        assert!(((0..200).map(|n| q.p(n)).sum::<f64>() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn simulation_confirms_mm1_mmc_and_little() {
        let mut rng = Rng::new(12);
        let s = simulate_queue(8.0, 10.0, 1, 400_000, &mut rng);
        let q = Mm1 { lambda: 8.0, mu: 10.0 };
        assert!((s.mean_system_time - q.w()).abs() / q.w() < 0.05);
        assert!((s.prob_wait - q.rho()).abs() < 0.01);
        assert!((s.mean_in_system - s.lambda * s.mean_system_time).abs() / s.mean_in_system < 0.02);
        let s = simulate_queue(4.0, 1.0, 5, 400_000, &mut rng);
        assert!((s.prob_wait - erlang_c(4.0, 5)).abs() < 0.02);
        let m = Mmc {
            lambda: 4.0,
            mu: 1.0,
            c: 5,
        };
        assert!((s.mean_system_time - m.w()).abs() / m.w() < 0.05);
    }

    #[test]
    fn mm1k_is_a_truncated_mm1() {
        let q = Mm1k {
            lambda: 8.0,
            mu: 10.0,
            k: 5,
        };
        let pi = birth_death_stationary(|_| 8.0, |_| 10.0, 5);
        assert!((0..=5).all(|n| (q.p(n) - pi[n as usize]).abs() < 1e-12));
        assert!((q.loss() - 0.0888).abs() < 1e-3);
        // A huge buffer behaves like M/M/1.
        let big = Mm1k {
            lambda: 8.0,
            mu: 10.0,
            k: 200,
        };
        assert!((big.w() - Mm1 { lambda: 8.0, mu: 10.0 }.w()).abs() < 1e-9);
        assert!(
            (Mm1k {
                lambda: 5.0,
                mu: 5.0,
                k: 4
            }
            .loss()
                - 0.2)
                .abs()
                < 1e-12
        );
    }

    #[test]
    fn pollaczek_khinchine() {
        // Exponential service: E[S²] = 2/μ² gives back M/M/1; constant service halves the wait.
        let (l, mu) = (8.0, 10.0);
        assert!((mg1_wait(l, 1.0 / mu, 2.0 / (mu * mu)) - Mm1 { lambda: l, mu }.wq()).abs() < 1e-12);
        let md1 = mg1_wait(l, 0.1, 0.01);
        assert!((md1 - Mm1 { lambda: l, mu }.wq() / 2.0).abs() < 1e-12);
        let sim = simulate_queue_with(l, 1, 400_000, &mut Rng::new(21), |_| 0.1);
        assert!((sim.mean_wait - md1).abs() / md1 < 0.05, "{} vs {md1}", sim.mean_wait);
    }

    #[test]
    fn erlang_b_is_insensitive_to_the_holding_distribution() {
        let b = erlang_b(8.0, 10);
        let constant = simulate_loss_with(8.0, 10, 300_000, &mut Rng::new(5), |_| 1.0);
        let two_values = simulate_loss_with(8.0, 10, 300_000, &mut Rng::new(6), |r| {
            if r.bernoulli(0.5) {
                0.2
            } else {
                1.8
            }
        });
        assert!(
            (constant - b).abs() < 0.006 && (two_values - b).abs() < 0.006,
            "{constant} {two_values} {b}"
        );
    }

    #[test]
    fn equivalent_random_method() {
        // The overflow of 10 Erl from 10 circuits maps back to roughly (10, 10).
        let (m, v) = overflow_moments(10.0, 10);
        let (a, n) = equivalent_random(m, v);
        assert!((a - 10.0).abs() < 1.0 && (n - 10.0).abs() < 1.0, "{a} {n}");
        // Against a two-stage simulation; a Poisson assumption would underestimate the secondary blocking.
        let (over, lost) = simulate_overflow(10.0, 10, 4, 400_000, &mut Rng::new(9));
        assert!((over - erlang_b(10.0, 10)).abs() < 0.005);
        let ert = overflow_blocking(m, v, 4);
        assert!((lost - ert).abs() < 0.02, "sim {lost} ert {ert}");
        assert!(
            erlang_b(m, 4) < lost - 0.03,
            "Poisson {} should be too optimistic",
            erlang_b(m, 4)
        );
    }

    #[test]
    fn busy_hours() {
        // 1800 calls of 3 minutes in an hour: 90 Erlang.
        assert!((offered_traffic(1800.0, 180.0, 3600.0) - 90.0).abs() < 1e-12);
        let mut day = vec![1.0; 96];
        day[40..44].copy_from_slice(&[10.0, 12.0, 11.0, 9.0]);
        assert_eq!(busy_hour(&day), (40, 10.5));
        // Two days peaking at different hours: the time-consistent busy hour is lower than either peak.
        let mut other = vec![1.0; 96];
        other[60..64].copy_from_slice(&[11.0; 4]);
        let (_, tcbh) = time_consistent_busy_hour(&[day.clone(), other]);
        assert!(tcbh < 10.5); // below both daily peaks (10.5 and 11)
    }

    #[test]
    fn continuous_erlang_b() {
        // Equal to the recursion at integers, from tiny to large groups.
        for (a, n) in [(5.0, 7u32), (0.5, 1), (10.0, 0), (30.0, 25), (100.0, 120), (10.0, 60)] {
            let (exact, cont) = (erlang_b(a, n), erlang_b_real(a, n as f64));
            assert!((cont / exact - 1.0).abs() < 1e-9, "A={a} N={n}: {cont} vs {exact}");
        }
        // Smooth and decreasing in between; the old linear interpolation overestimated (B is convex in N).
        let mid = erlang_b_real(5.0, 7.5);
        assert!(mid < erlang_b(5.0, 7) && mid > erlang_b(5.0, 8));
        assert!(mid < (erlang_b(5.0, 7) + erlang_b(5.0, 8)) / 2.0);
    }

    #[test]
    fn simulated_blocking_is_erlang_b() {
        let b = simulate_loss(10.0, 12, 400_000, &mut Rng::new(13));
        assert!((b - erlang_b(10.0, 12)).abs() < 0.005);
    }
}
