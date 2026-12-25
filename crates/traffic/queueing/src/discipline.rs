//! One server, several classes of customers, and the order in which they are served: FIFO, priority without and with
//! preemption, processor sharing. Formulas for the mean times and an event simulator to check them.

use fdt_math::Rng;

/// A class of customers: Poisson arrivals at rate `lambda`, service times drawn by `service`.
pub struct Class<'a> {
    pub lambda: f64,
    pub service: &'a dyn Fn(&mut Rng) -> f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Discipline {
    Fifo,
    /// Class 0 first; a customer in service is never interrupted.
    NonPreemptivePriority,
    /// Class 0 first; an arrival of a better class interrupts the service, which later resumes where it stopped.
    PreemptivePriority,
    /// All customers present are served at once, each at rate `1/n`.
    ProcessorSharing,
}

// --8<-- [start:formulas]
/// Mean residual work found by an arrival, `W₀ = Σ λᵢE[Sᵢ²]/2`, for classes given as `(λ, E[S], E[S²])`.
fn residual(classes: &[(f64, f64, f64)]) -> f64 {
    classes.iter().map(|&(l, _, s2)| l * s2 / 2.0).sum()
}

/// Mean waiting time of each class with non-preemptive priority (Cobham): `W_k = W₀ / ((1 − σ_{k−1})(1 − σ_k))`,
/// with `σ_k` the load of classes 0..=k.
pub fn priority_wait(classes: &[(f64, f64, f64)]) -> Vec<f64> {
    let w0 = residual(classes);
    let mut sigma = 0.0;
    classes
        .iter()
        .map(|&(l, s, _)| {
            let before = sigma;
            sigma += l * s;
            w0 / ((1.0 - before) * (1.0 - sigma))
        })
        .collect()
}

/// Mean time in system of each class with preemptive-resume priority: class `k` ignores the classes after it, and
/// `T_k = E[S_k]/(1 − σ_{k−1}) + W₀^(k)/((1 − σ_{k−1})(1 − σ_k))`, with `W₀^(k)` over classes 0..=k only.
pub fn preemptive_sojourn(classes: &[(f64, f64, f64)]) -> Vec<f64> {
    let mut sigma = 0.0;
    (0..classes.len())
        .map(|k| {
            let before = sigma;
            sigma += classes[k].0 * classes[k].1;
            classes[k].1 / (1.0 - before) + residual(&classes[..=k]) / ((1.0 - before) * (1.0 - sigma))
        })
        .collect()
}

/// M/G/1 with processor sharing: a customer that needs `x` of service stays `x/(1 − ρ)` on average, whatever the
/// distribution of the service times.
pub fn processor_sharing_sojourn(x: f64, rho: f64) -> f64 {
    x / (1.0 - rho)
}
// --8<-- [end:formulas]

struct Job {
    class: usize,
    arrival: f64,
    size: f64,
    left: f64,
}

// --8<-- [start:simulate]
/// Event simulation of one server. Returns, for each class, the mean time in system, and the list of
/// `(service time, time in system)` of every customer (to look at short and long jobs separately).
pub fn simulate_discipline(
    classes: &[Class],
    discipline: Discipline,
    customers: usize,
    rng: &mut Rng,
) -> (Vec<f64>, Vec<(f64, f64)>) {
    let total: f64 = classes.iter().map(|c| c.lambda).sum();
    let mut jobs: Vec<Job> = Vec::new();
    let mut in_service: Option<usize> = None; // index into `jobs`, for the non-preemptive disciplines
    let (mut t, mut next_arrival) = (0.0, rng.exponential(total));
    let (mut sum, mut count) = (vec![0.0; classes.len()], vec![0usize; classes.len()]);
    let mut done = Vec::new();
    let warm_up = customers / 10;
    let mut departed = 0;
    while departed < customers + warm_up {
        // Who is served now, and at what rate.
        let best = |jobs: &[Job], by_class: bool| {
            (0..jobs.len()).min_by(|&a, &b| {
                let key = |j: &Job| (if by_class { j.class } else { 0 }, j.arrival);
                key(&jobs[a]).partial_cmp(&key(&jobs[b])).unwrap()
            })
        };
        let served: Vec<usize> = match discipline {
            Discipline::ProcessorSharing => (0..jobs.len()).collect(),
            Discipline::PreemptivePriority => best(&jobs, true).into_iter().collect(),
            Discipline::Fifo | Discipline::NonPreemptivePriority => {
                if in_service.is_none() {
                    in_service = best(&jobs, discipline == Discipline::NonPreemptivePriority);
                }
                in_service.into_iter().collect()
            }
        };
        let rate = if served.is_empty() {
            0.0
        } else {
            1.0 / served.len() as f64
        };
        // Time to the next departure (the served job with the least work left) and to the next arrival.
        let first = served
            .iter()
            .copied()
            .min_by(|&a, &b| jobs[a].left.total_cmp(&jobs[b].left));
        let to_done = first.map_or(f64::INFINITY, |i| jobs[i].left / rate);
        let departure = to_done <= next_arrival - t;
        let dt = if departure { to_done } else { next_arrival - t };
        for &i in &served {
            jobs[i].left -= dt * rate;
        }
        t += dt;
        if departure {
            let i = first.unwrap();
            let j = jobs.swap_remove(i);
            if in_service == Some(i) {
                in_service = None;
            } else if in_service == Some(jobs.len()) {
                in_service = Some(i); // swap_remove moved the last job into slot i
            }
            departed += 1;
            if departed > warm_up {
                sum[j.class] += t - j.arrival;
                count[j.class] += 1;
                done.push((j.size, t - j.arrival));
            }
        } else {
            let mut u = rng.uniform() * total;
            let class = classes.iter().position(|c| {
                u -= c.lambda;
                u <= 0.0
            });
            let class = class.unwrap_or(classes.len() - 1);
            let size = (classes[class].service)(rng);
            jobs.push(Job {
                class,
                arrival: t,
                size,
                left: size,
            });
            next_arrival = t + rng.exponential(total);
        }
    }
    let means = sum.iter().zip(&count).map(|(s, &c)| s / c.max(1) as f64).collect();
    (means, done)
}
// --8<-- [end:simulate]

#[cfg(test)]
mod tests {
    use super::*;

    fn exp1(rng: &mut Rng) -> f64 {
        rng.exponential(1.0)
    }

    #[test]
    fn fifo_is_mm1() {
        let classes = [Class {
            lambda: 0.7,
            service: &exp1,
        }];
        let (t, _) = simulate_discipline(&classes, Discipline::Fifo, 200_000, &mut Rng::new(1));
        assert!((t[0] - 1.0 / 0.3).abs() < 0.15, "{}", t[0]);
    }

    #[test]
    fn priorities_match_the_formulas() {
        // Two classes at 0.4 each, exponential service of mean 1: ρ = 0.8.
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
        let (t, _) = simulate_discipline(&classes, Discipline::NonPreemptivePriority, 300_000, &mut Rng::new(2));
        for k in 0..2 {
            assert!(
                (t[k] - (w[k] + 1.0)).abs() / (w[k] + 1.0) < 0.05,
                "class {k}: {} vs {}",
                t[k],
                w[k] + 1.0
            );
        }
        let p = preemptive_sojourn(&params);
        let (t, _) = simulate_discipline(&classes, Discipline::PreemptivePriority, 300_000, &mut Rng::new(3));
        for k in 0..2 {
            assert!((t[k] - p[k]).abs() / p[k] < 0.05, "class {k}: {} vs {}", t[k], p[k]);
        }
        // With preemption the first class does not see the second at all: an M/M/1 at 0.4.
        assert!((p[0] - 1.0 / 0.6).abs() < 1e-12);
        // Conservation: the load-weighted mean waiting time does not depend on the order (Kleinrock).
        let fifo_wait = 0.8 * 1.0 / 0.2; // M/M/1 at ρ = 0.8: ρ/(μ − λ)
        assert!(((w[0] + w[1]) / 2.0 - fifo_wait).abs() < 1e-9);
    }

    #[test]
    fn processor_sharing_favours_short_jobs() {
        // Service 0.1 (90% of the jobs) or 9.1 (10%): mean 1, very variable. ρ = 0.5.
        let two = |rng: &mut Rng| if rng.bernoulli(0.9) { 0.1 } else { 9.1 };
        let classes = [Class {
            lambda: 0.5,
            service: &two,
        }];
        let (fifo, f_jobs) = simulate_discipline(&classes, Discipline::Fifo, 200_000, &mut Rng::new(4));
        let (ps, p_jobs) = simulate_discipline(&classes, Discipline::ProcessorSharing, 200_000, &mut Rng::new(4));
        let short = |jobs: &[(f64, f64)]| {
            let s: Vec<f64> = jobs.iter().filter(|j| j.0 < 1.0).map(|j| j.1).collect();
            s.iter().sum::<f64>() / s.len() as f64
        };
        // FIFO: Pollaczek–Khinchine with E[S²] = 0.9·0.01 + 0.1·82.81 = 8.29: W = 0.5·8.29/(2·0.5) = 4.15.
        assert!((fifo[0] - (1.0 + 4.145)).abs() < 0.3, "{}", fifo[0]);
        // PS: E[T] = 1/(1 − ρ) = 2 whatever the distribution, and a short job stays 0.1/(1 − ρ) = 0.2.
        assert!((ps[0] - 2.0).abs() < 0.1, "{}", ps[0]);
        assert!((short(&p_jobs) - processor_sharing_sojourn(0.1, 0.5)).abs() < 0.02);
        assert!(short(&f_jobs) > 20.0 * short(&p_jobs));
    }
}
