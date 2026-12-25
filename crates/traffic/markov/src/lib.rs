//! Section 6.2 — Markov chains in continuous time: the generator matrix, the stationary distribution (global
//! balance), the transient solution of the Chapman–Kolmogorov equations, birth–death chains, simulation, the
//! embedded jump chain, discrete-time chains, and the memoryless exponential with its residual-life paradox.

use fdt_math::Rng;

/// A continuous-time Markov chain on states `0..n`, given by its generator `Q`: `Q[i][j]` (i ≠ j) is the transition
/// rate from `i` to `j`, and each diagonal entry is minus the total rate out of the state.
#[derive(Clone, Debug)]
pub struct Ctmc {
    pub q: Vec<Vec<f64>>,
}

impl Ctmc {
    /// Build `Q` from the off-diagonal rates (the diagonal of `rates` is ignored).
    pub fn from_rates(rates: Vec<Vec<f64>>) -> Self {
        let mut q = rates;
        for (i, row) in q.iter_mut().enumerate() {
            row[i] = 0.0;
            row[i] = -row.iter().sum::<f64>();
        }
        Ctmc { q }
    }

    pub fn len(&self) -> usize {
        self.q.len()
    }
    pub fn is_empty(&self) -> bool {
        self.q.is_empty()
    }

    // --8<-- [start:stationary]
    /// Stationary distribution: solve `π·Q = 0` with `Σπ = 1` (one balance equation is redundant and is replaced by
    /// the normalization). Gaussian elimination with partial pivoting.
    pub fn stationary(&self) -> Vec<f64> {
        let n = self.len();
        // Row i of the system is the balance of state i: Σ_j π_j·Q[j][i] = 0.
        let mut a: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| self.q[j][i]).collect()).collect();
        let mut b = vec![0.0; n];
        a[n - 1] = vec![1.0; n];
        b[n - 1] = 1.0;
        solve(a, b)
    }
    // --8<-- [end:stationary]

    /// Net probability flow out of each state, `(π·Q)_i`: zero everywhere for a stationary `π` (flow conservation).
    pub fn balance_residual(&self, pi: &[f64]) -> Vec<f64> {
        (0..self.len())
            .map(|i| (0..self.len()).map(|j| pi[j] * self.q[j][i]).sum())
            .collect()
    }

    /// Transient distribution `p(t) = p(0)·e^(Qt)` by uniformization: with `Λ ≥ max |Q_ii|` and `P = I + Q/Λ`,
    /// `p(t) = Σ_k e^(−Λt)(Λt)^k/k! · p(0)·P^k`. Long intervals are split so `e^(−Λt)` never underflows.
    pub fn transient(&self, p0: &[f64], t: f64) -> Vec<f64> {
        let n = self.len();
        let lambda = self
            .q
            .iter()
            .enumerate()
            .map(|(i, r)| -r[i])
            .fold(0.0, f64::max)
            .max(1e-12);
        let steps = (lambda * t / 20.0).ceil().max(1.0) as usize;
        let h = t / steps as f64;
        let mut p = p0.to_vec();
        for _ in 0..steps {
            let (mut term, mut out) = (p.clone(), vec![0.0; n]);
            let mut weight = (-lambda * h).exp();
            let mut mass = 0.0;
            let mut k = 0;
            while mass < 1.0 - 1e-13 && k < 10_000 {
                for i in 0..n {
                    out[i] += weight * term[i];
                }
                mass += weight;
                k += 1;
                weight *= lambda * h / k as f64;
                term = (0..n)
                    .map(|j| {
                        (0..n)
                            .map(|i| term[i] * (self.q[i][j] / lambda + if i == j { 1.0 } else { 0.0 }))
                            .sum()
                    })
                    .collect();
            }
            p = out;
        }
        p
    }

    /// Simulate the chain from `start` for `duration`: exponential holding times, jumps chosen in proportion to the
    /// rates. Returns the fraction of time spent in each state.
    pub fn simulate(&self, start: usize, duration: f64, rng: &mut Rng) -> Vec<f64> {
        let mut time_in = vec![0.0; self.len()];
        let (mut s, mut t) = (start, 0.0);
        while t < duration {
            let out = -self.q[s][s];
            if out <= 0.0 {
                time_in[s] += duration - t; // absorbing state
                break;
            }
            let hold = rng.exponential(out).min(duration - t);
            time_in[s] += hold;
            t += hold;
            let mut u = rng.uniform() * out;
            s = (0..self.len())
                .filter(|&j| j != s)
                .find(|&j| {
                    u -= self.q[s][j];
                    u <= 0.0
                })
                .unwrap_or(s);
        }
        time_in.iter().map(|x| x / duration).collect()
    }
}

/// Solve `A·x = b` by Gaussian elimination with partial pivoting.
pub fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Vec<f64> {
    let n = b.len();
    for col in 0..n {
        let pivot = (col..n)
            .max_by(|&x, &y| a[x][col].abs().total_cmp(&a[y][col].abs()))
            .unwrap();
        a.swap(col, pivot);
        b.swap(col, pivot);
        assert!(a[col][col].abs() > 1e-300, "singular system");
        for row in 0..n {
            if row != col {
                let f = a[row][col] / a[col][col];
                for k in col..n {
                    a[row][k] -= f * a[col][k];
                }
                b[row] -= f * b[col];
            }
        }
    }
    (0..n).map(|i| b[i] / a[i][i]).collect()
}

impl Ctmc {
    /// Mean time to reach any state of `targets`, from each state (0 for the targets themselves): solve
    /// `Σ_j Q[i][j]·t_j = −1` on the other states, with `t = 0` on the targets.
    pub fn mean_time_to(&self, targets: &[usize]) -> Vec<f64> {
        let others: Vec<usize> = (0..self.len()).filter(|i| !targets.contains(i)).collect();
        let a = others
            .iter()
            .map(|&i| others.iter().map(|&j| self.q[i][j]).collect())
            .collect();
        let t = solve(a, vec![-1.0; others.len()]);
        let mut out = vec![0.0; self.len()];
        for (k, &i) in others.iter().enumerate() {
            out[i] = t[k];
        }
        out
    }
}

// --8<-- [start:dtmc]
/// A discrete-time Markov chain: `p[i][j]` is the probability of jumping from `i` to `j` at each step (rows sum to 1).
#[derive(Clone, Debug)]
pub struct Dtmc {
    pub p: Vec<Vec<f64>>,
}

impl Dtmc {
    pub fn new(p: Vec<Vec<f64>>) -> Self {
        for (i, row) in p.iter().enumerate() {
            assert!(
                (row.iter().sum::<f64>() - 1.0).abs() < 1e-9,
                "row {i} does not sum to 1"
            );
        }
        Dtmc { p }
    }

    /// Distribution after one step: `π' = π·P`.
    pub fn step(&self, pi: &[f64]) -> Vec<f64> {
        (0..pi.len())
            .map(|j| (0..pi.len()).map(|i| pi[i] * self.p[i][j]).sum())
            .collect()
    }

    /// Distribution after `n` steps from `pi0`.
    pub fn after(&self, pi0: &[f64], n: usize) -> Vec<f64> {
        (0..n).fold(pi0.to_vec(), |pi, _| self.step(&pi))
    }

    /// Stationary distribution: `π = π·P`, `Σπ = 1`.
    pub fn stationary(&self) -> Vec<f64> {
        let n = self.p.len();
        let mut a: Vec<Vec<f64>> = (0..n)
            .map(|i| (0..n).map(|j| self.p[j][i] - if i == j { 1.0 } else { 0.0 }).collect())
            .collect();
        let mut b = vec![0.0; n];
        a[n - 1] = vec![1.0; n];
        b[n - 1] = 1.0;
        solve(a, b)
    }

    /// Mean number of steps to reach `targets` from each state (absorption time, fundamental matrix `(I − Q)⁻¹`).
    pub fn mean_steps_to(&self, targets: &[usize]) -> Vec<f64> {
        let others: Vec<usize> = (0..self.p.len()).filter(|i| !targets.contains(i)).collect();
        let a = others
            .iter()
            .map(|&i| {
                others
                    .iter()
                    .map(|&j| if i == j { 1.0 } else { 0.0 } - self.p[i][j])
                    .collect()
            })
            .collect();
        let t = solve(a, vec![1.0; others.len()]);
        let mut out = vec![0.0; self.p.len()];
        for (k, &i) in others.iter().enumerate() {
            out[i] = t[k];
        }
        out
    }
}
// --8<-- [end:dtmc]

// --8<-- [start:embedded]
impl Ctmc {
    /// The embedded (jump) chain: look at the process only when it jumps. From `i` it goes to `j` with probability
    /// `q_ij / q_i`, where `q_i = −Q[i][i]` is the total rate out of `i`. An absorbing state jumps to itself.
    pub fn embedded(&self) -> Dtmc {
        let p = (0..self.len())
            .map(|i| {
                let out = -self.q[i][i];
                (0..self.len())
                    .map(|j| match (out > 0.0, i == j) {
                        (true, true) => 0.0,
                        (true, false) => self.q[i][j] / out,
                        (false, same) => same as u8 as f64,
                    })
                    .collect()
            })
            .collect();
        Dtmc::new(p)
    }

    /// The stationary distribution from the jump chain: a state visited with frequency `ν_i` and held for a mean
    /// `1/q_i` each time has a share of the time `π_i ∝ ν_i / q_i`.
    pub fn stationary_from_embedded(&self) -> Vec<f64> {
        let nu = self.embedded().stationary();
        let w: Vec<f64> = nu.iter().enumerate().map(|(i, v)| v / -self.q[i][i]).collect();
        let total: f64 = w.iter().sum();
        w.iter().map(|x| x / total).collect()
    }
}
// --8<-- [end:embedded]

// --8<-- [start:birthdeath]
/// Birth–death chain on `0..=n_max`: cutting between `k − 1` and `k`, the flows balance, `π_(k−1)·λ_(k−1) = π_k·μ_k`,
/// so `π_k = π_0 · Π_(i=1..k) λ_(i−1)/μ_i`.
pub fn birth_death_stationary(birth: impl Fn(usize) -> f64, death: impl Fn(usize) -> f64, n_max: usize) -> Vec<f64> {
    let mut pi = vec![1.0];
    for k in 1..=n_max {
        pi.push(pi[k - 1] * birth(k - 1) / death(k));
    }
    let total: f64 = pi.iter().sum();
    pi.iter().map(|x| x / total).collect()
}
// --8<-- [end:birthdeath]

/// Mean residual life seen by a random observer of a renewal process: `E[X²] / (2E[X])`.
/// For exponential gaps it equals the whole mean `E[X]` (memorylessness), not half of it.
pub fn mean_residual_life(mean: f64, second_moment: f64) -> f64 {
    second_moment / (2.0 * mean)
}

/// Simulate the inspection paradox: renewals with gaps drawn by `gap`, an observer arriving at a uniform random time
/// waits for the next renewal. Returns `(mean gap, mean wait, mean length of the gap the observer falls in)`.
pub fn simulate_residual_life(
    mut gap: impl FnMut(&mut Rng) -> f64,
    observers: usize,
    rng: &mut Rng,
) -> (f64, f64, f64) {
    let mut arrivals = vec![0.0];
    for _ in 0..observers * 4 {
        let next = arrivals.last().unwrap() + gap(rng);
        arrivals.push(next);
    }
    let horizon = *arrivals.last().unwrap();
    let (mut wait, mut seen) = (0.0, 0.0);
    for _ in 0..observers {
        let t = rng.uniform() * horizon;
        let i = arrivals.partition_point(|&a| a <= t);
        wait += arrivals[i] - t;
        seen += arrivals[i] - arrivals[i - 1];
    }
    let n = observers as f64;
    (horizon / (arrivals.len() - 1) as f64, wait / n, seen / n)
}

#[cfg(test)]
mod tests {
    use super::*;
    use fdt_math::poisson_pmf;

    fn three_states() -> Ctmc {
        Ctmc::from_rates(vec![vec![0.0, 2.0, 1.0], vec![1.0, 0.0, 1.0], vec![2.0, 2.0, 0.0]])
    }

    #[test]
    fn embedded_chain() {
        let c = three_states();
        let p = c.embedded();
        // From state 0 (rates 2 and 1, total 3): to 1 with 2/3, to 2 with 1/3.
        assert!((p.p[0][1] - 2.0 / 3.0).abs() < 1e-12 && (p.p[0][2] - 1.0 / 3.0).abs() < 1e-12);
        // Visits: ν solves ν = νP; times: π ∝ ν/q. With π = (0.3, 0.5, 0.2) and q = (3, 2, 4), ν ∝ π·q = (9, 10, 8)/27.
        let nu = p.stationary();
        assert!(
            nu.iter()
                .zip([9.0, 10.0, 8.0])
                .all(|(a, b)| (a - b / 27.0).abs() < 1e-12),
            "{nu:?}"
        );
        let pi = c.stationary_from_embedded();
        assert!(pi.iter().zip(c.stationary()).all(|(a, b)| (a - b).abs() < 1e-12));
        // The two views differ: state 2 gets 30% of the visits but only 20% of the time (it is left fast).
        assert!(nu[2] > pi[2]);
    }

    #[test]
    fn stationary_satisfies_global_balance() {
        let c = three_states();
        let pi = c.stationary();
        assert!((pi.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        // By hand: 3π₀ = π₁ + 2π₂ and 2π₁ = 2π₀ + 2π₂ give π = (0.3, 0.5, 0.2).
        assert!(pi.iter().zip([0.3, 0.5, 0.2]).all(|(a, b)| (a - b).abs() < 1e-12));
        assert!(c.balance_residual(&pi).iter().all(|r| r.abs() < 1e-12));
    }

    #[test]
    fn transient_converges_to_stationary() {
        let c = three_states();
        let pi = c.stationary();
        let p = c.transient(&[1.0, 0.0, 0.0], 50.0);
        assert!(p.iter().zip(&pi).all(|(a, b)| (a - b).abs() < 1e-9));
        assert_eq!(c.transient(&[0.0, 1.0, 0.0], 0.0), vec![0.0, 1.0, 0.0]);
    }

    #[test]
    fn pure_birth_is_poisson() {
        // A pure birth process at rate λ: after t, the number of births is Poisson(λt). Truncate at 40 states.
        let (lambda, t, n) = (2.0, 3.0, 40);
        let rates: Vec<Vec<f64>> = (0..n)
            .map(|i| (0..n).map(|j| if j == i + 1 { lambda } else { 0.0 }).collect())
            .collect();
        let mut p0 = vec![0.0; n];
        p0[0] = 1.0;
        let p = Ctmc::from_rates(rates).transient(&p0, t);
        for (k, &pk) in p.iter().enumerate().take(15) {
            assert!((pk - poisson_pmf(lambda * t, k as u64)).abs() < 1e-9, "k={k}");
        }
    }

    #[test]
    fn birth_death_matches_the_general_solver() {
        let (l, m, n) = (3.0, 4.0, 6);
        let rates: Vec<Vec<f64>> = (0..=n)
            .map(|i| {
                (0..=n)
                    .map(|j| {
                        if j == i + 1 {
                            l
                        } else if j + 1 == i {
                            m
                        } else {
                            0.0
                        }
                    })
                    .collect()
            })
            .collect();
        let general = Ctmc::from_rates(rates).stationary();
        let bd = birth_death_stationary(|_| l, |_| m, n);
        assert!(general.iter().zip(&bd).all(|(a, b)| (a - b).abs() < 1e-12));
    }

    #[test]
    fn simulation_spends_stationary_fractions_of_time() {
        let c = three_states();
        let frac = c.simulate(0, 50_000.0, &mut Rng::new(6));
        assert!(frac.iter().zip(c.stationary()).all(|(a, b)| (a - b).abs() < 0.01));
    }

    #[test]
    fn dtmc_weather_example() {
        // Sunny/rainy: P = [[0.9, 0.1], [0.5, 0.5]] → π = (5/6, 1/6).
        let c = Dtmc::new(vec![vec![0.9, 0.1], vec![0.5, 0.5]]);
        let pi = c.stationary();
        assert!((pi[0] - 5.0 / 6.0).abs() < 1e-12);
        let far = c.after(&[0.0, 1.0], 200);
        assert!((far[0] - pi[0]).abs() < 1e-12);
        assert_eq!(c.step(&[1.0, 0.0]), vec![0.9, 0.1]);
    }

    #[test]
    fn absorption_times() {
        // Gambler's ruin on 0..=4 with fair coin, absorbing at 0 and 4: from k, E[T] = k(4 − k).
        let mut p = vec![vec![0.0; 5]; 5];
        p[0][0] = 1.0;
        p[4][4] = 1.0;
        for k in 1..4 {
            p[k][k - 1] = 0.5;
            p[k][k + 1] = 0.5;
        }
        let t = Dtmc::new(p).mean_steps_to(&[0, 4]);
        assert!((t[1] - 3.0).abs() < 1e-12 && (t[2] - 4.0).abs() < 1e-12);
        // Continuous time: two machines fail at rate 1 each, one repairman at rate 10; mean time to "both down".
        let c = Ctmc::from_rates(vec![vec![0.0, 2.0, 0.0], vec![10.0, 0.0, 1.0], vec![0.0, 0.0, 0.0]]);
        let t = c.mean_time_to(&[2]);
        // From 0: t0 = 1/2 + t1, t1 = 1/11 + (10/11) t0 → t0 = 6.5.
        assert!((t[0] - 6.5).abs() < 1e-12);
    }

    #[test]
    fn residual_life_paradox() {
        let mut rng = Rng::new(10);
        let (mean, wait, seen) = simulate_residual_life(|r| r.exponential(1.0), 100_000, &mut rng);
        assert!((mean - 1.0).abs() < 0.02 && (wait - 1.0).abs() < 0.03 && (seen - 2.0).abs() < 0.05);
        let (_, wait, _) = simulate_residual_life(|_| 1.0, 100_000, &mut rng);
        assert!((wait - 0.5).abs() < 0.01);
        assert_eq!(mean_residual_life(1.0, 2.0), 1.0);
    }
}
