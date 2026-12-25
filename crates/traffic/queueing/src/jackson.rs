//! Open Jackson networks: M/M/1 nodes, Poisson arrivals from outside, random routing after each service.

use fdt_math::Rng;

// --8<-- [start:jackson]
/// Traffic equations `λ_i = γ_i + Σ_j λ_j·P[j][i]`: each node receives its outside arrivals plus what the other
/// nodes send it. Solved by iteration (it converges because customers eventually leave).
pub fn traffic_equations(gamma: &[f64], routing: &[Vec<f64>]) -> Vec<f64> {
    let mut lambda = gamma.to_vec();
    for _ in 0..10_000 {
        lambda = (0..gamma.len())
            .map(|i| gamma[i] + (0..gamma.len()).map(|j| lambda[j] * routing[j][i]).sum::<f64>())
            .collect();
    }
    lambda
}

/// Jackson's theorem: each node behaves as an independent M/M/1 with its total arrival rate, even though inside a
/// network with feedback its arrivals are not Poisson. Returns the mean number at each node and the mean time a
/// customer spends in the network (Little: total number / outside arrival rate).
pub fn jackson(gamma: &[f64], routing: &[Vec<f64>], mu: &[f64]) -> (Vec<f64>, f64) {
    let lambda = traffic_equations(gamma, routing);
    let l: Vec<f64> = lambda
        .iter()
        .zip(mu)
        .map(|(&la, &m)| {
            let rho = la / m;
            assert!(rho < 1.0, "node overloaded: ρ = {rho}");
            rho / (1.0 - rho)
        })
        .collect();
    let t = l.iter().sum::<f64>() / gamma.iter().sum::<f64>();
    (l, t)
}
// --8<-- [end:jackson]

/// Event simulation of the same network for `duration`: returns the time-average number at each node and the mean
/// time in the network of the customers that left.
pub fn simulate_jackson(
    gamma: &[f64],
    routing: &[Vec<f64>],
    mu: &[f64],
    duration: f64,
    rng: &mut Rng,
) -> (Vec<f64>, f64) {
    let n = gamma.len();
    let mut queues: Vec<std::collections::VecDeque<f64>> = vec![Default::default(); n]; // entry time in the network
    let (mut t, mut area) = (0.0, vec![0.0; n]);
    let (mut sojourn, mut left) = (0.0, 0usize);
    let total_in: f64 = gamma.iter().sum();
    while t < duration {
        // Every possible event is exponential: outside arrivals and services at the busy nodes.
        let busy: Vec<usize> = (0..n).filter(|&i| !queues[i].is_empty()).collect();
        let rate = total_in + busy.iter().map(|&i| mu[i]).sum::<f64>();
        let dt = rng.exponential(rate);
        for (a, q) in area.iter_mut().zip(&queues) {
            *a += q.len() as f64 * dt;
        }
        t += dt;
        let mut u = rng.uniform() * rate;
        if u < total_in {
            let node = (0..n).find(|&i| {
                u -= gamma[i];
                u <= 0.0
            });
            queues[node.unwrap_or(n - 1)].push_back(t);
            continue;
        }
        u -= total_in;
        let node = busy.iter().copied().find(|&i| {
            u -= mu[i];
            u <= 0.0
        });
        let node = node.unwrap_or(*busy.last().unwrap());
        let entered = queues[node].pop_front().unwrap();
        let mut r = rng.uniform();
        match (0..n).find(|&j| {
            r -= routing[node][j];
            r <= 0.0
        }) {
            Some(next) => queues[next].push_back(entered),
            None => {
                sojourn += t - entered;
                left += 1;
            }
        }
    }
    (area.iter().map(|a| a / t).collect(), sojourn / left as f64)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tandem_and_feedback() {
        // Two nodes in tandem: each an M/M/1 at the same λ.
        let routing = vec![vec![0.0, 1.0], vec![0.0, 0.0]];
        let (l, t) = jackson(&[0.5, 0.0], &routing, &[1.0, 2.0]);
        assert!((l[0] - 1.0).abs() < 1e-9 && (l[1] - 1.0 / 3.0).abs() < 1e-9);
        assert!((t - (2.0 + 2.0 / 3.0)).abs() < 1e-9);
        // CPU and disk: after the CPU a job goes to the disk with probability 0.6 and then comes back.
        let routing = vec![vec![0.0, 0.6], vec![1.0, 0.0]];
        let lambda = traffic_equations(&[0.2, 0.0], &routing);
        assert!((lambda[0] - 0.5).abs() < 1e-9 && (lambda[1] - 0.3).abs() < 1e-9); // 0.2 / (1 − 0.6)
        let (l, t) = jackson(&[0.2, 0.0], &routing, &[1.0, 0.5]);
        let (sim_l, sim_t) = simulate_jackson(&[0.2, 0.0], &routing, &[1.0, 0.5], 400_000.0, &mut Rng::new(1));
        for i in 0..2 {
            assert!(
                (sim_l[i] - l[i]).abs() / l[i] < 0.05,
                "node {i}: {} vs {}",
                sim_l[i],
                l[i]
            );
        }
        assert!((sim_t - t).abs() / t < 0.05, "{sim_t} vs {t}");
    }
}
