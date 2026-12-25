//! DNS cache poisoning, the Kaminsky race: the attacker makes the resolver ask for a fresh name and floods it with
//! forged answers before the real one arrives. A forged answer is accepted only if it guesses the 16-bit query ID and,
//! when the resolver randomizes it, the source port too.

use crate::Ipv4;
use fdt_math::Rng;
use std::collections::HashMap;

/// Source ports a randomizing resolver picks from (the Linux ephemeral range 32768–60999).
pub const EPHEMERAL_PORTS: u64 = 28_232;
const FIXED_PORT: u16 = 53;

// --8<-- [start:resolver]
/// A caching resolver with one outstanding query per name.
pub struct Resolver {
    cache: HashMap<String, Ipv4>,
    pending: HashMap<String, (u16, u16)>,
    random_port: bool,
    rng: Rng,
}

impl Resolver {
    pub fn new(random_port: bool, seed: u64) -> Self {
        Resolver {
            cache: HashMap::new(),
            pending: HashMap::new(),
            random_port,
            rng: Rng::new(seed),
        }
    }

    /// Answer from the cache, or send a query (random ID, fixed or random port) and return `None`.
    pub fn ask(&mut self, name: &str) -> Option<Ipv4> {
        if let Some(&a) = self.cache.get(name) {
            return Some(a);
        }
        let id = self.rng.below(1 << 16) as u16;
        let port = if self.random_port {
            32_768 + self.rng.below(EPHEMERAL_PORTS) as u16
        } else {
            FIXED_PORT
        };
        self.pending.insert(name.to_string(), (id, port));
        None
    }

    /// An answer reaches the resolver: it is cached only if it matches the outstanding query's ID and port. The first
    /// matching answer closes the query, so the real one arriving later is ignored.
    pub fn answer(&mut self, name: &str, id: u16, port: u16, addr: Ipv4) -> bool {
        if self.pending.get(name) != Some(&(id, port)) {
            return false;
        }
        self.pending.remove(name);
        self.cache.insert(name.to_string(), addr);
        true
    }

    /// What the real server would answer with (the attacker does not see this).
    pub fn outstanding(&self, name: &str) -> Option<(u16, u16)> {
        self.pending.get(name).copied()
    }
}
// --8<-- [end:resolver]

// --8<-- [start:race]
/// Races until a forged answer wins or `max_races` are lost. In each race the attacker triggers a query for a new name
/// (so the cache never stops him) and sends `forged` guesses before the real answer. Returns the winning race number.
pub fn kaminsky_attack(random_port: bool, forged: u32, max_races: u64, seed: u64) -> Option<u64> {
    let mut resolver = Resolver::new(random_port, seed);
    let mut attacker = Rng::new(seed ^ 0x5eed);
    let evil = [6, 6, 6, 6];
    for race in 1..=max_races {
        let name = format!("x{race}.bank.example");
        resolver.ask(&name);
        for _ in 0..forged {
            let id = attacker.below(1 << 16) as u16;
            let port = if random_port {
                32_768 + attacker.below(EPHEMERAL_PORTS) as u16
            } else {
                FIXED_PORT
            };
            if resolver.answer(&name, id, port, evil) {
                return Some(race);
            }
        }
        let (id, port) = resolver.outstanding(&name)?;
        resolver.answer(&name, id, port, [93, 184, 216, 34]);
    }
    None
}

/// Mean number of races: the guess space over the guesses per race.
pub fn expected_races(random_port: bool, forged: u32) -> f64 {
    let ports = if random_port { EPHEMERAL_PORTS as f64 } else { 1.0 };
    65_536.0 * ports / forged as f64
}
// --8<-- [end:race]

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cache_and_matching() {
        let mut r = Resolver::new(false, 1);
        assert_eq!(r.ask("a.example"), None);
        let (id, port) = r.outstanding("a.example").unwrap();
        assert!(!r.answer("a.example", id.wrapping_add(1), port, [1, 1, 1, 1]));
        assert!(r.answer("a.example", id, port, [1, 2, 3, 4]));
        assert!(!r.answer("a.example", id, port, [6, 6, 6, 6])); // query closed
        assert_eq!(r.ask("a.example"), Some([1, 2, 3, 4]));
    }

    #[test]
    fn fixed_port_falls_in_hundreds_of_races() {
        // 100 forged answers per race against 65536 IDs: about 655 races on average.
        let mean = (0..30)
            .map(|s| kaminsky_attack(false, 100, 1_000_000, s).unwrap() as f64)
            .sum::<f64>()
            / 30.0;
        assert!((mean / expected_races(false, 100) - 1.0).abs() < 0.4, "{mean}");
    }

    #[test]
    fn random_port_resists() {
        assert!(expected_races(true, 100) > 1.8e7);
        assert_eq!(kaminsky_attack(true, 100, 20_000, 7), None);
    }
}
