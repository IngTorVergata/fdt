//! Hidden terminals: a slot-by-slot DCF in which every station senses only the stations it can hear. All of them send
//! to one access point, which hears everybody and answers with CTS and ACK that everybody hears.

use crate::dcf::Phy;
use fdt_math::Rng;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    Rts,
    Data,
    Answer,
}

struct Tx {
    /// `None` for the access point.
    from: Option<usize>,
    start: u64,
    end: u64,
    kind: Kind,
    collided: bool,
}

// --8<-- [start:hidden]
/// Saturated stations, each sending to the AP; `hears[i][j]` says whether station `i` senses station `j`. Durations
/// are rounded up to whole slots. A frame reaches the AP only if no other station transmits during any of its slots.
/// With RTS/CTS the CTS from the AP sets the NAV of every station, hidden ones included, so only the short RTS can
/// collide. Frames are dropped after 7 retransmissions. Returns the throughput in Mb/s.
pub fn simulate_hidden(phy: &Phy, hears: &[Vec<bool>], payload: f64, rts_cts: bool, slots: u64, rng: &mut Rng) -> f64 {
    let n = hears.len();
    let len = |us: f64| (us / phy.slot).ceil().max(1.0) as u64;
    let (data, rts) = (len(phy.data_time(payload)), len(phy.control_time(phy.rts)));
    let (cts, ack) = (len(phy.control_time(phy.cts)), len(phy.control_time(phy.ack)));
    let (sifs, difs) = (len(phy.sifs), len(phy.difs));
    let cw = |stage: u32| (phy.cw_min << stage.min(phy.m)) as u64;
    let mut stage = vec![0u32; n];
    let mut counter: Vec<u64> = (0..n).map(|_| rng.below(cw(0))).collect();
    let (mut idle, mut busy_until, mut nav) = (vec![0u64; n], vec![0u64; n], vec![0u64; n]);
    let mut txs: Vec<Tx> = Vec::new();
    let mut delivered = 0u64;
    let mut outcome = |i: usize, ok: bool, stage: &mut [u32], counter: &mut [u64], rng: &mut Rng| {
        stage[i] = if ok || stage[i] >= 7 { 0 } else { stage[i] + 1 };
        counter[i] = rng.below(cw(stage[i]));
        delivered += ok as u64;
    };
    for t in 0..slots {
        txs.retain(|x| x.end > t);
        // The AP cannot receive two stations at once, nor while it is transmitting itself.
        let on_air: Vec<usize> = (0..txs.len()).filter(|&k| txs[k].start <= t).collect();
        let stations = on_air.iter().filter(|&&k| txs[k].from.is_some()).count();
        if stations >= 2 || (stations == 1 && on_air.len() > 1) {
            on_air.iter().for_each(|&k| txs[k].collided = true);
        }
        // Senses before anyone reacts to this slot.
        let sensed: Vec<bool> = (0..n)
            .map(|i| {
                nav[i] > t
                    || on_air
                        .iter()
                        .any(|&k| txs[k].from.map_or(true, |j| j != i && hears[i][j]))
            })
            .collect();
        // Frames that end with this slot.
        let mut answers = vec![];
        for x in txs.iter().filter(|x| x.end == t + 1) {
            let Some(i) = x.from else { continue };
            match (x.kind, x.collided) {
                (Kind::Rts, false) => {
                    let cts_start = t + 1 + sifs;
                    let data_start = cts_start + cts + sifs;
                    let done = data_start + data + sifs + ack;
                    answers.push((None, cts_start, cts, Kind::Answer));
                    answers.push((Some(i), data_start, data, Kind::Data));
                    for j in (0..n).filter(|&j| j != i) {
                        nav[j] = nav[j].max(done); // from the CTS (everybody) or the RTS (those who hear i)
                    }
                    busy_until[i] = u64::MAX;
                }
                (Kind::Data, false) => {
                    answers.push((None, t + 1 + sifs, ack, Kind::Answer));
                    busy_until[i] = t + 1 + sifs + ack;
                    outcome(i, true, &mut stage, &mut counter, rng);
                }
                (_, true) => {
                    // No CTS or no ACK: the station notices after the time-out and backs off again.
                    busy_until[i] = t + 1 + sifs + if x.kind == Kind::Rts { cts } else { ack };
                    outcome(i, false, &mut stage, &mut counter, rng);
                }
                _ => {}
            }
        }
        for (from, start, d, kind) in answers {
            txs.push(Tx {
                from,
                start,
                end: start + d,
                kind,
                collided: false,
            });
        }
        // Contention: DIFS of idle medium, then one backoff slot per idle slot.
        let free: Vec<usize> = (0..n).filter(|&i| t >= busy_until[i]).collect();
        for i in free {
            if sensed[i] {
                idle[i] = 0;
                continue;
            }
            idle[i] += 1;
            if idle[i] <= difs {
                continue;
            }
            if counter[i] > 0 {
                counter[i] -= 1;
                continue;
            }
            let (kind, d) = if rts_cts { (Kind::Rts, rts) } else { (Kind::Data, data) };
            txs.push(Tx {
                from: Some(i),
                start: t + 1,
                end: t + 1 + d,
                kind,
                collided: false,
            });
            busy_until[i] = u64::MAX;
            idle[i] = 0;
        }
    }
    delivered as f64 * payload / (slots as f64 * phy.slot)
}
// --8<-- [end:hidden]

/// Two groups of `k` stations on opposite sides of the AP: each station hears its own group only.
pub fn two_groups(k: usize, hidden: bool) -> Vec<Vec<bool>> {
    (0..2 * k)
        .map(|i| (0..2 * k).map(|j| !hidden || i / k == j / k).collect())
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dcf::bianchi_throughput;

    #[test]
    fn everybody_hears_everybody_matches_the_model() {
        let phy = Phy::dot11b();
        let mut rng = Rng::new(1);
        for rts in [false, true] {
            let sim = simulate_hidden(&phy, &two_groups(5, false), 12_000.0, rts, 1_000_000, &mut rng);
            let model = bianchi_throughput(&phy, 10, 12_000.0, rts);
            assert!((sim / model - 1.0).abs() < 0.1, "rts={rts}: {sim} vs {model}");
        }
    }

    #[test]
    fn rts_cts_rescues_hidden_terminals() {
        let phy = Phy::dot11b();
        let mut rng = Rng::new(2);
        let run =
            |hidden, rts, rng: &mut Rng| simulate_hidden(&phy, &two_groups(5, hidden), 12_000.0, rts, 1_000_000, rng);
        let (basic, basic_hidden) = (run(false, false, &mut rng), run(true, false, &mut rng));
        let (rts, rts_hidden) = (run(false, true, &mut rng), run(true, true, &mut rng));
        assert!(basic_hidden < 0.5 * basic, "{basic_hidden} vs {basic}");
        assert!(rts_hidden > 0.8 * rts, "{rts_hidden} vs {rts}");
        assert!(rts_hidden > basic_hidden);
    }
}
