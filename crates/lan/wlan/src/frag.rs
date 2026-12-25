//! Sequence Control: the 12-bit sequence number and 4-bit fragment number of every data frame, used to drop the
//! duplicates that retransmissions create and to put fragmented MSDUs back together.

use crate::dcf::Phy;
use crate::Header;
use fdt_ethernet::Mac;
use std::collections::HashMap;

pub const MORE_FRAGMENTS: u16 = 0x0400;
pub const RETRY: u16 = 0x0800;

impl Header {
    pub fn seq(&self) -> u16 {
        self.seq_ctrl >> 4
    }
    pub fn frag(&self) -> u16 {
        self.seq_ctrl & 0xF
    }
    pub fn more_fragments(&self) -> bool {
        self.frame_control & MORE_FRAGMENTS != 0
    }
    pub fn retry(&self) -> bool {
        self.frame_control & RETRY != 0
    }
}

// --8<-- [start:fragment]
/// Split an MSDU into fragments of at most `threshold` bytes: same sequence number, fragment numbers 0, 1, …, and the
/// More Fragments bit on all but the last.
pub fn fragment(header: Header, seq: u16, msdu: &[u8], threshold: usize) -> Vec<(Header, Vec<u8>)> {
    let chunks: Vec<&[u8]> = msdu.chunks(threshold).collect();
    assert!(chunks.len() <= 16, "at most 16 fragments");
    let last = chunks.len() - 1;
    chunks
        .iter()
        .enumerate()
        .map(|(i, c)| {
            let mut h = header;
            h.seq_ctrl = (seq & 0xFFF) << 4 | i as u16;
            if i < last {
                h.frame_control |= MORE_FRAGMENTS;
            }
            (h, c.to_vec())
        })
        .collect()
}

/// The receiving side: drops duplicates and reassembles.
#[derive(Default)]
pub struct Receiver {
    /// Last Sequence Control value seen from each transmitter.
    last: HashMap<Mac, u16>,
    /// MSDU being reassembled from each transmitter: sequence number, next fragment expected, bytes so far.
    partial: HashMap<Mac, (u16, u16, Vec<u8>)>,
    pub duplicates: usize,
}

impl Receiver {
    /// A data frame arrived (and is acknowledged in any case). Returns the MSDU when it is complete.
    pub fn receive(&mut self, h: &Header, body: &[u8]) -> Option<Vec<u8>> {
        let ta = h.addr2;
        // A retransmission whose original got through (only its ACK was lost) carries the same Sequence Control.
        if h.retry() && self.last.get(&ta) == Some(&h.seq_ctrl) {
            self.duplicates += 1;
            return None;
        }
        self.last.insert(ta, h.seq_ctrl);
        let entry = self.partial.entry(ta).or_insert((h.seq(), 0, Vec::new()));
        if h.frag() == 0 {
            *entry = (h.seq(), 0, Vec::new()); // a new MSDU replaces an unfinished one
        }
        if entry.0 != h.seq() || entry.1 != h.frag() {
            return None; // out of order: a fragment is missing
        }
        entry.1 += 1;
        entry.2.extend_from_slice(body);
        if h.more_fragments() {
            return None;
        }
        self.partial.remove(&ta).map(|(_, _, msdu)| msdu)
    }
}
// --8<-- [end:fragment]

// --8<-- [start:fragtime]
/// Mean time (µs) to deliver an MSDU of `msdu_bits` cut into fragments of `frag_bits` over a channel with bit error
/// rate `ber`, one station alone. Each fragment is retransmitted until it gets through, so it costs its attempt
/// time divided by its success probability. Fragments after the first follow at SIFS, without a new backoff.
pub fn fragmented_delivery_time(phy: &Phy, msdu_bits: f64, frag_bits: f64, ber: f64) -> f64 {
    let k = (msdu_bits / frag_bits).ceil();
    let (ts, _) = phy.ts_tc(frag_bits, false);
    let backoff = (phy.cw_min as f64 - 1.0) / 2.0 * phy.slot;
    let attempt = ts - phy.difs + phy.sifs; // a fragment burst replaces DIFS with SIFS
    let p_ok = (1.0 - ber).powf(frag_bits + phy.mac_header);
    phy.difs - phy.sifs + backoff + k * attempt / p_ok
}
// --8<-- [end:fragtime]

#[cfg(test)]
mod tests {
    use super::*;

    const STA: Mac = Mac([2, 0, 0, 0, 0, 1]);
    const AP: Mac = Mac([2, 0, 0, 0, 0xA, 1]);

    fn header() -> Header {
        Header::data(true, false, [AP, STA, Mac([2, 0, 0, 0, 0, 9])], None)
    }

    #[test]
    fn fragments_and_reassembly() {
        let msdu: Vec<u8> = (0..2500u32).map(|i| i as u8).collect();
        let frags = fragment(header(), 77, &msdu, 1000);
        assert_eq!(frags.len(), 3);
        assert!(frags[0].0.more_fragments() && frags[1].0.more_fragments() && !frags[2].0.more_fragments());
        assert_eq!(
            frags.iter().map(|f| (f.0.seq(), f.0.frag())).collect::<Vec<_>>(),
            vec![(77, 0), (77, 1), (77, 2)]
        );
        let mut rx = Receiver::default();
        assert_eq!(rx.receive(&frags[0].0, &frags[0].1), None);
        // The ACK of fragment 1 is lost: the station sends it again with Retry set.
        assert_eq!(rx.receive(&frags[1].0, &frags[1].1), None);
        let mut again = frags[1].0;
        again.frame_control |= RETRY;
        assert_eq!(rx.receive(&again, &frags[1].1), None);
        assert_eq!(rx.duplicates, 1);
        assert_eq!(rx.receive(&frags[2].0, &frags[2].1), Some(msdu));
        // A missing fragment means no delivery.
        let mut rx = Receiver::default();
        rx.receive(&frags[0].0, &frags[0].1);
        assert_eq!(rx.receive(&frags[2].0, &frags[2].1), None);
    }

    #[test]
    fn fragmentation_pays_on_a_noisy_channel() {
        let phy = Phy::dot11b();
        let msdu = 12_000.0;
        let best = |ber| {
            [12_000.0, 6_000.0, 4_000.0, 2_000.0, 1_000.0]
                .into_iter()
                .min_by(|&a, &b| {
                    fragmented_delivery_time(&phy, msdu, a, ber)
                        .total_cmp(&fragmented_delivery_time(&phy, msdu, b, ber))
                })
                .unwrap()
        };
        assert_eq!(best(1e-6), 12_000.0); // clean channel: fragments only add headers
        assert!(best(1e-4) < 12_000.0); // P(frame of 1500 B lost) ≈ 70%: shorter fragments win
    }
}
