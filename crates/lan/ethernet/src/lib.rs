//! Sections 2.1 and 2.2 — Ethernet: MAC addresses, the frame with padding, VLAN tag and CRC-32 FCS, preamble and line
//! codes (Manchester, 4B/5B with NRZI), LLC/SNAP, the learning switch (learning, forwarding, filtering, flooding,
//! aging, table overflow), store-and-forward vs cut-through, TCAM lookup and the Spanning Tree Protocol.

pub mod line;
pub mod stp;
pub mod tcam;
pub mod vlan;

use fdt_coding::crc::CRC32;
use std::collections::HashMap;
use std::fmt;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Mac(pub [u8; 6]);

impl Mac {
    pub const BROADCAST: Mac = Mac([0xFF; 6]);
    /// Group addresses (broadcast included) have the I/G bit, the least significant bit of the first byte, set:
    /// it is the very first bit on the wire.
    pub fn is_group(self) -> bool {
        self.0[0] & 1 == 1
    }
    /// Locally administered (U/L bit) rather than assigned by the manufacturer (OUI).
    pub fn is_local(self) -> bool {
        self.0[0] & 2 == 2
    }
}

impl fmt::Display for Mac {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        let [a, b, c, d, e, g] = self.0;
        write!(f, "{a:02x}:{b:02x}:{c:02x}:{d:02x}:{e:02x}:{g:02x}")
    }
}

pub const MIN_PAYLOAD: usize = 46;
/// EtherType value that announces an 802.1Q tag.
pub const TPID_VLAN: u16 = 0x8100;
pub const MAX_PAYLOAD: usize = 1500;
/// Preamble (7 × `0x55`) and start frame delimiter `0xD5`: 64 bits to let the receiver lock its clock.
pub const PREAMBLE: [u8; 8] = [0x55, 0x55, 0x55, 0x55, 0x55, 0x55, 0x55, 0xD5];

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Frame {
    pub dst: Mac,
    pub src: Mac,
    /// 802.1Q tag control information (3 bits of priority, 1 DEI, 12 bits of VLAN ID), if the frame is tagged.
    pub vlan: Option<u16>,
    /// EtherType (≥ 0x0600) or, in 802.3 framing, the payload length.
    pub ethertype: u16,
    pub payload: Vec<u8>,
}

#[derive(Debug, PartialEq, Eq)]
pub enum FrameError {
    TooShort,
    TooLong,
    BadFcs,
}

// --8<-- [start:frame]
impl Frame {
    /// Header, payload padded to 46 bytes, FCS (CRC-32 over everything before it, least significant byte first).
    /// The result is 64 to 1518 bytes, preamble excluded.
    pub fn encode(&self) -> Result<Vec<u8>, FrameError> {
        if self.payload.len() > MAX_PAYLOAD {
            return Err(FrameError::TooLong);
        }
        let mut out = Vec::with_capacity(18 + self.payload.len().max(MIN_PAYLOAD));
        out.extend_from_slice(&self.dst.0);
        out.extend_from_slice(&self.src.0);
        if let Some(tci) = self.vlan {
            out.extend_from_slice(&TPID_VLAN.to_be_bytes());
            out.extend_from_slice(&tci.to_be_bytes());
        }
        out.extend_from_slice(&self.ethertype.to_be_bytes());
        out.extend_from_slice(&self.payload);
        // The 4-byte tag counts towards the 64-byte minimum.
        let header = out.len() - self.payload.len();
        out.resize(header + self.payload.len().max(MIN_PAYLOAD + 14 - header), 0);
        let fcs = CRC32.checksum(&out) as u32;
        out.extend_from_slice(&fcs.to_le_bytes());
        Ok(out)
    }

    /// Check the FCS and split the fields. The padding stays in the payload: only the upper layer knows its length.
    pub fn decode(bytes: &[u8]) -> Result<Frame, FrameError> {
        if bytes.len() < 64 {
            return Err(FrameError::TooShort);
        }
        if bytes.len() > 1522 {
            return Err(FrameError::TooLong);
        }
        let (body, fcs) = bytes.split_at(bytes.len() - 4);
        if CRC32.checksum(body) as u32 != u32::from_le_bytes(fcs.try_into().unwrap()) {
            return Err(FrameError::BadFcs);
        }
        let tagged = u16::from_be_bytes([body[12], body[13]]) == TPID_VLAN;
        let at = if tagged { 16 } else { 12 };
        Ok(Frame {
            dst: Mac(body[0..6].try_into().unwrap()),
            src: Mac(body[6..12].try_into().unwrap()),
            vlan: tagged.then(|| u16::from_be_bytes([body[14], body[15]])),
            ethertype: u16::from_be_bytes([body[at], body[at + 1]]),
            payload: body[at + 2..].to_vec(),
        })
    }

    /// Values below 0x0600 are a length (IEEE 802.3 framing, an LLC header follows), not a protocol type.
    pub fn is_length(&self) -> bool {
        self.ethertype < 0x0600
    }

    /// VLAN ID (the low 12 bits of the tag).
    pub fn vlan_id(&self) -> Option<u16> {
        self.vlan.map(|tci| tci & 0x0FFF)
    }
}
// --8<-- [end:frame]

// --8<-- [start:llc]
/// The 802.2 LLC header that follows a length field: destination and source service access points and a control
/// byte. `DSAP = SSAP = 0xAA` with control `0x03` announces a SNAP header: a 3-byte OUI and a 2-byte EtherType, the
/// way to carry IP over 802.3 framing (and over 802.11).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Llc {
    Plain { dsap: u8, ssap: u8, control: u8 },
    Snap { oui: [u8; 3], ethertype: u16 },
}

/// SAP of the Spanning Tree Protocol: BPDUs travel in plain LLC frames.
pub const SAP_STP: u8 = 0x42;

impl Frame {
    /// An 802.3 frame: the type field holds the length of the LLC header plus data.
    pub fn with_llc(dst: Mac, src: Mac, llc: Llc, data: &[u8]) -> Frame {
        let mut payload = match llc {
            Llc::Plain { dsap, ssap, control } => vec![dsap, ssap, control],
            Llc::Snap { oui, ethertype } => {
                let [hi, lo] = ethertype.to_be_bytes();
                vec![0xAA, 0xAA, 0x03, oui[0], oui[1], oui[2], hi, lo]
            }
        };
        payload.extend_from_slice(data);
        Frame {
            dst,
            src,
            vlan: None,
            ethertype: payload.len() as u16,
            payload,
        }
    }

    /// For 802.3 framing: the LLC header and the data after it. The length field is what removes the padding, which
    /// an EtherType frame cannot do.
    pub fn llc(&self) -> Option<(Llc, &[u8])> {
        if !self.is_length() {
            return None;
        }
        let p = self.payload.get(..self.ethertype as usize)?;
        match *p {
            [0xAA, 0xAA, 0x03, a, b, c, hi, lo, ref data @ ..] => Some((
                Llc::Snap {
                    oui: [a, b, c],
                    ethertype: u16::from_be_bytes([hi, lo]),
                },
                data,
            )),
            [dsap, ssap, control, ref data @ ..] => Some((Llc::Plain { dsap, ssap, control }, data)),
            _ => None,
        }
    }
}
// --8<-- [end:llc]

/// Manchester coding (IEEE 802.3): each bit becomes two half-bit levels with a transition in the middle,
/// `1` = low→high, `0` = high→low. Bytes go least significant bit first. Twice the baud rate, but self-clocking.
pub fn manchester(bytes: &[u8]) -> Vec<u8> {
    bytes
        .iter()
        .flat_map(|&b| (0..8).map(move |i| (b >> i) & 1))
        .flat_map(|bit| if bit == 1 { [0, 1] } else { [1, 0] })
        .collect()
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Decision {
    /// Send on one port only.
    Forward(u16),
    /// Destination on the same port it came from: drop it, the segment already saw it.
    Filter,
    /// Unknown, broadcast or multicast destination: send on every other port.
    Flood(Vec<u16>),
    /// Port security: a new source address on a port that already has its maximum. The frame is dropped.
    Violation,
}

// --8<-- [start:switch]
/// A transparent learning bridge / switch.
#[derive(Debug)]
pub struct LearningSwitch {
    ports: u16,
    aging_s: f64,
    capacity: usize,
    max_per_port: usize,
    table: HashMap<Mac, (u16, f64)>,
}

impl LearningSwitch {
    pub fn new(ports: u16, aging_s: f64) -> Self {
        Self::with_capacity(ports, aging_s, usize::MAX)
    }

    /// A switch whose table holds at most `capacity` addresses (real CAM tables are finite).
    pub fn with_capacity(ports: u16, aging_s: f64, capacity: usize) -> Self {
        LearningSwitch {
            ports,
            aging_s,
            capacity,
            max_per_port: usize::MAX,
            table: HashMap::new(),
        }
    }

    /// Port security: each port may learn at most `max` addresses; a frame from one more is dropped. This defeats MAC
    /// flooding, whose fake sources all enter through the attacker's port.
    pub fn port_security(mut self, max: usize) -> Self {
        self.max_per_port = max;
        self
    }

    pub fn receive(&mut self, in_port: u16, src: Mac, dst: Mac, now: f64) -> Decision {
        // Learning: the source lives behind the port the frame came from (refreshes the entry, handles moves).
        let limited = self.max_per_port != usize::MAX;
        if limited && !src.is_group() && self.table.get(&src).map(|e| e.0) != Some(in_port) {
            let on_port = self.entries(now).iter().filter(|e| e.1 == in_port).count();
            if on_port >= self.max_per_port {
                return Decision::Violation;
            }
        }
        if !src.is_group() {
            if self.table.len() >= self.capacity && !self.table.contains_key(&src) {
                let aging = self.aging_s;
                self.table.retain(|_, &mut (_, t)| now - t <= aging);
            }
            // A full table cannot learn: frames to the new address will be flooded (MAC flooding attack).
            if self.table.len() < self.capacity || self.table.contains_key(&src) {
                self.table.insert(src, (in_port, now));
            }
        }
        let flood = || Decision::Flood((0..self.ports).filter(|&p| p != in_port).collect());
        if dst.is_group() {
            return flood();
        }
        match self.table.get(&dst) {
            Some(&(port, seen)) if now - seen <= self.aging_s => {
                if port == in_port {
                    Decision::Filter
                } else {
                    Decision::Forward(port)
                }
            }
            _ => flood(),
        }
    }

    /// Learned addresses that have not expired yet.
    pub fn entries(&self, now: f64) -> Vec<(Mac, u16)> {
        let mut v: Vec<_> = self
            .table
            .iter()
            .filter(|(_, &(_, t))| now - t <= self.aging_s)
            .map(|(&m, &(p, _))| (m, p))
            .collect();
        v.sort_by_key(|&(m, _)| m.0);
        v
    }
}
// --8<-- [end:switch]

// --8<-- [start:portqueue]
/// An output port with room for `buffer` frames (the one being sent included), fed by `inputs` ports that each send
/// Poisson traffic of `load_per_input` (in frame times of the output link). Frame lengths are exponential, or all
/// equal if `fixed_size`. Returns the fraction of frames dropped because the buffer was full.
pub fn simulate_output_port(
    inputs: usize,
    load_per_input: f64,
    buffer: usize,
    frames: usize,
    fixed_size: bool,
    rng: &mut fdt_math::Rng,
) -> f64 {
    let rate = inputs as f64 * load_per_input; // the sum of independent Poisson streams is Poisson
    let mut departures = std::collections::VecDeque::new();
    let (mut t, mut lost) = (0.0, 0);
    for _ in 0..frames {
        t += rng.exponential(rate);
        while departures.front().is_some_and(|&d| d <= t) {
            departures.pop_front();
        }
        if departures.len() >= buffer {
            lost += 1;
            continue;
        }
        let service = if fixed_size { 1.0 } else { rng.exponential(1.0) };
        let start = departures.back().copied().unwrap_or(t).max(t);
        departures.push_back(start + service);
    }
    lost as f64 / frames as f64
}
// --8<-- [end:portqueue]

/// Store-and-forward: every one of the `hops` links retransmits the whole frame.
pub fn store_and_forward_delay(frame_bits: f64, rate_bps: f64, hops: u32) -> f64 {
    hops as f64 * frame_bits / rate_bps
}

/// Cut-through: each switch starts forwarding once it has read the `header_bits` it needs (the destination address).
pub fn cut_through_delay(frame_bits: f64, header_bits: f64, rate_bps: f64, hops: u32) -> f64 {
    frame_bits / rate_bps + (hops as f64 - 1.0) * header_bits / rate_bps
}

#[cfg(test)]
mod tests {
    use super::*;

    const A: Mac = Mac([0x02, 0, 0, 0, 0, 0xA]);
    const B: Mac = Mac([0x02, 0, 0, 0, 0, 0xB]);
    const C: Mac = Mac([0x02, 0, 0, 0, 0, 0xC]);

    #[test]
    fn short_frames_are_padded_to_64_bytes() {
        let f = Frame {
            dst: Mac::BROADCAST,
            src: A,
            vlan: None,
            ethertype: 0x0806,
            payload: vec![1, 2, 3],
        };
        let bytes = f.encode().unwrap();
        assert_eq!(bytes.len(), 64);
        let back = Frame::decode(&bytes).unwrap();
        assert_eq!(&back.payload[..3], &[1, 2, 3]);
        assert_eq!(back.payload.len(), MIN_PAYLOAD);
    }

    #[test]
    fn fcs_catches_corruption() {
        let f = Frame {
            dst: B,
            src: A,
            vlan: None,
            ethertype: 0x0800,
            payload: vec![0xAB; 100],
        };
        let mut bytes = f.encode().unwrap();
        assert_eq!(Frame::decode(&bytes), Ok(f));
        bytes[30] ^= 0x04;
        assert_eq!(Frame::decode(&bytes), Err(FrameError::BadFcs));
        assert_eq!(Frame::decode(&bytes[..40]), Err(FrameError::TooShort));
    }

    #[test]
    fn vlan_tag_roundtrip() {
        // Priority 5, VLAN 42.
        let f = Frame {
            dst: B,
            src: A,
            vlan: Some(5 << 13 | 42),
            ethertype: 0x0800,
            payload: vec![1; 10],
        };
        let bytes = f.encode().unwrap();
        assert_eq!(bytes.len(), 64);
        assert_eq!(&bytes[12..16], &[0x81, 0x00, 0xA0, 0x2A]);
        let back = Frame::decode(&bytes).unwrap();
        assert_eq!(
            (back.vlan_id(), back.ethertype, back.payload.len()),
            (Some(42), 0x0800, 42)
        );
        assert!(Frame { ethertype: 46, ..f }.is_length());
    }

    #[test]
    fn llc_and_snap() {
        let (a, b) = (Mac([2, 0, 0, 0, 0, 1]), Mac([2, 0, 0, 0, 0, 2]));
        // IP over SNAP: 8 bytes of LLC/SNAP, 20 of data, padded to 46 on the wire.
        let f = Frame::with_llc(
            a,
            b,
            Llc::Snap {
                oui: [0; 3],
                ethertype: 0x0800,
            },
            &[0x45; 20],
        );
        assert_eq!(f.ethertype, 28);
        let wire = Frame::decode(&f.encode().unwrap()).unwrap();
        assert_eq!(wire.payload.len(), 46);
        let (llc, data) = wire.llc().unwrap();
        assert_eq!(
            llc,
            Llc::Snap {
                oui: [0; 3],
                ethertype: 0x0800
            }
        );
        assert_eq!(data, &[0x45; 20]); // the padding is gone
                                       // A BPDU: plain LLC with the STP SAP, to the bridge group address.
        let stp = Mac([0x01, 0x80, 0xC2, 0, 0, 0]);
        let bpdu = Frame::with_llc(
            stp,
            a,
            Llc::Plain {
                dsap: SAP_STP,
                ssap: SAP_STP,
                control: 0x03,
            },
            &[0; 35],
        );
        assert!(bpdu.dst.is_group());
        assert!(matches!(bpdu.llc(), Some((Llc::Plain { dsap: SAP_STP, .. }, d)) if d.len() == 35));
        // An EtherType frame has no LLC header.
        assert_eq!(Frame { ethertype: 0x0800, ..f }.llc(), None);
    }

    #[test]
    fn mac_flooding_turns_the_switch_into_a_hub() {
        let mut sw = LearningSwitch::with_capacity(4, 300.0, 100);
        sw.receive(1, B, A, 0.0); // B learned on port 1
                                  // The attacker on port 3 fills the table with fake sources.
        for i in 0..200u16 {
            let fake = Mac([0x02, 0xBA, 0xD0, 0, (i >> 8) as u8, i as u8]);
            sw.receive(3, fake, Mac::BROADCAST, 1.0);
        }
        // C is new: the table is full, C cannot be learned, so traffic to C is flooded, attacker's port included.
        sw.receive(2, C, A, 2.0);
        assert_eq!(sw.receive(1, B, C, 3.0), Decision::Flood(vec![0, 2, 3]));
        // B was learned before the attack and is still forwarded.
        assert_eq!(sw.receive(2, C, B, 4.0), Decision::Forward(1));
    }

    #[test]
    fn output_port_is_an_mm1k_queue() {
        let mut rng = fdt_math::Rng::new(2);
        // Three ports at 30% each towards one: ρ = 0.9 on the output, 8 places.
        let sim = simulate_output_port(3, 0.3, 8, 400_000, false, &mut rng);
        let model = fdt_queueing::Mm1k {
            lambda: 0.9,
            mu: 1.0,
            k: 8,
        }
        .loss();
        assert!((sim - model).abs() < 0.005, "{sim} vs {model}");
        // Equal frame lengths queue less, so they are lost less (M/D/1/K below M/M/1/K).
        assert!(simulate_output_port(3, 0.3, 8, 400_000, true, &mut rng) < 0.5 * model);
        // Overload: above 100% the loss tends to 1 − 1/ρ whatever the buffer.
        let over = simulate_output_port(4, 0.3, 64, 400_000, false, &mut rng);
        assert!((over - (1.0 - 1.0 / 1.2)).abs() < 0.01, "{over}");
    }

    #[test]
    fn port_security_stops_mac_flooding() {
        let mut sw = LearningSwitch::with_capacity(4, 300.0, 100).port_security(2);
        sw.receive(1, B, A, 0.0);
        let dropped = (0..200u16)
            .map(|i| Mac([0x02, 0xBA, 0xD0, 0, (i >> 8) as u8, i as u8]))
            .filter(|&fake| sw.receive(3, fake, Mac::BROADCAST, 1.0) == Decision::Violation)
            .count();
        assert_eq!(dropped, 198); // the first two fakes fit the port's quota
        assert_eq!(sw.entries(1.0).len(), 3);
        // The table still has room: C is learned and traffic to it is forwarded, not flooded to the attacker.
        sw.receive(2, C, A, 2.0);
        assert_eq!(sw.receive(1, B, C, 3.0), Decision::Forward(2));
        // A known address that moves to a full port is a violation too, but refreshing on its own port is not.
        assert_eq!(sw.receive(3, B, C, 4.0), Decision::Violation);
        assert_eq!(sw.receive(1, B, C, 5.0), Decision::Forward(2));
    }

    #[test]
    fn address_bits() {
        assert!(Mac::BROADCAST.is_group() && !A.is_group() && A.is_local());
        assert_eq!(A.to_string(), "02:00:00:00:00:0a");
    }

    #[test]
    fn manchester_has_a_transition_in_every_bit() {
        let m = manchester(&[0x55]);
        assert_eq!(m.len(), 16);
        assert!(m.chunks(2).all(|c| c[0] != c[1]));
        assert_eq!(&m[..4], &[0, 1, 1, 0]); // 0x55 starts with bit 1, then 0
    }

    #[test]
    fn learning_forwarding_filtering_aging() {
        let mut sw = LearningSwitch::new(4, 300.0);
        assert_eq!(sw.receive(0, A, B, 0.0), Decision::Flood(vec![1, 2, 3])); // B unknown
        assert_eq!(sw.receive(1, B, A, 1.0), Decision::Forward(0)); // A learned
        assert_eq!(sw.receive(0, A, B, 2.0), Decision::Forward(1)); // now B too
        assert_eq!(sw.receive(0, C, A, 3.0), Decision::Filter); // A and C share port 0 (a hub behind it)
        assert_eq!(sw.receive(2, A, Mac::BROADCAST, 4.0), Decision::Flood(vec![0, 1, 3])); // and A moved to port 2
        assert_eq!(sw.receive(1, B, A, 5.0), Decision::Forward(2));
        assert_eq!(sw.receive(3, C, B, 400.0), Decision::Flood(vec![0, 1, 2])); // B aged out
        assert_eq!(sw.entries(400.0), vec![(C, 3)]);
    }

    #[test]
    fn cut_through_is_faster_on_long_paths() {
        let l = 1500.0 * 8.0;
        assert!((store_and_forward_delay(l, 1e9, 3) - 36e-6).abs() < 1e-12);
        assert!(cut_through_delay(l, 14.0 * 8.0, 1e9, 3) < 13e-6);
    }
}
