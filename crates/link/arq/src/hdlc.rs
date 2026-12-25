//! HDLC framing: flags, bit stuffing (synchronous lines), byte stuffing (asynchronous lines), the control field
//! that tells I, S and U frames apart, the 16-bit FCS, and the link procedure (connect, numbered I-frames, RR, REJ
//! or SREJ, polling with the P/F bit).

use fdt_coding::crc::CRC16_HDLC;
use std::collections::{BTreeMap, VecDeque};

pub const FLAG: u8 = 0x7E;
pub const ESCAPE: u8 = 0x7D;

// --8<-- [start:stuffing]
/// Insert a 0 after every run of five 1s, so the data can never look like the flag `01111110`.
pub fn bit_stuff(bits: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(bits.len() + bits.len() / 5);
    let mut ones = 0;
    for &b in bits {
        out.push(b);
        ones = if b == 1 { ones + 1 } else { 0 };
        if ones == 5 {
            out.push(0);
            ones = 0;
        }
    }
    out
}

/// Remove the stuffed 0s. Six 1s in a row cannot appear inside a frame: it is a flag or an abort (`None`).
pub fn bit_unstuff(bits: &[u8]) -> Option<Vec<u8>> {
    let mut out = Vec::with_capacity(bits.len());
    let mut ones = 0;
    let mut skip = false;
    for &b in bits {
        if skip {
            if b != 0 {
                return None;
            }
            skip = false;
            continue;
        }
        out.push(b);
        ones = if b == 1 { ones + 1 } else { 0 };
        if ones == 5 {
            skip = true;
            ones = 0;
        }
    }
    Some(out)
}

/// Byte stuffing for asynchronous HDLC/PPP: `0x7E` and `0x7D` become `0x7D, byte ^ 0x20`.
pub fn byte_stuff(data: &[u8]) -> Vec<u8> {
    data.iter()
        .flat_map(|&b| {
            if b == FLAG || b == ESCAPE {
                vec![ESCAPE, b ^ 0x20]
            } else {
                vec![b]
            }
        })
        .collect()
}

pub fn byte_unstuff(data: &[u8]) -> Option<Vec<u8>> {
    let mut out = Vec::with_capacity(data.len());
    let mut it = data.iter();
    while let Some(&b) = it.next() {
        out.push(if b == ESCAPE { it.next()? ^ 0x20 } else { b });
    }
    Some(out)
}
// --8<-- [end:stuffing]

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Supervisory {
    ReceiveReady,
    ReceiveNotReady,
    Reject,
    SelectiveReject,
}

/// The control field (modulo 8). Bit 1 of the standard is the least significant bit of the byte.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Control {
    /// Information frame: carries data and piggybacks the acknowledgment N(R).
    I { ns: u8, nr: u8, pf: bool },
    /// Supervisory frame: acknowledgments and flow/error control only.
    S { kind: Supervisory, nr: u8, pf: bool },
    /// Unnumbered frame: link management. `code` is the control byte with the P/F bit cleared (SABM = 0x2F, …).
    U { code: u8, pf: bool },
}

impl Control {
    pub fn encode(self) -> u8 {
        match self {
            Control::I { ns, nr, pf } => (ns & 7) << 1 | (pf as u8) << 4 | (nr & 7) << 5,
            Control::S { kind, nr, pf } => 0b01 | (kind as u8) << 2 | (pf as u8) << 4 | (nr & 7) << 5,
            Control::U { code, pf } => (code & !0x10) | 0b11 | (pf as u8) << 4,
        }
    }

    pub fn decode(c: u8) -> Control {
        let pf = c & 0x10 != 0;
        match c & 0b11 {
            0b00 | 0b10 => Control::I {
                ns: (c >> 1) & 7,
                nr: c >> 5,
                pf,
            },
            0b01 => {
                let kind = [
                    Supervisory::ReceiveReady,
                    Supervisory::ReceiveNotReady,
                    Supervisory::Reject,
                    Supervisory::SelectiveReject,
                ][((c >> 2) & 3) as usize];
                Control::S { kind, nr: c >> 5, pf }
            }
            _ => Control::U { code: c & !0x10, pf },
        }
    }

    /// Name of the common unnumbered commands and responses.
    pub fn u_name(code: u8) -> &'static str {
        match code & !0x10 {
            0x2F => "SABM",
            0x63 => "UA",
            0x43 => "DISC",
            0x0F => "DM",
            0x03 => "UI",
            0x87 => "FRMR",
            _ => "U?",
        }
    }
}

/// Address, control and information, followed by the FCS-16 (sent least significant byte first).
pub fn frame_bytes(address: u8, control: Control, info: &[u8]) -> Vec<u8> {
    let mut f = vec![address, control.encode()];
    f.extend_from_slice(info);
    let fcs = CRC16_HDLC.checksum(&f) as u16;
    f.extend_from_slice(&fcs.to_le_bytes());
    f
}

/// What goes on a synchronous line: flag, bit-stuffed frame (each byte least significant bit first), flag.
pub fn to_line(frame: &[u8]) -> Vec<u8> {
    let flag: Vec<u8> = (0..8).map(|i| (FLAG >> i) & 1).collect();
    let bits: Vec<u8> = frame.iter().flat_map(|&b| (0..8).map(move |i| (b >> i) & 1)).collect();
    [flag.clone(), bit_stuff(&bits), flag].concat()
}

/// Parse a line produced by [`to_line`]: strip the flags, unstuff, check the FCS. Returns `(address, control, info)`.
pub fn from_line(line: &[u8]) -> Option<(u8, Control, Vec<u8>)> {
    let inner = line.get(8..line.len().checked_sub(8)?)?;
    let bits = bit_unstuff(inner)?;
    if bits.len() % 8 != 0 {
        return None;
    }
    let bytes: Vec<u8> = bits
        .chunks(8)
        .map(|c| c.iter().enumerate().fold(0, |acc, (i, &b)| acc | b << i))
        .collect();
    if bytes.len() < 4 {
        return None;
    }
    let (body, fcs) = bytes.split_at(bytes.len() - 2);
    if CRC16_HDLC.checksum(body) as u16 != u16::from_le_bytes([fcs[0], fcs[1]]) {
        return None;
    }
    Some((body[0], Control::decode(body[1]), body[2..].to_vec()))
}

pub const SABM: u8 = 0x2F;
pub const UA: u8 = 0x63;
pub const DISC: u8 = 0x43;

/// A frame as the link procedure sees it: control field and information.
pub type Pdu = (Control, Vec<u8>);

// --8<-- [start:station]
/// One end of an HDLC link in asynchronous balanced mode (LAPB style), modulo 8. Recovery is Go-Back-N via REJ, or
/// selective repeat via SREJ for a station built with [`Station::selective`].
#[derive(Debug, Default)]
pub struct Station {
    pub connected: bool,
    /// Send state variable V(S) and receive state variable V(R).
    vs: u8,
    vr: u8,
    /// Sent I-frames not yet acknowledged, oldest first.
    unacked: VecDeque<(u8, Vec<u8>)>,
    /// A REJ is outstanding: do not send another until the gap is filled.
    reject_sent: bool,
    /// Selective reject: out-of-sequence frames are kept, and only the missing one is asked for.
    selective: bool,
    buffer: BTreeMap<u8, Vec<u8>>,
    /// The frame for which a SREJ was last sent.
    srej_sent: Option<u8>,
    /// We sent a poll (P = 1) and wait for the final (F = 1).
    polled: bool,
    /// I-frames sent again, for comparing REJ and SREJ.
    pub retransmissions: usize,
    pub delivered: Vec<Vec<u8>>,
}

impl Station {
    /// A station that recovers with SREJ. With modulo 8 its window is 4 (`2^(k−1)`), not 7.
    pub fn selective() -> Station {
        Station {
            selective: true,
            ..Default::default()
        }
    }

    fn window(&self) -> usize {
        if self.selective {
            4
        } else {
            7
        }
    }

    /// Checkpoint, typically when the retransmission timer expires: an RR command with P = 1. The other station must
    /// answer at once with F = 1 and its N(R), and we resend what it has not received.
    pub fn poll(&mut self) -> Pdu {
        self.polled = true;
        let s = |kind, nr, pf| Control::S { kind, nr, pf };
        (s(Supervisory::ReceiveReady, self.vr, true), vec![])
    }

    fn i_frame(&self, ns: u8, data: &[u8]) -> Pdu {
        (
            Control::I {
                ns,
                nr: self.vr,
                pf: false,
            },
            data.to_vec(),
        )
    }

    fn supervisory(&self, kind: Supervisory) -> Pdu {
        (
            Control::S {
                kind,
                nr: self.vr,
                pf: false,
            },
            vec![],
        )
    }

    pub fn connect(&mut self) -> Pdu {
        (Control::U { code: SABM, pf: true }, vec![])
    }

    pub fn disconnect(&mut self) -> Pdu {
        (Control::U { code: DISC, pf: true }, vec![])
    }

    /// Send data in an I-frame with N(S) = V(S) and N(R) = V(R) (piggybacked acknowledgment).
    pub fn send(&mut self, data: &[u8]) -> Pdu {
        assert!(self.connected, "not connected");
        assert!(self.unacked.len() < self.window(), "window full");
        let ns = self.vs;
        self.vs = (self.vs + 1) % 8;
        self.unacked.push_back((ns, data.to_vec()));
        (
            Control::I {
                ns,
                nr: self.vr,
                pf: false,
            },
            data.to_vec(),
        )
    }

    /// N(R) acknowledges every frame before it.
    fn ack(&mut self, nr: u8) {
        while self.unacked.front().is_some_and(|&(ns, _)| ns != nr) {
            self.unacked.pop_front();
        }
    }

    /// Process a received frame; returns the frames to send back.
    pub fn receive(&mut self, (control, info): Pdu) -> Vec<Pdu> {
        match control {
            Control::U { code: SABM, pf } => {
                *self = Station {
                    connected: true,
                    selective: self.selective,
                    ..Default::default()
                };
                vec![(Control::U { code: UA, pf }, vec![])]
            }
            Control::U { code: DISC, pf } => {
                self.connected = false;
                vec![(Control::U { code: UA, pf }, vec![])]
            }
            // UA answers our SABM (connect) or our DISC (disconnect).
            Control::U { code: UA, .. } => {
                self.connected = !self.connected;
                vec![]
            }
            Control::U { .. } => vec![],
            Control::I { ns, nr, .. } if self.selective => {
                self.ack(nr);
                let ahead = ns.wrapping_sub(self.vr) % 8;
                if ahead == 0 {
                    self.delivered.push(info);
                    self.vr = (self.vr + 1) % 8;
                    while let Some(d) = self.buffer.remove(&self.vr) {
                        self.delivered.push(d);
                        self.vr = (self.vr + 1) % 8;
                    }
                } else if ahead < 4 {
                    self.buffer.insert(ns, info);
                } // otherwise an old duplicate: just acknowledge again
                if self.buffer.is_empty() {
                    self.srej_sent = None;
                    vec![self.supervisory(Supervisory::ReceiveReady)]
                } else if self.srej_sent != Some(self.vr) {
                    // A gap at V(R): ask for that frame only. SREJ N(R) also acknowledges everything before it.
                    self.srej_sent = Some(self.vr);
                    vec![self.supervisory(Supervisory::SelectiveReject)]
                } else {
                    vec![]
                }
            }
            Control::I { ns, nr, .. } => {
                self.ack(nr);
                if ns == self.vr {
                    self.delivered.push(info);
                    self.vr = (self.vr + 1) % 8;
                    self.reject_sent = false;
                    vec![(
                        Control::S {
                            kind: Supervisory::ReceiveReady,
                            nr: self.vr,
                            pf: false,
                        },
                        vec![],
                    )]
                } else if !self.reject_sent {
                    // Out of sequence: a frame was lost. Ask for everything from V(R) once.
                    self.reject_sent = true;
                    vec![(
                        Control::S {
                            kind: Supervisory::Reject,
                            nr: self.vr,
                            pf: false,
                        },
                        vec![],
                    )]
                } else {
                    vec![]
                }
            }
            Control::S {
                kind: Supervisory::Reject,
                nr,
                ..
            } => {
                self.ack(nr);
                // Go back: retransmit every unacknowledged frame, with the current N(R).
                self.resend_all()
            }
            Control::S {
                kind: Supervisory::SelectiveReject,
                nr,
                ..
            } => {
                self.ack(nr);
                // Only the frame asked for, which is now the oldest unacknowledged one.
                let first = self.unacked.front().cloned();
                first
                    .map(|(ns, d)| {
                        self.retransmissions += 1;
                        vec![self.i_frame(ns, &d)]
                    })
                    .unwrap_or_default()
            }
            Control::S { nr, pf: true, .. } if self.polled => {
                // The final answer to our poll: everything from N(R) on did not arrive.
                self.polled = false;
                self.ack(nr);
                self.resend_all()
            }
            Control::S { pf: true, .. } => {
                // A poll from the other side: answer at once with F = 1 and our V(R).
                let mut rr = self.supervisory(Supervisory::ReceiveReady);
                rr.0 = Control::S {
                    kind: Supervisory::ReceiveReady,
                    nr: self.vr,
                    pf: true,
                };
                vec![rr]
            }
            Control::S { nr, .. } => {
                self.ack(nr);
                vec![]
            }
        }
    }

    fn resend_all(&mut self) -> Vec<Pdu> {
        self.retransmissions += self.unacked.len();
        self.unacked.iter().map(|(ns, d)| self.i_frame(*ns, d)).collect()
    }

    /// Frames sent but not acknowledged yet.
    pub fn outstanding(&self) -> usize {
        self.unacked.len()
    }
}
// --8<-- [end:station]

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stuffing_breaks_every_run_of_ones() {
        let data = vec![0, 1, 1, 1, 1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1];
        let s = bit_stuff(&data);
        assert_eq!(s, vec![0, 1, 1, 1, 1, 1, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1, 0]);
        assert!(!s.windows(6).any(|w| w == [1, 1, 1, 1, 1, 1]));
        assert_eq!(bit_unstuff(&s), Some(data));
        assert_eq!(bit_unstuff(&[1, 1, 1, 1, 1, 1]), None);
    }

    #[test]
    fn byte_stuffing_roundtrip() {
        let data = [0x01, FLAG, 0x02, ESCAPE, 0x03];
        let s = byte_stuff(&data);
        assert_eq!(s, vec![0x01, 0x7D, 0x5E, 0x02, 0x7D, 0x5D, 0x03]);
        assert!(!s.contains(&FLAG));
        assert_eq!(byte_unstuff(&s), Some(data.to_vec()));
    }

    #[test]
    fn control_field_roundtrip() {
        for c in 0..=255u8 {
            assert_eq!(Control::decode(c).encode(), c);
        }
        assert_eq!(Control::decode(0x3F), Control::U { code: 0x2F, pf: true });
        assert_eq!(Control::u_name(0x73), "UA");
        assert_eq!(
            Control::decode(0b1010_1001),
            Control::S {
                kind: Supervisory::Reject,
                nr: 5,
                pf: false
            }
        );
    }

    #[test]
    fn a_session_with_a_lost_frame() {
        let (mut a, mut b) = (Station::default(), Station::default());
        let sabm = a.connect();
        let ua = b.receive(sabm);
        assert!(b.connected);
        a.receive(ua[0].clone());
        assert!(a.connected);
        // Frames 0 and 1 arrive; B acknowledges both with RR, N(R) = 2.
        for d in [b"zero".to_vec(), b"one".to_vec()] {
            let f = a.send(&d);
            for r in b.receive(f) {
                a.receive(r);
            }
        }
        assert_eq!(a.outstanding(), 0);
        // Frame 2 is corrupted on the line (never reaches B); frame 3 arrives out of sequence: REJ, N(R) = 2.
        let _lost = a.send(b"two");
        let f3 = a.send(b"three");
        let rej = b.receive(f3);
        assert_eq!(
            rej,
            vec![(
                Control::S {
                    kind: Supervisory::Reject,
                    nr: 2,
                    pf: false
                },
                vec![]
            )]
        );
        // A goes back and resends 2 and 3; B delivers them in order and acknowledges with RR, N(R) = 4.
        let resent = a.receive(rej[0].clone());
        assert_eq!(resent.len(), 2);
        let mut last = vec![];
        for f in resent {
            last = b.receive(f);
        }
        assert_eq!(
            last,
            vec![(
                Control::S {
                    kind: Supervisory::ReceiveReady,
                    nr: 4,
                    pf: false
                },
                vec![]
            )]
        );
        a.receive(last[0].clone());
        assert_eq!(a.outstanding(), 0);
        assert_eq!(
            b.delivered,
            vec![b"zero".to_vec(), b"one".to_vec(), b"two".to_vec(), b"three".to_vec()]
        );
        // Disconnect.
        let ua = b.receive(a.disconnect());
        a.receive(ua[0].clone());
        assert!(!a.connected && !b.connected);
    }

    fn connected(mut a: Station, mut b: Station) -> (Station, Station) {
        let ua = b.receive(a.connect());
        a.receive(ua[0].clone());
        (a, b)
    }

    #[test]
    fn selective_reject_resends_only_the_lost_frame() {
        let (mut a, mut b) = connected(Station::selective(), Station::selective());
        let frames: Vec<Pdu> = (0..4u8).map(|i| a.send(&[i])).collect();
        let mut replies = vec![];
        for (i, f) in frames.into_iter().enumerate() {
            if i != 1 {
                replies.extend(b.receive(f)); // frame 1 is lost
            }
        }
        // RR 1 after frame 0, then one SREJ 1 (frame 3 is buffered silently).
        let kinds: Vec<_> = replies.iter().map(|r| r.0).collect();
        assert_eq!(
            kinds[1],
            Control::S {
                kind: Supervisory::SelectiveReject,
                nr: 1,
                pf: false
            }
        );
        assert_eq!(kinds.len(), 2);
        let mut resent = vec![];
        for r in replies {
            resent.extend(a.receive(r));
        }
        assert_eq!(resent.len(), 1); // only frame 1, not 1, 2, 3 as with REJ
        assert_eq!(a.retransmissions, 1);
        let rr = b.receive(resent.remove(0));
        assert_eq!(
            rr[0].0,
            Control::S {
                kind: Supervisory::ReceiveReady,
                nr: 4,
                pf: false
            }
        );
        a.receive(rr[0].clone());
        assert_eq!(b.delivered, (0..4u8).map(|i| vec![i]).collect::<Vec<_>>());
        assert_eq!(a.outstanding(), 0);
    }

    #[test]
    fn poll_recovers_a_lost_last_frame() {
        // The last frame of a burst is lost: no later frame reveals the gap, so neither REJ nor SREJ can start.
        let (mut a, mut b) = connected(Station::default(), Station::default());
        for r in b.receive(a.send(b"first")) {
            a.receive(r);
        }
        let _lost = a.send(b"last");
        // The timer expires: A polls, B answers RR with F = 1 and N(R) = 1, A resends frame 1.
        let fin = b.receive(a.poll());
        assert_eq!(
            fin[0].0,
            Control::S {
                kind: Supervisory::ReceiveReady,
                nr: 1,
                pf: true
            }
        );
        let resent = a.receive(fin[0].clone());
        assert_eq!(resent.len(), 1);
        for r in b.receive(resent[0].clone()) {
            a.receive(r);
        }
        assert_eq!(b.delivered, vec![b"first".to_vec(), b"last".to_vec()]);
        assert_eq!(a.outstanding(), 0);
    }

    #[test]
    fn sequence_numbers_wrap_modulo_8() {
        let (mut a, mut b) = (Station::default(), Station::default());
        let ua = b.receive(a.connect());
        a.receive(ua[0].clone());
        for i in 0..20u8 {
            let f = a.send(&[i]);
            for r in b.receive(f) {
                a.receive(r);
            }
        }
        assert_eq!(b.delivered.len(), 20);
        assert_eq!(a.outstanding(), 0);
    }

    #[test]
    fn frame_over_a_synchronous_line() {
        let info = [0x7E, 0xFF, 0xFF, 0x00, 0x7D];
        let control = Control::I { ns: 3, nr: 6, pf: true };
        let line = to_line(&frame_bytes(0x03, control, &info));
        assert_eq!(from_line(&line), Some((0x03, control, info.to_vec())));
        // One flipped bit and the FCS (or the unstuffing) rejects the frame.
        let mut bad = line.clone();
        bad[20] ^= 1;
        assert_eq!(from_line(&bad), None);
    }
}
