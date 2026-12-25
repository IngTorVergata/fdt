//! The 802.11 MAC header: frame control, duration, up to four addresses, sequence control.

use fdt_ethernet::Mac;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Header {
    /// Frame control, as a little-endian 16-bit value: version (bits 0–1), type (2–3), subtype (4–7), ToDS (8),
    /// FromDS (9), More Fragments, Retry, Power Management, More Data, Protected, Order.
    pub frame_control: u16,
    /// Microseconds the medium stays reserved after this frame: other stations load it into their NAV.
    pub duration: u16,
    pub addr1: Mac,
    pub addr2: Mac,
    pub addr3: Mac,
    pub seq_ctrl: u16,
    /// Present only when ToDS = FromDS = 1 (wireless distribution system).
    pub addr4: Option<Mac>,
}

/// The roles that the address fields play, decoded from ToDS/FromDS.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Addresses {
    /// Receiver: the next radio hop.
    pub receiver: Mac,
    /// Transmitter: the radio that sent this frame.
    pub transmitter: Mac,
    /// Final destination and original source of the frame.
    pub destination: Mac,
    pub source: Mac,
    pub bssid: Option<Mac>,
}

pub const TYPE_DATA: u16 = 2;

impl Header {
    pub fn data(to_ds: bool, from_ds: bool, addr: [Mac; 3], addr4: Option<Mac>) -> Header {
        Header {
            frame_control: TYPE_DATA << 2 | (to_ds as u16) << 8 | (from_ds as u16) << 9,
            duration: 0,
            addr1: addr[0],
            addr2: addr[1],
            addr3: addr[2],
            seq_ctrl: 0,
            addr4,
        }
    }
    pub fn to_ds(&self) -> bool {
        self.frame_control & 0x100 != 0
    }
    pub fn from_ds(&self) -> bool {
        self.frame_control & 0x200 != 0
    }

    // --8<-- [start:roles]
    /// | ToDS | FromDS | Addr1 | Addr2 | Addr3 | Addr4 | case |
    /// |---|---|---|---|---|---|---|
    /// | 0 | 0 | DA | SA | BSSID | – | IBSS / ad hoc |
    /// | 0 | 1 | DA | BSSID | SA | – | AP → station |
    /// | 1 | 0 | BSSID | SA | DA | – | station → AP |
    /// | 1 | 1 | RA | TA | DA | SA | AP → AP (WDS) |
    pub fn addresses(&self) -> Addresses {
        let (a1, a2, a3) = (self.addr1, self.addr2, self.addr3);
        let (destination, source, bssid) = match (self.to_ds(), self.from_ds()) {
            (false, false) => (a1, a2, Some(a3)),
            (false, true) => (a1, a3, Some(a2)),
            (true, false) => (a3, a2, Some(a1)),
            (true, true) => (a3, self.addr4.unwrap_or(a2), None),
        };
        Addresses {
            receiver: a1,
            transmitter: a2,
            destination,
            source,
            bssid,
        }
    }
    // --8<-- [end:roles]

    pub fn encode(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(30);
        out.extend_from_slice(&self.frame_control.to_le_bytes());
        out.extend_from_slice(&self.duration.to_le_bytes());
        for a in [self.addr1, self.addr2, self.addr3] {
            out.extend_from_slice(&a.0);
        }
        out.extend_from_slice(&self.seq_ctrl.to_le_bytes());
        if let Some(a) = self.addr4 {
            out.extend_from_slice(&a.0);
        }
        out
    }

    pub fn decode(b: &[u8]) -> Option<Header> {
        let mac = |i: usize| Some(Mac(b.get(i..i + 6)?.try_into().ok()?));
        let u16le = |i: usize| Some(u16::from_le_bytes(b.get(i..i + 2)?.try_into().ok()?));
        let frame_control = u16le(0)?;
        let wds = frame_control & 0x300 == 0x300;
        Some(Header {
            frame_control,
            duration: u16le(2)?,
            addr1: mac(4)?,
            addr2: mac(10)?,
            addr3: mac(16)?,
            seq_ctrl: u16le(22)?,
            addr4: if wds { Some(mac(24)?) } else { None },
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const STA1: Mac = Mac([2, 0, 0, 0, 0, 1]);
    const STA2: Mac = Mac([2, 0, 0, 0, 0, 2]);
    const AP1: Mac = Mac([2, 0, 0, 0, 0xA, 1]);
    const AP2: Mac = Mac([2, 0, 0, 0, 0xA, 2]);

    #[test]
    fn station_to_station_through_the_ap() {
        // STA1 → AP1: ToDS. Then AP1 → STA2 in the same BSS: FromDS.
        let up = Header::data(true, false, [AP1, STA1, STA2], None).addresses();
        assert_eq!(
            (up.receiver, up.source, up.destination, up.bssid),
            (AP1, STA1, STA2, Some(AP1))
        );
        let down = Header::data(false, true, [STA2, AP1, STA1], None).addresses();
        assert_eq!((down.transmitter, down.source, down.destination), (AP1, STA1, STA2));
    }

    #[test]
    fn wds_needs_four_addresses() {
        // Across a wireless bridge, the two radio hops (AP1 → AP2) differ from the two end points (STA1 → STA2).
        let h = Header::data(true, true, [AP2, AP1, STA2], Some(STA1));
        let a = h.addresses();
        assert_eq!(
            (a.receiver, a.transmitter, a.destination, a.source),
            (AP2, AP1, STA2, STA1)
        );
        let bytes = h.encode();
        assert_eq!(bytes.len(), 30);
        assert_eq!(Header::decode(&bytes), Some(h));
    }

    #[test]
    fn three_address_header_is_24_bytes() {
        let h = Header::data(false, false, [STA2, STA1, AP1], None);
        assert_eq!(h.encode().len(), 24);
        assert_eq!(h.encode()[0], 0x08); // data frame
        assert_eq!(Header::decode(&h.encode()), Some(h));
        assert_eq!(Header::decode(&h.encode()[..20]), None);
    }
}
