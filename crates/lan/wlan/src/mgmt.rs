//! Management frames (beacon, probe, authentication, association, reassociation, deauthentication) with their codec,
//! and the association state machine of the access point.

use crate::Header;
use fdt_ethernet::Mac;
use std::collections::HashMap;

// --8<-- [start:frames]
/// The body of a management frame (type 0). Only the fields and information elements used here are modelled: the
/// SSID element (ID 0) and, in beacons and probe responses, the beacon interval in time units of 1024 µs.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Mgmt {
    AssocRequest {
        ssid: String,
    },
    AssocResponse {
        status: u16,
        aid: u16,
    },
    ReassocRequest {
        ssid: String,
        current_ap: Mac,
    },
    ReassocResponse {
        status: u16,
        aid: u16,
    },
    /// An empty SSID is the wildcard: "every network, answer".
    ProbeRequest {
        ssid: String,
    },
    ProbeResponse {
        ssid: String,
        interval_tu: u16,
    },
    Beacon {
        ssid: String,
        interval_tu: u16,
    },
    Disassoc {
        reason: u16,
    },
    /// Open System authentication: sequence 1 from the station, 2 with the status from the AP.
    Auth {
        seq: u16,
        status: u16,
    },
    Deauth {
        reason: u16,
    },
}

/// Reason code 6: a class 2 frame (association) from a station that is not authenticated.
pub const REASON_NOT_AUTHENTICATED: u16 = 6;
/// Reason code 7: a class 3 frame (data) from a station that is not associated.
pub const REASON_NOT_ASSOCIATED: u16 = 7;

impl Mgmt {
    pub fn subtype(&self) -> u16 {
        match self {
            Mgmt::AssocRequest { .. } => 0,
            Mgmt::AssocResponse { .. } => 1,
            Mgmt::ReassocRequest { .. } => 2,
            Mgmt::ReassocResponse { .. } => 3,
            Mgmt::ProbeRequest { .. } => 4,
            Mgmt::ProbeResponse { .. } => 5,
            Mgmt::Beacon { .. } => 8,
            Mgmt::Disassoc { .. } => 10,
            Mgmt::Auth { .. } => 11,
            Mgmt::Deauth { .. } => 12,
        }
    }

    /// Header (ToDS = FromDS = 0: addresses are destination, source and BSSID) followed by the body.
    pub fn encode(&self, da: Mac, sa: Mac, bssid: Mac) -> Vec<u8> {
        let mut h = Header::data(false, false, [da, sa, bssid], None);
        h.frame_control = self.subtype() << 4; // type 0
        let mut out = h.encode();
        let ssid_ie = |out: &mut Vec<u8>, s: &str| {
            out.extend_from_slice(&[0, s.len() as u8]);
            out.extend_from_slice(s.as_bytes());
        };
        let le = |out: &mut Vec<u8>, v: u16| out.extend_from_slice(&v.to_le_bytes());
        const CAPABILITY_ESS: u16 = 1;
        match self {
            Mgmt::AssocRequest { ssid } => {
                le(&mut out, CAPABILITY_ESS);
                le(&mut out, 10); // listen interval, in beacons
                ssid_ie(&mut out, ssid);
            }
            Mgmt::ReassocRequest { ssid, current_ap } => {
                le(&mut out, CAPABILITY_ESS);
                le(&mut out, 10);
                out.extend_from_slice(&current_ap.0);
                ssid_ie(&mut out, ssid);
            }
            Mgmt::AssocResponse { status, aid } | Mgmt::ReassocResponse { status, aid } => {
                le(&mut out, CAPABILITY_ESS);
                le(&mut out, *status);
                le(&mut out, aid | 0xC000); // the two top bits are always set
            }
            Mgmt::ProbeRequest { ssid } => ssid_ie(&mut out, ssid),
            Mgmt::ProbeResponse { ssid, interval_tu } | Mgmt::Beacon { ssid, interval_tu } => {
                out.extend_from_slice(&[0; 8]); // timestamp
                le(&mut out, *interval_tu);
                le(&mut out, CAPABILITY_ESS);
                ssid_ie(&mut out, ssid);
            }
            Mgmt::Auth { seq, status } => {
                le(&mut out, 0); // Open System
                le(&mut out, *seq);
                le(&mut out, *status);
            }
            Mgmt::Disassoc { reason } | Mgmt::Deauth { reason } => le(&mut out, *reason),
        }
        out
    }

    /// Header and body back; `None` if it is not a management frame or is truncated.
    pub fn decode(b: &[u8]) -> Option<(Header, Mgmt)> {
        let h = Header::decode(b)?;
        if h.frame_control >> 2 & 3 != 0 {
            return None;
        }
        let body = &b[24..];
        let u16le = |i: usize| Some(u16::from_le_bytes(body.get(i..i + 2)?.try_into().ok()?));
        let ssid = |i: usize| {
            let (id, len) = (*body.get(i)?, *body.get(i + 1)? as usize);
            (id == 0).then_some(())?;
            String::from_utf8(body.get(i + 2..i + 2 + len)?.to_vec()).ok()
        };
        let m = match h.frame_control >> 4 & 0xF {
            0 => Mgmt::AssocRequest { ssid: ssid(4)? },
            1 => Mgmt::AssocResponse {
                status: u16le(2)?,
                aid: u16le(4)? & 0x3FFF,
            },
            2 => Mgmt::ReassocRequest {
                ssid: ssid(10)?,
                current_ap: Mac(body.get(4..10)?.try_into().ok()?),
            },
            3 => Mgmt::ReassocResponse {
                status: u16le(2)?,
                aid: u16le(4)? & 0x3FFF,
            },
            4 => Mgmt::ProbeRequest { ssid: ssid(0)? },
            5 => Mgmt::ProbeResponse {
                ssid: ssid(12)?,
                interval_tu: u16le(8)?,
            },
            8 => Mgmt::Beacon {
                ssid: ssid(12)?,
                interval_tu: u16le(8)?,
            },
            10 => Mgmt::Disassoc { reason: u16le(0)? },
            11 => Mgmt::Auth {
                seq: u16le(2)?,
                status: u16le(4)?,
            },
            12 => Mgmt::Deauth { reason: u16le(0)? },
            _ => return None,
        };
        Some((h, m))
    }
}
// --8<-- [end:frames]

// --8<-- [start:states]
/// The three states of a station as the AP sees it (802.11, clause 11.3).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StaState {
    /// State 1: only class 1 frames (beacon, probe, authentication) are allowed.
    Unauthenticated,
    /// State 2: also association.
    Authenticated,
    /// State 3: also data. The AP has given it an association ID.
    Associated { aid: u16 },
}

/// The association side of an access point.
pub struct AccessPoint {
    pub bssid: Mac,
    pub ssid: String,
    stations: HashMap<Mac, StaState>,
    next_aid: u16,
}

impl AccessPoint {
    pub fn new(bssid: Mac, ssid: &str) -> Self {
        AccessPoint {
            bssid,
            ssid: ssid.to_string(),
            stations: HashMap::new(),
            next_aid: 1,
        }
    }

    pub fn state(&self, sta: Mac) -> StaState {
        self.stations.get(&sta).copied().unwrap_or(StaState::Unauthenticated)
    }

    pub fn beacon(&self) -> Mgmt {
        Mgmt::Beacon {
            ssid: self.ssid.clone(),
            interval_tu: 100,
        }
    }

    /// Handle a management frame from `sta`; returns the answer, if any.
    pub fn handle(&mut self, sta: Mac, m: &Mgmt) -> Option<Mgmt> {
        let state = self.state(sta);
        let answer = match m {
            Mgmt::ProbeRequest { ssid } if ssid.is_empty() || *ssid == self.ssid => Mgmt::ProbeResponse {
                ssid: self.ssid.clone(),
                interval_tu: 100,
            },
            Mgmt::Auth { seq: 1, .. } => {
                if state == StaState::Unauthenticated {
                    self.stations.insert(sta, StaState::Authenticated);
                }
                Mgmt::Auth { seq: 2, status: 0 }
            }
            Mgmt::AssocRequest { ssid } | Mgmt::ReassocRequest { ssid, .. } if *ssid == self.ssid => {
                if state == StaState::Unauthenticated {
                    // Association before authentication: refused, the station must start again.
                    return Some(Mgmt::Deauth {
                        reason: REASON_NOT_AUTHENTICATED,
                    });
                }
                let aid = match state {
                    StaState::Associated { aid } => aid,
                    _ => {
                        self.next_aid += 1;
                        self.next_aid - 1
                    }
                };
                self.stations.insert(sta, StaState::Associated { aid });
                match m {
                    Mgmt::AssocRequest { .. } => Mgmt::AssocResponse { status: 0, aid },
                    _ => Mgmt::ReassocResponse { status: 0, aid },
                }
            }
            Mgmt::Disassoc { .. } => {
                self.stations.insert(sta, StaState::Authenticated);
                return None;
            }
            Mgmt::Deauth { .. } => {
                self.stations.remove(&sta);
                return None;
            }
            _ => return None,
        };
        Some(answer)
    }

    /// A data frame from `sta`: accepted only in state 3; otherwise the AP answers with a deauthentication (from
    /// state 1) or a disassociation (from state 2), reason 7 in both cases.
    pub fn data_from(&self, sta: Mac) -> Result<(), Mgmt> {
        match self.state(sta) {
            StaState::Associated { .. } => Ok(()),
            StaState::Authenticated => Err(Mgmt::Disassoc {
                reason: REASON_NOT_ASSOCIATED,
            }),
            StaState::Unauthenticated => Err(Mgmt::Deauth {
                reason: REASON_NOT_ASSOCIATED,
            }),
        }
    }

    /// Another AP announced over the DS that `sta` reassociated with it: forget the station.
    pub fn station_left(&mut self, sta: Mac) {
        self.stations.remove(&sta);
    }
}
// --8<-- [end:states]

// --8<-- [start:update]
/// After a (re)association the new AP sends this on the wired DS: a broadcast 802.3 frame with LLC XID whose
/// *source* is the station (IEEE 802.11F). Every switch on the way learns the station behind the new AP's port.
pub fn layer2_update(sta: Mac) -> fdt_ethernet::Frame {
    let xid = fdt_ethernet::Llc::Plain {
        dsap: 0,
        ssap: 1,
        control: 0xAF,
    };
    fdt_ethernet::Frame::with_llc(Mac::BROADCAST, sta, xid, &[0x81, 0x01, 0x00])
}
// --8<-- [end:update]

#[cfg(test)]
mod tests {
    use super::*;

    const STA: Mac = Mac([2, 0, 0, 0, 0, 1]);
    const AP1: Mac = Mac([2, 0, 0, 0, 0xA, 1]);
    const AP2: Mac = Mac([2, 0, 0, 0, 0xA, 2]);

    #[test]
    fn every_frame_survives_the_codec() {
        let frames = [
            Mgmt::Beacon {
                ssid: "uniroma2".into(),
                interval_tu: 100,
            },
            Mgmt::ProbeRequest { ssid: "".into() },
            Mgmt::ProbeResponse {
                ssid: "uniroma2".into(),
                interval_tu: 100,
            },
            Mgmt::Auth { seq: 1, status: 0 },
            Mgmt::AssocRequest {
                ssid: "uniroma2".into(),
            },
            Mgmt::AssocResponse { status: 0, aid: 5 },
            Mgmt::ReassocRequest {
                ssid: "uniroma2".into(),
                current_ap: AP1,
            },
            Mgmt::ReassocResponse { status: 0, aid: 2 },
            Mgmt::Disassoc { reason: 8 },
            Mgmt::Deauth { reason: 3 },
        ];
        for m in frames {
            let bytes = m.encode(Mac::BROADCAST, STA, AP1);
            let (h, back) = Mgmt::decode(&bytes).unwrap();
            assert_eq!(back, m);
            assert_eq!((h.addr1, h.addr2, h.addr3), (Mac::BROADCAST, STA, AP1));
        }
        let beacon = Mgmt::Beacon {
            ssid: "uniroma2".into(),
            interval_tu: 100,
        }
        .encode(Mac::BROADCAST, AP1, AP1);
        assert_eq!(beacon[0], 0x80); // type 0, subtype 8
        assert_eq!(beacon.len(), 24 + 12 + 2 + 8);
    }

    #[test]
    fn association_needs_authentication_first() {
        let mut ap = AccessPoint::new(AP1, "uniroma2");
        assert!(ap.data_from(STA).is_err());
        assert!(matches!(
            ap.handle(
                STA,
                &Mgmt::AssocRequest {
                    ssid: "uniroma2".into()
                }
            ),
            Some(Mgmt::Deauth { .. })
        ));
        assert_eq!(
            ap.handle(STA, &Mgmt::Auth { seq: 1, status: 0 }),
            Some(Mgmt::Auth { seq: 2, status: 0 })
        );
        assert_eq!(
            ap.data_from(STA),
            Err(Mgmt::Disassoc {
                reason: REASON_NOT_ASSOCIATED
            })
        );
        let resp = ap.handle(
            STA,
            &Mgmt::AssocRequest {
                ssid: "uniroma2".into(),
            },
        );
        assert_eq!(resp, Some(Mgmt::AssocResponse { status: 0, aid: 1 }));
        assert!(ap.data_from(STA).is_ok());
        // Another network's name is ignored.
        assert_eq!(ap.handle(STA, &Mgmt::ProbeRequest { ssid: "other".into() }), None);
        // Reassociation to a new AP; the old one is told and forgets the station.
        let mut ap2 = AccessPoint::new(AP2, "uniroma2");
        ap2.handle(STA, &Mgmt::Auth { seq: 1, status: 0 });
        let r = ap2.handle(
            STA,
            &Mgmt::ReassocRequest {
                ssid: "uniroma2".into(),
                current_ap: AP1,
            },
        );
        assert_eq!(r, Some(Mgmt::ReassocResponse { status: 0, aid: 1 }));
        ap.station_left(STA);
        assert_eq!(ap.state(STA), StaState::Unauthenticated);
    }
}
