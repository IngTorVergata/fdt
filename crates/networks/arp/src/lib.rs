//! Section 1.1 — ARP and ARP poisoning: the packet format, a cache with expiry that (like real stacks) trusts any
//! reply, the attack that redirects a victim's traffic, and two defences: static entries and Dynamic ARP Inspection.
//! The [`dns`] module does the same for DNS: cache poisoning with and without source port randomization.

pub mod dns;

use fdt_ethernet::Mac;
use std::collections::HashMap;

pub type Ipv4 = [u8; 4];

pub const REQUEST: u16 = 1;
pub const REPLY: u16 = 2;

/// ARP for Ethernet and IPv4 (28 bytes, EtherType 0x0806).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ArpPacket {
    pub op: u16,
    pub sender_mac: Mac,
    pub sender_ip: Ipv4,
    pub target_mac: Mac,
    pub target_ip: Ipv4,
}

impl ArpPacket {
    pub fn encode(&self) -> Vec<u8> {
        let mut b = vec![0x00, 0x01, 0x08, 0x00, 6, 4]; // Ethernet, IPv4, address lengths
        b.extend_from_slice(&self.op.to_be_bytes());
        b.extend_from_slice(&self.sender_mac.0);
        b.extend_from_slice(&self.sender_ip);
        b.extend_from_slice(&self.target_mac.0);
        b.extend_from_slice(&self.target_ip);
        b
    }

    pub fn decode(b: &[u8]) -> Option<ArpPacket> {
        if b.len() < 28 || b[0..6] != [0x00, 0x01, 0x08, 0x00, 6, 4] {
            return None;
        }
        Some(ArpPacket {
            op: u16::from_be_bytes([b[6], b[7]]),
            sender_mac: Mac(b[8..14].try_into().ok()?),
            sender_ip: b[14..18].try_into().ok()?,
            target_mac: Mac(b[18..24].try_into().ok()?),
            target_ip: b[24..28].try_into().ok()?,
        })
    }
}

#[derive(Clone, Copy, Debug)]
struct Entry {
    mac: Mac,
    expires: f64,
    fixed: bool,
}

// --8<-- [start:cache]
/// An ARP cache. Like most real implementations it updates an entry from **any** ARP packet that names the IP,
/// solicited or not, unless the entry is static: that is the weakness ARP poisoning exploits.
#[derive(Debug)]
pub struct ArpCache {
    ttl: f64,
    entries: HashMap<Ipv4, Entry>,
}

impl ArpCache {
    pub fn new(ttl_s: f64) -> Self {
        ArpCache {
            ttl: ttl_s,
            entries: HashMap::new(),
        }
    }

    /// A static entry, configured by hand: ARP packets cannot change it.
    pub fn set_static(&mut self, ip: Ipv4, mac: Mac) {
        self.entries.insert(
            ip,
            Entry {
                mac,
                expires: f64::INFINITY,
                fixed: true,
            },
        );
    }

    /// Process a received ARP packet (request or reply): learn the sender's binding.
    pub fn receive(&mut self, packet: &ArpPacket, now: f64) {
        let fresh = Entry {
            mac: packet.sender_mac,
            expires: now + self.ttl,
            fixed: false,
        };
        self.entries
            .entry(packet.sender_ip)
            .and_modify(|e| {
                if !e.fixed {
                    *e = fresh
                }
            })
            .or_insert(fresh);
    }

    /// The MAC to put in a frame for this IP, if known and not expired (otherwise a request must be broadcast).
    pub fn lookup(&self, ip: Ipv4, now: f64) -> Option<Mac> {
        self.entries.get(&ip).filter(|e| e.expires > now).map(|e| e.mac)
    }
}
// --8<-- [end:cache]

/// The forged reply an attacker sends to `victim`: "the IP `impersonated` is at my MAC".
pub fn spoofed_reply(attacker: Mac, impersonated: Ipv4, victim_mac: Mac, victim_ip: Ipv4) -> ArpPacket {
    ArpPacket {
        op: REPLY,
        sender_mac: attacker,
        sender_ip: impersonated,
        target_mac: victim_mac,
        target_ip: victim_ip,
    }
}

// --8<-- [start:dai]
/// Dynamic ARP Inspection on a switch: drop ARP packets whose sender binding contradicts the table the switch built
/// by snooping DHCP (IP → MAC leased to it).
pub fn dai_allows(dhcp_bindings: &HashMap<Ipv4, Mac>, packet: &ArpPacket) -> bool {
    dhcp_bindings.get(&packet.sender_ip) == Some(&packet.sender_mac)
}
// --8<-- [end:dai]

#[cfg(test)]
mod tests {
    use super::*;

    const V: (Mac, Ipv4) = (Mac([2, 0, 0, 0, 0, 10]), [192, 168, 1, 10]);
    const G: (Mac, Ipv4) = (Mac([2, 0, 0, 0, 0, 1]), [192, 168, 1, 1]);
    const M: Mac = Mac([2, 0, 0, 0, 0, 66]);

    fn legit_reply_from_gateway() -> ArpPacket {
        ArpPacket {
            op: REPLY,
            sender_mac: G.0,
            sender_ip: G.1,
            target_mac: V.0,
            target_ip: V.1,
        }
    }

    #[test]
    fn packet_roundtrip() {
        let p = legit_reply_from_gateway();
        let b = p.encode();
        assert_eq!(b.len(), 28);
        assert_eq!(ArpPacket::decode(&b), Some(p));
        assert_eq!(ArpPacket::decode(&b[..20]), None);
    }

    #[test]
    fn poisoning_redirects_the_traffic() {
        let mut cache = ArpCache::new(60.0);
        cache.receive(&legit_reply_from_gateway(), 0.0);
        assert_eq!(cache.lookup(G.1, 1.0), Some(G.0));
        // An unsolicited reply overwrites the entry: frames for the gateway now go to the attacker.
        cache.receive(&spoofed_reply(M, G.1, V.0, V.1), 2.0);
        assert_eq!(cache.lookup(G.1, 3.0), Some(M));
        // Entries expire.
        assert_eq!(cache.lookup(G.1, 100.0), None);
    }

    #[test]
    fn static_entries_and_dai_defend() {
        let mut cache = ArpCache::new(60.0);
        cache.set_static(G.1, G.0);
        cache.receive(&spoofed_reply(M, G.1, V.0, V.1), 2.0);
        assert_eq!(cache.lookup(G.1, 3.0), Some(G.0));
        let bindings = HashMap::from([(G.1, G.0), (V.1, V.0)]);
        assert!(dai_allows(&bindings, &legit_reply_from_gateway()));
        assert!(!dai_allows(&bindings, &spoofed_reply(M, G.1, V.0, V.1)));
    }
}
