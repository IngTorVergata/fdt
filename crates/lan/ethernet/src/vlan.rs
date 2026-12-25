//! An 802.1Q switch: access ports belong to one VLAN and carry untagged frames, trunk ports carry tagged frames of the
//! VLANs they allow. Every VLAN is a separate learning bridge over its member ports, so a broadcast never leaves its
//! VLAN.

use crate::{Decision, Frame, LearningSwitch};
use std::collections::HashMap;

#[derive(Clone, Debug)]
pub enum PortMode {
    Access(u16),
    Trunk(Vec<u16>),
}

// --8<-- [start:vlan]
pub struct VlanSwitch {
    modes: Vec<PortMode>,
    aging_s: f64,
    bridges: HashMap<u16, LearningSwitch>,
}

impl VlanSwitch {
    pub fn new(modes: Vec<PortMode>, aging_s: f64) -> Self {
        VlanSwitch {
            modes,
            aging_s,
            bridges: HashMap::new(),
        }
    }

    fn carries(&self, port: u16, vlan: u16) -> bool {
        match &self.modes[port as usize] {
            PortMode::Access(v) => *v == vlan,
            PortMode::Trunk(allowed) => allowed.contains(&vlan),
        }
    }

    /// The frames that leave the switch, each with the port it leaves from: untagged on access ports, tagged on
    /// trunks. Empty if the frame is dropped (a tag on an access port, no tag or a VLAN not allowed on a trunk).
    pub fn receive(&mut self, in_port: u16, frame: &Frame, now: f64) -> Vec<(u16, Frame)> {
        let vlan = match (&self.modes[in_port as usize], frame.vlan_id()) {
            (PortMode::Access(v), None) => *v,
            (PortMode::Trunk(allowed), Some(v)) if allowed.contains(&v) => v,
            _ => return vec![],
        };
        let (ports, aging) = (self.modes.len() as u16, self.aging_s);
        let bridge = self
            .bridges
            .entry(vlan)
            .or_insert_with(|| LearningSwitch::new(ports, aging));
        let out = match bridge.receive(in_port, frame.src, frame.dst, now) {
            Decision::Forward(p) => vec![p],
            Decision::Flood(ps) => ps,
            Decision::Filter | Decision::Violation => vec![],
        };
        let priority = frame.vlan.unwrap_or(0) & 0xF000;
        out.into_iter()
            .filter(|&p| self.carries(p, vlan))
            .map(|p| {
                let vlan = match self.modes[p as usize] {
                    PortMode::Access(_) => None,
                    PortMode::Trunk(_) => Some(priority | vlan),
                };
                (p, Frame { vlan, ..frame.clone() })
            })
            .collect()
    }
}
// --8<-- [end:vlan]

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Mac;
    use PortMode::*;

    fn frame(src: u8, dst: Mac) -> Frame {
        Frame {
            dst,
            src: Mac([2, 0, 0, 0, 0, src]),
            vlan: None,
            ethertype: 0x0800,
            payload: vec![],
        }
    }

    #[test]
    fn broadcast_domains_are_separate() {
        // Two switches joined by a trunk on port 3; ports 0, 1 in VLAN 10, port 2 in VLAN 20.
        let modes = vec![Access(10), Access(10), Access(20), Trunk(vec![10, 20])];
        let (mut s1, mut s2) = (VlanSwitch::new(modes.clone(), 300.0), VlanSwitch::new(modes, 300.0));
        let out = s1.receive(0, &frame(1, Mac::BROADCAST), 0.0);
        let ports: Vec<u16> = out.iter().map(|(p, _)| *p).collect();
        assert_eq!(ports, vec![1, 3]); // not port 2: it is VLAN 20
        let on_trunk = &out[1].1;
        assert_eq!(on_trunk.vlan_id(), Some(10));
        assert_eq!(out[0].1.vlan, None);
        // Across the trunk: the other switch delivers it untagged to its VLAN 10 ports only.
        let far: Vec<u16> = s2.receive(3, on_trunk, 0.0).iter().map(|(p, _)| *p).collect();
        assert_eq!(far, vec![0, 1]);
        // A host in VLAN 20 cannot reach the VLAN 10 host it heard about: different bridge, unknown, flooded in 20.
        let out: Vec<u16> = s1
            .receive(2, &frame(3, Mac([2, 0, 0, 0, 0, 1])), 1.0)
            .iter()
            .map(|(p, _)| *p)
            .collect();
        assert_eq!(out, vec![3]);
        // Tagged frames on an access port and untagged frames on a trunk are dropped.
        assert!(s1.receive(0, on_trunk, 2.0).is_empty());
        assert!(s1.receive(3, &frame(9, Mac::BROADCAST), 2.0).is_empty());
    }
}
