//! Lab 1.1 — ARP poisoning: a victim learns the gateway's MAC, an attacker overwrites it with a forged reply, the
//! victim's frames for the Internet go to the attacker. Then the two defences, and the same race against a DNS cache.

use fdt_arp::{dai_allows, spoofed_reply, ArpCache, ArpPacket, REPLY};
use fdt_ethernet::{Frame, Mac};
use std::collections::HashMap;

fn main() {
    let victim = (Mac([2, 0, 0, 0, 0, 10]), [192, 168, 1, 10]);
    let gateway = (Mac([2, 0, 0, 0, 0, 1]), [192, 168, 1, 1]);
    let attacker = Mac([2, 0, 0, 0, 0, 66]);
    let ip = |a: [u8; 4]| format!("{}.{}.{}.{}", a[0], a[1], a[2], a[3]);

    // --8<-- [start:attack]
    let mut cache = ArpCache::new(60.0);
    let legit = ArpPacket {
        op: REPLY,
        sender_mac: gateway.0,
        sender_ip: gateway.1,
        target_mac: victim.0,
        target_ip: victim.1,
    };
    cache.receive(&legit, 0.0);
    println!("t=0  the gateway answers: {} is at {}", ip(gateway.1), gateway.0);
    println!(
        "     victim's cache: {} -> {}",
        ip(gateway.1),
        cache.lookup(gateway.1, 0.0).unwrap()
    );

    let forged = spoofed_reply(attacker, gateway.1, victim.0, victim.1);
    println!(
        "t=5  the attacker sends an unsolicited reply: {} is at {}",
        ip(gateway.1),
        attacker
    );
    println!(
        "     ARP bytes: {}",
        forged
            .encode()
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect::<Vec<_>>()
            .join(" ")
    );
    cache.receive(&forged, 5.0);
    let next_hop = cache.lookup(gateway.1, 6.0).unwrap();
    let frame = Frame {
        dst: next_hop,
        src: victim.0,
        vlan: None,
        ethertype: 0x0800,
        payload: b"to the Internet".to_vec(),
    };
    println!(
        "t=6  the victim sends a packet to the Internet: Ethernet frame to {}",
        frame.dst
    );
    println!("     -> it reaches the attacker, who can read it and forward it to the real gateway (man in the middle)");
    // --8<-- [end:attack]

    println!("\nDefence 1, static entry for the gateway:");
    let mut hardened = ArpCache::new(60.0);
    hardened.set_static(gateway.1, gateway.0);
    hardened.receive(&forged, 5.0);
    println!(
        "     after the forged reply the cache still says {}",
        hardened.lookup(gateway.1, 6.0).unwrap()
    );

    println!("Defence 2, Dynamic ARP Inspection on the switch (bindings learned from DHCP):");
    let bindings = HashMap::from([(gateway.1, gateway.0), (victim.1, victim.0)]);
    println!(
        "     legitimate reply: {}",
        if dai_allows(&bindings, &legit) {
            "forwarded"
        } else {
            "dropped"
        }
    );
    println!(
        "     forged reply:     {}",
        if dai_allows(&bindings, &forged) {
            "forwarded"
        } else {
            "dropped"
        }
    );

    // --8<-- [start:dns]
    println!("\nDNS cache poisoning (Kaminsky race), 100 forged answers per race:");
    use fdt_arp::dns::{expected_races, kaminsky_attack};
    let runs: Vec<u64> = (0..20)
        .filter_map(|s| kaminsky_attack(false, 100, 1_000_000, s))
        .collect();
    println!(
        "  fixed port 53: won after {:?} races (mean {:.0}, expected {:.0})",
        &runs[..6],
        runs.iter().sum::<u64>() as f64 / runs.len() as f64,
        expected_races(false, 100)
    );
    println!(
        "  random port:   {} after 100000 races (expected {:.2e})",
        kaminsky_attack(true, 100, 100_000, 3).map_or("still safe".into(), |r| format!("won at {r}")),
        expected_races(true, 100)
    );
    // --8<-- [end:dns]
}
