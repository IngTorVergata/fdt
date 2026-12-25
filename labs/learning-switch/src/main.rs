//! Lab 2.1 / 2.2 — an Ethernet frame on the wire (also with LLC/SNAP), a learning switch between four ports, MAC
//! flooding and port security, VLANs over a trunk, output port losses, the spanning tree computed and distributed.

use fdt_ethernet::line::{encode_4b5b, nrzi};
use fdt_ethernet::stp::{spanning_tree, Link};
use fdt_ethernet::tcam::Tcam;
use fdt_ethernet::{simulate_output_port, Decision, Frame, LearningSwitch, Llc, Mac};

fn main() {
    let host = |n: u8| Mac([0x02, 0, 0, 0, 0, n]);
    let frame = Frame {
        dst: host(2),
        src: host(1),
        vlan: None,
        ethertype: 0x0800,
        payload: b"hello".to_vec(),
    };
    let bytes = frame.encode().unwrap();
    println!(
        "Frame of {} bytes (5 bytes of payload padded to 46, FCS last):",
        bytes.len()
    );
    for row in bytes.chunks(16) {
        println!(
            "  {}",
            row.iter().map(|b| format!("{b:02x}")).collect::<Vec<_>>().join(" ")
        );
    }
    println!("  decoded back: {:?}", Frame::decode(&bytes).map(|f| f.src.to_string()));

    // --8<-- [start:switch]
    // Hosts 1 and 4 share port 0 through a hub; hosts 2 and 3 are on ports 1 and 2.
    let mut sw = LearningSwitch::new(4, 300.0);
    let traffic = [
        (0.0, 0, 1, 2),
        (1.0, 1, 2, 1),
        (2.0, 0, 1, 2),
        (3.0, 0, 4, 1),
        (4.0, 2, 3, 0xFF),
        (5.0, 0, 4, 3),
        (400.0, 1, 2, 3),
    ];
    println!("\n  time  port  src -> dst          decision");
    for (t, port, src, dst) in traffic {
        let dst = if dst == 0xFF { Mac::BROADCAST } else { host(dst) };
        let d = sw.receive(port, host(src), dst, t);
        let what = match d {
            Decision::Forward(p) => format!("forward to port {p}"),
            Decision::Filter => "filter (same segment)".into(),
            Decision::Flood(ports) => format!("flood to {ports:?}"),
            Decision::Violation => "drop (port security)".into(),
        };
        println!("{t:6}  {port:4}  host{src} -> {dst}  {what}");
    }
    // --8<-- [end:switch]
    println!("\nMAC table at t = 400 s (aging 300 s):");
    for (mac, port) in sw.entries(400.0) {
        println!("  {mac}  port {port}");
    }

    let tagged = Frame {
        dst: host(2),
        src: host(1),
        vlan: Some(3 << 13 | 42),
        ethertype: 0x0800,
        payload: b"hello".to_vec(),
    };
    let bytes = tagged.encode().unwrap();
    println!(
        "\nThe same frame tagged for VLAN 42, priority 3: bytes 12..16 = {:02x?}",
        &bytes[12..16]
    );

    // --8<-- [start:flooding]
    let mut small = LearningSwitch::with_capacity(4, 300.0, 100);
    small.receive(1, host(2), host(1), 0.0);
    for i in 0..200u16 {
        small.receive(
            3,
            Mac([0x02, 0xBA, 0xD0, 0, (i >> 8) as u8, i as u8]),
            Mac::BROADCAST,
            1.0,
        );
    }
    small.receive(2, host(3), host(1), 2.0);
    println!("\nMAC flooding: table of 100 entries filled by 200 fake sources from port 3");
    println!(
        "  host2 -> host3 (learned after the attack): {:?}",
        small.receive(1, host(2), host(3), 3.0)
    );
    println!(
        "  host3 -> host2 (learned before):           {:?}",
        small.receive(2, host(3), host(2), 4.0)
    );
    // --8<-- [end:flooding]

    // --8<-- [start:stp]
    let links = [
        Link {
            a: (0, 1),
            b: (1, 1),
            cost: 19,
        },
        Link {
            a: (0, 2),
            b: (2, 1),
            cost: 19,
        },
        Link {
            a: (1, 2),
            b: (2, 2),
            cost: 19,
        },
    ];
    let tree = spanning_tree(&[10, 20, 30], &links);
    println!("\nSpanning tree on a triangle of bridges with IDs 10, 20, 30 (all links cost 19):");
    let mut roles: Vec<_> = tree.roles.iter().collect();
    roles.sort_by_key(|(key, _)| **key);
    for ((bridge, port), role) in roles {
        println!(
            "  bridge {} port {port}: {role:?} (root cost {})",
            [10, 20, 30][*bridge],
            tree.root_cost[*bridge]
        );
    }
    // --8<-- [end:stp]

    let code = encode_4b5b(&[0x00, 0xFF]);
    println!(
        "\n4B/5B of 00 FF: {}",
        code.iter().map(|b| (b'0' + b) as char).collect::<String>()
    );
    println!(
        "NRZI line:      {}",
        nrzi(&code).iter().map(|b| (b'0' + b) as char).collect::<String>()
    );

    let mut tcam = Tcam::new();
    tcam.push_prefix(0x0A01_0100, 24, "port 3");
    tcam.push_prefix(0x0A01_0000, 16, "port 1");
    tcam.push_prefix(0, 0, "port 0");
    for key in [0x0A01_0105u32, 0x0A01_0905, 0xC0A8_0001] {
        println!(
            "TCAM lookup {}.{}.{}.{} -> {}",
            key >> 24,
            key >> 16 & 255,
            key >> 8 & 255,
            key & 255,
            tcam.lookup(key).unwrap()
        );
    }

    // --8<-- [start:llc]
    let snap = Frame::with_llc(
        host(2),
        host(1),
        Llc::Snap {
            oui: [0; 3],
            ethertype: 0x0800,
        },
        b"IP packet",
    );
    let wire = Frame::decode(&snap.encode().unwrap()).unwrap();
    println!(
        "\n802.3 frame with LLC/SNAP: length field {}, payload on the wire {} bytes, LLC says {:?}",
        wire.ethertype,
        wire.payload.len(),
        wire.llc()
            .map(|(llc, data)| (llc, String::from_utf8_lossy(data).into_owned()))
    );
    // --8<-- [end:llc]

    // --8<-- [start:vlan]
    use fdt_ethernet::vlan::{PortMode::*, VlanSwitch};
    // Two switches joined by a trunk on port 3; ports 0 and 1 are in VLAN 10, port 2 in VLAN 20.
    let modes = vec![Access(10), Access(10), Access(20), Trunk(vec![10, 20])];
    let (mut s1, mut s2) = (VlanSwitch::new(modes.clone(), 300.0), VlanSwitch::new(modes, 300.0));
    let bcast = Frame {
        dst: Mac::BROADCAST,
        src: host(1),
        vlan: None,
        ethertype: 0x0806,
        payload: vec![],
    };
    println!("\nVLANs: a broadcast from host1 (VLAN 10, switch 1 port 0)");
    for (port, f) in s1.receive(0, &bcast, 0.0) {
        println!("  switch 1 sends it on port {port}, tag {:?}", f.vlan_id());
        if port == 3 {
            for (p2, f2) in s2.receive(3, &f, 0.0) {
                println!("    switch 2 sends it on port {p2}, tag {:?}", f2.vlan_id());
            }
        }
    }
    // --8<-- [end:vlan]

    // --8<-- [start:security]
    let mut guarded = LearningSwitch::with_capacity(4, 300.0, 100).port_security(2);
    guarded.receive(1, host(2), host(1), 0.0);
    let dropped = (0..200u16)
        .filter(|&i| {
            let fake = Mac([0x02, 0xBA, 0xD0, 0, (i >> 8) as u8, i as u8]);
            guarded.receive(3, fake, Mac::BROADCAST, 1.0) == Decision::Violation
        })
        .count();
    guarded.receive(2, host(3), host(1), 2.0);
    println!("\nPort security, at most 2 addresses per port: {dropped} of the 200 fake sources dropped");
    println!(
        "  host2 -> host3 after the attack: {:?}",
        guarded.receive(1, host(2), host(3), 3.0)
    );
    // --8<-- [end:security]

    // --8<-- [start:portqueue]
    let mut rng = fdt_math::Rng::new(6);
    println!("\nOutput port fed by 3 inputs at 30% each (load 0.9), loss against the buffer size:");
    println!("  buffer  exponential sizes  M/M/1/K   equal sizes");
    for k in [2, 4, 8, 16, 32] {
        println!(
            "  {k:6}  {:17.4}  {:7.4}   {:11.4}",
            simulate_output_port(3, 0.3, k, 400_000, false, &mut rng),
            fdt_queueing::Mm1k {
                lambda: 0.9,
                mu: 1.0,
                k: k as u32
            }
            .loss(),
            simulate_output_port(3, 0.3, k, 400_000, true, &mut rng)
        );
    }
    println!(
        "  4 inputs at 30% (load 1.2), 32 places: loss {:.4} (at least 1 - 1/1.2 = {:.4})",
        simulate_output_port(4, 0.3, 32, 400_000, false, &mut rng),
        1.0 - 1.0 / 1.2
    );
    // --8<-- [end:portqueue]

    // --8<-- [start:bpdu]
    use fdt_ethernet::stp::{hellos_to_converge, Distributed};
    let l = |a: (usize, u16), b: (usize, u16), cost| Link { a, b, cost };
    let ring = [
        l((0, 1), (1, 1), 19),
        l((1, 2), (2, 1), 19),
        l((2, 2), (3, 1), 19),
        l((3, 2), (4, 1), 19),
        l((4, 2), (0, 2), 19),
        l((1, 3), (4, 3), 4),
    ];
    let ids = [50, 20, 40, 10, 30];
    println!("\nDistributed STP on a ring of 5 bridges with a chord (hello 2 s, max age 20 s, forward delay 15 s):");
    let mut stp = Distributed::new(&ids, &ring, 10);
    let start = hellos_to_converge(&mut stp, 100).unwrap();
    println!("  start-up: roles settled after {start} hellos ({} s)", 2 * start);
    for (label, detected) in [("loss of carrier", true), ("silent failure", false)] {
        let mut stp = Distributed::new(&ids, &ring, 10);
        hellos_to_converge(&mut stp, 100);
        stp.fail(2, detected);
        let h = hellos_to_converge(&mut stp, 100).unwrap();
        println!(
            "  link 40-10 fails, {label:15}: roles settled after {h:2} hellos ({:2} s), forwarding after {} s",
            2 * h,
            2 * h + 30
        );
    }
    // --8<-- [end:bpdu]
}
