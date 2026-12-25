//! Lab 2.4 — one packet from STA1 to STA2 through two access points joined by a wireless bridge (WDS): the 802.11
//! address fields at every hop, and the Ethernet frame on the wired side. Then joining a BSS, roaming between two
//! APs on a switched DS, fragmentation and duplicate detection.

use fdt_ethernet::{Decision, LearningSwitch, Mac};
use fdt_wlan::frag::{fragment, fragmented_delivery_time, Receiver, RETRY};
use fdt_wlan::mgmt::{layer2_update, AccessPoint, Mgmt};
use fdt_wlan::Header;

fn main() {
    let sta1 = Mac([2, 0, 0, 0, 0, 1]);
    let sta2 = Mac([2, 0, 0, 0, 0, 2]);
    let ap1 = Mac([2, 0, 0, 0, 0xA, 1]);
    let ap2 = Mac([2, 0, 0, 0, 0xA, 2]);

    // --8<-- [start:hops]
    let hops = [
        (
            "STA1 -> AP1 (into the DS)",
            Header::data(true, false, [ap1, sta1, sta2], None),
        ),
        (
            "AP1 -> AP2 (wireless DS)",
            Header::data(true, true, [ap2, ap1, sta2], Some(sta1)),
        ),
        (
            "AP2 -> STA2 (out of the DS)",
            Header::data(false, true, [sta2, ap2, sta1], None),
        ),
    ];
    for (name, h) in hops {
        let a = h.addresses();
        let bytes = h.encode();
        println!(
            "{name}: ToDS={} FromDS={}, {} header bytes",
            h.to_ds() as u8,
            h.from_ds() as u8,
            bytes.len()
        );
        println!("  radio hop:   {} -> {}", a.transmitter, a.receiver);
        println!("  end to end:  {} -> {}", a.source, a.destination);
        println!("  frame control {:02x} {:02x}", bytes[0], bytes[1]);
    }
    // --8<-- [end:hops]
    println!(
        "\nWith a wired DS the middle hop is an Ethernet frame {sta1} -> {sta2}: the APs bridge, the end points never \
         change."
    );

    // --8<-- [start:assoc]
    let mut ap = AccessPoint::new(ap1, "uniroma2");
    println!("\nJoining the BSS of AP1 (\"uniroma2\"):");
    println!(
        "  data before joining: AP answers {:?}",
        ap.data_from(sta1).unwrap_err()
    );
    let beacon = ap.beacon().encode(Mac::BROADCAST, ap1, ap1);
    println!(
        "  AP1 -> all   Beacon, {} bytes, first byte {:02x}",
        beacon.len(),
        beacon[0]
    );
    let steps = [
        Mgmt::ProbeRequest { ssid: String::new() },
        Mgmt::Auth { seq: 1, status: 0 },
        Mgmt::AssocRequest {
            ssid: "uniroma2".into(),
        },
    ];
    for m in steps {
        let answer = ap.handle(sta1, &m).expect("the AP answers");
        println!(
            "  STA1 -> AP1  {m:?}\n  AP1 -> STA1  {answer:?}   (state now {:?})",
            ap.state(sta1)
        );
    }
    println!("  data after joining: {:?}", ap.data_from(sta1));
    // --8<-- [end:assoc]

    // --8<-- [start:roaming]
    // The DS: one switch, AP1 on port 0, AP2 on port 1, a server on port 2.
    let server = Mac([2, 0, 0, 0, 0, 0x50]);
    for update in [false, true] {
        let mut ds = LearningSwitch::new(3, 300.0);
        let (mut a1, mut a2) = (AccessPoint::new(ap1, "uniroma2"), AccessPoint::new(ap2, "uniroma2"));
        a1.handle(sta1, &Mgmt::Auth { seq: 1, status: 0 });
        a1.handle(
            sta1,
            &Mgmt::AssocRequest {
                ssid: "uniroma2".into(),
            },
        );
        ds.receive(0, sta1, server, 0.0); // STA1 talks to the server through AP1
        ds.receive(2, server, sta1, 0.1);
        // STA1 walks to AP2 and reassociates.
        a2.handle(sta1, &Mgmt::Auth { seq: 1, status: 0 });
        a2.handle(
            sta1,
            &Mgmt::ReassocRequest {
                ssid: "uniroma2".into(),
                current_ap: ap1,
            },
        );
        a1.station_left(sta1);
        if update {
            let f = layer2_update(sta1);
            ds.receive(1, f.src, f.dst, 1.0);
        }
        let to_sta = ds.receive(2, server, sta1, 1.1);
        let reaches = match to_sta {
            Decision::Forward(1) => "AP2: delivered",
            Decision::Forward(0) => "AP1, which no longer has STA1: lost",
            _ => "flooded",
        };
        println!(
            "\nRoaming {} the layer 2 update frame: the server's next frame goes to {reaches}",
            if update { "with" } else { "without" }
        );
    }
    // --8<-- [end:roaming]

    // --8<-- [start:frag]
    let msdu: Vec<u8> = (0..2500u32).map(|i| i as u8).collect();
    let frags = fragment(Header::data(true, false, [ap1, sta1, sta2], None), 77, &msdu, 1000);
    let mut rx = Receiver::default();
    println!("\nAn MSDU of 2500 bytes with a fragmentation threshold of 1000:");
    for (i, (h, body)) in frags.iter().enumerate() {
        let mut out = rx.receive(h, body);
        print!(
            "  seq {} frag {} more {} ({} bytes)",
            h.seq(),
            h.frag(),
            h.more_fragments() as u8,
            body.len()
        );
        if i == 1 {
            let mut again = *h;
            again.frame_control |= RETRY; // the ACK was lost: the same fragment again
            out = rx.receive(&again, body);
            print!(" + a retransmission: duplicates dropped {}", rx.duplicates);
        }
        println!(
            "{}",
            if let Some(m) = out {
                format!(" -> MSDU of {} bytes delivered", m.len())
            } else {
                String::new()
            }
        );
    }
    // --8<-- [end:frag]

    // --8<-- [start:fragtime]
    let b = fdt_wlan::Phy::dot11b();
    println!("\nTime to deliver 1500 bytes at 11 Mb/s with fragments of F bytes (ms):");
    println!("     BER   F=1500   F=750   F=500   F=250");
    for ber in [1e-6, 1e-5, 3e-5, 1e-4] {
        let row: Vec<String> = [1500.0, 750.0, 500.0, 250.0]
            .iter()
            .map(|f: &f64| format!("{:7.2}", fragmented_delivery_time(&b, 12_000.0, f * 8.0, ber) / 1e3))
            .collect();
        println!("  {ber:6.0e}  {}", row.join(" "));
    }
    // --8<-- [end:fragtime]
}
