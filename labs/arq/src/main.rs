//! Lab 3.2 — ARQ: Stop & Wait, Go-Back-N and Selective Repeat, formulas against the slot simulator; the window for
//! continuous transmission; an HDLC frame on a synchronous line.

use fdt_arq::hdlc::{frame_bytes, from_line, to_line, Control, Station};
use fdt_arq::{
    efficiency, min_window, simulate, simulate_detailed, tcp_throughput_with_loss, window_limited_throughput,
    ArqConfig, Protocol,
};
use fdt_math::Rng;

fn main() {
    let mut rng = Rng::new(42);
    let a = 3.0; // propagation = 3 frame times: round trip of 7 slots
                 // --8<-- [start:table]
    println!("a = 3 (round trip = 7 frame times), efficiency: theory / simulation");
    println!("   p     S&W            GBN W=7        GBN W=4        SR W=7         SR W=16");
    for p in [0.0, 0.01, 0.05, 0.1, 0.2, 0.4] {
        print!("{p:5.2}");
        for proto in [
            Protocol::StopAndWait,
            Protocol::GoBackN(7),
            Protocol::GoBackN(4),
            Protocol::SelectiveRepeat(7),
            Protocol::SelectiveRepeat(16),
        ] {
            print!(
                "   {:.3} / {:.3}",
                efficiency(proto, p, a),
                simulate(proto, p, 7, 200_000, &mut rng)
            );
        }
        println!();
    }
    // --8<-- [end:table]
    println!("(SR W=7 loses to its formula: a lost frame stalls a window that only covers one round trip)");

    println!("\nWindow for continuous transmission, 1000-bit frames at 1 Mb/s:");
    for (name, prop) in [("LAN, 1 km", 5e-6), ("WAN, 2000 km", 10e-3), ("GEO satellite", 0.27)] {
        println!("  {name:14} W >= {}", min_window(1e-3, prop, 0.0));
    }
    println!(
        "TCP without window scaling (64 KiB) on 1 Gb/s, RTT 100 ms: {:.2} Mb/s",
        window_limited_throughput(65_535.0 * 8.0, 0.1, 1e9) / 1e6
    );

    let control = Control::I {
        ns: 2,
        nr: 5,
        pf: false,
    };
    let line = to_line(&frame_bytes(0x03, control, &[0x7E, 0xFF, 0x41]));
    println!(
        "\nHDLC I-frame N(S)=2 N(R)=5 on the line ({} bits, stuffed):",
        line.len()
    );
    println!("  {}", line.iter().map(|b| (b'0' + b) as char).collect::<String>());
    println!("  parsed back: {:?}", from_line(&line));

    // --8<-- [start:detailed]
    println!("\nSelective Repeat W = 32, p_frame = 0.1, round trip 5: the cost of lost ACKs");
    println!("  p_ack  throughput  duplicates per 1000 slots");
    for p_ack in [0.0, 0.1, 0.2, 0.4] {
        let cfg = ArqConfig {
            protocol: Protocol::SelectiveRepeat(32),
            p_frame: 0.1,
            p_ack,
            rtt_slots: 5,
            timeout_slots: 5,
            seq_bits: None,
        };
        let st = simulate_detailed(cfg, 200_000, &mut rng);
        println!(
            "  {p_ack:5.1}  {:10.3}  {:8.1}",
            st.throughput,
            st.duplicates as f64 / 200.0
        );
    }
    println!("\n3-bit sequence numbers (modulo 8), p_frame = 0.2, p_ack = 0.3: old frames accepted as new");
    for proto in [
        Protocol::GoBackN(7),
        Protocol::GoBackN(8),
        Protocol::SelectiveRepeat(4),
        Protocol::SelectiveRepeat(5),
    ] {
        let cfg = ArqConfig {
            protocol: proto,
            p_frame: 0.2,
            p_ack: 0.3,
            rtt_slots: 9,
            timeout_slots: 9,
            seq_bits: Some(3),
        };
        println!(
            "  {proto:?}: {} wrong deliveries in 100 000 slots",
            simulate_detailed(cfg, 100_000, &mut rng).misdeliveries
        );
    }
    // --8<-- [end:detailed]

    // --8<-- [start:session]
    let show = |dir: &str, (c, info): &(Control, Vec<u8>)| {
        let name = match *c {
            Control::U { code, .. } => Control::u_name(code).to_string(),
            Control::S { kind, nr, pf } => format!("{kind:?}, N(R) = {nr}{}", if pf { ", P/F" } else { "" }),
            Control::I { ns, nr, .. } => format!("I, N(S) = {ns}, N(R) = {nr}"),
        };
        println!("  {dir} {name:32} {}", String::from_utf8_lossy(info));
    };
    for (recovery, selective) in [("REJ", false), ("SREJ", true)] {
        let make = || {
            if selective {
                Station::selective()
            } else {
                Station::default()
            }
        };
        println!("\nHDLC session (ABM, modulo 8, recovery with {recovery}), frame 2 lost on the line:");
        let (mut a, mut b) = (make(), make());
        let sabm = a.connect();
        show("A→B", &sabm);
        for r in b.receive(sabm) {
            show("B→A", &r);
            a.receive(r);
        }
        for (i, data) in ["zero", "one", "two", "three"].iter().enumerate() {
            let f = a.send(data.as_bytes());
            show("A→B", &f);
            if i == 2 {
                println!("      (corrupted: B discards it)");
                continue;
            }
            for r in b.receive(f) {
                show("B→A", &r);
                for again in a.receive(r) {
                    show("A→B", &again);
                    for r2 in b.receive(again) {
                        show("B→A", &r2);
                        a.receive(r2);
                    }
                }
            }
        }
        println!(
            "  B delivered: {:?}; A retransmitted {} frame(s)",
            b.delivered
                .iter()
                .map(|d| String::from_utf8_lossy(d).into_owned())
                .collect::<Vec<_>>(),
            a.retransmissions
        );
    }
    // --8<-- [end:session]

    // --8<-- [start:poll]
    println!("\nThe last frame is lost: nothing follows it to reveal the gap. A's timer expires and A polls:");
    let (mut a, mut b) = (Station::default(), Station::default());
    for r in b.receive(a.connect()) {
        a.receive(r);
    }
    for r in b.receive(a.send(b"first")) {
        a.receive(r);
    }
    show("A→B", &a.send(b"last"));
    println!("      (corrupted: B discards it)");
    let poll = a.poll();
    show("A→B", &poll);
    for fin in b.receive(poll) {
        show("B→A", &fin);
        for again in a.receive(fin) {
            show("A→B", &again);
            for r in b.receive(again) {
                show("B→A", &r);
                a.receive(r);
            }
        }
    }
    println!(
        "  B delivered {} frames, {} outstanding at A",
        b.delivered.len(),
        a.outstanding()
    );
    // --8<-- [end:poll]

    // --8<-- [start:timeout]
    println!("\nRetransmission timer against the round trip (5 slots), p_frame = 0.1, p_ack = 0.2:");
    println!("  timeout   SR(32) throughput  duplicates/1000   GBN(16) throughput  duplicates/1000");
    for timeout_slots in [5, 6, 8, 10, 15, 25] {
        let run = |protocol, rng: &mut Rng| {
            let cfg = ArqConfig {
                protocol,
                p_frame: 0.1,
                p_ack: 0.2,
                rtt_slots: 5,
                timeout_slots,
                seq_bits: None,
            };
            simulate_detailed(cfg, 200_000, rng)
        };
        let (sr, gbn) = (
            run(Protocol::SelectiveRepeat(32), &mut rng),
            run(Protocol::GoBackN(16), &mut rng),
        );
        println!(
            "  {timeout_slots:7}   {:17.3}  {:15.1}   {:18.3}  {:15.1}",
            sr.throughput,
            sr.duplicates as f64 / 200.0,
            gbn.throughput,
            gbn.duplicates as f64 / 200.0
        );
    }
    // --8<-- [end:timeout]

    // --8<-- [start:netcode]
    use fdt_arq::netcode::{broadcast_cost, relay_exchange};
    println!("\nTwo-way relay, transmissions per exchange (simulated):");
    println!("     p   forwarding  XOR broadcast  saving");
    for p in [0.0, 0.1, 0.2, 0.4] {
        let (plain, coded) = (
            relay_exchange(p, false, 100_000, &mut rng),
            relay_exchange(p, true, 100_000, &mut rng),
        );
        println!(
            "  {p:4.1}   {plain:10.3}  {coded:13.3}  {:5.1}%",
            100.0 * (1.0 - coded / plain)
        );
    }
    println!("\nBroadcast of 32 packets with 10% loss per receiver, transmissions per packet:");
    println!("  receivers  repetition  random linear coding (GF(2))");
    for n in [1, 2, 5, 10, 20, 50] {
        let mean =
            |coding, rng: &mut Rng| (0..200).map(|_| broadcast_cost(32, n, 0.1, coding, rng)).sum::<f64>() / 200.0;
        println!("  {n:9}  {:10.3}  {:28.3}", mean(false, &mut rng), mean(true, &mut rng));
    }
    // --8<-- [end:netcode]

    println!(
        "\nTCP with random losses (MSS 1460 B, RTT 100 ms): 0.1% → {:.1} Mb/s, 1% → {:.2} Mb/s",
        tcp_throughput_with_loss(11_680.0, 0.1, 0.001) / 1e6,
        tcp_throughput_with_loss(11_680.0, 0.1, 0.01) / 1e6
    );
}
