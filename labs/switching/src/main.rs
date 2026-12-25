//! Lab 1.2 — transfer modes: TDM frames, the end-to-end delay of circuit, message and packet switching, the
//! optimal packet size, statistical multiplexing, label switching, blocking along a path and onion routing.

use fdt_switching::{
    onion_peel, onion_wrap, overflow_probability, path_blocking, setup_time, simulate_path, tdm_line_rate, trace_lsp,
    LabelOp, LabelTable, Lsr, Path,
};

fn main() {
    println!("TDM frames (125 us):");
    println!(
        "  E1  32 x 8 bit      = {:.3} Mb/s",
        tdm_line_rate(32, 8, 0, 125e-6) / 1e6
    );
    println!(
        "  T1  24 x 8 bit + 1  = {:.3} Mb/s",
        tdm_line_rate(24, 8, 1, 125e-6) / 1e6
    );

    // --8<-- [start:delays]
    let path = Path {
        hops: 4,
        rate_bps: 1e6,
        prop_s: 1e-3,
    };
    let (msg, header) = (100_000.0, 320.0);
    println!("\n100 kbit message over 4 hops at 1 Mb/s, 1 ms propagation per hop, 320-bit headers:");
    println!(
        "  circuit (200 ms setup)  {:8.1} ms",
        path.circuit_delay(0.2, msg) * 1e3
    );
    println!(
        "  message                 {:8.1} ms",
        path.message_delay(msg, header) * 1e3
    );
    for payload in [500.0, 1_000.0, 3_266.0, 10_000.0, 50_000.0] {
        println!(
            "  packets of {payload:>6} bit   {:8.1} ms",
            path.packet_delay(msg, payload, header) * 1e3
        );
    }
    println!(
        "  optimal payload sqrt(M h / (H - 1)) = {:.0} bit",
        path.optimal_payload(msg, header)
    );
    // --8<-- [end:delays]

    println!("\nStatistical multiplexing: 1 Mb/s link, users of 100 kb/s active 10% of the time");
    println!("  circuit switching serves 10 users; with packet switching:");
    for users in [10, 20, 35, 50, 70] {
        println!(
            "  {users:>3} users  P(more than 10 active) = {:.2e}",
            overflow_probability(users, 0.1, 10)
        );
    }

    let mut a = LabelTable::default();
    a.insert(1, 17, 2, 22);
    let mut b = LabelTable::default();
    b.insert(1, 22, 3, 5);
    let mut c = LabelTable::default();
    c.insert(2, 5, 4, 0);
    let labels = trace_lsp(&[a, b, c], &[(2, 1), (3, 2)], 1, 17).expect("the LSP is configured");
    println!("\nLabel switched path, labels hop by hop: {labels:?}");

    // --8<-- [start:stack]
    let mut pe1 = Lsr::default();
    pe1.insert(1, None, 2, vec![LabelOp::Push(100), LabelOp::Push(17)]);
    let mut core = Lsr::default();
    core.insert(1, Some(17), 2, vec![LabelOp::Swap(22)]);
    let mut php = Lsr::default();
    php.insert(1, Some(22), 2, vec![LabelOp::Pop]);
    let mut pe2 = Lsr::default();
    pe2.insert(1, Some(100), 7, vec![LabelOp::Pop]);
    let mut stack = vec![];
    println!("\nMPLS VPN, label stack after each router (bottom first):");
    for (name, lsr) in [
        ("PE1 (ingress)", &pe1),
        ("P (core)", &core),
        ("P (penultimate hop)", &php),
        ("PE2 (egress)", &pe2),
    ] {
        let port = lsr.forward(1, &mut stack).expect("configured");
        println!("  {name:20} -> port {port}, stack {stack:?}");
    }
    // --8<-- [end:stack]

    println!(
        "\nA call over 3 trunk groups, each blocking 2%: path blocking {:.2}%",
        100.0 * path_blocking(&[0.02; 3])
    );
    println!(
        "Set-up over 4 switches (5 ms processing, 1 ms propagation per hop): {:.0} ms",
        1e3 * setup_time(4, 5e-3, 1e-3)
    );

    // --8<-- [start:pathsim]
    println!("\nThree links of 10 circuits, 6 Erlang offered to each link (simulation):");
    println!("  through  local  path blocking  per-link blocking  product formula");
    let mut rng = fdt_math::Rng::new(9);
    for (through, local) in [(6.0, 0.0), (3.0, 3.0), (0.5, 5.5)] {
        let (b, per_link) = simulate_path(3, 10, through, local, 400_000, &mut rng);
        let link = if local > 0.0 {
            per_link.iter().sum::<f64>() / 3.0
        } else {
            b
        };
        println!(
            "  {through:7.1}  {local:5.1}  {:12.2}%  {:16.2}%  {:14.2}%",
            100.0 * b,
            100.0 * link,
            100.0 * path_blocking(&[link; 3])
        );
    }
    // --8<-- [end:pathsim]

    // --8<-- [start:tor]
    let keys = [[0x11; 32], [0x22; 32], [0x33; 32]]; // shared with guard, middle, exit
    let nonce = [0; 12]; // a cell counter in practice: never reuse a nonce with the same key
    let cell = onion_wrap(b"GET /index.html", &keys, &nonce);
    println!(
        "\nTor cell of {} bytes for 15 bytes of data: {:02x?}…",
        cell.len(),
        &cell[..6]
    );
    println!(
        "  the middle relay tries first: {:?}",
        onion_peel(&cell, &keys[1], &nonce).map(|_| "opened")
    );
    let g = onion_peel(&cell, &keys[0], &nonce).expect("guard layer");
    let m = onion_peel(&g, &keys[1], &nonce).expect("middle layer");
    let e = onion_peel(&m, &keys[2], &nonce).expect("exit layer");
    println!("  after the guard  {:02x?}… ({} bytes)", &g[..6], g.len());
    println!("  after the middle {:02x?}… ({} bytes)", &m[..6], m.len());
    println!("  after the exit   {:?}", String::from_utf8_lossy(&e));
    let mut tampered = cell.clone();
    tampered[20] ^= 0x01;
    println!(
        "  one bit flipped on the way: the guard says {:?}",
        onion_peel(&tampered, &keys[0], &nonce).map(|_| "fine")
    );
    // --8<-- [end:tor]
}
