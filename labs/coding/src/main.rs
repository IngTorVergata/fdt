//! Lab 3.1 — error control: CRC by hand and by register, block codes and their distances, Reed–Solomon against a
//! burst, convolutional codes with hard and soft Viterbi decoding on a BPSK/AWGN channel, hard and soft decisions for
//! block codes, and the iterative codes (LDPC, turbo) near the Shannon limit.

use fdt_coding::block::{BCH_15_5, BCH_15_7, GOLAY_23_12, HAMMING_7_4};
use fdt_coding::conv::asymptotic_gain_db;
use fdt_coding::crc::{gf2_remainder, CRC32};
use fdt_coding::{deinterleave, interleave, ConvCode, LinearCode, ReedSolomon};
use fdt_math::{from_db, q, Rng};

fn main() {
    let bits = |s: &str| s.bytes().map(|b| b - b'0').collect::<Vec<u8>>();
    let show = |v: &[u8]| v.iter().map(|b| (b'0' + b) as char).collect::<String>();
    println!(
        "CRC by long division: 1101011011 mod 10011 -> {}",
        show(&gf2_remainder(&bits("1101011011"), &bits("10011")))
    );
    println!("CRC-32 of \"123456789\" = {:#010x}", CRC32.checksum(b"123456789"));

    println!("\ncode          n   k  rate   d_min  detects  corrects");
    for (name, c) in [
        ("Hamming", HAMMING_7_4),
        ("BCH", BCH_15_7),
        ("BCH", BCH_15_5),
        ("Golay", GOLAY_23_12),
    ] {
        let d = c.min_distance();
        println!(
            "{name:10} {:4} {:3}  {:.3}  {d:5}  {:7}  {:8}",
            c.n,
            c.k,
            c.k as f64 / c.n as f64,
            d - 1,
            (d - 1) / 2
        );
    }
    let table = BCH_15_7.syndrome_table(2);
    let sent = BCH_15_7.encode(0b1011001);
    let got = sent ^ (1 << 3 | 1 << 11);
    println!(
        "BCH(15,7): sent {sent:015b}, received {got:015b} -> message {:07b}",
        BCH_15_7.decode(&table, got).unwrap()
    );

    // --8<-- [start:rs]
    let rs = ReedSolomon::new(8);
    let mut word = rs.encode(b"Reed-Solomon corrects symbols, so a burst of bits costs few symbols");
    for b in &mut word[20..27] {
        *b ^= 0xFF; // a 56-bit burst: 7 symbols
    }
    let fixed = rs.decode(&mut word).unwrap();
    println!("\nRS(n, n-16), t = 8: a 56-bit burst hit {fixed} symbols, all corrected:");
    println!("  {:?}", String::from_utf8_lossy(&word[16..]));
    // --8<-- [end:rs]

    // --8<-- [start:viterbi]
    println!("\nBit error rate, BPSK on AWGN, rate-1/2 codes (energy per coded bit = Eb/2):");
    println!("Eb/N0 dB  uncoded   K=3 hard  K=3 soft  K=7 hard  K=7 soft");
    let mut rng = Rng::new(42);
    let (k3, k7) = (ConvCode::k3(), ConvCode::k7());
    for ebn0_db in [1.0, 2.0, 3.0, 4.0, 5.0, 6.0] {
        let sigma = (1.0 / (2.0 * 0.5 * from_db(ebn0_db))).sqrt();
        let mut errors = [0usize; 4];
        let blocks = 60;
        for _ in 0..blocks {
            let msg: Vec<u8> = (0..1000).map(|_| rng.below(2) as u8).collect();
            for (i, code) in [&k3, &k7].into_iter().enumerate() {
                let rx: Vec<f64> = code
                    .encode(&msg)
                    .iter()
                    .map(|&b| 1.0 - 2.0 * b as f64 + sigma * rng.normal())
                    .collect();
                let hard: Vec<u8> = rx.iter().map(|&r| (r < 0.0) as u8).collect();
                let count = |d: Vec<u8>| d.iter().zip(&msg).filter(|(a, b)| a != b).count();
                errors[2 * i] += count(code.decode_hard(&hard, msg.len()));
                errors[2 * i + 1] += count(code.decode_soft(&rx, msg.len()));
            }
        }
        let ber = |e: usize| e as f64 / (blocks * 1000) as f64;
        let uncoded = q((2.0 * from_db(ebn0_db)).sqrt());
        print!("{ebn0_db:8.1}  {uncoded:.2e}");
        for e in errors {
            print!("  {:.2e}", ber(e));
        }
        println!();
    }
    // --8<-- [end:viterbi]
    println!(
        "Asymptotic gains: K=3 (d_free {}) {:.1} dB soft, K=7 (d_free {}) {:.1} dB soft, about 3 dB less hard",
        k3.free_distance(),
        asymptotic_gain_db(0.5, k3.free_distance(), true),
        k7.free_distance(),
        asymptotic_gain_db(0.5, k7.free_distance(), true)
    );

    // --8<-- [start:linear]
    let rows = |s: &[&str]| {
        s.iter()
            .map(|r| r.bytes().map(|b| b - b'0').collect())
            .collect::<Vec<Vec<u8>>>()
    };
    let code = LinearCode::from_generator(rows(&["1101001", "0110101", "1110010", "1111111"])).unwrap();
    let show_m = |m: &Vec<Vec<u8>>| {
        m.iter()
            .map(|r| r.iter().map(|b| (b'0' + b) as char).collect::<String>())
            .collect::<Vec<_>>()
            .join(" ")
    };
    println!(
        "\nA (7, 4) code given by a non-systematic G, reduced to G = [I | P]: {}",
        show_m(&code.g)
    );
    println!("  H = [Pᵀ | I]: {}   d_min = {}", show_m(&code.h), code.min_distance());
    // --8<-- [end:linear]

    // --8<-- [start:interleave]
    let words: Vec<u32> = (0..8u32).map(|i| (i * 5 + 3) % 16).collect();
    let coded: Vec<u8> = words
        .iter()
        .flat_map(|&m| {
            let c = HAMMING_7_4.encode(m);
            (0..7).map(move |i| ((c >> i) & 1) as u8)
        })
        .collect();
    let table = HAMMING_7_4.syndrome_table(1);
    let decode_all = |bits: &[u8]| {
        bits.chunks(7)
            .zip(&words)
            .filter(|(c, &m)| {
                let r = c.iter().enumerate().fold(0u32, |acc, (i, &b)| acc | (b as u32) << i);
                HAMMING_7_4.decode(&table, r) == Some(m)
            })
            .count()
    };
    let mut plain = coded.clone();
    let mut spread = interleave(&coded, 8, 7);
    for i in 20..26 {
        plain[i] ^= 1; // a burst of 6 errors
        spread[i] ^= 1;
    }
    println!("\n8 Hamming (7, 4) words hit by a 6-bit burst:");
    println!(
        "  without interleaving: {} of 8 words decoded correctly",
        decode_all(&plain)
    );
    println!(
        "  with an 8 × 7 interleaver: {} of 8",
        decode_all(&deinterleave(&spread, 8, 7))
    );
    // --8<-- [end:interleave]

    let c = BCH_15_7.encode(0b1011001);
    let r = c ^ (1 << 2 | 1 << 13);
    println!(
        "\nBCH(15, 7) algebraic decoding (Berlekamp–Massey over GF(16)): {r:015b} -> {:015b} (sent {c:015b})",
        BCH_15_7.bch_decode(0b10011, 2, r).unwrap()
    );

    // --8<-- [start:blockber]
    println!("\nBlock codes, hard decision, BPSK on AWGN (energy per coded bit = R·Eb):");
    println!("Eb/N0 dB  uncoded   Hamming(7,4)  BCH(15,7)  Golay(23,12)");
    for ebn0_db in [4.0, 6.0, 8.0] {
        print!("{ebn0_db:8.1}  {:.2e}", q((2.0 * from_db(ebn0_db)).sqrt()));
        for (code, t) in [(HAMMING_7_4, 1), (BCH_15_7, 2), (GOLAY_23_12, 3)] {
            let table = code.syndrome_table(t);
            let rate = code.k as f64 / code.n as f64;
            let p = q((2.0 * rate * from_db(ebn0_db)).sqrt()); // crossover probability of each coded bit
            let (mut errors, mut bits) = (0u32, 0u32);
            for _ in 0..40_000 {
                let m = rng.below(1 << code.k) as u32;
                let noise = (0..code.n).fold(0u32, |e, i| e | (rng.bernoulli(p) as u32) << i);
                let got = code.decode(&table, code.encode(m) ^ noise).unwrap_or(0);
                errors += (got ^ m).count_ones();
                bits += code.k;
            }
            print!("  {:11.2e}", errors as f64 / bits as f64);
        }
        println!();
    }
    // --8<-- [end:blockber]

    // --8<-- [start:soft]
    // The same codes as LinearCode, from the shifts of their generator polynomials, decoded both ways.
    let cyclic_rows = |g: u32, n: usize, k: usize| -> Vec<Vec<u8>> {
        (0..k)
            .map(|i| (0..n).map(|j| (j >= i && (g >> (j - i)) & 1 == 1) as u8).collect())
            .collect()
    };
    println!("\nHard against soft (maximum likelihood) decisions, BPSK on AWGN, bit error rate:");
    println!("Eb/N0 dB  uncoded   Hamming(7,4) hard  soft      BCH(15,7) hard  soft");
    let codes = [
        LinearCode::from_generator(cyclic_rows(0b1011, 7, 4)).unwrap(),
        LinearCode::from_generator(cyclic_rows(0b1_1101_0001, 15, 7)).unwrap(),
    ];
    // No errors in N bits only says that the error rate is below about 1/N.
    let rate = |errors: f64, bits: f64| {
        if errors == 0.0 {
            format!("<{:.0e}", 1.0 / bits)
        } else {
            format!("{:.2e}", errors / bits)
        }
    };
    for ebn0_db in [2.0, 4.0, 6.0, 8.0] {
        print!("{ebn0_db:8.1}  {:.2e}", q((2.0 * from_db(ebn0_db)).sqrt()));
        for (code, t) in codes.iter().zip([1, 2]) {
            let table = code.syndrome_table(t);
            let sigma = (1.0 / (2.0 * code.k as f64 / code.n as f64 * from_db(ebn0_db))).sqrt();
            let (mut hard, mut soft, mut bits) = (0, 0, 0);
            for _ in 0..20_000 {
                let msg: Vec<u8> = (0..code.k).map(|_| rng.below(2) as u8).collect();
                let y: Vec<f64> = code
                    .encode(&msg)
                    .iter()
                    .map(|&c| 1.0 - 2.0 * c as f64 + sigma * rng.normal())
                    .collect();
                let r: Vec<u8> = y.iter().map(|&v| (v < 0.0) as u8).collect();
                let wrong = |m: &[u8]| m.iter().zip(&msg).filter(|(a, b)| a != b).count();
                hard += code.decode(&table, &r).map_or(code.k / 2, |m| wrong(&m));
                soft += wrong(&code.decode_soft(&y));
                bits += code.k;
            }
            print!(
                "  {:>17}  {:>7}",
                rate(hard as f64, bits as f64),
                rate(soft as f64, bits as f64)
            );
        }
        println!();
    }
    // --8<-- [end:soft]

    // --8<-- [start:iterative]
    use fdt_coding::ldpc::{ldpc_ber, Ldpc};
    use fdt_coding::turbo::{turbo_ber, Turbo};
    let ldpc = Ldpc::gallager(1008, 3, 6, &mut rng);
    let turbo = Turbo::new(1024, &mut rng);
    let shannon = |rate: f64| fdt_math::db((2f64.powf(2.0 * rate) - 1.0) / (2.0 * rate));
    println!(
        "\nIterative codes on BPSK/AWGN: LDPC (3,6) n = {} k = {}, turbo rate 1/3 with k = 1024",
        ldpc.n, ldpc.k
    );
    println!(
        "Shannon limits: rate 1/2 {:.2} dB, rate 1/3 {:.2} dB",
        shannon(0.5),
        shannon(1.0 / 3.0)
    );
    println!("Eb/N0 dB  uncoded   LDPC (50 it.)  turbo 1 it.  turbo 8 it.");
    for ebn0_db in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5] {
        let g = from_db(ebn0_db);
        let (lb, tb) = (60.0 * ldpc.k as f64, 30.0 * 1024.0);
        println!(
            "{ebn0_db:8.1}  {:.2e}  {:>13}  {:>11}  {:>11}",
            q((2.0 * g).sqrt()),
            rate(ldpc_ber(&ldpc, g, 60, 50, &mut rng) * lb, lb),
            rate(turbo_ber(&turbo, g, 30, 1, &mut rng) * tb, tb),
            rate(turbo_ber(&turbo, g, 30, 8, &mut rng) * tb, tb)
        );
    }
    // --8<-- [end:iterative]
}
