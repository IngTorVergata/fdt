//! 4B/5B block coding with NRZI, the line code of 100BASE-TX/FX (with MLT-3 on copper) and FDDI.

/// The 16 data code groups: each 4-bit nibble becomes 5 bits with at most one leading and two trailing zeros, so the
/// stream never has more than three zeros in a row.
pub const CODE_4B5B: [u8; 16] = [
    0b11110, 0b01001, 0b10100, 0b10101, 0b01010, 0b01011, 0b01110, 0b01111, 0b10010, 0b10011, 0b10110, 0b10111,
    0b11010, 0b11011, 0b11100, 0b11101,
];

// --8<-- [start:4b5b]
/// Encode bytes (low nibble first) into 4B/5B code bits, most significant bit of each group first.
pub fn encode_4b5b(bytes: &[u8]) -> Vec<u8> {
    bytes
        .iter()
        .flat_map(|&b| [b & 0x0F, b >> 4])
        .flat_map(|nib| (0..5).rev().map(move |i| (CODE_4B5B[nib as usize] >> i) & 1))
        .collect()
}

/// Decode 4B/5B bits back to bytes; `None` on an invalid group.
pub fn decode_4b5b(bits: &[u8]) -> Option<Vec<u8>> {
    let nibbles: Option<Vec<u8>> = bits
        .chunks(5)
        .map(|g| {
            let v = g.iter().fold(0, |acc, &b| acc << 1 | b);
            CODE_4B5B.iter().position(|&c| c == v).map(|p| p as u8)
        })
        .collect();
    Some(nibbles?.chunks(2).map(|p| p[0] | p[1] << 4).collect())
}

/// NRZI: a 1 is a transition of the line level, a 0 keeps it. With 4B/5B the line changes at least every 4 bits,
/// enough for the receiver to keep its clock, at 25% overhead (Manchester costs 100%).
pub fn nrzi(bits: &[u8]) -> Vec<u8> {
    let mut level = 0;
    bits.iter()
        .map(|&b| {
            level ^= b;
            level
        })
        .collect()
}
// --8<-- [end:4b5b]

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip_and_run_length() {
        let data: Vec<u8> = (0..=255).collect();
        let bits = encode_4b5b(&data);
        assert_eq!(bits.len(), data.len() * 10);
        assert_eq!(decode_4b5b(&bits), Some(data));
        let longest_zeros = bits.split(|&b| b == 1).map(|run| run.len()).max().unwrap();
        assert!(longest_zeros <= 3);
        // Even all-zero data gives transitions on the line.
        let line = nrzi(&encode_4b5b(&[0; 4]));
        assert!(line.windows(5).all(|w| w.iter().any(|&l| l != w[0])));
        assert_eq!(decode_4b5b(&[0, 0, 0, 0, 0]), None);
    }
}
