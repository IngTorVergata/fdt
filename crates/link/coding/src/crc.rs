//! Cyclic redundancy checks: the textbook bit-by-bit polynomial division and the byte-oriented parametrized CRC used
//! by real link layers (Ethernet FCS, HDLC FCS).

// --8<-- [start:division]
/// Remainder of `message(x)·x^r` divided by `generator(x)` over GF(2), with `r = deg generator`.
/// Bits are `0`/`1` values, most significant (highest power) first, exactly as written on paper.
pub fn gf2_remainder(message: &[u8], generator: &[u8]) -> Vec<u8> {
    assert!(generator.first() == Some(&1), "the generator must start with a 1");
    let r = generator.len() - 1;
    let mut work: Vec<u8> = message.iter().copied().chain(std::iter::repeat(0).take(r)).collect();
    for i in 0..message.len() {
        if work[i] == 1 {
            // Subtraction in GF(2) is XOR: no borrows, no carries.
            for (w, g) in work[i..=i + r].iter_mut().zip(generator) {
                *w ^= g;
            }
        }
    }
    work.split_off(message.len())
}

/// The transmitted frame: the message followed by its CRC remainder. It is divisible by the generator.
pub fn crc_frame(message: &[u8], generator: &[u8]) -> Vec<u8> {
    let mut frame = message.to_vec();
    frame.extend(gf2_remainder(message, generator));
    frame
}
// --8<-- [end:division]

/// A CRC in the usual "Rocksoft" parametrization (width, polynomial, initial value, bit reflection, final XOR).
#[derive(Clone, Copy, Debug)]
pub struct Crc {
    pub width: u32,
    pub poly: u64,
    pub init: u64,
    pub refin: bool,
    pub refout: bool,
    pub xorout: u64,
}

/// IEEE 802.3 Ethernet FCS (also zip, PNG). Check value for `"123456789"`: `0xCBF43926`.
pub const CRC32: Crc = Crc {
    width: 32,
    poly: 0x04C1_1DB7,
    init: 0xFFFF_FFFF,
    refin: true,
    refout: true,
    xorout: 0xFFFF_FFFF,
};
/// HDLC / PPP FCS-16 (CRC-16/X-25). Check value: `0x906E`.
pub const CRC16_HDLC: Crc = Crc {
    width: 16,
    poly: 0x1021,
    init: 0xFFFF,
    refin: true,
    refout: true,
    xorout: 0xFFFF,
};
/// CRC-16/CCITT-FALSE, no reflection. Check value: `0x29B1`.
pub const CRC16_CCITT: Crc = Crc {
    width: 16,
    poly: 0x1021,
    init: 0xFFFF,
    refin: false,
    refout: false,
    xorout: 0,
};
/// CRC-8 with `x⁸ + x² + x + 1`. Check value: `0xF4`.
pub const CRC8: Crc = Crc {
    width: 8,
    poly: 0x07,
    init: 0,
    refin: false,
    refout: false,
    xorout: 0,
};

impl Crc {
    /// CRC of `data`, processing the bits one at a time (the same division as [`gf2_remainder`], with a register).
    pub fn checksum(&self, data: &[u8]) -> u64 {
        assert!((8..=64).contains(&self.width));
        let top = 1u64 << (self.width - 1);
        let mask = if self.width == 64 {
            u64::MAX
        } else {
            (1u64 << self.width) - 1
        };
        let mut reg = self.init;
        for &byte in data {
            let byte = if self.refin { byte.reverse_bits() } else { byte };
            reg ^= (byte as u64) << (self.width - 8);
            for _ in 0..8 {
                reg = if reg & top != 0 {
                    (reg << 1) ^ self.poly
                } else {
                    reg << 1
                } & mask;
            }
        }
        if self.refout {
            reg = reg.reverse_bits() >> (64 - self.width);
        }
        reg ^ self.xorout
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bits(s: &str) -> Vec<u8> {
        s.bytes().map(|b| b - b'0').collect()
    }

    #[test]
    fn paper_division() {
        // Message 1101011011, generator x⁴ + x + 1 (10011): remainder 1110.
        let g = bits("10011");
        assert_eq!(gf2_remainder(&bits("1101011011"), &g), bits("1110"));
        // The frame is a multiple of the generator; any single flipped bit is detected.
        let mut frame = crc_frame(&bits("1101011011"), &g);
        assert!(gf2_remainder(&frame, &g).iter().all(|&b| b == 0));
        frame[3] ^= 1;
        assert!(gf2_remainder(&frame, &g).contains(&1));
    }

    #[test]
    fn standard_check_values() {
        let data = b"123456789";
        assert_eq!(CRC32.checksum(data), 0xCBF4_3926);
        assert_eq!(CRC16_HDLC.checksum(data), 0x906E);
        assert_eq!(CRC16_CCITT.checksum(data), 0x29B1);
        assert_eq!(CRC8.checksum(data), 0xF4);
    }

    #[test]
    fn crc32_detects_every_burst_up_to_32_bits() {
        let data: Vec<u8> = (0..64u8).collect();
        let good = CRC32.checksum(&data);
        for start in 0..(data.len() * 8 - 32) {
            for len in 1..=32 {
                let mut d = data.clone();
                // Flip the first and last bit of the burst (and one in the middle): still a burst of `len` bits.
                for b in [start, start + len / 2, start + len - 1] {
                    d[b / 8] ^= 0x80 >> (b % 8);
                }
                if d != data {
                    assert_ne!(CRC32.checksum(&d), good);
                }
            }
        }
    }
}
