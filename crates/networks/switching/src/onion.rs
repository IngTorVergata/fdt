//! Onion routing with real authenticated encryption: every layer is ChaCha20-Poly1305 (RFC 8439) under the key the
//! client shares with that relay. A relay can only remove its own layer, and only if the tag verifies.

fn quarter(s: &mut [u32; 16], a: usize, b: usize, c: usize, d: usize) {
    s[a] = s[a].wrapping_add(s[b]);
    s[d] = (s[d] ^ s[a]).rotate_left(16);
    s[c] = s[c].wrapping_add(s[d]);
    s[b] = (s[b] ^ s[c]).rotate_left(12);
    s[a] = s[a].wrapping_add(s[b]);
    s[d] = (s[d] ^ s[a]).rotate_left(8);
    s[c] = s[c].wrapping_add(s[d]);
    s[b] = (s[b] ^ s[c]).rotate_left(7);
}

fn le32(b: &[u8]) -> u32 {
    u32::from_le_bytes([b[0], b[1], b[2], b[3]])
}

/// One 64-byte ChaCha20 block.
fn chacha_block(key: &[u8; 32], counter: u32, nonce: &[u8; 12]) -> [u8; 64] {
    let mut init = [0u32; 16];
    init[..4].copy_from_slice(&[0x6170_7865, 0x3320_646e, 0x7962_2d32, 0x6b20_6574]);
    for i in 0..8 {
        init[4 + i] = le32(&key[4 * i..]);
    }
    init[12] = counter;
    for i in 0..3 {
        init[13 + i] = le32(&nonce[4 * i..]);
    }
    let mut s = init;
    for _ in 0..10 {
        quarter(&mut s, 0, 4, 8, 12);
        quarter(&mut s, 1, 5, 9, 13);
        quarter(&mut s, 2, 6, 10, 14);
        quarter(&mut s, 3, 7, 11, 15);
        quarter(&mut s, 0, 5, 10, 15);
        quarter(&mut s, 1, 6, 11, 12);
        quarter(&mut s, 2, 7, 8, 13);
        quarter(&mut s, 3, 4, 9, 14);
    }
    let mut out = [0u8; 64];
    for i in 0..16 {
        out[4 * i..4 * i + 4].copy_from_slice(&s[i].wrapping_add(init[i]).to_le_bytes());
    }
    out
}

/// ChaCha20 stream: XOR with the key stream starting at block `counter`.
pub fn chacha20(key: &[u8; 32], counter: u32, nonce: &[u8; 12], data: &[u8]) -> Vec<u8> {
    data.chunks(64)
        .enumerate()
        .flat_map(|(i, chunk)| {
            let ks = chacha_block(key, counter + i as u32, nonce);
            chunk.iter().zip(ks).map(|(d, k)| d ^ k).collect::<Vec<_>>()
        })
        .collect()
}

/// Poly1305 one-time authenticator: the message as a polynomial evaluated at `r` modulo 2¹³⁰ − 5, plus `s`. Limbs of
/// 26 bits so that every product fits in a u64.
pub fn poly1305(key: &[u8; 32], msg: &[u8]) -> [u8; 16] {
    const M: u64 = 0x3ff_ffff;
    let r = [
        le32(&key[0..]) as u64 & 0x3ff_ffff,
        (le32(&key[3..]) >> 2) as u64 & 0x3ff_ff03,
        (le32(&key[6..]) >> 4) as u64 & 0x3ff_c0ff,
        (le32(&key[9..]) >> 6) as u64 & 0x3f0_3fff,
        (le32(&key[12..]) >> 8) as u64 & 0x00f_ffff,
    ];
    let s5 = [0, r[1] * 5, r[2] * 5, r[3] * 5, r[4] * 5];
    let mut h = [0u64; 5];
    for chunk in msg.chunks(16) {
        let mut b = [0u8; 17];
        b[..chunk.len()].copy_from_slice(chunk);
        b[chunk.len()] = 1; // the 2^(8·len) bit
        h[0] += le32(&b[0..]) as u64 & M;
        h[1] += (le32(&b[3..]) >> 2) as u64 & M;
        h[2] += (le32(&b[6..]) >> 4) as u64 & M;
        h[3] += (le32(&b[9..]) >> 6) as u64 & M;
        h[4] += (le32(&b[12..]) >> 8) as u64 | (b[16] as u64) << 24;
        let d = [
            h[0] * r[0] + h[1] * s5[4] + h[2] * s5[3] + h[3] * s5[2] + h[4] * s5[1],
            h[0] * r[1] + h[1] * r[0] + h[2] * s5[4] + h[3] * s5[3] + h[4] * s5[2],
            h[0] * r[2] + h[1] * r[1] + h[2] * r[0] + h[3] * s5[4] + h[4] * s5[3],
            h[0] * r[3] + h[1] * r[2] + h[2] * r[1] + h[3] * r[0] + h[4] * s5[4],
            h[0] * r[4] + h[1] * r[3] + h[2] * r[2] + h[3] * r[1] + h[4] * r[0],
        ];
        let mut c = 0;
        for i in 0..5 {
            let t = d[i] + c;
            h[i] = t & M;
            c = t >> 26;
        }
        h[0] += c * 5;
        h[1] += h[0] >> 26;
        h[0] &= M;
    }
    // Full carry, then subtract p = 2^130 − 5 if h ≥ p.
    let mut c = 0;
    for x in h.iter_mut().skip(1) {
        *x += c;
        c = *x >> 26;
        *x &= M;
    }
    h[0] += c * 5;
    h[1] += h[0] >> 26;
    h[0] &= M;
    let mut g = [0u64; 5];
    let mut c = 5;
    for i in 0..5 {
        let t = h[i] + c;
        g[i] = t & M;
        c = t >> 26;
    }
    if c != 0 {
        h = g; // h + 5 overflowed 2^130, so h ≥ p
    }
    let acc = h[0] as u128 | (h[1] as u128) << 26 | (h[2] as u128) << 52 | (h[3] as u128) << 78 | (h[4] as u128) << 104;
    let s = u128::from_le_bytes(key[16..].try_into().unwrap());
    acc.wrapping_add(s).to_le_bytes()
}

fn aead_tag(key: &[u8; 32], nonce: &[u8; 12], ct: &[u8]) -> [u8; 16] {
    let otk: [u8; 32] = chacha_block(key, 0, nonce)[..32].try_into().unwrap();
    let mut mac = ct.to_vec();
    mac.resize(ct.len().div_ceil(16) * 16, 0);
    mac.extend_from_slice(&0u64.to_le_bytes()); // no associated data
    mac.extend_from_slice(&(ct.len() as u64).to_le_bytes());
    poly1305(&otk, &mac)
}

/// ChaCha20-Poly1305 without associated data: ciphertext followed by the 16-byte tag.
pub fn seal(key: &[u8; 32], nonce: &[u8; 12], plain: &[u8]) -> Vec<u8> {
    let mut ct = chacha20(key, 1, nonce, plain);
    let tag = aead_tag(key, nonce, &ct);
    ct.extend_from_slice(&tag);
    ct
}

/// Verify the tag and decrypt; `None` if the data was not sealed with this key and nonce or was modified.
pub fn open(key: &[u8; 32], nonce: &[u8; 12], sealed: &[u8]) -> Option<Vec<u8>> {
    let (ct, tag) = sealed.split_at(sealed.len().checked_sub(16)?);
    // Constant-time comparison, so that the time taken does not reveal how many tag bytes were right.
    let diff = aead_tag(key, nonce, ct)
        .iter()
        .zip(tag)
        .fold(0, |d, (a, b)| d | (a ^ b));
    (diff == 0).then(|| chacha20(key, 1, nonce, ct))
}

// --8<-- [start:onion]
/// The client wraps for the exit first, so the guard's layer is the outermost. Each layer adds a 16-byte tag.
pub fn onion_wrap(data: &[u8], keys: &[[u8; 32]], nonce: &[u8; 12]) -> Vec<u8> {
    keys.iter().rev().fold(data.to_vec(), |d, k| seal(k, nonce, &d))
}

/// What a relay does: check and remove its own layer. It fails if the cell was altered on the way or if this is not
/// the relay whose layer is on top.
pub fn onion_peel(cell: &[u8], key: &[u8; 32], nonce: &[u8; 12]) -> Option<Vec<u8>> {
    open(key, nonce, cell)
}
// --8<-- [end:onion]

#[cfg(test)]
mod tests {
    use super::*;

    fn hex(s: &str) -> Vec<u8> {
        (0..s.len())
            .step_by(2)
            .map(|i| u8::from_str_radix(&s[i..i + 2], 16).unwrap())
            .collect()
    }

    const SEQ: [u8; 32] = {
        let mut k = [0u8; 32];
        let mut i = 0;
        while i < 32 {
            k[i] = i as u8;
            i += 1;
        }
        k
    };

    #[test]
    fn chacha20_rfc8439_vector() {
        // RFC 8439 §2.4.2, also produced by `openssl enc -chacha20`.
        let nonce = [0, 0, 0, 0, 0, 0, 0, 0x4a, 0, 0, 0, 0];
        let text = b"Ladies and Gentlemen of the class of '99: If I could offer you only one tip for the future, \
sunscreen would be it.";
        let ct = chacha20(&SEQ, 1, &nonce, text);
        assert_eq!(
            ct,
            hex(
                "6e2e359a2568f98041ba0728dd0d6981e97e7aec1d4360c20a27afccfd9fae0bf91b65c5524733ab8f593dabcd\
62b3571639d624e65152ab8f530c359f0861d807ca0dbf500d6a6156a38e088a22b65e52bc514d16ccf806818ce91ab77937365af90bbf74a35\
be6b40b8eedf2785e42874d"
            )
        );
    }

    #[test]
    fn poly1305_vectors() {
        // RFC 8439 §2.5.2, and two more from `openssl mac POLY1305` (empty message; carries through all limbs).
        let key: [u8; 32] = hex("85d6be7857556d337f4452fe42d506a80103808afb0db2fd4abff6af4149f51b")
            .try_into()
            .unwrap();
        assert_eq!(
            poly1305(&key, b"Cryptographic Forum Research Group").to_vec(),
            hex("a8061dc1305136c6c22b8baf0c0127a9")
        );
        assert_eq!(poly1305(&key, b"").to_vec(), hex("0103808afb0db2fd4abff6af4149f51b"));
        let msg: Vec<u8> = [[0xff; 16].as_slice(), &[0xab; 20]].concat();
        assert_eq!(poly1305(&SEQ, &msg).to_vec(), hex("d24cc0a857c4c3a52ca5fee2ce295ef1"));
    }

    #[test]
    fn layers_must_be_removed_in_order() {
        let keys = [[1u8; 32], [2; 32], [3; 32]]; // guard, middle, exit
        let n = [9u8; 12];
        let cell = onion_wrap(b"GET /", &keys, &n);
        assert_eq!(cell.len(), 5 + 3 * 16);
        assert_eq!(onion_peel(&cell, &keys[1], &n), None); // the middle cannot skip the guard
        let a = onion_peel(&cell, &keys[0], &n).unwrap();
        let b = onion_peel(&a, &keys[1], &n).unwrap();
        assert_eq!(onion_peel(&b, &keys[2], &n).unwrap(), b"GET /");
        // A single bit flipped anywhere is caught by the first relay.
        let mut bad = cell.clone();
        bad[3] ^= 1;
        assert_eq!(onion_peel(&bad, &keys[0], &n), None);
    }
}
