//! A ternary CAM: every entry stores a value and a mask (mask bit 0 = "don't care"); all entries are compared with
//! the key at once and the first match, in priority order, wins.

// --8<-- [start:tcam]
#[derive(Clone, Debug, Default)]
pub struct Tcam<A> {
    entries: Vec<(u32, u32, A)>,
}

impl<A: Copy> Tcam<A> {
    pub fn new() -> Self {
        Tcam { entries: Vec::new() }
    }

    /// Append an entry with the lowest priority so far.
    pub fn push(&mut self, value: u32, mask: u32, action: A) {
        self.entries.push((value & mask, mask, action));
    }

    /// An IPv4-style prefix: the first `len` bits must match.
    pub fn push_prefix(&mut self, prefix: u32, len: u32, action: A) {
        let mask = if len == 0 { 0 } else { u32::MAX << (32 - len) };
        self.push(prefix, mask, action);
    }

    /// Hardware compares every row in parallel in one cycle; here it is a loop, with the same result.
    pub fn lookup(&self, key: u32) -> Option<A> {
        self.entries.iter().find(|&&(v, m, _)| key & m == v).map(|&(_, _, a)| a)
    }
}
// --8<-- [end:tcam]

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn longest_prefix_first() {
        // Rows sorted by decreasing prefix length: the first match is the longest prefix.
        let mut t = Tcam::new();
        t.push_prefix(0x0A01_0100, 24, 3); // 10.1.1.0/24 → port 3
        t.push_prefix(0x0A01_0000, 16, 1); // 10.1.0.0/16 → port 1
        t.push_prefix(0, 0, 0); // default
        assert_eq!(t.lookup(0x0A01_0105), Some(3));
        assert_eq!(t.lookup(0x0A01_0905), Some(1));
        assert_eq!(t.lookup(0xC0A8_0001), Some(0));
        let empty: Tcam<u8> = Tcam::new();
        assert_eq!(empty.lookup(1), None);
    }
}
