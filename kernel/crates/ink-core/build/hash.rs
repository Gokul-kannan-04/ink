/// Two 64x64-bit multiplies per 16 bytes, which cannot overflow, so const
/// evaluation runs them (about 1 MB/s). Not collision-resistant.
pub const fn hash(b: &[u8]) -> u128 {
    let (words, tail) = b.as_chunks::<16>();
    let mut last = [0u8; 16];
    let mut i = 0;
    while i < tail.len() {
        last[i] = tail[i];
        i += 1;
    }
    let (mut x, mut y) = (b.len() as u64, !(b.len() as u64));
    let mut i = 0;
    while i <= words.len() {
        let w = u128::from_le_bytes(if i < words.len() { words[i] } else { last });
        let m = ((x ^ (w as u64)) as u128) * 0x9e3779b97f4a7c15;
        let n = ((y ^ ((w >> 64) as u64)) as u128) * 0xc2b2ae3d27d4eb4f;
        x = (m as u64) ^ ((n >> 64) as u64);
        y = (n as u64) ^ ((m >> 64) as u64) ^ x;
        i += 1;
    }
    ((x as u128) << 64) | y as u128
}

pub const fn with(h: u128, x: u128) -> u128 {
    let (h, x) = (h.to_le_bytes(), x.to_le_bytes());
    let mut both = [0u8; 32];
    let mut i = 0;
    while i < 16 {
        both[i] = h[i];
        both[16 + i] = x[i];
        i += 1;
    }
    hash(&both)
}
