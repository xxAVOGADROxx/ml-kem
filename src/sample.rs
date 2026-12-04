//! Hash functions (FIPS 203, section 4.1) and sampling (section 4.2.2).

use sha3::digest::{Digest, ExtendableOutput, Update, XofReader};
use sha3::{Sha3_256, Sha3_512, Shake128, Shake256};

use crate::poly::{N, Poly, Q, csub};

/// H = SHA3-256.
pub fn h(x: &[u8]) -> [u8; 32] {
    Sha3_256::digest(x).into()
}

/// G = SHA3-512, split into two 32-byte halves.
pub fn g(parts: &[&[u8]]) -> ([u8; 32], [u8; 32]) {
    let mut hasher = Sha3_512::new();
    for p in parts {
        Digest::update(&mut hasher, p);
    }
    let out = hasher.finalize();
    (out[..32].try_into().unwrap(), out[32..].try_into().unwrap())
}

/// J(s) = SHAKE256(s, 32 bytes).
pub fn j(z: &[u8], c: &[u8]) -> [u8; 32] {
    let mut x = Shake256::default();
    x.update(z);
    x.update(c);
    let mut out = [0; 32];
    x.finalize_xof_into(&mut out);
    out
}

/// PRF_eta(s, b) = SHAKE256(s || b, 64 eta bytes).
pub fn prf(eta: usize, s: &[u8; 32], b: u8) -> Vec<u8> {
    let mut x = Shake256::default();
    x.update(s);
    x.update(&[b]);
    let mut out = vec![0; 64 * eta];
    x.finalize_xof_into(&mut out);
    out
}

/// Algorithm 7, SampleNTT: a uniformly random polynomial in NTT form, by
/// rejection sampling from SHAKE128(rho || j || i). Its input and output
/// are public, so branching on them is fine.
pub fn sample_ntt(rho: &[u8; 32], j: u8, i: u8) -> Poly {
    let mut x = Shake128::default();
    x.update(rho);
    x.update(&[j, i]);
    let mut reader = x.finalize_xof();
    let mut f = [0u16; N];
    let mut n = 0;
    // 168 bytes is the SHAKE128 rate; reading a block at a time gives the
    // same byte stream as reading 3 bytes at a time.
    let mut block = [0u8; 168];
    while n < N {
        reader.read(&mut block);
        for c in block.as_chunks::<3>().0 {
            let d1 = c[0] as u32 | (c[1] as u32 & 0x0f) << 8;
            let d2 = (c[1] as u32 >> 4) | (c[2] as u32) << 4;
            for d in [d1, d2] {
                if d < Q && n < N {
                    f[n] = d as u16;
                    n += 1;
                }
            }
        }
    }
    f
}

/// Algorithm 8, SamplePolyCBD_eta: coefficients `x - y` where `x` and `y`
/// are sums of `eta` random bits. `bytes` is `64 eta` bytes from `prf`.
pub fn sample_cbd(eta: usize, bytes: &[u8]) -> Poly {
    assert_eq!(bytes.len(), 64 * eta);
    let bit = |k: usize| ((bytes[k / 8] >> (k % 8)) & 1) as u32;
    core::array::from_fn(|i| {
        let base = 2 * i * eta;
        let x: u32 = (0..eta).map(|t| bit(base + t)).sum();
        let y: u32 = (0..eta).map(|t| bit(base + eta + t)).sum();
        csub(x + Q - y) as u16
    })
}
