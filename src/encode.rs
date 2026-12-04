//! Byte encoding and compression (FIPS 203, sections 4.2.1 and 4.2.2).

use crate::poly::{N, Poly, Q, csub};

/// Algorithm 5, ByteEncode_d: 256 integers of `d` bits each, packed
/// little-endian into `32 d` bytes appended to `out`. Coefficients must be
/// `< 2^d` (or `< q` when `d = 12`).
pub fn byte_encode(d: u32, f: &Poly, out: &mut Vec<u8>) {
    let mut acc: u32 = 0;
    let mut bits = 0;
    for &a in f {
        acc |= (a as u32) << bits;
        bits += d;
        while bits >= 8 {
            out.push(acc as u8);
            acc >>= 8;
            bits -= 8;
        }
    }
}

/// Algorithm 6, ByteDecode_d. `bytes` must be exactly `32 d` long. For
/// `d = 12` the result is reduced mod q, as the standard requires (the
/// encapsulation key check relies on this to detect values `>= q`).
pub fn byte_decode(d: u32, bytes: &[u8]) -> Poly {
    assert_eq!(bytes.len(), 32 * d as usize);
    let mask = (1u32 << d) - 1;
    let mut f = [0u16; N];
    let mut acc: u32 = 0;
    let mut bits = 0;
    let mut input = bytes.iter();
    for c in f.iter_mut() {
        while bits < d {
            acc |= (*input.next().unwrap() as u32) << bits;
            bits += 8;
        }
        let x = acc & mask;
        *c = if d == 12 { csub(x) } else { x } as u16;
        acc >>= d;
        bits -= d;
    }
    f
}

/// `ceil(2^40 / 2q)`: multiplying by it and shifting right by 40 divides
/// exactly by `2q` for every numerator that `compress` produces. This
/// avoids a division instruction, whose timing can depend on its operands
/// (the KyberSlash attacks).
const DIV_2Q: u64 = (1u64 << 40).div_ceil(2 * Q as u64);

/// Compress_d (equation 4.7): `round(2^d / q * x) mod 2^d`, for `d < 12`.
#[inline]
pub fn compress(d: u32, x: u16) -> u16 {
    let numerator = ((x as u64) << (d + 1)) + Q as u64;
    (((numerator * DIV_2Q) >> 40) as u32 & ((1 << d) - 1)) as u16
}

/// Decompress_d (equation 4.8): `round(q / 2^d * y)`, for `d < 12`.
#[inline]
pub fn decompress(d: u32, y: u16) -> u16 {
    ((Q * y as u32 + (1 << (d - 1))) >> d) as u16
}

pub fn compress_poly(d: u32, f: &Poly) -> Poly {
    core::array::from_fn(|i| compress(d, f[i]))
}

pub fn decompress_poly(d: u32, f: &Poly) -> Poly {
    core::array::from_fn(|i| decompress(d, f[i]))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The definitions with exact rational rounding.
    fn compress_ref(d: u32, x: u16) -> u16 {
        let num = (x as u64) << d;
        // round(num / q), ties up.
        (((2 * num + Q as u64) / (2 * Q as u64)) % (1 << d)) as u16
    }

    fn decompress_ref(d: u32, y: u16) -> u16 {
        let num = Q as u64 * y as u64;
        ((2 * num + (1 << d)) / (1 << (d + 1))) as u16
    }

    #[test]
    fn compress_matches_definition_exhaustively() {
        for d in 1..12 {
            for x in 0..Q as u16 {
                assert_eq!(compress(d, x), compress_ref(d, x), "d = {d}, x = {x}");
            }
            for y in 0..(1u16 << d) {
                assert_eq!(decompress(d, y), decompress_ref(d, y), "d = {d}, y = {y}");
            }
        }
    }

    #[test]
    fn encode_decode_round_trip() {
        for d in 1..=12 {
            let m = if d == 12 { Q } else { 1 << d };
            let f: Poly = core::array::from_fn(|i| ((i as u32 * 2654435761) % m) as u16);
            let mut bytes = Vec::new();
            byte_encode(d, &f, &mut bytes);
            assert_eq!(bytes.len(), 32 * d as usize);
            assert_eq!(byte_decode(d, &bytes), f);
        }
    }

    #[test]
    fn decode_12_reduces_mod_q() {
        let bytes = [0xff; 384];
        assert!(byte_decode(12, &bytes).iter().all(|&c| c as u32 == 4095 - Q));
    }
}
