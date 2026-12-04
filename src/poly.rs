//! Arithmetic in `Z_q[X]/(X^256 + 1)` and the NTT (FIPS 203, section 4.3).
//!
//! Coefficients are stored as `u16` in `[0, q)`. Every operation on
//! coefficients is branch-free, because coefficients of secret polynomials
//! are secret.

pub const N: usize = 256;
pub const Q: u32 = 3329;

pub type Poly = [u16; N];

/// `x - q` if `x >= q`, else `x`, without branching. Needs `x < q + 2^31`.
#[inline]
pub fn csub(x: u32) -> u32 {
    let t = x.wrapping_sub(Q);
    // mask is all ones when t wrapped around, that is when x < q.
    let mask = 0u32.wrapping_sub(t >> 31);
    t ^ ((x ^ t) & mask)
}

/// `floor(2^36 / q)`, for Barrett reduction.
const BARRETT_M: u64 = (1 << 36) / Q as u64;

/// `x mod q` for `x < 2^26` (products of two coefficients are `< 2^24`).
///
/// The estimate `floor(x * M / 2^36)` of `floor(x / q)` is exact or one
/// too small, so the remainder is in `[0, 2q)` and one conditional
/// subtraction finishes the job.
#[inline]
pub fn reduce(x: u32) -> u16 {
    let quotient = ((x as u64 * BARRETT_M) >> 36) as u32;
    csub(x - quotient * Q) as u16
}

#[inline]
pub fn add(a: u16, b: u16) -> u16 {
    csub(a as u32 + b as u32) as u16
}

#[inline]
pub fn sub(a: u16, b: u16) -> u16 {
    csub(a as u32 + Q - b as u32) as u16
}

#[inline]
pub fn mul(a: u16, b: u16) -> u16 {
    reduce(a as u32 * b as u32)
}

pub fn poly_add(a: &Poly, b: &Poly) -> Poly {
    core::array::from_fn(|i| add(a[i], b[i]))
}

pub fn poly_sub(a: &Poly, b: &Poly) -> Poly {
    core::array::from_fn(|i| sub(a[i], b[i]))
}

const fn bit_rev7(i: usize) -> usize {
    let mut r = 0;
    let mut k = 0;
    while k < 7 {
        r |= ((i >> k) & 1) << (6 - k);
        k += 1;
    }
    r
}

const fn pow_zeta(e: usize) -> u16 {
    let mut r = 1u32;
    let mut k = 0;
    while k < e {
        r = r * 17 % Q;
        k += 1;
    }
    r as u16
}

/// `zeta^BitRev7(i)` with `zeta = 17`, a primitive 256-th root of unity mod q.
const ZETAS: [u16; 128] = {
    let mut z = [0; 128];
    let mut i = 0;
    while i < 128 {
        z[i] = pow_zeta(bit_rev7(i));
        i += 1;
    }
    z
};

/// `zeta^(2 BitRev7(i) + 1)`, the roots of the 128 quadratic factors
/// `X^2 - gamma` used by `multiply_ntts`.
const GAMMAS: [u16; 128] = {
    let mut g = [0; 128];
    let mut i = 0;
    while i < 128 {
        g[i] = pow_zeta(2 * bit_rev7(i) + 1);
        i += 1;
    }
    g
};

/// `128^-1 mod q`.
const N_INV: u16 = 3303;

/// Algorithm 9, NTT. In place.
pub fn ntt(f: &mut Poly) {
    let mut i = 1;
    let mut len = 128;
    while len >= 2 {
        for start in (0..N).step_by(2 * len) {
            let zeta = ZETAS[i];
            i += 1;
            for j in start..start + len {
                let t = mul(zeta, f[j + len]);
                f[j + len] = sub(f[j], t);
                f[j] = add(f[j], t);
            }
        }
        len /= 2;
    }
}

/// Algorithm 10, NTT^-1. In place.
pub fn ntt_inv(f: &mut Poly) {
    let mut i = 127;
    let mut len = 2;
    while len <= 128 {
        for start in (0..N).step_by(2 * len) {
            let zeta = ZETAS[i];
            i -= 1;
            for j in start..start + len {
                let t = f[j];
                f[j] = add(t, f[j + len]);
                f[j + len] = mul(zeta, sub(f[j + len], t));
            }
        }
        len *= 2;
    }
    for c in f.iter_mut() {
        *c = mul(*c, N_INV);
    }
}

/// Algorithms 11 and 12: product of two polynomials in NTT form.
pub fn multiply_ntts(a: &Poly, b: &Poly) -> Poly {
    let mut c = [0; N];
    for i in 0..128 {
        let (a0, a1, b0, b1) = (a[2 * i], a[2 * i + 1], b[2 * i], b[2 * i + 1]);
        c[2 * i] = add(mul(a0, b0), mul(mul(a1, b1), GAMMAS[i]));
        c[2 * i + 1] = add(mul(a0, b1), mul(a1, b0));
    }
    c
}

/// `sum_i a[i] * b[i]` for vectors in NTT form.
pub fn dot_ntt<'a>(pairs: impl Iterator<Item = (&'a Poly, &'a Poly)>) -> Poly {
    pairs.fold([0; N], |acc, (a, b)| poly_add(&acc, &multiply_ntts(a, b)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reduce_is_exact_on_its_whole_domain() {
        for x in 0..(1u32 << 26) {
            assert_eq!(reduce(x) as u32, x % Q, "x = {x}");
        }
    }

    #[test]
    fn csub_matches_branching_version() {
        for x in 0..2 * Q {
            assert_eq!(csub(x), if x >= Q { x - Q } else { x });
        }
    }

    #[test]
    fn tables_match_fips_203_appendix_a() {
        assert_eq!(&ZETAS[..4], &[1, 1729, 2580, 3289]);
        // BitRev7(127) = 127.
        assert_eq!(ZETAS[127], pow_zeta(127));
        // ZETAS[1] = zeta^64, and zeta has order 256, so its square is -1.
        assert_eq!(mul(ZETAS[1], ZETAS[1]), Q as u16 - 1);
        assert_eq!(&GAMMAS[..4], &[17, 3312, 2761, 568]);
        assert_eq!(mul(N_INV, 128), 1);
    }

    fn sample(seed: u32) -> Poly {
        // Small LCG; only needs to look random-ish.
        let mut s = seed;
        core::array::from_fn(|_| {
            s = s.wrapping_mul(1_103_515_245).wrapping_add(12345);
            ((s >> 16) % Q) as u16
        })
    }

    /// Schoolbook product in Z_q[X]/(X^256 + 1).
    fn naive_mul(a: &Poly, b: &Poly) -> Poly {
        let mut c = [0u16; N];
        for i in 0..N {
            for j in 0..N {
                let p = mul(a[i], b[j]);
                if i + j < N {
                    c[i + j] = add(c[i + j], p);
                } else {
                    c[i + j - N] = sub(c[i + j - N], p);
                }
            }
        }
        c
    }

    #[test]
    fn ntt_round_trip() {
        for seed in 0..20 {
            let f = sample(seed);
            let mut g = f;
            ntt(&mut g);
            ntt_inv(&mut g);
            assert_eq!(f, g);
        }
    }

    #[test]
    fn ntt_multiplication_is_polynomial_multiplication() {
        for seed in 0..5 {
            let (a, b) = (sample(seed), sample(seed + 100));
            let (mut x, mut y) = (a, b);
            ntt(&mut x);
            ntt(&mut y);
            let mut c = multiply_ntts(&x, &y);
            ntt_inv(&mut c);
            assert_eq!(c, naive_mul(&a, &b));
        }
    }
}
