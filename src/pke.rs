//! K-PKE, the internal public-key encryption scheme (FIPS 203, section 5).
//! It is only CPA-secure and is never exposed on its own.

use crate::Params;
use crate::encode::{byte_decode, byte_encode, compress_poly, decompress_poly};
use crate::poly::{Poly, dot_ntt, ntt, ntt_inv, poly_add, poly_sub};
use crate::sample::{g, prf, sample_cbd, sample_ntt};

/// The matrix `A` in NTT form, row-major: `a[i * k + j] = SampleNTT(rho || j || i)`.
fn matrix(p: &Params, rho: &[u8; 32]) -> Vec<Poly> {
    let k = p.k;
    (0..k * k)
        .map(|n| sample_ntt(rho, (n % k) as u8, (n / k) as u8))
        .collect()
}

/// `k` polynomials from SamplePolyCBD_eta(PRF_eta(seed, counter)), counter
/// incremented after each one.
fn sample_vector(k: usize, eta: usize, seed: &[u8; 32], counter: &mut u8) -> Vec<Poly> {
    (0..k)
        .map(|_| {
            let f = sample_cbd(eta, &prf(eta, seed, *counter));
            *counter += 1;
            f
        })
        .collect()
}

fn ntt_vector(v: &mut [Poly]) {
    v.iter_mut().for_each(ntt);
}

/// Algorithm 13, K-PKE.KeyGen. Returns `(ek, dk)`.
pub fn keygen(p: &Params, d: &[u8; 32]) -> (Vec<u8>, Vec<u8>) {
    let k = p.k;
    let (rho, sigma) = g(&[d, &[k as u8]]);
    let a = matrix(p, &rho);
    let mut counter = 0;
    let mut s = sample_vector(k, p.eta1, &sigma, &mut counter);
    let mut e = sample_vector(k, p.eta1, &sigma, &mut counter);
    ntt_vector(&mut s);
    ntt_vector(&mut e);

    let mut ek = Vec::with_capacity(p.ek_len());
    for i in 0..k {
        let row = a[i * k..(i + 1) * k].iter().zip(&s);
        let t = poly_add(&dot_ntt(row), &e[i]);
        byte_encode(12, &t, &mut ek);
    }
    ek.extend_from_slice(&rho);

    let mut dk = Vec::with_capacity(384 * k);
    for si in &s {
        byte_encode(12, si, &mut dk);
    }
    (ek, dk)
}

/// Algorithm 14, K-PKE.Encrypt. `ek` must already have the right length.
pub fn encrypt(p: &Params, ek: &[u8], m: &[u8; 32], r: &[u8; 32]) -> Vec<u8> {
    let k = p.k;
    let t: Vec<Poly> = ek[..384 * k]
        .as_chunks::<384>()
        .0
        .iter()
        .map(|b| byte_decode(12, b))
        .collect();
    let rho: [u8; 32] = ek[384 * k..].try_into().unwrap();
    let a = matrix(p, &rho);

    let mut counter = 0;
    let mut y = sample_vector(k, p.eta1, r, &mut counter);
    let e1 = sample_vector(k, p.eta2, r, &mut counter);
    let e2 = sample_cbd(p.eta2, &prf(p.eta2, r, counter));
    ntt_vector(&mut y);

    let mut c = Vec::with_capacity(p.ct_len());
    for i in 0..k {
        // Column i of A, that is row i of A transposed.
        let column = (0..k).map(|j| &a[j * k + i]).zip(&y);
        let mut u = dot_ntt(column);
        ntt_inv(&mut u);
        let u = poly_add(&u, &e1[i]);
        byte_encode(p.du, &compress_poly(p.du, &u), &mut c);
    }

    let mu = decompress_poly(1, &byte_decode(1, m));
    let mut v = dot_ntt(t.iter().zip(&y));
    ntt_inv(&mut v);
    let v = poly_add(&poly_add(&v, &e2), &mu);
    byte_encode(p.dv, &compress_poly(p.dv, &v), &mut c);
    c
}

/// Algorithm 15, K-PKE.Decrypt. Lengths must already be checked.
pub fn decrypt(p: &Params, dk: &[u8], c: &[u8]) -> [u8; 32] {
    let k = p.k;
    let (c1, c2) = c.split_at(32 * p.du as usize * k);
    let mut u: Vec<Poly> = c1
        .chunks_exact(32 * p.du as usize)
        .map(|b| decompress_poly(p.du, &byte_decode(p.du, b)))
        .collect();
    let v = decompress_poly(p.dv, &byte_decode(p.dv, c2));
    let s: Vec<Poly> = dk
        .as_chunks::<384>()
        .0
        .iter()
        .map(|b| byte_decode(12, b))
        .collect();

    ntt_vector(&mut u);
    let mut su = dot_ntt(s.iter().zip(&u));
    ntt_inv(&mut su);
    let w = poly_sub(&v, &su);

    let mut m = Vec::with_capacity(32);
    byte_encode(1, &compress_poly(1, &w), &mut m);
    m.try_into().unwrap()
}
