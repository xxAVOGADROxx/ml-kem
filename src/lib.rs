//! ML-KEM (FIPS 203), the module-lattice key-encapsulation mechanism
//! standardised by NIST in August 2024.
//!
//! This is a from-scratch implementation written to be read alongside the
//! standard: function and variable names follow FIPS 203, and each
//! function cites the algorithm it implements. It passes the NIST ACVP
//! test vectors for all three parameter sets.
//!
//! **Not audited. Do not use it to protect real data.** Secret-dependent
//! code is written to be branch-free and division-free, but this has not
//! been verified on compiled output, and secrets are not zeroized.
//!
//! ```
//! use ml_kem::{ML_KEM_768, keygen_internal, encaps_internal, decaps};
//!
//! // In real use these 32-byte seeds come from a CSPRNG.
//! let (ek, dk) = keygen_internal(&ML_KEM_768, &[1; 32], &[2; 32]);
//! let (key, ct) = encaps_internal(&ML_KEM_768, &ek, &[3; 32]).unwrap();
//! assert_eq!(decaps(&ML_KEM_768, &dk, &ct).unwrap(), key);
//! ```

mod encode;
mod pke;
mod poly;
mod sample;

use sample::{g, h, j};

/// A parameter set (FIPS 203, table 2).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Params {
    pub name: &'static str,
    pub k: usize,
    pub eta1: usize,
    pub eta2: usize,
    pub du: u32,
    pub dv: u32,
}

pub const ML_KEM_512: Params = Params {
    name: "ML-KEM-512",
    k: 2,
    eta1: 3,
    eta2: 2,
    du: 10,
    dv: 4,
};
pub const ML_KEM_768: Params = Params {
    name: "ML-KEM-768",
    k: 3,
    eta1: 2,
    eta2: 2,
    du: 10,
    dv: 4,
};
pub const ML_KEM_1024: Params = Params {
    name: "ML-KEM-1024",
    k: 4,
    eta1: 2,
    eta2: 2,
    du: 11,
    dv: 5,
};

impl Params {
    /// Encapsulation key length in bytes, `384 k + 32`.
    pub const fn ek_len(&self) -> usize {
        384 * self.k + 32
    }

    /// Decapsulation key length in bytes, `768 k + 96`.
    pub const fn dk_len(&self) -> usize {
        768 * self.k + 96
    }

    /// Ciphertext length in bytes, `32 (du k + dv)`.
    pub const fn ct_len(&self) -> usize {
        32 * (self.du as usize * self.k + self.dv as usize)
    }

    /// Look up a parameter set by its FIPS 203 name, e.g. `"ML-KEM-768"`.
    pub fn by_name(name: &str) -> Option<Params> {
        [ML_KEM_512, ML_KEM_768, ML_KEM_1024]
            .into_iter()
            .find(|p| p.name == name)
    }
}

pub type SharedSecret = [u8; 32];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    /// The encapsulation key failed the type or modulus check (section 7.2).
    InvalidEncapsulationKey,
    /// The decapsulation key failed the type or hash check (section 7.3).
    InvalidDecapsulationKey,
    /// The ciphertext has the wrong length (section 7.3).
    InvalidCiphertext,
}

impl core::fmt::Display for Error {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Error::InvalidEncapsulationKey => "invalid ML-KEM encapsulation key",
            Error::InvalidDecapsulationKey => "invalid ML-KEM decapsulation key",
            Error::InvalidCiphertext => "invalid ML-KEM ciphertext",
        })
    }
}

impl std::error::Error for Error {}

/// Algorithm 16, ML-KEM.KeyGen_internal. Deterministic: `d` and `z` must
/// be fresh 32-byte values from a CSPRNG. Returns `(ek, dk)`.
pub fn keygen_internal(p: &Params, d: &[u8; 32], z: &[u8; 32]) -> (Vec<u8>, Vec<u8>) {
    let (ek, mut dk) = pke::keygen(p, d);
    dk.extend_from_slice(&ek);
    dk.extend_from_slice(&h(&ek));
    dk.extend_from_slice(z);
    (ek, dk)
}

/// Algorithm 19, ML-KEM.KeyGen, with randomness from `fill`, which must
/// fill its argument from a CSPRNG.
pub fn keygen(p: &Params, mut fill: impl FnMut(&mut [u8])) -> (Vec<u8>, Vec<u8>) {
    let (mut d, mut z) = ([0; 32], [0; 32]);
    fill(&mut d);
    fill(&mut z);
    keygen_internal(p, &d, &z)
}

/// Encapsulation key check (section 7.2): the right length, and every
/// coefficient already reduced mod q (decoding then re-encoding is the
/// identity).
pub fn check_encapsulation_key(p: &Params, ek: &[u8]) -> bool {
    if ek.len() != p.ek_len() {
        return false;
    }
    let polys = &ek[..384 * p.k];
    let mut reencoded = Vec::with_capacity(polys.len());
    for chunk in polys.as_chunks::<384>().0 {
        encode::byte_encode(12, &encode::byte_decode(12, chunk), &mut reencoded);
    }
    reencoded == polys
}

/// Decapsulation key check (section 7.3): the right length, and the hash
/// of the embedded encapsulation key matches the stored one.
pub fn check_decapsulation_key(p: &Params, dk: &[u8]) -> bool {
    let k = p.k;
    dk.len() == p.dk_len() && ct_eq(&h(&dk[384 * k..768 * k + 32]), &dk[768 * k + 32..768 * k + 64]) == 0xff
}

/// Algorithm 17, ML-KEM.Encaps_internal. Deterministic: `m` must be a
/// fresh 32-byte value from a CSPRNG. Returns `(K, c)`.
pub fn encaps_internal(p: &Params, ek: &[u8], m: &[u8; 32]) -> Result<(SharedSecret, Vec<u8>), Error> {
    if !check_encapsulation_key(p, ek) {
        return Err(Error::InvalidEncapsulationKey);
    }
    let (key, r) = g(&[m, &h(ek)]);
    Ok((key, pke::encrypt(p, ek, m, &r)))
}

/// Algorithm 20, ML-KEM.Encaps, with randomness from `fill`.
pub fn encaps(
    p: &Params,
    ek: &[u8],
    mut fill: impl FnMut(&mut [u8]),
) -> Result<(SharedSecret, Vec<u8>), Error> {
    let mut m = [0; 32];
    fill(&mut m);
    encaps_internal(p, ek, &m)
}

/// Algorithms 18 and 21, ML-KEM.Decaps.
///
/// Uses implicit rejection: an invalid ciphertext does not produce an
/// error but a pseudorandom key `J(z || c)`, chosen in constant time, so
/// that an attacker cannot tell which ciphertexts were rejected.
pub fn decaps(p: &Params, dk: &[u8], c: &[u8]) -> Result<SharedSecret, Error> {
    if c.len() != p.ct_len() {
        return Err(Error::InvalidCiphertext);
    }
    if !check_decapsulation_key(p, dk) {
        return Err(Error::InvalidDecapsulationKey);
    }
    let k = p.k;
    let dk_pke = &dk[..384 * k];
    let ek = &dk[384 * k..768 * k + 32];
    let hash = &dk[768 * k + 32..768 * k + 64];
    let z = &dk[768 * k + 64..];

    let m = pke::decrypt(p, dk_pke, c);
    let (key, r) = g(&[&m, hash]);
    let rejected = j(z, c);
    let c2 = pke::encrypt(p, ek, &m, &r);

    let equal = ct_eq(c, &c2);
    Ok(core::array::from_fn(|i| ct_select(equal, key[i], rejected[i])))
}

/// `0xff` if `a == b`, else `0x00`, in time that depends only on the
/// lengths.
fn ct_eq(a: &[u8], b: &[u8]) -> u8 {
    if a.len() != b.len() {
        return 0;
    }
    let diff = a.iter().zip(b).fold(0u8, |acc, (x, y)| acc | (x ^ y));
    // diff = 0 gives 0xffff >> 8 = 0xff; diff in 1..=255 gives 0.
    let mask = ((diff as u16).wrapping_sub(1) >> 8) as u8;
    core::hint::black_box(mask)
}

/// `a` if `mask == 0xff`, `b` if `mask == 0`.
fn ct_select(mask: u8, a: u8, b: u8) -> u8 {
    b ^ ((a ^ b) & mask)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sizes_match_fips_203_table_3() {
        let sizes = |p: Params| (p.ek_len(), p.dk_len(), p.ct_len());
        assert_eq!(sizes(ML_KEM_512), (800, 1632, 768));
        assert_eq!(sizes(ML_KEM_768), (1184, 2400, 1088));
        assert_eq!(sizes(ML_KEM_1024), (1568, 3168, 1568));
    }

    #[test]
    fn round_trip_and_implicit_rejection() {
        for p in [ML_KEM_512, ML_KEM_768, ML_KEM_1024] {
            let (ek, dk) = keygen_internal(&p, &[7; 32], &[8; 32]);
            let (key, mut c) = encaps_internal(&p, &ek, &[9; 32]).unwrap();
            assert_eq!(decaps(&p, &dk, &c).unwrap(), key);

            c[0] ^= 1;
            let rejected = decaps(&p, &dk, &c).unwrap();
            assert_ne!(rejected, key);
            assert_eq!(rejected, j(&dk[dk.len() - 32..], &c));
        }
    }

    #[test]
    fn rejects_bad_lengths() {
        let p = ML_KEM_512;
        let (ek, dk) = keygen_internal(&p, &[1; 32], &[2; 32]);
        assert_eq!(
            encaps_internal(&p, &ek[1..], &[0; 32]),
            Err(Error::InvalidEncapsulationKey)
        );
        assert_eq!(decaps(&p, &dk, &[0; 767]), Err(Error::InvalidCiphertext));
        assert_eq!(
            decaps(&p, &dk[1..], &[0; 768]),
            Err(Error::InvalidDecapsulationKey)
        );
    }
}
