# ml-kem

A from-scratch implementation of **ML-KEM** ([FIPS 203](https://csrc.nist.gov/pubs/fips/203/final)),
the post-quantum key-encapsulation mechanism NIST standardised in 2024 (formerly Kyber),
in Rust, with all three parameter sets: ML-KEM-512, ML-KEM-768 and ML-KEM-1024.

> **Not audited. Do not use it to protect real data.** For production use
> [RustCrypto's `ml-kem`](https://crates.io/crates/ml-kem), [`libcrux`](https://github.com/cryspen/libcrux)
> or [`aws-lc-rs`](https://crates.io/crates/aws-lc-rs). This crate is meant to be read next to
> the standard.

## Validation

The test suite runs the official NIST
[ACVP](https://github.com/usnistgov/ACVP-Server) vectors (`internalProjection.json` of
`ML-KEM-keyGen-FIPS203` and `ML-KEM-encapDecap-FIPS203`), 240 vectors in total:

| Function                   | Vectors | Checks                                               |
|----------------------------|--------:|------------------------------------------------------|
| KeyGen                     |      75 | `(d, z) → (ek, dk)`                                  |
| Encapsulation              |      75 | `(ek, m) → (K, c)`                                   |
| Decapsulation              |      30 | `(dk, c) → K`, half of them with modified ciphertexts (implicit rejection) |
| Encapsulation key check    |      30 | modulus check (section 7.2)                          |
| Decapsulation key check    |      30 | hash check (section 7.3)                             |

Unit tests also check, exhaustively where possible:

- Barrett reduction against `x % q` for every `x < 2^26`;
- `Compress_d` and `Decompress_d` against their definitions for every `d` and every input;
- NTT multiplication against schoolbook multiplication in `Z_q[X]/(X^256 + 1)`.

```
cargo test --release
```

## Usage

```rust
use ml_kem::{ML_KEM_768, keygen, encaps, decaps};

// Any CSPRNG, e.g. getrandom::fill.
let rng = |buf: &mut [u8]| getrandom::fill(buf).unwrap();

let (ek, dk) = keygen(&ML_KEM_768, rng);            // receiver
let (key, ct) = encaps(&ML_KEM_768, &ek, rng)?;     // sender
assert_eq!(decaps(&ML_KEM_768, &dk, &ct)?, key);    // receiver
```

The deterministic `keygen_internal` and `encaps_internal` take the seeds directly; they are
what the test vectors exercise.

## Layout

| File            | FIPS 203                                                        |
|-----------------|-----------------------------------------------------------------|
| `src/poly.rs`   | 4.3: arithmetic mod q, NTT, NTT⁻¹, MultiplyNTTs (Algorithms 9–12) |
| `src/encode.rs` | 4.2.1: ByteEncode, ByteDecode, Compress, Decompress (Algorithms 5–6) |
| `src/sample.rs` | 4.1 and 4.2.2: G, H, J, PRF, SampleNTT, SamplePolyCBD (Algorithms 7–8) |
| `src/pke.rs`    | 5: K-PKE KeyGen, Encrypt, Decrypt (Algorithms 13–15)            |
| `src/lib.rs`    | 6 and 7: ML-KEM and its input checks (Algorithms 16–21)          |

## Side channels

Code that touches secret data avoids secret-dependent branches, memory accesses and
divisions:

- Reduction mod q is Barrett reduction followed by a branch-free conditional subtraction.
- `Compress_d` divides by `2q` with a multiplication and a shift instead of `/`, whose
  timing can depend on its operands on many CPUs. Variable-time division in this exact
  step is what the [KyberSlash](https://kyberslash.cr.yp.to/) attacks exploited.
- Decapsulation compares the re-encrypted ciphertext and selects between the real key
  and the rejection key `J(z || c)` with masks, never with `if`.

What is **not** done: the compiled code has not been checked for constant-time behaviour
(for example with `dudect` or by reading the assembly), secrets are not zeroized after use,
and nothing is vectorised.

## License

Licensed under either of [Apache License 2.0](LICENSE-APACHE) or [MIT](LICENSE-MIT), at your option.
