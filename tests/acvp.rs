//! NIST ACVP test vectors for FIPS 203, from
//! <https://github.com/usnistgov/ACVP-Server> (`gen-val/json-files`,
//! `internalProjection.json` of ML-KEM-keyGen-FIPS203 and
//! ML-KEM-encapDecap-FIPS203).

use ml_kem::*;
use serde_json::Value;

fn load(name: &str) -> Value {
    let path = format!("{}/tests/acvp/{name}", env!("CARGO_MANIFEST_DIR"));
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

fn hex(v: &Value) -> Vec<u8> {
    let s = v.as_str().expect("hex string");
    (0..s.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&s[i..i + 2], 16).unwrap())
        .collect()
}

fn hex32(v: &Value) -> [u8; 32] {
    hex(v).try_into().unwrap()
}

/// Run `check` on every test, grouped with its parameter set and the
/// group's function, and return the number of tests run.
fn each_test(file: &str, mut check: impl FnMut(&Params, &str, &Value)) -> usize {
    let mut n = 0;
    for group in load(file)["testGroups"].as_array().unwrap() {
        let p = Params::by_name(group["parameterSet"].as_str().unwrap()).unwrap();
        let function = group["function"].as_str().unwrap_or("keyGen");
        for test in group["tests"].as_array().unwrap() {
            check(&p, function, test);
            n += 1;
        }
    }
    n
}

#[test]
fn key_generation() {
    let n = each_test("ML-KEM-keyGen-FIPS203.json", |p, _, t| {
        let (ek, dk) = keygen_internal(p, &hex32(&t["d"]), &hex32(&t["z"]));
        assert_eq!(ek, hex(&t["ek"]), "{} tcId {}", p.name, t["tcId"]);
        assert_eq!(dk, hex(&t["dk"]), "{} tcId {}", p.name, t["tcId"]);
    });
    assert_eq!(n, 75);
}

#[test]
fn encapsulation_decapsulation_and_key_checks() {
    let mut seen = std::collections::BTreeMap::new();
    each_test("ML-KEM-encapDecap-FIPS203.json", |p, function, t| {
        let id = format!("{} {function} tcId {}", p.name, t["tcId"]);
        match function {
            "encapsulation" => {
                let (k, c) = encaps_internal(p, &hex(&t["ek"]), &hex32(&t["m"])).unwrap();
                assert_eq!(c, hex(&t["c"]), "{id}");
                assert_eq!(k.to_vec(), hex(&t["k"]), "{id}");
            }
            // Valid and modified ciphertexts: both must give the expected
            // key (the real one, or the implicit rejection value).
            "decapsulation" => {
                let k = decaps(p, &hex(&t["dk"]), &hex(&t["c"])).unwrap();
                assert_eq!(k.to_vec(), hex(&t["k"]), "{id}");
            }
            "encapsulationKeyCheck" => {
                let expected = t["testPassed"].as_bool().unwrap();
                assert_eq!(check_encapsulation_key(p, &hex(&t["ek"])), expected, "{id}");
            }
            "decapsulationKeyCheck" => {
                let expected = t["testPassed"].as_bool().unwrap();
                assert_eq!(check_decapsulation_key(p, &hex(&t["dk"])), expected, "{id}");
            }
            other => panic!("unknown function {other}"),
        }
        *seen.entry(function.to_string()).or_insert(0) += 1;
    });
    assert_eq!(seen["encapsulation"], 75);
    assert_eq!(seen["decapsulation"], 30);
    assert_eq!(seen["encapsulationKeyCheck"], 30);
    assert_eq!(seen["decapsulationKeyCheck"], 30);
}
