//! Canonical JSON and the run fingerprint.
//!
//! Canonical form: object keys sorted, no whitespace, `serde_json` number formatting.
//! Fingerprint = SHA-256 hex over the canonical JSON of `{"config", "packs", "adapters",
//! "inputs"}` where `inputs` maps names (reference region, model files) to their SHA-256.

use std::fmt::Write as _;

use serde_json::Value;
use sha2::{Digest, Sha256};

/// Canonical JSON text of a value (sorted keys, compact).
#[must_use]
pub fn canonical_json(value: &Value) -> String {
    let mut out = String::new();
    write_canonical(value, &mut out);
    out
}

// Sorts explicitly: serde_json's Map keeps insertion order if any crate enables `preserve_order`.
fn write_canonical(value: &Value, out: &mut String) {
    match value {
        Value::Array(items) => {
            out.push('[');
            for (i, v) in items.iter().enumerate() {
                if i > 0 {
                    out.push(',');
                }
                write_canonical(v, out);
            }
            out.push(']');
        }
        Value::Object(map) => {
            let mut entries: Vec<_> = map.iter().collect();
            entries.sort_by_key(|(k, _)| *k);
            out.push('{');
            for (i, (k, v)) in entries.into_iter().enumerate() {
                if i > 0 {
                    out.push(',');
                }
                out.push_str(&Value::String(k.clone()).to_string());
                out.push(':');
                write_canonical(v, out);
            }
            out.push('}');
        }
        scalar => out.push_str(&scalar.to_string()),
    }
}

/// Lowercase hex SHA-256.
#[must_use]
pub fn sha256_hex(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .fold(String::with_capacity(64), |mut s, b| {
            let _ = write!(s, "{b:02x}");
            s
        })
}

/// `sha256:<hex>` of the canonical JSON of `value`.
#[must_use]
pub fn fingerprint(value: &Value) -> String {
    format!("sha256:{}", sha256_hex(canonical_json(value).as_bytes()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn sha256_of_empty_input() {
        assert_eq!(
            sha256_hex(b""),
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
    }

    #[test]
    fn key_order_does_not_matter_but_values_do() {
        let a: Value = serde_json::from_str(r#"{"b": {"y": 1, "x": [2, 3]}, "a": "s"}"#).unwrap();
        let b: Value = serde_json::from_str(r#"{"a":"s","b":{"x":[2,3],"y":1}}"#).unwrap();
        assert_eq!(canonical_json(&a), r#"{"a":"s","b":{"x":[2,3],"y":1}}"#);
        assert_eq!(fingerprint(&a), fingerprint(&b));
        assert_ne!(
            fingerprint(&a),
            fingerprint(&json!({"a": "s", "b": {"x": [2, 3], "y": 2}}))
        );
    }

    #[test]
    fn floats_round_trip() {
        for f in [0.1, 1.0 / 3.0, 1e-300, f64::MAX, -2.5e-8, 5e-324] {
            let text = canonical_json(&json!({ "f": f }));
            let back: Value = serde_json::from_str(&text).unwrap();
            assert_eq!(back["f"].as_f64().unwrap().to_bits(), f.to_bits(), "{text}");
            assert_eq!(canonical_json(&back), text);
        }
    }

    #[test]
    fn pinned_vector() {
        // Pinned 2026-11-10; hash cross-checked with `printf '%s' <canonical> | sha256sum`.
        // Changing the canonical form changes every run fingerprint.
        let v = json!({"seed": 42, "packs": ["HD_HTT"], "w": 0.5, "s": "a\"b"});
        assert_eq!(
            canonical_json(&v),
            r#"{"packs":["HD_HTT"],"s":"a\"b","seed":42,"w":0.5}"#
        );
        assert_eq!(
            fingerprint(&v),
            "sha256:4b937712418c874f63d936dade5507b140a4379324a345de9efaa0c254972fa8"
        );
    }
}
