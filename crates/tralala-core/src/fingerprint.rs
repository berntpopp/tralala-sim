//! Canonical JSON and the run fingerprint.
//!
//! Canonical form: object keys sorted, no whitespace, serde_json number formatting.
//! Fingerprint = SHA-256 hex over the canonical JSON of `{"config", "packs", "adapters",
//! "inputs"}` where `inputs` maps names (reference region, model files) to their SHA-256.

use serde_json::Value;

/// Canonical JSON text of a value (sorted keys, compact).
#[must_use]
pub fn canonical_json(value: &Value) -> String {
    let _ = value;
    todo!("agent core-model")
}

/// Lowercase hex SHA-256.
#[must_use]
pub fn sha256_hex(bytes: &[u8]) -> String {
    let _ = bytes;
    todo!("agent core-model")
}

/// `sha256:<hex>` of the canonical JSON of `value`.
#[must_use]
pub fn fingerprint(value: &Value) -> String {
    format!("sha256:{}", sha256_hex(canonical_json(value).as_bytes()))
}
