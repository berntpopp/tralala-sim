//! The run fingerprint: everything that determines the simulated reads (and so the read names).

use std::collections::BTreeMap;

use serde_json::{Value, json};
use tralala_core::config::RunConfig;
use tralala_core::fingerprint::fingerprint;

use super::{Locus, Res, Sims, ctx};

/// Fingerprint of everything that determines the simulated reads (and so the read names).
pub(super) fn run_fingerprint(
    cfg: &RunConfig,
    loci: &[Locus],
    sims: &Sims,
    inputs: &BTreeMap<String, Value>,
) -> Res<String> {
    Ok(fingerprint(&json!({
        "config": content_config(cfg)?,
        "packs": loci.iter().map(|l| serde_json::to_value(&l.pack).map(|v| (l.pack.id.clone(), v)))
            .collect::<Result<BTreeMap<_, _>, _>>().map_err(ctx("pack"))?,
        "adapters": sims.iter().map(|(id, (d, _))| serde_json::to_value(d).map(|v| (id.clone(), v)))
            .collect::<Result<BTreeMap<_, _>, _>>().map_err(ctx("adapter"))?,
        "inputs": inputs,
        // Keep the "tralala" key (not "tralala-sim") so existing run caches/fingerprints stay valid.
        "tralala": env!("CARGO_PKG_VERSION"),
    })))
}

/// The config as it affects the simulated reads: `run.threads`, `run.out_dir`, `run.gzip` (a
/// container format) and every alignment setting (`reference.*.align|align_pad_bp|mmi`,
/// `library[].align`, `sample.name`, which only feeds the BAM read group) are excluded, so they
/// change neither the fingerprint nor the read names derived from it. Provenance records them.
fn content_config(cfg: &RunConfig) -> Res<Value> {
    let mut v = serde_json::to_value(cfg).map_err(ctx("config"))?;
    let strip = |v: &mut Value, keys: &[&str]| {
        if let Some(o) = v.as_object_mut() {
            for k in keys {
                o.remove(*k);
            }
        }
    };
    strip(&mut v["run"], &["threads", "out_dir", "gzip"]);
    strip(&mut v["sample"], &["name"]);
    if let Some(refs) = v.get_mut("reference").and_then(Value::as_object_mut) {
        for r in refs.values_mut() {
            strip(r, &["align", "align_pad_bp", "mmi"]);
        }
    }
    if let Some(libs) = v.get_mut("library").and_then(Value::as_array_mut) {
        for l in libs {
            strip(l, &["align"]);
        }
    }
    Ok(v)
}
