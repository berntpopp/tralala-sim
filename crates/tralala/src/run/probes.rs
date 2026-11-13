//! `probes = { bed, ... }` on a `wgs` library: read and check each library's probe BED.

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

use serde_json::Value;
use tralala_core::capture::{Bed, parse_bed};
use tralala_core::config::{Library, RunConfig};
use tralala_core::fingerprint::sha256_hex;

use super::{Res, ctx};
use crate::io::read_fai;

/// Library index → its probe intervals.
pub(super) type Beds = BTreeMap<usize, Bed>;

/// Each library's probe BED, parsed; every contig must be in the sample build's `.fai` (hard
/// error). Its content hash goes into `inputs["probes/{library}"]`.
pub(super) fn load(cfg: &RunConfig, inputs: &mut BTreeMap<String, Value>) -> Res<Beds> {
    let mut beds = Beds::new();
    for (i, lib) in cfg.library.iter().enumerate() {
        let Library::Wgs {
            probes: Some(p), ..
        } = lib
        else {
            continue;
        };
        let text = fs::read_to_string(&p.bed).map_err(ctx(&p.bed))?;
        let bed = parse_bed(&text).map_err(ctx(&p.bed))?;
        let build = &cfg.sample.build;
        let reference = cfg
            .reference
            .get(build)
            .ok_or_else(|| format!("config: sample.build {build:?} has no reference"))?;
        let fai = format!("{}.fai", reference.fasta);
        let contigs = read_fai(Path::new(&fai)).map_err(ctx(&fai))?;
        if let Some(c) = bed.keys().find(|c| !contigs.contains_key(*c)) {
            return Err(format!("{}: contig {c:?} is not in {fai}", p.bed));
        }
        inputs.insert(
            format!("probes/{i}"),
            Value::String(sha256_hex(text.as_bytes())),
        );
        beds.insert(i, bed);
    }
    Ok(beds)
}
