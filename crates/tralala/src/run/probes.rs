//! Library BED inputs: `probes = { bed, ... }` on `wgs` and `cuts = "<bed>"` on `cas9`.

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

use serde_json::Value;
use tralala_core::capture::{Bed, parse_bed};
use tralala_core::cas9::{locus_cuts, parse_cuts};
use tralala_core::config::{Library, RunConfig};
use tralala_core::fingerprint::sha256_hex;

use super::{Locus, Res, ctx};
use crate::io::read_fai;

/// Parsed library BEDs and sampled Cas9 genome-wide off-target windows.
pub(super) struct Beds {
    pub(super) probes: BTreeMap<usize, Bed>,
    pub(super) cuts: BTreeMap<usize, Vec<(u64, u64)>>,
    pub(super) off_targets: super::offtarget::OffTargets,
}

/// Read and check each library's `probes` or `cuts` BED against the sample build's `.fai` and
/// loci, recording `inputs["probes/{i}"]` / `inputs["cuts/{i}"]`.
pub(super) fn load(
    cfg: &RunConfig,
    loci: &[Locus],
    inputs: &mut BTreeMap<String, Value>,
) -> Res<Beds> {
    let (mut probes, mut cuts) = (BTreeMap::new(), BTreeMap::new());
    for (i, lib) in cfg.library.iter().enumerate() {
        match lib {
            Library::Wgs {
                probes: Some(p), ..
            } => {
                let text = read_checked(cfg, &p.bed, parse_bed)?;
                inputs.insert(
                    format!("probes/{i}"),
                    Value::String(sha256_hex(text.0.as_bytes())),
                );
                probes.insert(i, text.1);
            }
            Library::Cas9 {
                cuts: Some(path), ..
            } => {
                let (raw, bed) = read_checked(cfg, path, parse_cuts)?;
                let pairs = loci
                    .iter()
                    .map(|l| {
                        let b = &l.pack.builds[&l.build];
                        locus_cuts(&bed, &l.chrom, (b.start0, b.end), &l.pack.id).map_err(ctx(path))
                    })
                    .collect::<Res<Vec<_>>>()?;
                inputs.insert(
                    format!("cuts/{i}"),
                    Value::String(sha256_hex(raw.as_bytes())),
                );
                cuts.insert(i, pairs);
            }
            _ => {}
        }
    }
    let off_targets = super::offtarget::load(cfg, inputs)?;
    Ok(Beds {
        probes,
        cuts,
        off_targets,
    })
}

fn read_checked(
    cfg: &RunConfig,
    path: &str,
    parse: fn(&str) -> tralala_core::Result<Bed>,
) -> Res<(String, Bed)> {
    let text = fs::read_to_string(path).map_err(ctx(path))?;
    let bed = parse(&text).map_err(ctx(path))?;
    let build = &cfg.sample.build;
    let reference = cfg
        .reference
        .get(build)
        .ok_or_else(|| format!("config: sample.build {build:?} has no reference"))?;
    let fai = format!("{}.fai", reference.fasta);
    let contigs = read_fai(Path::new(&fai)).map_err(ctx(&fai))?;
    if let Some(c) = bed.keys().find(|c| !contigs.contains_key(*c)) {
        return Err(format!("{path}: contig {c:?} is not in {fai}"));
    }
    for (c, ivs) in &bed {
        let len = contigs[c].len;
        if let Some((s, e)) = ivs.iter().find(|iv| iv.1 > len) {
            return Err(format!(
                "{path}: {c}:{s}-{e} ends past the contig end {len} in {fai}"
            ));
        }
    }
    Ok((text, bed))
}
