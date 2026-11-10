//! `[emit.snps]`: read the SNP file and place file and random SNPs on each locus.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;

use serde_json::Value;
use tralala_core::allele::Assembled;
use tralala_core::config::RunConfig;
use tralala_core::fingerprint::sha256_hex;
use tralala_core::rng::Stream;
use tralala_core::snp::{Snp, SnpSpec, apply, from_specs, parse_tsv, random};

use super::{Res, ctx};

/// The SNP file's rows, if one is configured; its content hash goes into `inputs["snps"]`.
pub(super) fn read_file(
    cfg: &RunConfig,
    inputs: &mut BTreeMap<String, Value>,
) -> Res<Vec<SnpSpec>> {
    let Some(path) = cfg.emit.snps.as_ref().and_then(|s| s.file.as_ref()) else {
        return Ok(Vec::new());
    };
    let text = fs::read_to_string(path).map_err(ctx(path))?;
    let specs = parse_tsv(&text).map_err(ctx(path))?;
    inputs.insert("snps".into(), Value::String(sha256_hex(text.as_bytes())));
    Ok(specs)
}

/// File SNPs, then random SNPs (stream `snp/<haplotype>` under the locus master seed), applied to
/// each haplotype; returns them per haplotype.
pub(super) fn place(
    cfg: &RunConfig,
    master: u64,
    asm: &mut [Assembled],
    specs: &[SnpSpec],
) -> Res<Vec<Vec<Snp>>> {
    let Some(conf) = &cfg.emit.snps else {
        return Ok(vec![Vec::new(); asm.len()]);
    };
    if !(conf.random_per_kb >= 0.0 && conf.random_per_kb.is_finite()) {
        return Err(format!(
            "config: emit.snps.random_per_kb {} must be >= 0",
            conf.random_per_kb
        ));
    }
    asm.iter_mut()
        .map(|a| {
            let mine: Vec<&SnpSpec> = specs.iter().filter(|s| s.haplotype == a.name).collect();
            let mut snps = from_specs(a, &mine).map_err(ctx(&a.name))?;
            let mut rng = Stream::new(master, &format!("snp/{}", a.name));
            snps.extend(random(a, conf.region, conf.random_per_kb, &snps, &mut rng));
            apply(a, &snps).map_err(ctx(&a.name))?;
            Ok(snps)
        })
        .collect()
}

/// Every file row must name a haplotype of the run.
pub(super) fn check_names<'a>(specs: &[SnpSpec], names: impl Iterator<Item = &'a str>) -> Res<()> {
    let names: BTreeSet<&str> = names.collect();
    match specs.iter().find(|s| !names.contains(s.haplotype.as_str())) {
        Some(s) => Err(format!(
            "snps: haplotype {:?} is not in this run (see haplotypes.fa)",
            s.haplotype
        )),
        None => Ok(()),
    }
}
