//! Truth files: `truth.json` rows, and the caller-facing `truth.vcf` plus `catalogs/`.

use std::fs;
use std::path::Path;

use serde_json::{Value, json};
use tralala_core::allele::{Assembled, MapKind};
use tralala_core::config::RunConfig;
use tralala_core::emit::{LocusTruth, catalogs, truth_vcf};
use tralala_core::sample::Haplotype;

use super::{Locus, Res, ctx};

/// `truth.vcf` and `catalogs/*` for the run's build. The VCF sample is `sample.name`, else
/// `sample`.
pub(super) fn write_caller_truth(dir: &Path, cfg: &RunConfig, loci: &[Locus], fp: &str) -> Res<()> {
    let alleles: Vec<Vec<(&Haplotype, &[u8])>> = loci
        .iter()
        .map(|l| {
            l.haps
                .iter()
                .zip(&l.asm)
                .map(|(h, a)| {
                    (
                        h,
                        &a.sequence[l.flank5.len()..a.sequence.len() - l.flank3.len()],
                    )
                })
                .collect()
        })
        .collect();
    let views: Vec<LocusTruth<'_>> = loci
        .iter()
        .zip(&alleles)
        .map(|(l, haps)| LocusTruth {
            pack: &l.pack,
            build: &l.build,
            chrom: &l.chrom,
            chrom_len: l.chrom_len,
            ref_padded: &l.ref_padded,
            haps,
        })
        .collect();
    let source = format!("tralala-{}", env!("CARGO_PKG_VERSION"));
    let meta = [
        ("source", source.as_str()),
        ("tralala_fingerprint", fp),
        ("tralala_build", cfg.sample.build.as_str()),
    ];
    let sample = cfg.sample.name.as_deref().unwrap_or("sample");
    let vcf = truth_vcf(&views, sample, &meta).map_err(ctx("truth.vcf"))?;
    fs::write(dir.join("truth.vcf"), vcf).map_err(ctx(dir.display()))?;
    let cat_dir = dir.join("catalogs");
    fs::create_dir_all(&cat_dir).map_err(ctx(cat_dir.display()))?;
    for (name, text) in catalogs(&views).map_err(ctx("catalogs"))? {
        fs::write(cat_dir.join(name), text).map_err(ctx(cat_dir.join(name).display()))?;
    }
    Ok(())
}

pub(super) fn truth_json(l: &Locus, h: &Haplotype, a: &Assembled) -> Value {
    let segments: Vec<Value> = h
        .segments
        .iter()
        .map(|s| {
            json!({
                "id": s.id, "repeat": s.repeat, "units": s.units.len(),
                "chain": s.units.iter().map(|u| u.symbol.as_str()).collect::<Vec<_>>(),
                "variants": s.units.iter().enumerate()
                    .filter_map(|(i, u)| u.variant.as_ref().map(|v| json!({"unit": i + 1, "name": v})))
                    .collect::<Vec<_>>(),
            })
        })
        .collect();
    let map: Vec<Value> = a
        .map
        .iter()
        .map(|r| match &r.kind {
            MapKind::Flank { ref_start0 } => json!({"hap": [r.hap_start, r.hap_end], "flank_ref_start0": ref_start0}),
            MapKind::Unit { segment, index, symbol, variant } => {
                json!({"hap": [r.hap_start, r.hap_end], "segment": segment, "unit": index, "symbol": symbol, "variant": variant})
            }
        })
        .collect();
    json!({
        "haplotype": h.name, "locus": l.pack.id, "copy": h.copy, "fraction": h.fraction,
        "class": h.class, "length_bp": a.sequence.len(), "segments": segments, "map": map,
    })
}
