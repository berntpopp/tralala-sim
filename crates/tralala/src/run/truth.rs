//! Truth files: `truth.json` rows, and the caller-facing `truth.vcf` plus `catalogs/`.

use std::fs;
use std::path::Path;

use serde_json::{Value, json};
use tralala_core::allele::{Assembled, MapKind};
use tralala_core::config::RunConfig;
use tralala_core::emit::{LocusTruth, catalogs, truth_vcf};
use tralala_core::sample::Haplotype;
use tralala_core::snp::{Snp, position};

use super::{Locus, Res, ctx};

/// `truth.vcf` (plus `background_alleles` records, `bgtruth`) and `catalogs/*` for the run's build. The VCF sample is
/// `sample.name`, else `sample`.
pub(super) fn write_caller_truth(dir: &Path, cfg: &RunConfig, loci: &[Locus], fp: &str) -> Res<()> {
    let alleles: Vec<Vec<(&Haplotype, &[u8])>> = loci
        .iter()
        .map(|l| {
            l.haps
                .iter()
                .zip(&l.asm)
                .map(|(h, a)| {
                    let (s, e) = a.body(h, (l.flank5.len(), l.flank3.len()));
                    (h, &a.sequence[s..e])
                })
                .collect()
        })
        .collect();
    let snps: Vec<Vec<(&str, &Snp)>> = loci
        .iter()
        .map(|l| {
            let named = l.asm.iter().zip(&l.snps);
            named
                .flat_map(|(a, s)| s.iter().map(move |x| (a.name.as_str(), x)))
                .collect()
        })
        .collect();
    let views: Vec<LocusTruth<'_>> = loci
        .iter()
        .zip(&alleles)
        .zip(&snps)
        .map(|((l, haps), snps)| LocusTruth {
            pack: &l.pack,
            build: &l.build,
            chrom: &l.chrom,
            chrom_len: l.chrom_len,
            ref_padded: &l.ref_padded,
            flanks: [&l.flank5, &l.flank3],
            haps,
            snps,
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
    let vcf = super::bgtruth::merge(cfg, vcf)?;
    fs::write(dir.join("truth.vcf"), vcf).map_err(ctx(dir.display()))?;
    let cat_dir = dir.join("catalogs");
    fs::create_dir_all(&cat_dir).map_err(ctx(cat_dir.display()))?;
    for (name, text) in catalogs(&views).map_err(ctx("catalogs"))? {
        fs::write(cat_dir.join(name), text).map_err(ctx(cat_dir.join(name).display()))?;
    }
    Ok(())
}

pub(super) fn truth_json(l: &Locus, h: &Haplotype, a: &Assembled, snps: &[Snp]) -> Value {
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
    let mut row = json!({
        "haplotype": h.name, "locus": l.pack.id, "copy": h.copy, "fraction": h.fraction,
        "class": h.class, "length_bp": a.sequence.len(), "segments": segments, "map": map,
    });
    // Optional keys only when set, so runs without them keep their truth.json bytes.
    if let Some(m) = h.methylation {
        row["methylation"] = json!(m);
    }
    if let Some(s) = &h.somatic {
        row["somatic"] = json!(s);
    }
    if let Some(d) = h.flank_deletion {
        row["flank_deletion"] = json!(d);
    }
    // The class's block duplication, in source-array unit indices (the map counts after it).
    let class = l.pack.allele_classes.iter().find(|c| c.id == h.class);
    if let Some(d) = class.and_then(|c| c.duplicate.as_ref()) {
        row["duplicate"] = json!(d);
    }
    if !snps.is_empty() {
        row["snps"] = snps
            .iter()
            .map(|s| {
                let mut v = json!(s);
                v["pos"] = json!(position(a, &s.target).map(|p| p + 1));
                v
            })
            .collect();
    }
    row
}
