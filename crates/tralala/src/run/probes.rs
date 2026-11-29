//! Library BED inputs: `probes = { bed, ... }`, `background = "<bed>"` and `background_snps` on `wgs`,
//! `cuts = "<bed>"` on `cas9`.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;

use serde_json::{Value, json};
use tralala_core::allele::{Assembled, MapKind, MapRecord};
use tralala_core::capture::{Bed, parse_background, parse_bed};
use tralala_core::cas9::{locus_cuts, parse_cuts};
use tralala_core::config::{Library, RunConfig};
use tralala_core::fingerprint::sha256_hex;

use super::{Locus, Res, ctx};
use crate::io::{fetch, read_fai};

/// Parsed library BEDs and sampled Cas9 genome-wide off-target windows.
pub(super) struct Beds {
    pub(super) probes: BTreeMap<usize, Bed>,
    /// Per `wgs` library: its `background` intervals as reference haplotypes, each with its contig.
    pub(super) background: BTreeMap<usize, Vec<(String, Assembled)>>,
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
    let mut background = BTreeMap::new();
    for (i, lib) in cfg.library.iter().enumerate() {
        if let Some(path) = lib.background() {
            let mut haps = load_background(cfg, (i, path), loci, inputs)?;
            if let Some(snps) = lib.background_snps() {
                let text = fs::read_to_string(snps).map_err(ctx(snps))?;
                apply_background_snps(snps, &text, &mut haps)?;
                inputs.insert(
                    format!("background/{i}/snps"),
                    Value::String(sha256_hex(text.as_bytes())),
                );
            }
            background.insert(i, haps);
        } else if lib.background_snps().is_some() {
            return Err(format!("library {i}: background_snps needs background"));
        }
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
        background,
        cuts,
        off_targets,
    })
}

/// ponytail: at most 100 Mb and 10,000 merged intervals of background per library (a real repeat
/// catalogue plus a caller's reference sink tracts fit), held in memory;
/// each interval is one simulator job whose fragments cannot extend past its ends, so very short
/// islands lose edge coverage. Upgrade: stream large backgrounds in chunks, and pad each interval
/// by the fragment length.
const MAX_BACKGROUND_BP: u64 = 100_000_000;
const MAX_BACKGROUND_INTERVALS: usize = 10_000;

/// Library `i`'s `background` BED (merged, sorted by contig and start) as haplotypes
/// `background{k}`, each with a single flank record onto the reference; records
/// `inputs["background/{i}"]` (the BED's SHA-256) and `inputs["background/{i}/background{k}"]`
/// (chrom, interval, sequence SHA-256). An interval overlapping a locus window is an error.
fn load_background(
    cfg: &RunConfig,
    (i, path): (usize, &str),
    loci: &[Locus],
    inputs: &mut BTreeMap<String, Value>,
) -> Res<Vec<(String, Assembled)>> {
    let (text, bed) = read_checked(cfg, path, parse_background)?;
    let total: u64 = bed.values().flatten().map(|(s, e)| e - s).sum();
    if total > MAX_BACKGROUND_BP {
        return Err(format!(
            "{path}: background covers {total} bp, more than the {MAX_BACKGROUND_BP} bp limit"
        ));
    }
    let n = bed.values().map(Vec::len).sum::<usize>();
    if n > MAX_BACKGROUND_INTERVALS {
        return Err(format!(
            "{path}: background has {n} merged intervals, more than the \
             {MAX_BACKGROUND_INTERVALS} limit"
        ));
    }
    // A background over a locus window would add a reference-allele copy of the locus.
    for l in loci {
        let b = &l.pack.builds[&l.build];
        let (ws, we) = (
            b.start0.saturating_sub(l.flank5.len() as u64),
            b.end + l.flank3.len() as u64,
        );
        let ivs = bed.get(&l.chrom).map_or(&[][..], Vec::as_slice);
        if let Some((s, e)) = ivs.iter().find(|&&(s, e)| s < we && ws < e) {
            return Err(format!(
                "{path}: background {}:{s}-{e} overlaps the window {ws}-{we} of locus {}",
                l.chrom, l.pack.id
            ));
        }
    }
    inputs.insert(
        format!("background/{i}"),
        Value::String(sha256_hex(text.as_bytes())),
    );
    let fasta = &cfg.reference[&cfg.sample.build].fasta;
    let fai = format!("{fasta}.fai");
    let ivs = bed
        .iter()
        .flat_map(|(c, v)| v.iter().map(move |iv| (c, *iv)));
    let mut haps = Vec::new();
    for (k, (chrom, (a, b))) in ivs.enumerate() {
        let name = format!("background{}", k + 1);
        let sequence = fetch(Path::new(fasta), Path::new(&fai), chrom, a, b)
            .map_err(ctx(format!("{path}: {name}: {fasta}:{chrom}:{a}-{b}")))?;
        inputs.insert(
            format!("background/{i}/{name}"),
            json!({ "chrom": chrom, "start0": a, "end": b, "sha256": sha256_hex(&sequence) }),
        );
        let map = vec![MapRecord {
            hap_start: 0,
            hap_end: b - a,
            kind: MapKind::Flank { ref_start0: a },
        }];
        let hap = Assembled {
            name,
            sequence,
            map,
        };
        haps.push((chrom.clone(), hap));
    }
    Ok(haps)
}

/// Apply `chrom pos ref alt` SNVs (1-based genomic) to the background haplotypes, keeping the
/// base's case. A wrong `ref`, a position in no interval or two SNVs on one base stop the run.
fn apply_background_snps(path: &str, text: &str, haps: &mut [(String, Assembled)]) -> Res<()> {
    let specs = tralala_core::snp::parse_tsv(text).map_err(ctx(path))?;
    let mut seen = BTreeSet::new();
    for s in &specs {
        let (chrom, p0) = (&s.haplotype, s.pos - 1);
        if !seen.insert((chrom.clone(), p0)) {
            return Err(format!("{path}: two SNVs at {chrom}:{}", s.pos));
        }
        let hit = haps.iter_mut().find_map(|(c, h)| {
            let MapKind::Flank { ref_start0: a } = h.map[0].kind else {
                return None;
            };
            (c == chrom && a <= p0 && p0 < a + h.sequence.len() as u64).then_some((a, h))
        });
        let Some((a, h)) = hit else {
            return Err(format!(
                "{path}: {chrom}:{} is in no background interval",
                s.pos
            ));
        };
        let b = &mut h.sequence[usize::try_from(p0 - a).map_err(|e| e.to_string())?];
        if b.to_ascii_uppercase() != s.ref_base {
            return Err(format!(
                "{path}: {chrom}:{} ref {} but the reference has {}",
                s.pos, s.ref_base as char, *b as char
            ));
        }
        *b = if b.is_ascii_lowercase() {
            s.alt.to_ascii_lowercase()
        } else {
            s.alt
        };
    }
    Ok(())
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

#[cfg(test)]
mod tests {
    use super::*;

    fn haps() -> Vec<(String, Assembled)> {
        let map = vec![MapRecord {
            hap_start: 0,
            hap_end: 8,
            kind: MapKind::Flank { ref_start0: 100 },
        }];
        let name = "background1".to_string();
        vec![(
            "chr1".to_string(),
            Assembled {
                name,
                sequence: b"ACGTacgt".to_vec(),
                map,
            },
        )]
    }

    #[test]
    fn background_snps_edit_in_place_and_stop_on_bad_rows() {
        let mut h = haps();
        apply_background_snps("s", "chr1\t102\tC\tT\nchr1\t106\tC\tG\n", &mut h).unwrap();
        assert_eq!(h[0].1.sequence, b"ATGTaggt", "1-based genomic, case kept");
        for bad in [
            "chr1\t102\tG\tT\n",
            "chr1\t200\tA\tT\n",
            "chr2\t102\tC\tT\n",
            "chr1\t101\tA\tT\nchr1\t101\tA\tG\n",
        ] {
            assert!(
                apply_background_snps("s", bad, &mut haps()).is_err(),
                "{bad:?}"
            );
        }
    }
}
