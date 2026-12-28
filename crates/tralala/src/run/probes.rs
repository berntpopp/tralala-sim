//! Library BED inputs: `probes = { bed, ... }`, `background = "<bed>"`, `background_snps` and `background_alleles` on `wgs`,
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
use crate::io::{IndexedFasta, read_fai};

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
        if let Some(haps) = library_background(cfg, (i, lib), loci, inputs)? {
            background.insert(i, haps);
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

/// Library `i`'s `background` haplotypes with its `background_snps` and `background_alleles` applied (`None`
/// without a background; either TSV without one is an error).
fn library_background(
    cfg: &RunConfig,
    (i, lib): (usize, &Library),
    loci: &[Locus],
    inputs: &mut BTreeMap<String, Value>,
) -> Res<Option<Vec<(String, Assembled)>>> {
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
        if let Some(al) = lib.background_alleles() {
            let text = fs::read_to_string(al).map_err(ctx(al))?;
            haps = background_alleles(al, &text, &haps)?;
            inputs.insert(
                format!("background/{i}/alleles"),
                Value::String(sha256_hex(text.as_bytes())),
            );
        }
        return Ok(Some(haps));
    } else if lib.background_snps().is_some() {
        return Err(format!("library {i}: background_snps needs background"));
    } else if lib.background_alleles().is_some() {
        return Err(format!("library {i}: background_alleles needs background"));
    }
    Ok(None)
}

fn check_bg_bounds(path: &str, bed: &Bed, loci: &[Locus]) -> Res<()> {
    let total: u64 = bed.values().flatten().map(|(s, e)| e - s).sum();
    if total > MAX_BACKGROUND_BP {
        return Err(format!(
            "{path}: background covers {total} bp, more than the {MAX_BACKGROUND_BP} bp limit"
        ));
    }
    let n = bed.values().map(Vec::len).sum::<usize>();
    if n > MAX_BACKGROUND_INTERVALS {
        return Err(format!(
            "{path}: background has {n} merged intervals, more than the {MAX_BACKGROUND_INTERVALS} limit"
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
    Ok(())
}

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
    check_bg_bounds(path, &bed, loci)?;
    inputs.insert(
        format!("background/{i}"),
        Value::String(sha256_hex(text.as_bytes())),
    );
    let fasta = &cfg.reference[&cfg.sample.build].fasta;
    let fai = format!("{fasta}.fai");
    let mut fa = IndexedFasta::open(Path::new(fasta), Path::new(&fai)).map_err(ctx(fasta))?;
    let ivs = bed
        .iter()
        .flat_map(|(c, v)| v.iter().map(move |iv| (c, *iv)));
    let mut haps = Vec::new();
    for (k, (chrom, (a, b))) in ivs.enumerate() {
        let name = format!("background{}", k + 1);
        let sequence = fa
            .fetch(chrom, a, b)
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
        haps.push((
            chrom.clone(),
            Assembled {
                name,
                sequence,
                map,
            },
        ));
    }
    Ok(haps)
}

fn flank_start(h: &Assembled) -> u64 {
    match h.map[0].kind {
        MapKind::Flank { ref_start0 } => ref_start0,
        MapKind::Unit { .. } => unreachable!("background haplotypes start on a flank"),
    }
}

/// Index of the sorted, non-overlapping background haplotype containing `(chrom, start0..end)`.
fn find_hap(haps: &[(String, Assembled)], chrom: &str, start0: u64, end: u64) -> Option<usize> {
    let idx = haps.partition_point(|(c, h)| (c.as_str(), flank_start(h)) <= (chrom, start0));
    let i = idx.checked_sub(1)?;
    let (c, h) = &haps[i];
    let a = flank_start(h);
    (c == chrom && a <= start0 && end <= a + h.sequence.len() as u64).then_some(i)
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
        let Some(i) = find_hap(haps, chrom, p0, p0 + 1) else {
            return Err(format!(
                "{path}: {chrom}:{} is in no background interval",
                s.pos
            ));
        };
        let h = &mut haps[i].1;
        let a = flank_start(h);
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

/// One `background_alleles` row: chrom, `[start0, end)`, copy 1 / copy 2 replacements (`None` =
/// reference), and optional non-empty VCF `id` / `motif` labels.
pub(super) struct AlleleRow {
    pub(super) chrom: String,
    pub(super) start0: u64,
    pub(super) end: u64,
    pub(super) alleles: [Option<Vec<u8>>; 2],
    pub(super) id: Option<String>,
    pub(super) motif: Option<String>,
}

fn opt_vcf_label(
    raw: Option<&&str>,
    col: &str,
    bad: &dyn Fn(&str) -> String,
) -> Res<Option<String>> {
    let Some(&s) = raw else { return Ok(None) };
    if s.is_empty() {
        return Ok(None);
    }
    if s.chars()
        .any(|c| c.is_whitespace() || matches!(c, ';' | '='))
    {
        return Err(bad(&format!(
            "{col} {s:?} must not contain whitespace, ';' or '='"
        )));
    }
    Ok(Some(s.to_owned()))
}

/// `background_alleles` rows sorted by chrom and start; a bad row or two overlapping rows stop the run.
pub(super) fn parse_alleles(path: &str, text: &str) -> Res<Vec<AlleleRow>> {
    let mut rows: Vec<AlleleRow> = Vec::new();
    for (n, line) in text.lines().enumerate() {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let bad = |why: &str| format!("{path}: line {}: {why}", n + 1);
        let f: Vec<&str> = line.split('\t').collect();
        let (5..=7, [chrom, s, e, a1, a2, ..]) = (f.len(), &f[..]) else {
            return Err(bad(
                "chrom start0 end allele1 allele2 [id [motif]] expected",
            ));
        };
        let (Ok(start0), Ok(end)) = (s.parse::<u64>(), e.parse::<u64>()) else {
            return Err(bad("start0 and end must be integers"));
        };
        if start0 >= end {
            return Err(bad("start0 must be below end"));
        }
        let allele = |a: &str| match a {
            "." => Ok(None),
            _ if a.bytes().all(|b| b"ACGT".contains(&b)) && !a.is_empty() => {
                Ok(Some(a.as_bytes().to_vec()))
            }
            _ => Err(bad(&format!("allele {a:?}: ACGT or . expected"))),
        };
        let id = opt_vcf_label(f.get(5), "id", &bad)?;
        let motif = opt_vcf_label(f.get(6), "motif", &bad)?;
        rows.push(AlleleRow {
            chrom: (*chrom).to_owned(),
            start0,
            end,
            alleles: [allele(a1)?, allele(a2)?],
            id,
            motif,
        });
    }
    rows.sort_by(|x, y| (&x.chrom, x.start0).cmp(&(&y.chrom, y.start0)));
    for w in rows.windows(2) {
        if w[0].chrom == w[1].chrom && w[1].start0 < w[0].end {
            return Err(format!(
                "{path}: rows {}:{}-{} and {}-{} overlap",
                w[0].chrom, w[0].start0, w[0].end, w[1].start0, w[1].end
            ));
        }
    }
    Ok(rows)
}

/// Split every background haplotype into copies `{name}.c1.1` / `{name}.c2.1` and replace each row's span on a copy
/// by its allele (`chrom start0 end allele1 allele2`, 0-based half-open, `.` = reference, alleles ACGT). The map keeps
/// the reference flanks and marks a replaced span as unit 1 of segment `background_allele`. A span outside every
/// interval, overlapping rows, a bad allele or a row without five fields stop the run.
fn background_alleles(
    path: &str,
    text: &str,
    haps: &[(String, Assembled)],
) -> Res<Vec<(String, Assembled)>> {
    let rows = parse_alleles(path, text)?;
    for r in &rows {
        if find_hap(haps, &r.chrom, r.start0, r.end).is_none() {
            return Err(format!(
                "{path}: {}:{}-{} is in no background interval",
                r.chrom, r.start0, r.end
            ));
        }
    }
    let mut out = Vec::new();
    for (chrom, h) in haps {
        let a = flank_start(h);
        let end = a + h.sequence.len() as u64;
        let lo = rows.partition_point(|r| (r.chrom.as_str(), r.start0) < (chrom.as_str(), a));
        let hi = rows.partition_point(|r| (r.chrom.as_str(), r.start0) < (chrom.as_str(), end));
        let mine: Vec<&AlleleRow> = rows[lo..hi].iter().filter(|r| r.end <= end).collect();
        for copy in 0..2 {
            out.push((chrom.clone(), edited_copy(chrom, h, (a, &mine), copy)));
        }
    }
    Ok(out)
}

/// Copy `copy` (0 / 1) of background haplotype `h` on `chrom` (reference start `a`) with `rows`' alleles in place.
fn edited_copy(
    chrom: &str,
    h: &Assembled,
    (a, rows): (u64, &[&AlleleRow]),
    copy: usize,
) -> Assembled {
    let end = a + h.sequence.len() as u64;
    let (mut seq, mut map, mut pos) = (Vec::new(), Vec::new(), a);
    let mut push = |seq: &mut Vec<u8>, bytes: &[u8], kind: MapKind| {
        let hap_start = seq.len() as u64;
        seq.extend_from_slice(bytes);
        if !bytes.is_empty() {
            map.push(MapRecord {
                hap_start,
                hap_end: seq.len() as u64,
                kind,
            });
        }
    };
    #[expect(
        clippy::cast_possible_truncation,
        reason = "background intervals are far below usize::MAX"
    )]
    let slice = |x: u64, y: u64| &h.sequence[(x - a) as usize..(y - a) as usize];
    for r in rows {
        let Some(allele) = &r.alleles[copy] else {
            continue;
        };
        push(
            &mut seq,
            slice(pos, r.start0),
            MapKind::Flank { ref_start0: pos },
        );
        let unit = MapKind::Unit {
            segment: "background_allele".into(),
            index: 1,
            symbol: format!("{chrom}:{}-{}", r.start0, r.end),
            variant: None,
        };
        push(&mut seq, allele, unit);
        pos = r.end;
    }
    push(
        &mut seq,
        slice(pos, end),
        MapKind::Flank { ref_start0: pos },
    );
    Assembled {
        name: format!("{}.c{}.1", h.name, copy + 1),
        sequence: seq,
        map,
    }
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
    fn background_alleles_make_two_copies_and_stop_on_bad_rows() {
        // chr1 [100, 108) = ACGTacgt: copy 1 gets GT -> GTGT at [102, 104), copy 2 stays reference there; both
        // replace [106, 108) by A.
        let out = background_alleles(
            "a",
            "chr1\t102\t104\tGTGT\t.\nchr1\t106\t108\tA\tA\n",
            &haps(),
        )
        .unwrap();
        let names: Vec<&str> = out.iter().map(|(_, h)| h.name.as_str()).collect();
        assert_eq!(names, ["background1.c1.1", "background1.c2.1"]);
        assert_eq!(out[0].1.sequence, b"ACGTGTacA");
        assert_eq!(out[1].1.sequence, b"ACGTacA");
        for (_, h) in &out {
            // gap-free map from 0 to the end; flanks keep their reference coordinate
            assert_eq!(h.map[0].hap_start, 0);
            assert!(h.map.windows(2).all(|w| w[0].hap_end == w[1].hap_start));
            assert_eq!(h.map.last().unwrap().hap_end, h.sequence.len() as u64);
        }
        assert_eq!(out[0].1.map[2].kind, MapKind::Flank { ref_start0: 104 });
        // no rows: two reference copies
        let plain = background_alleles("a", "", &haps()).unwrap();
        assert!(plain.iter().all(|(_, h)| h.sequence == b"ACGTacgt"));
        for bad in [
            "chr1\t102\t104\tGT\n",
            "chr1\t104\t102\tA\t.\n",
            "chr1\t102\t104\tGTN\t.\n",
            "chr1\t106\t110\tA\t.\n",
            "chr2\t102\t104\tA\t.\n",
            "chr1\t102\t105\tA\t.\nchr1\t104\t106\tC\t.\n",
        ] {
            assert!(background_alleles("a", bad, &haps()).is_err(), "{bad:?}");
        }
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
