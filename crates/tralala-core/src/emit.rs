//! Caller-facing truth: a truth VCF (TRGT-style `TRID`/`AL`/`MC`, EH-style `REPCN`) and locus
//! catalogues for ExpansionHunter, TRGT, `LongTR`, `straglr` and `strkit`. Formats follow
//! `.planning/research/02-locus-sources.md` §3; column layouts mirror STRchive's catalogues.
//!
//! ponytail: every record uses the pack interval `[start0, end)` (the region tralala varies),
//! not STRchive's own interval, which differs by a few bp for some loci; join on the STRchive id.
//! upgrade: a structured STRchive interval per build, then pad REF/ALT out to it.
//!
//! ponytail: a region pack (several tracts with `reference` segments between them) is one record
//! and one catalogue entry over its whole interval, with REPCN summed over the tracts; only the EH
//! catalogue splits it into per-segment regions when `eh_regions` can (one `VariantId` per repeat
//! segment, `<LocusId>_<segment id>`, joined to `truth.json` `segments[].units`).
//! upgrade: one VCF record per repeat segment, cut at the reference segments' coordinates.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use serde_json::json;

use crate::allele::revcomp;
use crate::pack::{Orientation, Pack, Segment, Strand};
use crate::sample::Haplotype;
use crate::snp::{Snp, Target};

/// One locus as the run resolved it.
#[derive(Debug, Clone, Copy)]
pub struct LocusTruth<'a> {
    pub pack: &'a Pack,
    pub build: &'a str,
    /// Reference contig name (after `chrom_alias`).
    pub chrom: &'a str,
    pub chrom_len: u64,
    /// Reference bases `[start0 - 1, end)`: the VCF padding base, then the pack interval.
    pub ref_padded: &'a [u8],
    /// Each haplotype component with its allele (the bases between the flanks, reference
    /// orientation).
    pub haps: &'a [(&'a Haplotype, &'a [u8])],
    /// SNPs by haplotype name; flank SNPs become SNV records, unit SNPs are in the alleles.
    pub snps: &'a [(&'a str, &'a Snp)],
}

fn bad(pack: &Pack, problem: String) -> crate::Error {
    crate::Error::InvalidPack {
        id: pack.id.clone(),
        problems: vec![problem],
    }
}

/// Repeat-unit symbols of a chain: start states by weight (highest first, ties by name), then
/// every other state.
fn chain_symbols(seg: &Segment) -> Vec<&str> {
    if let Segment::Array { units, .. } = seg {
        return units.iter().map(String::as_str).collect();
    }
    let Segment::Repeat { chain, .. } = seg else {
        return Vec::new();
    };
    let mut start: Vec<(&str, f64)> = chain.start.iter().map(|(s, w)| (s.as_str(), *w)).collect();
    start.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(b.0)));
    let mut out: Vec<&str> = start.into_iter().map(|s| s.0).collect();
    for (from, to) in &chain.transitions {
        for s in std::iter::once(from).chain(to.keys()) {
            if !out.contains(&s.as_str()) {
                out.push(s);
            }
        }
    }
    out
}

/// Symbol → motif in reference orientation for this build.
fn oriented(pack: &Pack, build: &str, symbol: &str) -> crate::Result<String> {
    let seq = pack
        .units
        .get(symbol)
        .ok_or_else(|| bad(pack, format!("unit {symbol:?} is not in units")))?;
    let reverse = pack.builds.get(build).is_some_and(|b| b.reverse);
    let gene_minus =
        pack.unit_orientation == Orientation::Gene && pack.identity.strand == Strand::Minus;
    let bytes = if gene_minus == reverse {
        seq.as_bytes().to_vec()
    } else {
        revcomp(seq.as_bytes())?
    };
    Ok(String::from_utf8_lossy(&bytes).to_ascii_uppercase())
}

/// Locus motifs in reference orientation, deduplicated. The first is the primary motif (for
/// single-motif catalogues): the top start state of the first repeat segment of the first
/// `pathogenic`-labelled allele class, else of the base segments; both restricted to
/// `ranges.counted_segments` when set (a counted polyA must not get the motif of an uncounted
/// polyQ next to it).
///
/// ponytail: one primary motif; EH gets `(motif)*` over the whole interval (exact for pure STRs
/// only) unless `eh_regions` tiles the reference. upgrade: per-run regions for multi-motif
/// chains from a parsed reference allele.
pub fn motifs(pack: &Pack, build: &str) -> crate::Result<Vec<String>> {
    let counted = pack
        .ranges
        .as_ref()
        .map(|r| &r.counted_segments)
        .filter(|c| !c.is_empty());
    let is_counted = |s: &&Segment| counted.is_none_or(|c| c.iter().any(|id| id == s.id()));
    let pathogenic = pack
        .allele_classes
        .iter()
        .filter(|c| c.label.as_deref() == Some("pathogenic"))
        .flat_map(|c| &c.segments);
    let all = pack
        .segments
        .iter()
        .chain(pack.allele_classes.iter().flat_map(|c| &c.segments));
    let primary = pathogenic
        .clone()
        .filter(is_counted)
        .chain(all.clone().filter(is_counted))
        .chain(pathogenic)
        .flat_map(chain_symbols)
        .take(1);
    let mut out: Vec<String> = Vec::new();
    for s in primary.chain(all.flat_map(chain_symbols)) {
        let m = oriented(pack, build, s)?;
        if !out.contains(&m) {
            out.push(m);
        }
    }
    if out.is_empty() {
        return Err(bad(pack, "no repeat segment, so no motif".into()));
    }
    Ok(out)
}

/// Counted repeat units: units of `ranges.counted_segments`, else of every repeat segment.
fn repcn(pack: &Pack, h: &Haplotype) -> usize {
    let counted = pack
        .ranges
        .as_ref()
        .map(|r| &r.counted_segments)
        .filter(|c| !c.is_empty());
    h.segments
        .iter()
        .filter(|s| counted.map_or(s.repeat, |c| c.contains(&s.id)))
        .map(|s| s.units.len())
        .sum()
}

/// Units of repeat segments per motif, `_`-joined in `motifs` order.
fn motif_counts(l: &LocusTruth<'_>, motifs: &[String], h: &Haplotype) -> crate::Result<String> {
    let mut n = vec![0_usize; motifs.len()];
    for u in h
        .segments
        .iter()
        .filter(|s| s.repeat)
        .flat_map(|s| &s.units)
    {
        let m = oriented(l.pack, l.build, &u.symbol)?;
        if let Some(i) = motifs.iter().position(|x| *x == m) {
            n[i] += 1;
        }
    }
    Ok(n.iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join("_"))
}

/// Loci sorted by (contig, start), the order of every emitted file.
fn sorted<'a>(loci: &'a [LocusTruth<'a>]) -> Vec<&'a LocusTruth<'a>> {
    let mut v: Vec<&LocusTruth<'_>> = loci.iter().collect();
    v.sort_by_key(|l| (l.chrom, l.pack.builds.get(l.build).map(|b| b.start0)));
    v
}

fn interval(l: &LocusTruth<'_>) -> crate::Result<(u64, u64)> {
    l.pack
        .builds
        .get(l.build)
        .map(|b| (b.start0, b.end))
        .ok_or_else(|| bad(l.pack, format!("no build {:?}", l.build)))
}

/// The truth VCF. `meta` adds `##key=value` header lines (fingerprint, build). Per copy, GT takes
/// the component with the largest fraction (the first on ties, or the median-length draw of a somatic copy). A `METH` FORMAT field is
/// added only when some GT component carries a methylation level, so other runs keep their bytes.
///
/// ponytail: mosaic minor components are not in the VCF (they are in truth.json); no MS/AP
/// fields; one record per locus, not per EH `VariantId`. upgrade: when a benchmark needs them.
pub fn truth_vcf(
    loci: &[LocusTruth<'_>],
    sample: &str,
    meta: &[(&str, &str)],
) -> crate::Result<String> {
    let mut out = String::from("##fileformat=VCFv4.2\n");
    for (k, v) in meta {
        let _ = writeln!(out, "##{k}={v}");
    }
    let loci = sorted(loci);
    let mut contigs: Vec<(&str, u64)> = loci.iter().map(|l| (l.chrom, l.chrom_len)).collect();
    contigs.dedup();
    for (c, len) in contigs {
        let _ = writeln!(out, "##contig=<ID={c},length={len}>");
    }
    out.push_str(concat!(
        "##INFO=<ID=TRID,Number=1,Type=String,Description=\"Locus pack id (STRchive id)\">\n",
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End of the repeat region (1-based, inclusive)\">\n",
        "##INFO=<ID=MOTIFS,Number=.,Type=String,Description=\"Motifs in reference orientation, the order of MC\">\n",
        "##INFO=<ID=STRUC,Number=1,Type=String,Description=\"Structure of the region\">\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Phased genotype, copy 1 first\">\n",
        "##FORMAT=<ID=AL,Number=.,Type=Integer,Description=\"Allele length in bp without the padding base, in GT order\">\n",
        "##FORMAT=<ID=MC,Number=.,Type=String,Description=\"Repeat units per motif (_-joined, MOTIFS order) per allele, in GT order\">\n",
        "##FORMAT=<ID=REPCN,Number=1,Type=String,Description=\"Counted repeat units (pack count_convention) per allele, /-joined in GT order\">\n",
    ));
    let mut has_meth = false;
    for l in &loci {
        has_meth |= gt_components(l)?
            .iter()
            .any(|(h, _)| h.methylation.is_some());
    }
    if has_meth {
        out.push_str("##FORMAT=<ID=METH,Number=.,Type=Float,Description=\"Fraction of CpGs methylated per allele, in GT order (. = not set)\">\n");
    }
    out.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t");
    out.push_str(sample);
    out.push('\n');
    let mut recs: Vec<(&str, u64, String)> = Vec::new();
    for l in loci {
        if let Some(rec) = vcf_record(l, has_meth)? {
            recs.push((l.chrom, interval(l)?.0, rec));
        }
        recs.extend(snv_records(l)?.into_iter().map(|(p, r)| (l.chrom, p, r)));
    }
    // Stable: a flank SNV on the padding base stays after its repeat record.
    recs.sort_by_key(|r| (r.0, r.1));
    for (_, _, rec) in recs {
        out.push_str(&rec);
    }
    Ok(out)
}

/// Per copy (1, 2, ...), the component with the largest fraction. On ties the first, unless all
/// tied components are somatic draws: then the median by allele length (the lower median for an
/// even count, the first among equal lengths), the centre of the distribution, not a random draw.
fn gt_components<'a>(l: &LocusTruth<'a>) -> crate::Result<Vec<(&'a Haplotype, &'a [u8])>> {
    let copies = l.haps.iter().map(|(h, _)| h.copy).max().unwrap_or(0);
    (1..=copies)
        .map(|c| {
            let comps = l.haps.iter().filter(|(h, _)| h.copy == c);
            let top = comps.clone().map(|(h, _)| h.fraction).fold(0.0, f64::max);
            let mut tied: Vec<_> = comps.filter(|(h, _)| h.fraction >= top).copied().collect();
            let mut pick = 0;
            if tied.iter().all(|(h, _)| h.somatic.is_some()) {
                tied.sort_by_key(|(_, a)| a.len()); // stable
                #[expect(clippy::integer_division, reason = "lower median index")]
                let mid = tied.len().saturating_sub(1) / 2;
                pick = mid;
            }
            tied.get(pick)
                .copied()
                .ok_or_else(|| bad(l.pack, format!("copy {c} has no haplotype")))
        })
        .collect()
}

/// Flank SNPs of the GT components as phased SNV records `(POS, line)`, one per position. SNPs
/// in a `reference` segment lie inside the pack interval, so they are already in the locus allele.
fn snv_records(l: &LocusTruth<'_>) -> crate::Result<Vec<(u64, String)>> {
    let gt_haps = gt_components(l)?;
    let (start0, end) = interval(l)?;
    let mut at: BTreeMap<u64, (u8, Vec<u8>)> = BTreeMap::new();
    for (ci, (h, _)) in gt_haps.iter().enumerate() {
        for (_, s) in l.snps.iter().filter(|(n, _)| *n == h.name) {
            if let Target::Flank { ref_pos } = s.target
                && (ref_pos <= start0 || ref_pos > end)
            {
                let e = at
                    .entry(ref_pos)
                    .or_insert_with(|| (s.ref_base, vec![s.ref_base; gt_haps.len()]));
                e.1[ci] = s.alt;
            }
        }
    }
    Ok(at
        .into_iter()
        .map(|(pos, (r, per_copy))| {
            let mut alts: Vec<u8> = Vec::new();
            let gt: Vec<String> = per_copy
                .iter()
                .map(|&b| {
                    if b == r {
                        return "0".to_string();
                    }
                    let i = alts.iter().position(|&a| a == b).unwrap_or_else(|| {
                        alts.push(b);
                        alts.len() - 1
                    });
                    (i + 1).to_string()
                })
                .collect();
            let alt: Vec<String> = alts.iter().map(|&a| char::from(a).to_string()).collect();
            let line = format!(
                "{}\t{pos}\t.\t{}\t{}\t.\tPASS\t.\tGT\t{}\n",
                l.chrom,
                char::from(r),
                alt.join(","),
                gt.join("|")
            );
            (pos, line)
        })
        .collect())
}

/// One locus line, or `None` when the sample carries no copy (e.g. chrY in XX).
#[expect(clippy::too_many_lines, reason = "one VCF line, field by field")]
fn vcf_record(l: &LocusTruth<'_>, meth: bool) -> crate::Result<Option<String>> {
    let (start0, end) = interval(l)?;
    let gt_haps = gt_components(l)?;
    if gt_haps.is_empty() {
        return Ok(None);
    }
    if l.ref_padded.len() as u64 != end - start0 + 1 {
        return Err(bad(
            l.pack,
            "reference slice does not cover the interval plus padding base".into(),
        ));
    }
    let up = |s: &[u8]| String::from_utf8_lossy(s).to_ascii_uppercase();
    let (pad, ref_body) = (up(&l.ref_padded[..1]), up(&l.ref_padded[1..]));
    let motifs = motifs(l.pack, l.build)?;
    let (mut alts, mut gt, mut al, mut mc, mut cn, mut me) = (
        Vec::<String>::new(),
        Vec::new(),
        Vec::new(),
        Vec::new(),
        Vec::new(),
        Vec::new(),
    );
    for (h, allele) in &gt_haps {
        let a = up(allele);
        let idx = if a == ref_body {
            0
        } else if let Some(i) = alts.iter().position(|x| *x == a) {
            i + 1
        } else {
            alts.push(a.clone());
            alts.len()
        };
        gt.push(idx.to_string());
        al.push(a.len().to_string());
        mc.push(motif_counts(l, &motifs, h)?);
        cn.push(repcn(l.pack, h).to_string());
        me.push(h.methylation.map_or_else(|| ".".into(), |m| m.to_string()));
    }
    let (meth_key, meth_val) = if meth {
        (":METH", format!(":{}", me.join(",")))
    } else {
        ("", String::new())
    };
    let alt = if alts.is_empty() {
        ".".into()
    } else {
        alts.iter()
            .map(|a| format!("{pad}{a}"))
            .collect::<Vec<_>>()
            .join(",")
    };
    Ok(Some(format!(
        "{}\t{start0}\t{id}\t{pad}{ref_body}\t{alt}\t.\tPASS\tTRID={id};END={end};MOTIFS={};STRUC=<TR>\tGT:AL:MC:REPCN{meth_key}\t{}:{}:{}:{}{meth_val}\n",
        l.chrom,
        motifs.join(","),
        gt.join("|"),
        al.join(","),
        mc.join(","),
        cn.join("/"),
        id = l.pack.id,
    )))
}

/// The motif of a single-state repeat chain.
fn one_motif(s: &Segment) -> Option<&str> {
    match chain_symbols(s)[..] {
        [m] => Some(m),
        _ => None,
    }
}

/// Base segments in reference order as `(repeat segment id, motif or literal)`, or `None` when a
/// segment cannot be tiled (multi-state repeat, `choice`, `array`, empty `fixed` placeholder).
#[expect(clippy::type_complexity, reason = "private (id, bytes) parts")]
fn eh_parts<'a>(
    l: &LocusTruth<'a>,
    start0: u64,
    body: &[u8],
) -> crate::Result<Option<Vec<(Option<&'a str>, Vec<u8>)>>> {
    let p = l.pack;
    let b = p
        .builds
        .get(l.build)
        .ok_or_else(|| bad(p, format!("no build {:?}", l.build)))?;
    let flip = (p.unit_orientation == Orientation::Gene && p.identity.strand == Strand::Minus)
        != b.reverse;
    let mut parts = Vec::new();
    for s in &p.segments {
        parts.push(match s {
            Segment::Repeat { id, .. } => match one_motif(s) {
                Some(m) => (Some(id.as_str()), oriented(p, l.build, m)?.into_bytes()),
                None => return Ok(None),
            },
            Segment::Fixed { sequence, .. } if !sequence.is_empty() => {
                let seq = sequence.to_ascii_uppercase().into_bytes();
                (None, if flip { revcomp(&seq)? } else { seq })
            }
            Segment::Reference { builds, .. } => {
                let off = |x: u64| usize::try_from(x.checked_sub(start0)?).ok();
                let cut = builds
                    .get(l.build)
                    .and_then(|sp| body.get(off(sp.start0)?..off(sp.end)?));
                let why = || bad(p, format!("segment {}: no span in the interval", s.id()));
                (None, cut.ok_or_else(why)?.to_vec())
            }
            Segment::Fixed { .. } | Segment::Choice { .. } | Segment::Array { .. } => {
                return Ok(None);
            }
        });
    }
    if flip {
        parts.reverse();
    }
    Ok(Some(parts))
}

/// Per-segment ExpansionHunter regions: the reference body tiled left to right into the pack's
/// base segments (reference orientation): `(structure, [(segment id, start0, end)])`. `None` (one
/// `(primary)*` entry instead) unless the pack has two or more repeat segments, every repeat
/// segment (also in allele classes) has one motif, no segment is a `choice` or an empty `fixed`
/// placeholder, and the reference tiles exactly with at least one unit per repeat. Literals before
/// the first and after the last repeat are left to EH's flanks.
///
/// ponytail: greedy tiling (each repeat takes every whole unit it can), so a repeat followed by a
/// literal that starts with its motif falls back to `(primary)*`; upgrade: backtracking.
#[expect(clippy::type_complexity, reason = "private (structure, regions) pair")]
fn eh_regions<'a>(l: &LocusTruth<'a>) -> crate::Result<Option<(String, Vec<(&'a str, u64, u64)>)>> {
    let p = l.pack;
    let (start0, end) = interval(l)?;
    let reps = p
        .segments
        .iter()
        .filter(|s| matches!(s, Segment::Repeat { .. }));
    if reps.count() < 2 {
        return Ok(None);
    }
    if l.ref_padded.len() as u64 != end - start0 + 1 {
        return Err(bad(
            p,
            "reference slice does not cover the interval plus padding base".into(),
        ));
    }
    for s in p.allele_classes.iter().flat_map(|c| &c.segments) {
        let base = p.segments.iter().find(|b| b.id() == s.id());
        if matches!(s, Segment::Repeat { .. })
            && (one_motif(s).is_none() || base.and_then(one_motif) != one_motif(s))
        {
            return Ok(None);
        }
    }
    let body = l.ref_padded[1..].to_ascii_uppercase();
    let Some(parts) = eh_parts(l, start0, &body)? else {
        return Ok(None);
    };
    let (mut pos, mut text, mut pending, mut regions) =
        (0, String::new(), String::new(), Vec::new());
    for (id, seq) in &parts {
        let mut n = 0;
        while body.get(pos + n..).is_some_and(|r| r.starts_with(seq)) && (id.is_some() || n == 0) {
            n += seq.len();
        }
        if n == 0 {
            return Ok(None);
        }
        if let Some(id) = id {
            let _ = write!(text, "{pending}({})*", String::from_utf8_lossy(seq));
            pending.clear();
            regions.push((*id, start0 + pos as u64, start0 + (pos + n) as u64));
        } else if !regions.is_empty() {
            pending.push_str(&String::from_utf8_lossy(seq));
        }
        pos += n;
    }
    Ok((pos == body.len()).then_some((text, regions)))
}

/// Caller catalogues, file name → content, in (contig, start) order.
pub fn catalogs(loci: &[LocusTruth<'_>]) -> crate::Result<BTreeMap<&'static str, String>> {
    let (mut trgt, mut longtr, mut straglr, mut strkit, mut eh) = (
        String::new(),
        String::new(),
        String::new(),
        String::new(),
        Vec::new(),
    );
    let mut skipped = String::from("id\treason\n");
    for l in sorted(loci) {
        // A patched build lacks sequence every allele carries: a catalogue over its short
        // interval makes callers report nonsense, so the locus is listed as skipped instead.
        if l.pack
            .builds
            .get(l.build)
            .is_some_and(|b| !b.patches.is_empty())
        {
            let _ = writeln!(skipped, "{}\tpatched_build", l.pack.id);
            continue;
        }
        let (s, e) = interval(l)?;
        let (c, id) = (l.chrom, &l.pack.id);
        let m = motifs(l.pack, l.build)?;
        let all = m.join(",");
        let _ = writeln!(trgt, "{c}\t{s}\t{e}\tID={id};MOTIFS={all};STRUC=<TR>");
        let _ = writeln!(longtr, "{c}\t{}\t{e}\t{all}\t{id}", s + 1);
        let _ = writeln!(straglr, "{c}\t{s}\t{e}\t{}\t{id}\t{id}", m[0]);
        let _ = writeln!(strkit, "{c}\t{s}\t{e}\tID={id};MOTIF={}", m[0]);
        eh.push(match eh_regions(l)? {
            Some((structure, regions)) => json!({
                "LocusId": id, "LocusStructure": structure,
                "ReferenceRegion": regions.iter().map(|r| format!("{c}:{}-{}", r.1, r.2)).collect::<Vec<_>>(),
                "VariantId": regions.iter().map(|r| format!("{id}_{}", r.0)).collect::<Vec<_>>(),
                "VariantType": vec!["Repeat"; regions.len()],
            }),
            None => json!({
                "LocusId": id, "LocusStructure": format!("({})*", m[0]),
                "ReferenceRegion": format!("{c}:{s}-{e}"), "VariantType": "Repeat",
            }),
        });
    }
    let eh = serde_json::to_string_pretty(&eh)? + "\n";
    Ok(BTreeMap::from([
        ("expansionhunter.json", eh),
        ("longtr.bed", longtr),
        ("skipped.tsv", skipped),
        ("straglr.bed", straglr),
        ("strkit.bed", strkit),
        ("trgt.bed", trgt),
    ]))
}

#[cfg(test)]
mod tests;
