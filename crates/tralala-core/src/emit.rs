//! Caller-facing truth: a truth VCF (TRGT-style `TRID`/`AL`/`MC`, EH-style `REPCN`) and locus
//! catalogues for ExpansionHunter, TRGT, `LongTR`, `straglr` and `strkit`. Formats follow
//! `.planning/research/02-locus-sources.md` §3; column layouts mirror STRchive's catalogues.
//!
//! ponytail: every record uses the pack interval `[start0, end)` (the region tralala varies; strkit
//! from the padding base),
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
use mc::motif_counts;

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
    /// The reference flanks `[left, right]` around the pack interval.
    pub flanks: [&'a [u8]; 2],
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
pub(super) fn oriented(pack: &Pack, build: &str, symbol: &str) -> crate::Result<String> {
    let seq = pack
        .units
        .get(symbol)
        .ok_or_else(|| bad(pack, format!("unit {symbol:?} is not in units")))?;
    orient_seq(pack, build, seq)
}

/// A sequence in pack `unit_orientation`, turned into reference orientation.
pub(super) fn orient_seq(pack: &Pack, build: &str, seq: &str) -> crate::Result<String> {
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
/// only) unless `eh_regions` tiles the reference. upgrade: per-segment records in the other
/// catalogues.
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
/// Explicit mosaic components outside GT go to INFO `MOSAIC_REPCN` / `MOSAIC_FRAC` (header lines only
/// when a run has one, so other runs keep their bytes).
///
/// ponytail: somatic draws are not listed (truth.json has them); no MS/AP fields; one record per locus, not per EH `VariantId`. upgrade: when a benchmark needs them.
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
    if loci
        .iter()
        .any(|l| gt_components(l).is_ok_and(|g| !mosaic(l, &g).is_empty()))
    {
        out.push_str(concat!(
            "##INFO=<ID=MOSAIC_REPCN,Number=.,Type=Integer,Description=\"Counted repeat units (REPCN convention) of each mosaic component not in GT\">\n",
            "##INFO=<ID=MOSAIC_FRAC,Number=.,Type=Float,Description=\"Share of the sample's molecules at the locus per MOSAIC_REPCN component (fraction within its copy / copies)\">\n",
        ));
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
        let more = snv::records(l)?.into_iter().chain(deletion::records(l)?);
        recs.extend(more.map(|(p, r)| (l.chrom, p, r)));
    }
    recs.sort_by_key(|r| (r.0, r.1));
    for (_, _, rec) in recs {
        out.push_str(&rec);
    }
    Ok(out)
}

/// Explicit mosaic components that GT does not report, as (counted units, share of the sample's
/// molecules), in `haps` order. Somatic draws are a length spread, not a mosaic call: left out.
fn mosaic(l: &LocusTruth<'_>, gt: &[(&Haplotype, &[u8])]) -> Vec<(usize, f64)> {
    #[expect(clippy::cast_precision_loss, reason = "copy count is 1..=4")]
    let copies = gt.len() as f64;
    l.haps
        .iter()
        .filter(|(h, _)| h.somatic.is_none() && !gt.iter().any(|(g, _)| std::ptr::eq(*g, *h)))
        .map(|(h, _)| (repcn(l.pack, h), h.fraction / copies))
        .collect()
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
    let full_ref = format!("{pad}{ref_body}");
    for (h, allele) in &gt_haps {
        let a = up(allele);
        // A flank SNP on the padding base is this allele's first base, not a record of its own.
        let pad_snp = l
            .snps
            .iter()
            .find(|(n, s)| *n == h.name && s.target == Target::Flank { ref_pos: start0 });
        let full = pad_snp.map_or_else(|| pad.clone(), |(_, s)| up(&[s.alt])) + &a;
        let idx = if full == full_ref {
            0
        } else if let Some(i) = alts.iter().position(|x| *x == full) {
            i + 1
        } else {
            alts.push(full);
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
        alts.join(",")
    };
    let mos = mosaic(l, &gt_haps);
    let mos = if mos.is_empty() {
        String::new()
    } else {
        let (cn, fr): (Vec<String>, Vec<String>) = mos
            .iter()
            .map(|(c, f)| (c.to_string(), ((f * 1e6).round() / 1e6).to_string()))
            .unzip();
        format!(
            ";MOSAIC_REPCN={};MOSAIC_FRAC={}",
            cn.join(","),
            fr.join(",")
        )
    };
    Ok(Some(format!(
        "{}\t{start0}\t{id}\t{full_ref}\t{alt}\t.\tPASS\tTRID={id};END={end};MOTIFS={};STRUC=<TR>{mos}\tGT:AL:MC:REPCN{meth_key}\t{}:{}:{}:{}{meth_val}\n",
        l.chrom,
        motifs.join(","),
        gt.join("|"),
        al.join(","),
        mc.join(","),
        cn.join("/"),
        id = l.pack.id,
    )))
}

/// IUPAC codes indexed by base bitmask (A = 1, C = 2, G = 4, T = 8).
const IUPAC: &[u8; 16] = b"-ACMGRSVTWYHKDBN";

/// Bitmask of an IUPAC code (0 for anything else).
fn mask(b: u8) -> u8 {
    IUPAC
        .iter()
        .position(|&c| c == b)
        .map_or(0, |i| u8::try_from(i).unwrap_or(0))
}

/// The IUPAC motif matching exactly these same-length units, e.g. GCG, GCA, GCT -> GCD.
fn degenerate(units: &[Vec<u8>]) -> Option<Vec<u8>> {
    let k = units.first()?.len();
    let mut out = vec![0u8; k];
    for u in units {
        if u.len() != k || u.iter().any(|&b| !matches!(mask(b), 1 | 2 | 4 | 8)) {
            return None;
        }
        out.iter_mut().zip(u).for_each(|(m, &b)| *m |= mask(b));
    }
    Some(out.into_iter().map(|m| IUPAC[usize::from(m)]).collect())
}

/// Does the IUPAC `motif` match the plain `unit`?
fn covers(motif: &[u8], unit: &[u8]) -> bool {
    motif.len() == unit.len()
        && motif
            .iter()
            .zip(unit)
            .all(|(&m, &u)| mask(m) & mask(u) != 0)
}

/// Does the IUPAC `motif` match `unit` or repeats of it (CCG CCG ~ CCGCYG): a neighbour clash.
fn fills(motif: &[u8], unit: &[u8]) -> bool {
    !unit.is_empty()
        && motif.len().is_multiple_of(unit.len())
        && covers(motif, &unit.repeat(motif.len().div_euclid(unit.len())))
}

/// One tiling part: a repeat segment (`id`, its units and end units in reference orientation,
/// empty `ends` = any unit may end it, `primary` = its top start unit) or a literal (`units` = the
/// one sequence).
struct Part<'a> {
    id: Option<&'a str>,
    units: Vec<Vec<u8>>,
    ends: Vec<Vec<u8>>,
    primary: Vec<u8>,
}

/// Repeat part for segment `id`: the units of the base segment and of every allele-class segment
/// with that id. `None` if one of them is not a repeat (an empty fixed class segment is skipped).
fn repeat_part<'a>(l: &LocusTruth<'a>, id: &'a str, flip: bool) -> crate::Result<Option<Part<'a>>> {
    let p = l.pack;
    let (mut units, mut ends, mut any_end) = (Vec::<Vec<u8>>::new(), Vec::new(), false);
    let all = p
        .segments
        .iter()
        .chain(p.allele_classes.iter().flat_map(|c| &c.segments));
    // An empty fixed class segment is zero copies of the repeat, which `(X)*` already allows.
    let absent = |s: &&Segment| matches!(s, Segment::Fixed { sequence, .. } if sequence.is_empty());
    for s in all.filter(|s| s.id() == id && !absent(s)) {
        let Segment::Repeat { chain, .. } = s else {
            return Ok(None);
        };
        for u in chain_symbols(s) {
            let m = oriented(p, l.build, u)?.into_bytes();
            if !units.contains(&m) {
                units.push(m);
            }
        }
        if flip {
            for u in chain.start.keys() {
                ends.push(oriented(p, l.build, u)?.into_bytes());
            }
        } else {
            any_end |= chain.end_states.is_empty();
            for u in &chain.end_states {
                ends.push(oriented(p, l.build, u)?.into_bytes());
            }
        }
    }
    if any_end {
        ends.clear();
    }
    let primary = units.first().cloned().unwrap_or_default();
    Ok(Some(Part {
        id: Some(id),
        units,
        ends,
        primary,
    }))
}

/// Base segments in reference order as tiling parts, or `None` when a segment cannot be tiled
/// (`choice`, `array`, empty `fixed` placeholder, a non-repeat class segment for a repeat id).
fn eh_parts<'a>(
    l: &LocusTruth<'a>,
    start0: u64,
    body: &[u8],
) -> crate::Result<Option<Vec<Part<'a>>>> {
    let p = l.pack;
    let b = p
        .builds
        .get(l.build)
        .ok_or_else(|| bad(p, format!("no build {:?}", l.build)))?;
    let flip = (p.unit_orientation == Orientation::Gene && p.identity.strand == Strand::Minus)
        != b.reverse;
    let lit = |seq: Vec<u8>| Part {
        id: None,
        units: vec![seq],
        ends: Vec::new(),
        primary: Vec::new(),
    };
    let mut parts = Vec::new();
    for s in &p.segments {
        parts.push(match s {
            Segment::Repeat { id, .. } => match repeat_part(l, id, flip)? {
                Some(part) => part,
                None => return Ok(None),
            },
            Segment::Fixed { sequence, .. } if !sequence.is_empty() => {
                let seq = sequence.to_ascii_uppercase().into_bytes();
                lit(if flip { revcomp(&seq)? } else { seq })
            }
            Segment::Reference { builds, .. } => {
                let off = |x: u64| usize::try_from(x.checked_sub(start0)?).ok();
                let cut = builds
                    .get(l.build)
                    .and_then(|sp| body.get(off(sp.start0)?..off(sp.end)?));
                let why = || bad(p, format!("segment {}: no span in the interval", s.id()));
                lit(cut.ok_or_else(why)?.to_vec())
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

/// Bases a part takes at `pos`: a literal its sequence; a repeat every unit of its chain it can,
/// cut back to its last end-state unit. `None` if it takes nothing.
fn take(part: &Part<'_>, body: &[u8], pos: usize) -> Option<usize> {
    let rest = &body[pos..];
    let first = part.units.first()?;
    if part.id.is_none() {
        return rest.starts_with(first).then_some(first.len());
    }
    let k = first.len();
    if k == 0 {
        return None;
    }
    let mut cut = None;
    for (i, u) in rest.chunks_exact(k).enumerate() {
        if !part.units.iter().any(|x| x == u) {
            break;
        }
        if part.ends.is_empty() || part.ends.iter().any(|x| x == u) {
            cut = Some((i + 1) * k);
        }
    }
    cut
}

/// Per-segment ExpansionHunter regions: the reference body tiled left to right into the pack's
/// base segments (reference orientation): `(structure, [(segment id, start0, end)])`. `None` (one
/// `(primary)*` entry instead) unless the pack has two or more repeat segments or a multi-unit
/// one, every repeat segment's units (also in allele classes) have one length, no segment is a
/// `choice` or an empty `fixed` placeholder, and the reference tiles exactly with at least one
/// unit per repeat. A repeat's motif is the IUPAC code of its units (`(GCD)*` for GCG/GCA/GCT;
/// ExpansionHunter matches IUPAC codes in the graph), so EH `REPCN` counts every unit as
/// `truth.json` does. If that code also matches a unit of an adjacent repeat (`CAGV`
/// next to `CAGA`), the segment gets its top start unit instead, which EH counts through
/// interruptions as mismatches. Literals before the first and after the last repeat are left to
/// EH's flanks.
///
/// ponytail: greedy tiling, so a repeat followed by a literal or repeat that starts with one of
/// its units may fall back to `(primary)*` or move a boundary; upgrade: backtracking.
#[expect(clippy::type_complexity, reason = "private (structure, regions) pair")]
fn eh_regions<'a>(l: &LocusTruth<'a>) -> crate::Result<Option<(String, Vec<(&'a str, u64, u64)>)>> {
    let p = l.pack;
    let (start0, end) = interval(l)?;
    let is_rep = |s: &&Segment| matches!(s, Segment::Repeat { .. });
    let base_rep = |id: &str| p.segments.iter().filter(is_rep).any(|s| s.id() == id);
    let mut class_reps = p
        .allele_classes
        .iter()
        .flat_map(|c| &c.segments)
        .filter(is_rep);
    if class_reps.any(|s| !base_rep(s.id())) {
        return Ok(None);
    }
    if class_edits_literal(l) {
        return Ok(None);
    }
    if l.ref_padded.len() as u64 != end - start0 + 1 {
        return Err(bad(
            p,
            "reference slice does not cover the interval plus padding base".into(),
        ));
    }
    let body = l.ref_padded[1..].to_ascii_uppercase();
    let Some(parts) = eh_parts(l, start0, &body)? else {
        return Ok(None);
    };
    let reps: Vec<&Part<'_>> = parts.iter().filter(|x| x.id.is_some()).collect();
    if reps.len() < 2 && reps.iter().all(|x| x.units.len() < 2) {
        return Ok(None);
    }
    let (mut pos, mut text, mut pending, mut regions) =
        (0, String::new(), String::new(), Vec::new());
    for (i, part) in parts.iter().enumerate() {
        let Some(n) = take(part, &body, pos) else {
            return Ok(None);
        };
        if let Some(id) = part.id {
            let Some(mut motif) = degenerate(&part.units) else {
                return Ok(None);
            };
            let near = [i.checked_sub(1), Some(i + 1)].into_iter().flatten();
            let clash = near
                .filter_map(|j| parts.get(j).filter(|x| x.id.is_some()))
                .any(|x| x.units.iter().any(|u| fills(&motif, u)));
            if clash {
                motif.clone_from(&part.primary);
            }
            let _ = write!(text, "{pending}({})*", String::from_utf8_lossy(&motif));
            pending.clear();
            regions.push((id, start0 + pos as u64, start0 + (pos + n) as u64));
        } else if !regions.is_empty() {
            pending.push_str(&String::from_utf8_lossy(&part.units[0]));
        }
        pos += n;
    }
    Ok((pos == body.len()).then_some((text, regions)))
}

/// TRGT `(MOTIFS, STRUC)`: an explicit structure, since TRGT v0.5.0 panics on `STRUC=<TR>`
/// (TRGT >= 0.7.0 syntax; current TRGT ignores STRUC). A tiled locus (`eh`, the EH structure)
/// keeps its structure with `n` for `*`, and MOTIFS lists every motif in it (TRGT requires it),
/// the one matching the primary motif first.
///
/// ponytail: an untiled locus gets `(m1)n(m2)n...` in `motifs` order, not reference order (labels
/// MC/MS follow it, AL does not); upgrade: tile more packs in `eh_regions`.
fn trgt_structure(eh: Option<&str>, motifs: &[String]) -> (String, String) {
    let Some(st) = eh else {
        let struc = motifs.iter().fold(String::new(), |mut s, m| {
            let _ = write!(s, "({m})n");
            s
        });
        return (motifs.join(","), struc);
    };
    let mut ms: Vec<&str> = Vec::new();
    for (m, _) in st.split('(').filter_map(|x| x.split_once(')')) {
        if !ms.contains(&m) {
            ms.push(m);
        }
    }
    ms.sort_by_key(|m| !covers(m.as_bytes(), motifs[0].as_bytes()));
    (ms.join(","), st.replace(")*", ")n"))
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
        let tiled = eh_regions(l)?;
        let (tm, struc) = trgt_structure(tiled.as_ref().map(|t| t.0.as_str()), &m);
        let _ = writeln!(trgt, "{c}\t{s}\t{e}\tID={id};MOTIFS={tm};STRUC={struc}");
        let _ = writeln!(longtr, "{c}\t{}\t{e}\t{all}\t{id}", s + 1);
        let _ = writeln!(straglr, "{c}\t{s}\t{e}\t{}\t{id}\t{id}", m[0]);
        // strkit counts only what lies inside the BED interval, and minimap2 left-aligns an
        // insertion onto or before the tract's first base; starting at the VCF padding base
        // (as STRchive's own strkit.bed does for most loci) keeps it in. The others add flanks.
        let pad = s
            .checked_sub(1)
            .ok_or_else(|| bad(l.pack, "no padding base at 0".into()))?;
        let _ = writeln!(strkit, "{c}\t{pad}\t{e}\tID={id};MOTIF={}", m[0]);
        eh.push(match tiled {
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

mod deletion;
mod literal;
mod mc;
mod snv;
use literal::class_edits_literal;

#[cfg(test)]
mod tests;
