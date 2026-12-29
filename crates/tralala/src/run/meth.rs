//! Post-error `MM:Z:C+m?`, `ML:B:C`, and `MN:i` `CpG` 5mC tag stamping on `FastqRecord`s.
//!
//! Scans `CG` dinucleotides directly on the final post-error sequenced read (`5'->3'`), drawing
//! deterministic per-read Bernoulli calls: `haplotype.methylation` inside the locus + ±500 bp
//! promoter window, and `0.75` genomic background methylation outside.

use std::fmt::Write as _;

use tralala_core::adapter::FastqRecord;
use tralala_core::allele::{Assembled, MapKind, MapRecord};
use tralala_core::rng::Stream;

/// Realistic genomic background `CpG` methylation fraction outside the locus/promoter window.
pub(super) const BACKGROUND_METH: f64 = 0.75;
/// Promoter/flank pad around the locus body `[first_unit, last_unit)` using haplotype methylation.
pub(super) const PROMOTER_PAD_BP: u64 = 500;

/// `(hap_start, hap_end, is_rev)` of one sequenced mate on its assembled haplotype.
pub(super) type ReadSpan = (u64, u64, bool);

/// `[first_unit.hap_start - 500, last_unit.hap_end + 500)` on `asm`; `None` if `asm` has no units.
pub(super) fn locus_window(asm: &Assembled) -> Option<(u64, u64)> {
    let is_unit = |r: &&MapRecord| matches!(r.kind, MapKind::Unit { .. });
    let first = asm.map.iter().find(is_unit)?;
    let last = asm.map.iter().rfind(is_unit)?;
    Some((
        first.hap_start.saturating_sub(PROMOTER_PAD_BP),
        last.hap_end.saturating_add(PROMOTER_PAD_BP),
    ))
}

/// Stamp `MM`/`ML`/`MN` onto `r1` (and `r2` when paired) using deterministic per-read `Stream`s.
pub(super) fn stamp_pair(
    (seed, lib, adapter, read_id): (u64, usize, &str, &str),
    asm: &Assembled,
    locus_p: f64,
    span: Option<(u64, u64, char)>,
    (r1, r2): (&mut FastqRecord, Option<&mut FastqRecord>),
) {
    let win = locus_window(asm);
    let l1 = r1.seq.len() as u64;
    let l2 = r2.as_ref().map(|m| m.seq.len() as u64);
    let (s1, s2) = mate_spans(span, l1, l2);
    let mut rng1 = Stream::new(seed, &format!("meth/{lib}/{adapter}/{read_id}"));
    stamp_record(r1, locus_p, win, s1, &mut rng1);
    if let Some(m) = r2 {
        let mut rng2 = Stream::new(seed, &format!("meth/{lib}/{adapter}/{read_id}/R2"));
        stamp_record(m, locus_p, win, s2, &mut rng2);
    }
}

/// `(r1_span, r2_span)` on the assembled haplotype.
fn mate_spans(
    span: Option<(u64, u64, char)>,
    l1: u64,
    l2: Option<u64>,
) -> (Option<ReadSpan>, Option<ReadSpan>) {
    let Some((s, e, strand)) = span else {
        return (None, None);
    };
    let rev = strand == '-';
    let Some(l2) = l2 else {
        return (Some((s, e, rev)), None);
    };
    if rev {
        let r1 = (e.saturating_sub(l1).max(s), e, true);
        let r2 = (s, s.saturating_add(l2).min(e), false);
        (Some(r1), Some(r2))
    } else {
        let r1 = (s, s.saturating_add(l1).min(e), false);
        let r2 = (e.saturating_sub(l2).max(s), e, true);
        (Some(r1), Some(r2))
    }
}

fn cpg_prob(
    q_idx: usize,
    seq_len: usize,
    locus_p: f64,
    win: Option<(u64, u64)>,
    read_span: Option<ReadSpan>,
) -> f64 {
    let (Some((w_beg, w_end)), Some((r_beg, r_end, is_rev))) = (win, read_span) else {
        return locus_p;
    };
    let span_len = r_end.saturating_sub(r_beg);
    let off = if seq_len == 0 {
        0
    } else {
        let num = u128::from(q_idx as u64) * u128::from(span_len);
        u64::try_from(num.div_euclid(u128::from(seq_len as u64))).unwrap_or(span_len)
    };
    let hap_pos = if is_rev {
        r_end.saturating_sub(1).saturating_sub(off)
    } else {
        r_beg.saturating_add(off)
    };
    if hap_pos >= w_beg && hap_pos < w_end {
        locus_p
    } else {
        BACKGROUND_METH
    }
}

/// Append `MM:Z:C+m?,...;`, `ML:B:C,...`, and `MN:i:<seq.len()>` to `rec.tags`.
pub(super) fn stamp_record(
    rec: &mut FastqRecord,
    locus_p: f64,
    win: Option<(u64, u64)>,
    read_span: Option<ReadSpan>,
    rng: &mut Stream,
) {
    let seq = &rec.seq;
    let mut mm = String::from("MM:Z:C+m?");
    let mut ml = String::from("ML:B:C");
    let mut skip_c = 0_usize;
    for (i, &b) in seq.iter().enumerate() {
        if !b.eq_ignore_ascii_case(&b'C') {
            continue;
        }
        let is_cpg = seq
            .get(i + 1)
            .is_some_and(|n| n.eq_ignore_ascii_case(&b'G'));
        if is_cpg {
            let _ = write!(mm, ",{skip_c}");
            let p = cpg_prob(i, seq.len(), locus_p, win, read_span);
            let byte: u8 = if rng.unit_f64() < p { 255 } else { 0 };
            let _ = write!(ml, ",{byte}");
            skip_c = 0;
        } else {
            skip_c += 1;
        }
    }
    mm.push(';');
    if !rec.tags.is_empty() {
        rec.tags.push('\t');
    }
    let _ = write!(rec.tags, "{mm}\t{ml}\tMN:i:{}", seq.len());
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mk_rec(seq: &[u8], tags: &str) -> FastqRecord {
        FastqRecord {
            name: "r1".into(),
            seq: seq.to_vec(),
            qual: vec![b'I'; seq.len()],
            tags: tags.into(),
        }
    }

    fn parse_tags(tags: &str) -> (Vec<usize>, Vec<u8>, usize) {
        let mut mm = None;
        let mut ml = None;
        let mut mn = None;
        for tok in tags.split('\t') {
            if let Some(v) = tok.strip_prefix("MM:Z:C+m?") {
                let body = v.strip_suffix(';').expect("MM trailing semicolon");
                mm = Some(
                    body.split(',')
                        .skip(1)
                        .map(|d| d.parse::<usize>().expect("delta"))
                        .collect::<Vec<_>>(),
                );
            } else if let Some(v) = tok.strip_prefix("ML:B:C") {
                ml = Some(
                    v.split(',')
                        .skip(1)
                        .map(|p| p.parse::<u8>().expect("prob"))
                        .collect::<Vec<_>>(),
                );
            } else if let Some(v) = tok.strip_prefix("MN:i:") {
                mn = Some(v.parse::<usize>().expect("mn"));
            }
        }
        (mm.expect("MM"), ml.expect("ML"), mn.expect("MN"))
    }

    #[test]
    fn deltas_ml_len_mn_and_error_destroyed_cpgs() {
        // C at 1 (CC), 2 (CC), 3 (CG -> d=2), 6 (CG -> d=0), 8 (C-end); destroyed CG at 4..6 is TG.
        let mut rec = mk_rec(b"ACCCGTGCGA", "rq:f:0.999");
        let mut rng = Stream::new(7, "test/meth");
        stamp_record(&mut rec, 1.0, Some((0, 10)), Some((0, 10, false)), &mut rng);
        assert!(rec.tags.starts_with("rq:f:0.999\tMM:Z:C+m?"));
        let (deltas, probs, mn) = parse_tags(&rec.tags);
        assert_eq!(deltas, vec![2, 0]);
        assert_eq!(probs, vec![255, 255]);
        assert_eq!(mn, rec.seq.len());

        // Zero-CpG sequence emits valid empty series with MN == seq.len().
        let mut empty = mk_rec(b"AAAATTTTCCCA", "");
        stamp_record(
            &mut empty,
            0.5,
            Some((0, 12)),
            Some((0, 12, false)),
            &mut rng,
        );
        let (deltas, probs, mn) = parse_tags(&empty.tags);
        assert_eq!(deltas, Vec::<usize>::new());
        assert_eq!(probs, Vec::<u8>::new());
        assert_eq!(mn, empty.seq.len());
    }

    #[test]
    fn locus_vs_flank_background_on_forward_and_reverse_reads() {
        // Haplotype 3000 bp: flank5 [0, 1000), locus window [1000, 2000), flank3 [2000, 3000).
        // Put 200 CGs in [0, 1000), 200 CGs in [1000, 2000), 200 CGs in [2000, 3000).
        let mut seq = vec![b'A'; 3_000];
        for base in [100_usize, 1_100, 2_100] {
            for k in 0..200 {
                let p = base + k * 4;
                seq[p..p + 2].copy_from_slice(b"CG");
            }
        }
        for is_rev in [false, true] {
            let mut rec = mk_rec(&seq, "");
            let mut rng = Stream::new(99, if is_rev { "rev" } else { "fwd" });
            stamp_record(
                &mut rec,
                0.0,
                Some((1_000, 2_000)),
                Some((0, 3_000, is_rev)),
                &mut rng,
            );
            let (deltas, probs, mn) = parse_tags(&rec.tags);
            assert_eq!(mn, 3_000);
            assert_eq!(deltas.len(), 600);
            assert_eq!(probs.len(), 600);
            let mean = |s: &[u8]| {
                let n = f64::from(u32::try_from(s.len()).unwrap());
                s.iter().map(|&b| f64::from(b) / 255.0).sum::<f64>() / n
            };
            // First 200 and last 200 CpGs lie in the flanks (0.75); middle 200 in locus (0.0).
            assert!((mean(&probs[..200]) - 0.75).abs() < 0.12);
            assert!(mean(&probs[200..400]) < 1e-6);
            assert!((mean(&probs[400..600]) - 0.75).abs() < 0.12);
        }
    }
}
