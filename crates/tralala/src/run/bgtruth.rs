//! `truth.vcf` records for library `background_alleles` (designed diploid genotypes on background intervals).

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use tralala_core::config::RunConfig;

use super::probes::{AlleleRow, parse_alleles};
use super::{Res, ctx};
use crate::io::IndexedFasta;

/// `vcf` (from `emit::truth_vcf`) with one record per `background_alleles` row merged in, sorted as the core sorts its
/// records (contig name, then POS), plus `##contig` lines for contigs only the background has. A record: POS = the
/// padding base before the span, ID = column 6 (else `chrom_start0`), INFO TRID / END (/ MOTIFS from column 7), FORMAT
/// GT (phased, copy 1 first) and AL (bp without the padding base, GT order). No REPCN: callers count impure tracts by
/// their own convention, so allele bp is the truth to score on. Libraries setting different TSVs, or a span starting
/// at base 0 (no padding base), stop the run.
pub(super) fn merge(cfg: &RunConfig, vcf: String) -> Res<String> {
    let paths: BTreeSet<&str> = cfg
        .library
        .iter()
        .filter_map(|l| l.background_alleles())
        .collect();
    let Some(&path) = paths.iter().next() else {
        return Ok(vcf);
    };
    let text = fs::read_to_string(path).map_err(ctx(path))?;
    for other in paths.iter().skip(1) {
        if fs::read_to_string(other).map_err(ctx(other))? != text {
            return Err(format!(
                "background_alleles: libraries set different files ({path}, {other}): one sample has one truth"
            ));
        }
    }
    let fasta = &cfg.reference[&cfg.sample.build].fasta;
    let fai = format!("{fasta}.fai");
    let mut fa = IndexedFasta::open(Path::new(fasta), Path::new(&fai)).map_err(ctx(fasta))?;
    let recs = rows_records(path, &text, &mut fa, Path::new(fasta))?;
    let len = |c: &str| fa.len(c).unwrap_or(0);
    Ok(splice(&vcf, recs, &len))
}

/// The records of every row (contig, POS, line).
fn rows_records(
    path: &str,
    text: &str,
    fa: &mut IndexedFasta,
    fasta: &Path,
) -> Res<Vec<(String, u64, String)>> {
    let mut recs = Vec::new();
    for row in parse_alleles(path, text)? {
        if row.start0 == 0 {
            return Err(format!(
                "{path}: {}:{}-{} starts at the contig start (no padding base)",
                row.chrom, row.start0, row.end
            ));
        }
        let refseq = fa
            .fetch(&row.chrom, row.start0 - 1, row.end)
            .map_err(ctx(format!(
                "{path}: {}:{}:{}-{}",
                fasta.display(),
                row.chrom,
                row.start0 - 1,
                row.end
            )))?;
        recs.push((row.chrom.clone(), row.start0, record(&row, &refseq)));
    }
    Ok(recs)
}

/// `vcf` with `recs` merged into its records (sorted by contig name, then POS) and a `##contig` line (length from
/// `len`) after the last existing one for each contig only `recs` have.
fn splice(vcf: &str, recs: Vec<(String, u64, String)>, len: &dyn Fn(&str) -> u64) -> String {
    let (head, body): (Vec<&str>, Vec<&str>) = vcf.lines().partition(|l| l.starts_with('#'));
    let known: BTreeSet<&str> = head
        .iter()
        .filter_map(|l| l.strip_prefix("##contig=<ID=")?.split(',').next())
        .collect();
    let new: BTreeSet<String> = recs
        .iter()
        .map(|r| r.0.clone())
        .filter(|c| !known.contains(c.as_str()))
        .collect();
    let mut all: Vec<(String, u64, String)> = body
        .iter()
        .map(|l| {
            let mut f = l.split('\t');
            let c = f.next().unwrap_or_default().to_owned();
            (
                c,
                f.next().and_then(|p| p.parse().ok()).unwrap_or(0),
                format!("{l}\n"),
            )
        })
        .collect();
    all.extend(recs);
    all.sort_by(|x, y| (&x.0, x.1).cmp(&(&y.0, y.1)));
    let at = head
        .iter()
        .rposition(|h| h.starts_with("##contig="))
        .map_or_else(
            || {
                head.iter()
                    .position(|h| h.starts_with("##INFO"))
                    .unwrap_or(1)
            },
            |p| p + 1,
        );
    let mut out = String::new();
    for (i, l) in head.iter().enumerate() {
        if i == at {
            for c in &new {
                let _ = writeln!(out, "##contig=<ID={c},length={}>", len(c));
            }
        }
        out.push_str(l);
        out.push('\n');
    }
    for (_, _, l) in all {
        out.push_str(&l);
    }
    out
}

/// One row's record line; `refseq` is the padding base plus the reference span.
fn record(row: &AlleleRow, refseq: &[u8]) -> String {
    let seqs: Vec<Vec<u8>> = row
        .alleles
        .iter()
        .map(|a| {
            a.as_ref().map_or_else(
                || refseq.to_vec(),
                |x| [&refseq[..1], x.as_slice()].concat(),
            )
        })
        .collect();
    let mut alts: Vec<&Vec<u8>> = Vec::new();
    let gt: Vec<String> = seqs
        .iter()
        .map(|q| {
            if q.as_slice() == refseq {
                return "0".to_owned();
            }
            let i = alts.iter().position(|a| *a == q).unwrap_or_else(|| {
                alts.push(q);
                alts.len() - 1
            });
            (i + 1).to_string()
        })
        .collect();
    let alt = if alts.is_empty() {
        ".".to_owned()
    } else {
        alts.iter()
            .map(|a| String::from_utf8_lossy(a).into_owned())
            .collect::<Vec<_>>()
            .join(",")
    };
    let id = row
        .id
        .as_deref()
        .map_or_else(|| format!("{}_{}", row.chrom, row.start0), str::to_owned);
    let motifs = row
        .motif
        .as_deref()
        .map_or_else(String::new, |m| format!(";MOTIFS={m}"));
    let al: Vec<String> = seqs.iter().map(|q| (q.len() - 1).to_string()).collect();
    format!(
        "{}\t{}\t{id}\t{}\t{alt}\t.\tPASS\tTRID={id};END={}{motifs}\tGT:AL\t{}:{}\n",
        row.chrom,
        row.start0,
        String::from_utf8_lossy(refseq),
        row.end,
        gt.join("|"),
        al.join(",")
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn records_are_phased_with_bp_lengths() {
        let row =
            |a: Option<&[u8]>, b: Option<&[u8]>, id: Option<&str>, motif: Option<&str>| AlleleRow {
                chrom: "chr1".to_owned(),
                start0: 101,
                end: 105,
                alleles: [a.map(<[u8]>::to_vec), b.map(<[u8]>::to_vec)],
                id: id.map(str::to_owned),
                motif: motif.map(str::to_owned),
            };
        // reference span [101, 105) = ACAC after the padding base G (1-based POS 101)
        let refseq = b"GACAC";
        assert_eq!(
            record(&row(Some(b"ACACAC"), None, Some("L1"), Some("AC")), refseq),
            "chr1\t101\tL1\tGACAC\tGACACAC\t.\tPASS\tTRID=L1;END=105;MOTIFS=AC\tGT:AL\t1|0:6,4\n"
        );
        assert_eq!(
            record(&row(Some(b"ACACAC"), Some(b"ACACAC"), None, None), refseq),
            "chr1\t101\tchr1_101\tGACAC\tGACACAC\t.\tPASS\tTRID=chr1_101;END=105\tGT:AL\t1|1:6,6\n"
        );
        assert!(
            record(&row(None, None, None, None), refseq)
                .ends_with("\t.\t.\tPASS\tTRID=chr1_101;END=105\tGT:AL\t0|0:4,4\n")
        );
        assert!(
            record(&row(Some(b"AC"), Some(b"ACACAC"), None, None), refseq)
                .contains("\tGAC,GACACAC\t.\tPASS\t")
        );
    }

    #[test]
    fn splice_sorts_records_and_adds_new_contigs() {
        let vcf = "##fileformat=VCFv4.2\n##contig=<ID=chr2,length=9>\n##INFO=<ID=END>\n#CHROM\tPOS\nchr2\t5\tA\n";
        let recs = vec![
            ("chr1".to_owned(), 7, "chr1\t7\tB\n".to_owned()),
            ("chr2".to_owned(), 3, "chr2\t3\tC\n".to_owned()),
        ];
        let out = splice(vcf, recs, &|c: &str| if c == "chr1" { 100 } else { 0 });
        assert_eq!(
            out,
            "##fileformat=VCFv4.2\n##contig=<ID=chr2,length=9>\n##contig=<ID=chr1,length=100>\n##INFO=<ID=END>\n\
             #CHROM\tPOS\nchr1\t7\tB\nchr2\t3\tC\nchr2\t5\tA\n"
        );
    }

    #[test]
    fn rows_records_handles_blank_optional_cols_and_leading_zeros() {
        let dir = crate::io::tests::TempDir::new("bgtruth");
        let fa_path = dir.0.join("ref.fa");
        let fai = dir.0.join("ref.fa.fai");
        let mut buf = Vec::new();
        crate::io::write_fasta(&mut buf, "chr1", b"GGGGGGGGGGACACGGGG").unwrap();
        fs::write(&fa_path, &buf).unwrap();
        fs::write(&fai, "chr1\t18\t6\t60\t61\n").unwrap();
        let mut fa = IndexedFasta::open(&fa_path, &fai).unwrap();
        // Blank col 6 & 7 must omit empty TRID/MOTIFS; leading zero start0 still keeps id/motif.
        let tsv = "chr1\t10\t14\tACACAC\t.\t\t\nchr1\t014\t16\tGG\t.\tL2\tG\n";
        let recs = rows_records("a.tsv", tsv, &mut fa, &fa_path).unwrap();
        assert_eq!(recs.len(), 2);
        assert!(
            recs[0].2.contains("\tchr1_10\t")
                && recs[0].2.contains("TRID=chr1_10;END=14\t")
                && !recs[0].2.contains("MOTIFS="),
            "{}",
            recs[0].2
        );
        assert!(
            recs[1].2.contains("\tL2\t") && recs[1].2.contains("TRID=L2;END=16;MOTIFS=G\t"),
            "{}",
            recs[1].2
        );
        // Invalid VCF label chars in id/motif are rejected.
        for bad in [
            "chr1\t10\t14\tAC\t.\tbad;id\tAC\n",
            "chr1\t10\t14\tAC\t.\tL1\tA=C\n",
            "chr1\t10\t14\tAC\t.\tbad id\tAC\n",
        ] {
            assert!(
                rows_records("a.tsv", bad, &mut fa, &fa_path).is_err(),
                "{bad:?}"
            );
        }
    }
}
