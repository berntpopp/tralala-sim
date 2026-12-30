//! Lift an aligner's SAM from region records to genome coordinates.
//!
//! Header: `@SQ` lines are replaced by the genome's (every `.fai` contig, in `.fai` order) and
//! `@PG` lines are dropped (they hold argv with paths and thread counts; provenance has the argv).
//! Records: RNAME/POS, RNEXT/PNEXT and the coordinate-bearing tags `SA:Z` (bwa, minimap2) and
//! `XA:Z` (bwa) are moved by the region's offset. Every other tag carries no reference
//! coordinate in bwa 0.7.18 or minimap2 2.30 output (NM MD AS XS MC ms nn tp cm s1 s2 de rl cs
//! cg ds) and is copied as is.
//!
//! ponytail: tags are matched by name only; upgrade: a list per aligner if one adds another
//! coordinate tag.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::io::{BufRead, Write};

/// Record name the aligner saw → (genome contig, 0-based offset of its first base).
pub(crate) type LiftMap = BTreeMap<String, (String, u64)>;

/// Copy `input` to `out` lifted to the genome; returns the number of records.
pub(crate) fn lift(
    mut input: impl BufRead,
    mut out: impl Write,
    contigs: &[(String, u64)],
    map: &LiftMap,
    hp: &BTreeMap<String, u8>,
) -> Result<u64, String> {
    let io = |e: std::io::Error| e.to_string();
    let (mut hd, mut other, mut header_done, mut n) = (None, Vec::new(), false, 0_u64);
    let mut raw = String::with_capacity(1024);
    let mut rec_buf = String::with_capacity(1024);
    let mut line_no = 0_usize;
    loop {
        raw.clear();
        if input.read_line(&mut raw).map_err(io)? == 0 {
            break;
        }
        line_no += 1;
        let line = raw.trim_end_matches(['\n', '\r']);
        let at = |e: String| format!("SAM line {line_no}: {e}");
        if line.starts_with('@') {
            if header_done {
                return Err(at("header line after the first record".into()));
            }
            match line.get(..3) {
                Some("@HD") => hd = Some(line.to_owned()),
                Some("@SQ" | "@PG") => {}
                _ => other.push(line.to_owned()),
            }
            continue;
        }
        if line.is_empty() {
            continue;
        }
        if !header_done {
            write_header(&mut out, hd.as_deref(), contigs, &other).map_err(io)?;
            header_done = true;
        }
        rec_buf.clear();
        lift_record_into(line, map, hp, &mut rec_buf).map_err(at)?;
        rec_buf.push('\n');
        out.write_all(rec_buf.as_bytes()).map_err(io)?;
        n += 1;
    }
    if !header_done {
        write_header(&mut out, hd.as_deref(), contigs, &other).map_err(io)?;
    }
    out.flush().map_err(io)?;
    Ok(n)
}

fn write_header(
    out: &mut impl Write,
    hd: Option<&str>,
    contigs: &[(String, u64)],
    other: &[String],
) -> std::io::Result<()> {
    let mut h = String::new();
    if let Some(hd) = hd {
        h.push_str(hd);
        h.push('\n');
    }
    for (name, len) in contigs {
        let _ = writeln!(h, "@SQ\tSN:{name}\tLN:{len}");
    }
    for l in other {
        h.push_str(l);
        h.push('\n');
    }
    out.write_all(h.as_bytes())
}

fn lookup<'m>(map: &'m LiftMap, name: &str) -> Result<&'m (String, u64), String> {
    map.get(name)
        .ok_or_else(|| format!("reference {name:?} is not a region tralala wrote"))
}

/// `pos` (1-based, 0 = none) moved by `off`; `signed` keeps a leading `+`/`-` (XA).
fn shift_into(pos: &str, off: u64, signed: bool, out: &mut String) -> Result<(), String> {
    let (sign, digits) = match pos.as_bytes().first() {
        Some(b'+' | b'-') if signed => pos.split_at(1),
        _ => ("", pos),
    };
    let p: u64 = digits
        .parse()
        .map_err(|_| format!("bad position {pos:?}"))?;
    let p = if p == 0 { 0 } else { p + off };
    let _ = write!(out, "{sign}{p}");
    Ok(())
}

fn is_mod_tag(tag: &str) -> bool {
    matches!(
        tag.get(..5),
        Some("MM:Z:" | "Mm:Z:" | "ML:B:" | "Ml:B:" | "MN:i:")
    )
}

/// Hard-clipped `0x800` supplementaries (or any `0x800` whose `MN:i` disagrees with `SEQ.len()`)
/// cannot carry FASTQ-length `MM`/`ML`/`MN` tags verbatim: strip them so SAM/BAM stays valid.
fn should_strip_mod_tags<'a>(
    flag: u16,
    fixed: &[&str; 11],
    mut tags: impl Iterator<Item = &'a str>,
) -> bool {
    if flag & 0x800 == 0 {
        return false;
    }
    let seq_len = (fixed[9] != "*").then_some(fixed[9].len());
    let hard_clipped = fixed[5].contains('H') || seq_len.is_none();
    let bad_mn = tags.any(|t| {
        t.strip_prefix("MN:i:")
            .is_some_and(|v| v.parse::<usize>().ok() != seq_len)
    });
    hard_clipped || bad_mn
}

fn write_lifted_tag(t: &str, map: &LiftMap, out: &mut String) -> Result<(), String> {
    let signed = match t.get(..5) {
        Some("SA:Z:") => false,
        Some("XA:Z:") => true,
        _ => {
            out.push_str(t);
            return Ok(());
        }
    };
    out.push_str(&t[..5]);
    for entry in t[5..].split(';').filter(|e| !e.is_empty()) {
        let mut parts = entry.splitn(3, ',');
        let (Some(rname), Some(pos)) = (parts.next(), parts.next()) else {
            return Err(format!("malformed {} entry {entry:?}", &t[..2]));
        };
        let (chrom, off) = lookup(map, rname)?;
        out.push_str(chrom);
        out.push(',');
        shift_into(pos, *off, signed, out)?;
        if let Some(rest) = parts.next() {
            out.push(',');
            out.push_str(rest);
        }
        out.push(';');
    }
    Ok(())
}

fn write_rnext(
    (rnext, pnext): (&str, &str),
    rname: &str,
    own: Option<u64>,
    map: &LiftMap,
    out: &mut String,
) -> Result<(), String> {
    match rnext {
        "*" => {
            out.push_str("*\t");
            out.push_str(pnext);
        }
        "=" => {
            let off = own.ok_or("RNEXT '=' with RNAME '*'")?;
            out.push_str("=\t");
            shift_into(pnext, off, false, out)?;
        }
        name => {
            let (chrom, off) = lookup(map, name)?;
            out.push_str(if chrom.as_str() == rname { "=" } else { chrom });
            out.push('\t');
            shift_into(pnext, *off, false, out)?;
        }
    }
    Ok(())
}

fn lift_record_into(
    line: &str,
    map: &LiftMap,
    hp: &BTreeMap<String, u8>,
    out: &mut String,
) -> Result<(), String> {
    let mut it = line.split('\t');
    let mut fixed = [""; 11];
    for (idx, slot) in fixed.iter_mut().enumerate() {
        let Some(f) = it.next() else {
            return Err(format!("{idx} fields, need 11"));
        };
        *slot = f;
    }
    let flag: u16 = fixed[1]
        .parse()
        .map_err(|_| format!("bad FLAG {:?}", fixed[1]))?;
    let strip_mods = should_strip_mod_tags(flag, &fixed, it.clone());
    out.push_str(fixed[0]);
    out.push('\t');
    out.push_str(fixed[1]);
    out.push('\t');
    let (rname, own) = if fixed[2] == "*" {
        out.push_str("*\t");
        out.push_str(fixed[3]);
        ("*", None)
    } else {
        let (chrom, off) = lookup(map, fixed[2])?;
        out.push_str(chrom);
        out.push('\t');
        shift_into(fixed[3], *off, false, out)?;
        (chrom.as_str(), Some(*off))
    };
    out.push('\t');
    out.push_str(fixed[4]);
    out.push('\t');
    out.push_str(fixed[5]);
    out.push('\t');
    write_rnext((fixed[6], fixed[7]), rname, own, map, out)?;
    for f in &fixed[8..11] {
        out.push('\t');
        out.push_str(f);
    }
    for t in it {
        if strip_mods && is_mod_tag(t) {
            continue;
        }
        out.push('\t');
        write_lifted_tag(t, map, out)?;
    }
    if flag & 4 == 0
        && let Some(&h) = hp.get(fixed[0])
    {
        let _ = write!(out, "\tHP:i:{h}");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn map() -> LiftMap {
        BTreeMap::from([
            ("tll_region0".to_string(), ("chr4".to_string(), 3_000_000)),
            ("tll_region1".to_string(), ("chr7".to_string(), 100)),
        ])
    }

    fn run(sam: &str) -> Result<String, String> {
        let contigs = [
            ("chr4".to_string(), 190_214_555),
            ("chr7".to_string(), 159_345_973),
        ];
        let mut out = Vec::new();
        lift(sam.as_bytes(), &mut out, &contigs, &map(), &BTreeMap::new())?;
        Ok(String::from_utf8(out).unwrap())
    }

    #[test]
    fn header_takes_genome_contigs_and_drops_pg() {
        let sam = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:tll_region0\tLN:500\n\
                   @RG\tID:L0.x\tSM:s\tPL:ILLUMINA\n@PG\tID:bwa\tCL:bwa mem -t 4 /abs/ref\n";
        assert_eq!(
            run(sam).unwrap(),
            "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr4\tLN:190214555\n@SQ\tSN:chr7\tLN:159345973\n\
             @RG\tID:L0.x\tSM:s\tPL:ILLUMINA\n"
        );
    }

    #[test]
    fn records_mates_and_tags_are_lifted() {
        let sam = "@SQ\tSN:tll_region0\tLN:500\n\
            r1\t99\ttll_region0\t11\t60\t5M\t=\t41\t35\tACGTA\tIIIII\tNM:i:0\tSA:Z:tll_region1,7,-,3S2M,0,1;tll_region0,2,+,5M,9,0;\n\
            r2\t147\ttll_region0\t41\t60\t5M\ttll_region0\t11\t-35\tACGTA\tIIIII\tXA:Z:tll_region1,-5,5M,1;tll_region0,+3,5M,0;\tMD:Z:5\n\
            r3\t73\ttll_region0\t20\t60\t5M\t=\t20\t0\tACGTA\tIIIII\n\
            r3\t133\ttll_region0\t20\t0\t*\t=\t20\t0\tACGTA\tIIIII\n\
            r4\t4\t*\t0\t0\t*\t*\t0\t0\tACGTA\tIIIII\n\
            r5\t65\ttll_region0\t5\t60\t5M\ttll_region1\t9\t0\tACGTA\tIIIII\n";
        let out = run(sam).unwrap();
        let recs: Vec<&str> = out.lines().filter(|l| !l.starts_with('@')).collect();
        assert_eq!(
            recs,
            [
                "r1\t99\tchr4\t3000011\t60\t5M\t=\t3000041\t35\tACGTA\tIIIII\tNM:i:0\t\
                 SA:Z:chr7,107,-,3S2M,0,1;chr4,3000002,+,5M,9,0;",
                "r2\t147\tchr4\t3000041\t60\t5M\t=\t3000011\t-35\tACGTA\tIIIII\t\
                 XA:Z:chr7,-105,5M,1;chr4,+3000003,5M,0;\tMD:Z:5",
                "r3\t73\tchr4\t3000020\t60\t5M\t=\t3000020\t0\tACGTA\tIIIII",
                "r3\t133\tchr4\t3000020\t0\t*\t=\t3000020\t0\tACGTA\tIIIII",
                "r4\t4\t*\t0\t0\t*\t*\t0\t0\tACGTA\tIIIII",
                "r5\t65\tchr4\t3000005\t60\t5M\tchr7\t109\t0\tACGTA\tIIIII",
            ]
        );
    }

    #[test]
    fn haplotags_go_on_mapped_records_only() {
        let contigs = [("chr4".to_string(), 190_214_555)];
        let hp = BTreeMap::from([("a".to_string(), 2), ("u".to_string(), 1)]);
        let sam = "a\t0\ttll_region0\t5\t60\t1M\t*\t0\t0\tA\tI\tNM:i:0\n\
                   a\t2048\ttll_region0\t9\t60\t1M\t*\t0\t0\tA\tI\n\
                   b\t0\ttll_region0\t7\t60\t1M\t*\t0\t0\tA\tI\n\
                   u\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\n";
        let mut out = Vec::new();
        lift(sam.as_bytes(), &mut out, &contigs, &map(), &hp).unwrap();
        let out = String::from_utf8(out).unwrap();
        let tags: Vec<_> = out
            .lines()
            .filter(|l| !l.starts_with('@'))
            .map(|l| l.rsplit('\t').next().unwrap())
            .collect();
        // a: primary and supplementary tagged; b: not in the map; u: unmapped, never tagged
        assert_eq!(tags, ["HP:i:2", "HP:i:2", "I", "I"], "{out}");
    }

    #[test]
    fn bad_input_is_an_error() {
        let e = run("r\t0\tchrX\t1\t60\t1M\t*\t0\t0\tA\tI\n").unwrap_err();
        assert!(e.contains("line 1") && e.contains("\"chrX\""), "{e}");
        assert!(
            run("r\t0\ttll_region0\t1\n")
                .unwrap_err()
                .contains("need 11")
        );
        assert!(run("r\t4\t*\t0\t0\t*\t=\t5\t0\tA\tI\n").is_err());
        let late = "r\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\n@SQ\tSN:x\tLN:1\n";
        assert!(run(late).unwrap_err().contains("after the first record"));
        assert!(run("r\t0\ttll_region0\tx\t60\t1M\t*\t0\t0\tA\tI\n").is_err());
        // A header-only SAM (no reads) still gets the genome header.
        assert_eq!(run("").unwrap().lines().count(), 2);
    }

    #[test]
    fn hard_clipped_supplementary_strips_mod_tags_while_valid_keeps_them() {
        let sam = "@SQ\tSN:tll_region0\tLN:500\n\
            p\t0\ttll_region0\t10\t60\t8M\t*\t0\t0\tACGTCGCG\tIIIIIIII\tNM:i:0\tMM:Z:C+m?,0,0;\tML:B:C,255,0\tMN:i:8\n\
            h\t2048\ttll_region0\t20\t60\t4H4M\t*\t0\t0\tCGCG\tIIII\tNM:i:0\tMM:Z:C+m?,0,0;\tML:B:C,255,0\tMN:i:8\n\
            s\t2048\ttll_region0\t20\t60\t4S4M\t*\t0\t0\tACGTCGCG\tIIIIIIII\tNM:i:0\tMM:Z:C+m?,0,0;\tML:B:C,255,0\tMN:i:8\n\
            m\t2048\ttll_region0\t20\t60\t4M\t*\t0\t0\tCGCG\tIIII\tNM:i:0\tMM:Z:C+m?,0,0;\tML:B:C,255,0\tMN:i:8\n";
        let out = run(sam).unwrap();
        let recs: Vec<&str> = out.lines().filter(|l| !l.starts_with('@')).collect();
        assert!(recs[0].contains("\tMM:Z:C+m?,0,0;\tML:B:C,255,0\tMN:i:8"));
        assert!(
            !recs[1].contains("MM:Z:") && !recs[1].contains("ML:B:") && !recs[1].contains("MN:i:")
        );
        assert!(recs[1].contains("\tNM:i:0"));
        assert!(recs[2].contains("\tMM:Z:C+m?,0,0;\tML:B:C,255,0\tMN:i:8"));
        assert!(
            !recs[3].contains("MM:Z:") && !recs[3].contains("ML:B:") && !recs[3].contains("MN:i:")
        );
    }

    #[test]
    fn crlf_lines_are_trimmed_cleanly() {
        let sam = "@HD\tVN:1.6\tSO:unsorted\r\n@SQ\tSN:tll_region0\tLN:500\r\n\r\n\
                   r1\t99\ttll_region0\t11\t60\t5M\t=\t41\t35\tACGTA\tIIIII\tNM:i:0\r\n";
        let out = run(sam).unwrap();
        assert!(!out.contains('\r'), "CRLF leaked into output: {out:?}");
        assert!(
            out.contains("r1\t99\tchr4\t3000011\t60\t5M\t=\t3000041\t35\tACGTA\tIIIII\tNM:i:0\n")
        );
    }
}
