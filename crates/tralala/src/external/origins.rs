//! Truth-file origin parsers (MAF, ZMW multi-pass MAF, and SAM) for single-haplotype and
//! multi-record template jobs.

use std::collections::BTreeMap;

pub(super) type Origin = Option<(u64, u64, char)>;
pub(super) type PlacedRecord = (String, u64, u64, char);
pub(super) type RecordOrigin = Option<PlacedRecord>;

/// Read origins from a PBSIM-style MAF: per `a` block, the first `s` line is the reference
/// (`(record_name, start, end, strand)`) and the second the read.
pub(super) fn parse_maf_records(text: &str) -> Result<BTreeMap<String, PlacedRecord>, String> {
    let mut out = BTreeMap::new();
    let mut reference: Option<PlacedRecord> = None;
    for (i, line) in text.lines().enumerate() {
        let f: Vec<&str> = line.split_whitespace().collect();
        match f.first() {
            Some(&"a") => reference = None,
            Some(&"s") => {
                let bad = || format!("line {}: malformed MAF 's' line", i + 1);
                let name = (*f.get(1).ok_or_else(bad)?).to_string();
                let num = |k: usize| f.get(k).and_then(|v| v.parse::<u64>().ok()).ok_or_else(bad);
                let (start, size, src) = (num(2)?, num(3)?, num(5)?);
                let strand = match f.get(4) {
                    Some(&"+") => '+',
                    Some(&"-") => '-',
                    _ => return Err(bad()),
                };
                match reference.take() {
                    None => {
                        let s = if strand == '-' {
                            src.checked_sub(start + size).ok_or_else(bad)?
                        } else {
                            start
                        };
                        reference = Some((name, s, s + size, strand));
                    }
                    Some((rname, s, e, ref_strand)) => {
                        let read_strand = if strand == ref_strand { '+' } else { '-' };
                        out.insert(name, (rname, s, e, read_strand));
                    }
                }
            }
            _ => {}
        }
    }
    Ok(out)
}

#[cfg(test)]
pub(super) fn parse_maf(text: &str) -> Result<BTreeMap<String, (u64, u64, char)>, String> {
    Ok(parse_maf_records(text)?
        .into_iter()
        .map(|(k, (_, s, e, st))| (k, (s, e, st)))
        .collect())
}

pub(super) fn maf_records(text: &str) -> Result<BTreeMap<String, RecordOrigin>, String> {
    Ok(parse_maf_records(text)?
        .into_iter()
        .map(|(k, v)| (k, Some(v)))
        .collect())
}

/// A read name without a `/1` or `/2` mate suffix.
pub(super) fn mate_key(name: &str) -> &str {
    name.strip_suffix("/1")
        .or_else(|| name.strip_suffix("/2"))
        .unwrap_or(name)
}

fn cigar_ref_len(cigar: &str) -> Option<u64> {
    let (mut len, mut num, mut seen_op) = (0_u64, 0_u64, false);
    for c in cigar.chars() {
        match c {
            '0'..='9' => {
                num = num
                    .checked_mul(10)?
                    .checked_add(u64::from(c as u8 - b'0'))?;
            }
            'M' | 'D' | 'N' | '=' | 'X' if num > 0 => {
                (len, num, seen_op) = (len.checked_add(num)?, 0, true);
            }
            'I' | 'S' | 'H' | 'P' if num > 0 => (num, seen_op) = (0, true),
            _ => return None,
        }
    }
    (seen_op && num == 0).then_some(len)
}

/// Template origins from a truth SAM (Mason, ART): primary records only (no 0x100/0x800); a
/// template spans its mates' reference extents on `RNAME` and takes the strand of its first read.
pub(super) fn parse_sam_records(text: &str) -> Result<BTreeMap<String, RecordOrigin>, String> {
    let mut out: BTreeMap<String, RecordOrigin> = BTreeMap::new();
    let mut first_strand: BTreeMap<String, char> = BTreeMap::new();
    for (i, line) in text.lines().enumerate() {
        if line.starts_with('@') || line.is_empty() {
            continue;
        }
        let bad = |what: &str| format!("line {}: SAM {what}", i + 1);
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 11 {
            return Err(bad("record has fewer than 11 fields"));
        }
        let flag: u16 = f[1].parse().map_err(|_| bad("FLAG"))?;
        if flag & 0x900 != 0 {
            continue;
        }
        let name = mate_key(f[0]).to_string();
        let slot = out.entry(name.clone()).or_insert(None);
        if flag & 0x4 != 0 {
            continue;
        }
        let pos: u64 = f[3]
            .parse()
            .ok()
            .filter(|&p| p > 0)
            .ok_or_else(|| bad("POS"))?;
        let len = cigar_ref_len(f[5]).ok_or_else(|| bad("CIGAR"))?;
        let (start, end) = (pos - 1, pos - 1 + len);
        let strand = if flag & 0x10 != 0 { '-' } else { '+' };
        if flag & 0x80 == 0 {
            first_strand.insert(name, strand);
        }
        *slot = Some(match slot.take() {
            Some((rname, lo, hi, st)) if rname == f[2] => (rname, lo.min(start), hi.max(end), st),
            Some(_) => return Err(bad("mates map to different references")),
            None => (f[2].to_string(), start, end, strand),
        });
    }
    for (name, st) in first_strand {
        if let Some(Some(o)) = out.get_mut(&name) {
            o.3 = st;
        }
    }
    Ok(out)
}

#[cfg(test)]
pub(super) fn parse_sam(text: &str) -> Result<BTreeMap<String, Origin>, String> {
    Ok(parse_sam_records(text)?
        .into_iter()
        .map(|(k, v)| (k, v.map(|(_, s, e, st)| (s, e, st))))
        .collect())
}

/// The ZMW of a read name, `movie/zmw/...` -> `movie/zmw` (ccs `m/7/ccs`, subread `m/7/0`).
pub(super) fn zmw(name: &str) -> Result<&str, String> {
    match name.rsplit_once('/') {
        Some((z, _)) if z.contains('/') => Ok(z),
        _ => Err(format!("read name {name:?} is not movie/zmw/...")),
    }
}

/// Per-ZMW template origins from per-subread MAF records. All subreads of a ZMW must share one
/// template, span and strand, otherwise the consensus read's origin would be a guess.
pub(super) fn zmw_spans<T: Clone + PartialEq + std::fmt::Debug>(
    subreads: &BTreeMap<String, T>,
) -> Result<BTreeMap<String, T>, String> {
    let mut out = BTreeMap::new();
    for (name, o) in subreads {
        let z = zmw(name)?;
        if let Some(prev) = out.insert(z.to_string(), o.clone())
            && prev != *o
        {
            return Err(format!(
                "ZMW {z}: subreads disagree on the template ({prev:?} vs {o:?} at {name})"
            ));
        }
    }
    Ok(out)
}

pub(super) fn template_index(
    rname: &str,
    n_templates: usize,
    read_name: &str,
) -> Result<usize, String> {
    rname
        .strip_prefix('t')
        .and_then(|s| s.parse::<usize>().ok())
        .filter(|&i| i < n_templates)
        .ok_or_else(|| {
            format!(
                "read {read_name}: unknown template record {rname:?} (expected t0..t{n_templates})"
            )
        })
}

pub(super) fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            b'a' => b't',
            b'c' => b'g',
            b'g' => b'c',
            b't' => b'a',
            b'n' => b'n',
            _ => b'N',
        })
        .collect()
}

/// Map a read's `(start, end, strand)` on the written template back to the forward template of
/// length `len`, flipping `[s, e)` to `[len - e, len - s)` and toggling strand when `tpl_strand`
/// is `'-'`.
pub(super) fn map_template_span(
    (s, e, st): (u64, u64, char),
    len: u64,
    tpl_strand: char,
    read_name: &str,
) -> Result<(u64, u64, char), String> {
    if s > e || e > len {
        return Err(format!(
            "read {read_name}: template span {s}..{e} outside 0..{len}"
        ));
    }
    Ok(if tpl_strand == '-' {
        let flipped = match st {
            '+' => '-',
            '-' => '+',
            c => c,
        };
        (len - e, len - s, flipped)
    } else {
        (s, e, st)
    })
}

#[cfg(test)]
mod tests {
    use super::cigar_ref_len;

    #[test]
    fn cigar_ref_len_rejects_malformed() {
        assert_eq!(cigar_ref_len("10M"), Some(10));
        assert_eq!(cigar_ref_len("2S3M1I4M"), Some(7));
        assert_eq!(cigar_ref_len("5M2D3M"), Some(10));
        for bad in ["", "10", "M", "10M5", "0M", "5M0D", "*"] {
            assert_eq!(cigar_ref_len(bad), None, "{bad:?}");
        }
    }
}
