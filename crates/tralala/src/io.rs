//! File formats: `.fai` region fetch, FASTA writer, plain FASTQ reader/writer, gzip writer.
//!
//! ponytail: plain gzip only, no BGZF (no random access); upgrade: BGZF blocks if a reader needs
//! indexed FASTQ.
//! ponytail: `.fai` required, tralala does not index FASTA itself.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, BufRead, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

use tralala_core::adapter::FastqRecord;

/// One `.fai` line: length, byte offset of the first base, bases and bytes per line.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct FaiEntry {
    pub(crate) len: u64,
    pub(crate) offset: u64,
    pub(crate) line_bases: u64,
    pub(crate) line_bytes: u64,
}

fn invalid(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

fn read_fai_vec(fai: &Path) -> io::Result<Vec<(String, FaiEntry)>> {
    let text = std::fs::read_to_string(fai).map_err(|e| {
        io::Error::new(
            e.kind(),
            format!("{}: {e} (.fai index required)", fai.display()),
        )
    })?;
    let mut out = Vec::new();
    for (i, line) in text.lines().enumerate().filter(|(_, l)| !l.is_empty()) {
        let f: Vec<&str> = line.split('\t').collect();
        let num = |k: usize| f.get(k).and_then(|v| v.parse::<u64>().ok());
        let (Some(len), Some(offset), Some(line_bases), Some(line_bytes)) =
            (num(1), num(2), num(3), num(4))
        else {
            return Err(invalid(format!(
                "{}:{}: malformed .fai line",
                fai.display(),
                i + 1
            )));
        };
        if line_bases == 0 || line_bytes < line_bases {
            return Err(invalid(format!(
                "{}:{}: bad line widths",
                fai.display(),
                i + 1
            )));
        }
        out.push((
            f[0].to_string(),
            FaiEntry {
                len,
                offset,
                line_bases,
                line_bytes,
            },
        ));
    }
    Ok(out)
}

/// Parse a samtools `.fai` index.
pub(crate) fn read_fai(fai: &Path) -> io::Result<BTreeMap<String, FaiEntry>> {
    Ok(read_fai_vec(fai)?.into_iter().collect())
}

/// `(name, length)` of every `.fai` contig in file order (a BAM header lists them so).
pub(crate) fn fai_contigs(fai: &Path) -> io::Result<Vec<(String, u64)>> {
    Ok(read_fai_vec(fai)?
        .into_iter()
        .map(|(n, e)| (n, e.len))
        .collect())
}

/// Reusable `.fai`-indexed FASTA reader: parses `.fai` once and keeps the FASTA handle open.
pub(crate) struct IndexedFasta {
    file: File,
    fasta: PathBuf,
    fai: PathBuf,
    index: BTreeMap<String, FaiEntry>,
}

impl IndexedFasta {
    pub(crate) fn open(fasta: &Path, fai: &Path) -> io::Result<Self> {
        let index = read_fai(fai)?;
        let file = File::open(fasta)
            .map_err(|err| io::Error::new(err.kind(), format!("{}: {err}", fasta.display())))?;
        Ok(Self {
            file,
            fasta: fasta.to_path_buf(),
            fai: fai.to_path_buf(),
            index,
        })
    }

    pub(crate) fn index(&self) -> &BTreeMap<String, FaiEntry> {
        &self.index
    }

    pub(crate) fn len(&self, chrom: &str) -> Option<u64> {
        self.index.get(chrom).map(|e| e.len)
    }

    /// Bases `[start0, end)` of `chrom`, uppercase, read by seeking via the parsed `.fai` index.
    pub(crate) fn fetch(&mut self, chrom: &str, start0: u64, end: u64) -> io::Result<Vec<u8>> {
        let e = self
            .index
            .get(chrom)
            .ok_or_else(|| invalid(format!("{}: unknown chrom {chrom:?}", self.fai.display())))?;
        if start0 >= end || end > e.len {
            return Err(invalid(format!(
                "{chrom}:{start0}-{end} outside [0, {}) or empty",
                e.len
            )));
        }
        let pos = |p: u64| {
            e.offset + p.div_euclid(e.line_bases) * e.line_bytes + p.rem_euclid(e.line_bases)
        };
        let (from, to) = (pos(start0), pos(end - 1) + 1);
        self.file.seek(SeekFrom::Start(from))?;
        let mut raw = Vec::with_capacity(usize::try_from(to - from).unwrap_or(0));
        (&self.file).take(to - from).read_to_end(&mut raw)?;
        let seq: Vec<u8> = raw
            .into_iter()
            .filter(|b| !matches!(b, b'\n' | b'\r'))
            .map(|b| b.to_ascii_uppercase())
            .collect();
        if seq.len() as u64 != end - start0 || seq.contains(&b'>') {
            return Err(invalid(format!(
                "{}: .fai does not match the FASTA at {chrom}:{start0}-{end}",
                self.fasta.display()
            )));
        }
        Ok(seq)
    }
}

#[cfg(test)]
pub(crate) fn fetch(
    fasta: &Path,
    fai: &Path,
    chrom: &str,
    start0: u64,
    end: u64,
) -> io::Result<Vec<u8>> {
    IndexedFasta::open(fasta, fai)?.fetch(chrom, start0, end)
}

/// One FASTA record, 60 bases per line.
pub(crate) fn write_fasta(w: &mut impl Write, name: &str, seq: &[u8]) -> io::Result<()> {
    writeln!(w, ">{name}")?;
    for line in seq.chunks(60) {
        w.write_all(line)?;
        w.write_all(b"\n")?;
    }
    Ok(())
}

/// Plain 4-line FASTQ records.
pub(crate) fn write_fastq(w: &mut impl Write, records: &[FastqRecord]) -> io::Result<()> {
    for r in records {
        if r.tags.is_empty() {
            writeln!(w, "@{}", r.name)?;
        } else {
            writeln!(w, "@{}\t{}", r.name, r.tags)?;
        }
        w.write_all(&r.seq)?;
        w.write_all(b"\n+\n")?;
        w.write_all(&r.qual)?;
        w.write_all(b"\n")?;
    }
    Ok(())
}

/// Stream FASTQ records directly to `path`, optionally gzip-compressed deterministically
/// (flate2 header has mtime 0, no name, fixed OS byte and level 6).
pub(crate) fn write_fastq_file(path: &Path, records: &[FastqRecord], gz: bool) -> io::Result<()> {
    let file = File::create(path)?;
    let mut w = BufWriter::new(file);
    if gz {
        let mut enc = flate2::write::GzEncoder::new(w, flate2::Compression::new(6));
        write_fastq(&mut enc, records)?;
        enc.finish()?.flush()
    } else {
        write_fastq(&mut w, records)?;
        w.flush()
    }
}

#[cfg(test)]
fn gzip(bytes: &[u8]) -> io::Result<Vec<u8>> {
    let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(6));
    enc.write_all(bytes)?;
    enc.finish()
}

/// Parse plain 4-line FASTQ. The name is the header up to the first whitespace; of the comment
/// only SAM-tag tokens (`XX:T:value`, e.g. `samtools fastq -T rq`) are kept, in order.
///
/// ponytail: other header comments are dropped and multi-line FASTQ is rejected; upgrade when a
/// tool needs either.
pub(crate) fn read_fastq(r: impl BufRead) -> io::Result<Vec<FastqRecord>> {
    let mut lines = r.lines();
    let mut out = Vec::new();
    let mut n = 0usize;
    while let Some(header) = lines.next() {
        let header = header?;
        n += 1;
        if header.is_empty() {
            continue;
        }
        let mut next = || -> io::Result<String> {
            lines
                .next()
                .unwrap_or_else(|| Err(invalid(format!("FASTQ record {n}: truncated"))))
        };
        let (seq, plus, qual) = (next()?, next()?, next()?);
        let mut words = header.strip_prefix('@').unwrap_or("").split_whitespace();
        let name = words.next();
        let Some(name) = name.filter(|_| plus.starts_with('+') && seq.len() == qual.len()) else {
            return Err(invalid(format!("FASTQ record {n} ({header:?}): malformed")));
        };
        let is_tag = |w: &&str| {
            let b = w.as_bytes();
            b.len() > 5
                && b[0].is_ascii_alphabetic()
                && b[1].is_ascii_alphanumeric()
                && b[2] == b':'
                && b"AifZHB".contains(&b[3])
                && b[4] == b':'
        };
        out.push(FastqRecord {
            name: name.to_string(),
            seq: seq.into_bytes(),
            qual: qual.into_bytes(),
            tags: words.filter(is_tag).collect::<Vec<_>>().join("\t"),
        });
    }
    Ok(out)
}

#[cfg(test)]
pub(crate) mod tests {
    use std::path::PathBuf;

    use super::*;

    /// A fresh, empty temp directory, removed on drop.
    pub(crate) struct TempDir(pub(crate) PathBuf);

    impl TempDir {
        pub(crate) fn new(tag: &str) -> Self {
            let nanos = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map_or(0, |d| d.as_nanos());
            let p =
                std::env::temp_dir().join(format!("tralala-{tag}-{}-{nanos}", std::process::id()));
            std::fs::create_dir_all(&p).unwrap();
            Self(p)
        }
    }

    impl Drop for TempDir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    #[test]
    fn fai_fetch() {
        let dir = TempDir::new("fai");
        let seq: Vec<u8> = (0..130).map(|i| b"acgt"[i % 4]).collect();
        let fa = dir.0.join("x.fa");
        let mut buf = Vec::new();
        write_fasta(&mut buf, "chrA", &seq).unwrap();
        write_fasta(&mut buf, "chrB", b"GGGG").unwrap();
        std::fs::write(&fa, &buf).unwrap();
        let fai = dir.0.join("x.fa.fai");
        // chrA: 3 lines (60, 60, 10); chrB starts after ">chrB\n".
        let b_off = 6 + 130 + 3 + 6;
        std::fs::write(
            &fai,
            format!("chrA\t130\t6\t60\t61\nchrB\t4\t{b_off}\t60\t61\n"),
        )
        .unwrap();
        let upper = seq.to_ascii_uppercase();
        assert_eq!(fetch(&fa, &fai, "chrA", 0, 130).unwrap(), upper);
        assert_eq!(fetch(&fa, &fai, "chrA", 58, 63).unwrap(), &upper[58..63]);
        assert_eq!(
            fetch(&fa, &fai, "chrA", 120, 121).unwrap(),
            &upper[120..121]
        );
        assert_eq!(fetch(&fa, &fai, "chrB", 1, 4).unwrap(), b"GGG");
        assert!(
            fetch(&fa, &fai, "chrC", 0, 1)
                .unwrap_err()
                .to_string()
                .contains("unknown chrom")
        );
        assert!(fetch(&fa, &fai, "chrA", 10, 131).is_err());
        assert!(fetch(&fa, &fai, "chrA", 10, 10).is_err());
        let missing = fetch(&fa, &dir.0.join("none.fai"), "chrA", 0, 1).unwrap_err();
        assert!(
            missing.to_string().contains(".fai index required"),
            "{missing}"
        );
        // A stale index pointing at the wrong bytes is an error, not wrong sequence.
        std::fs::write(&fai, "chrA\t200\t6\t60\t61\n").unwrap();
        assert!(fetch(&fa, &fai, "chrA", 100, 200).is_err());
    }

    #[test]
    fn fai_contigs_keeps_file_order_and_validates() {
        let dir = TempDir::new("contigs");
        let fai = dir.0.join("x.fa.fai");
        std::fs::write(
            &fai,
            "chrZ\t10\t0\t60\t61\nchrA\t20\t20\t60\t61\n\nchrM\t5\t50\t60\t61\n",
        )
        .unwrap();
        assert_eq!(
            fai_contigs(&fai).unwrap(),
            vec![("chrZ".into(), 10), ("chrA".into(), 20), ("chrM".into(), 5),]
        );
        std::fs::write(&fai, "chrZ\tx\t0\t60\t61\n").unwrap();
        assert!(fai_contigs(&fai).is_err());
    }

    #[test]
    fn fasta_wraps_at_60() {
        let mut buf = Vec::new();
        write_fasta(&mut buf, "h", &[b'A'; 121]).unwrap();
        let text = String::from_utf8(buf).unwrap();
        let lens: Vec<usize> = text.lines().map(str::len).collect();
        assert_eq!(lens, vec![2, 60, 60, 1]);
    }

    #[test]
    fn fastq_roundtrip_and_errors() {
        let recs = vec![
            FastqRecord {
                name: "r1".into(),
                seq: b"ACGT".to_vec(),
                qual: b"IIII".to_vec(),
                tags: String::new(),
            },
            FastqRecord {
                name: "r2".into(),
                seq: b"GG".to_vec(),
                qual: b"##".to_vec(),
                tags: "rq:f:0.998\tnp:i:10".into(),
            },
        ];
        let mut buf = Vec::new();
        write_fastq(&mut buf, &recs).unwrap();
        assert!(buf.starts_with(b"@r1\nACGT\n+\nIIII\n@r2\trq:f:0.998\tnp:i:10\n"));
        assert_eq!(read_fastq(buf.as_slice()).unwrap(), recs);
        let gz = gzip(&buf).unwrap();
        assert_eq!(&gz[4..8], &[0, 0, 0, 0], "gzip mtime is 0");
        assert_eq!(gz, gzip(&buf).unwrap());
        let mut back = Vec::new();
        flate2::read::MultiGzDecoder::new(&gz[..])
            .read_to_end(&mut back)
            .unwrap();
        assert_eq!(back, buf);
        // Streamed write_fastq_file produces byte-identical plain and gzip files.
        let dir = TempDir::new("fq-stream");
        let plain_p = dir.0.join("out.fq");
        let gz_p = dir.0.join("out.fq.gz");
        write_fastq_file(&plain_p, &recs, false).unwrap();
        write_fastq_file(&gz_p, &recs, true).unwrap();
        assert_eq!(std::fs::read(&plain_p).unwrap(), buf);
        assert_eq!(std::fs::read(&gz_p).unwrap(), gz);
        let with_comment = b"@r1 cigar E0\nACGT\n+\nIIII\n";
        assert_eq!(read_fastq(&with_comment[..]).unwrap()[0].name, "r1");
        // Only SAM-tag tokens survive (ccs's own FASTQ `np=10 rq=0.99` would not).
        let ccs = b"@S1/1/ccs np=10 rq=0.99 rq:f:0.99\nA\n+\n~\n";
        assert_eq!(read_fastq(&ccs[..]).unwrap()[0].tags, "rq:f:0.99");
        assert_eq!(read_fastq(&with_comment[..]).unwrap()[0].tags, "");
        // Non-SAM colon tokens must not pass as SAM tags (would break minimap2 -y / samtools).
        let illumina_comment = b"@r1 12:N:0:ATCACG 00:1:2 ab:X:1 1a:i:1 RG:Z:rg1 HP:i:2\nA\n+\nI\n";
        assert_eq!(
            read_fastq(&illumina_comment[..]).unwrap()[0].tags,
            "RG:Z:rg1\tHP:i:2"
        );
        assert!(read_fastq(&b"@r1\nACGT\n+\nIII\n"[..]).is_err());
        assert!(read_fastq(&b"@r1\nACGT\n+\n"[..]).is_err());
        assert!(read_fastq(&b"r1\nACGT\n+\nIIII\n"[..]).is_err());
    }

    #[test]
    fn fastq_mm_ml_mn_tags_roundtrip() {
        // MM/ML/MN methylation tags (populated and empty-CpG ML:B:C) round-trip verbatim.
        let meth_fq = b"@m1\tMM:Z:C+m?,0,1;\tML:B:C,255,0\tMN:i:8\nACGTCGCG\n+\nIIIIIIII\n\
                        @m2\tMM:Z:C+m?;\tML:B:C\tMN:i:4\nAAAA\n+\nIIII\n";
        let meth_recs = read_fastq(&meth_fq[..]).unwrap();
        assert_eq!(meth_recs[0].tags, "MM:Z:C+m?,0,1;\tML:B:C,255,0\tMN:i:8");
        assert_eq!(meth_recs[1].tags, "MM:Z:C+m?;\tML:B:C\tMN:i:4");
        let mut meth_out = Vec::new();
        write_fastq(&mut meth_out, &meth_recs).unwrap();
        assert_eq!(meth_out, meth_fq);
    }
}
