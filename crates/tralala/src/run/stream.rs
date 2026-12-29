//! Bounded-memory ordered streaming of FASTQ (plain or gzip) and `manifest.tsv` with atomic rename.

use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

use flate2::Compression;
use flate2::write::GzEncoder;
use tralala_core::adapter::FastqRecord;
use tralala_core::truth::ManifestRow;

use super::{Res, ctx};

const MANIFEST_HEADER: &[u8] = b"read_id\thap\torig_name\thap_start\thap_end\tstrand\tfirst_unit\tlast_unit\tvariants\tspans_repeat\tmolecule\n";
const CHUNK_BYTES: usize = 256 * 1024;

enum FastqSink {
    Plain(BufWriter<File>),
    Gz(GzEncoder<BufWriter<File>>),
}

impl FastqSink {
    fn open(path: &Path, gz: bool) -> io::Result<Self> {
        let w = BufWriter::new(File::create(path)?);
        Ok(if gz {
            Self::Gz(GzEncoder::new(w, Compression::new(6)))
        } else {
            Self::Plain(w)
        })
    }

    fn write_bytes(&mut self, bytes: &[u8]) -> io::Result<()> {
        if bytes.is_empty() {
            return Ok(());
        }
        match self {
            Self::Plain(w) => w.write_all(bytes),
            Self::Gz(enc) => enc.write_all(bytes),
        }
    }

    fn finish(self) -> io::Result<()> {
        match self {
            Self::Plain(mut w) => w.flush(),
            Self::Gz(enc) => enc.finish()?.flush(),
        }
    }
}

fn write_named_fastq(w: &mut impl Write, name: &str, r: &FastqRecord) -> io::Result<()> {
    if r.tags.is_empty() {
        writeln!(w, "@{name}")?;
    } else {
        writeln!(w, "@{name}\t{}", r.tags)?;
    }
    w.write_all(&r.seq)?;
    w.write_all(b"\n+\n")?;
    w.write_all(&r.qual)?;
    w.write_all(b"\n")
}

fn write_manifest_row(w: &mut impl Write, r: &ManifestRow) -> io::Result<()> {
    write!(w, "{}\t{}\t{}\t", r.read_id, r.hap, r.orig_name)?;
    write_opt_u64(w, r.hap_start)?;
    w.write_all(b"\t")?;
    write_opt_u64(w, r.hap_end)?;
    w.write_all(b"\t")?;
    match r.strand {
        Some(c) => write!(w, "{c}")?,
        None => w.write_all(b".")?,
    }
    write!(
        w,
        "\t{}\t{}\t",
        r.first_unit.as_deref().unwrap_or("."),
        r.last_unit.as_deref().unwrap_or(".")
    )?;
    if r.variants.is_empty() {
        w.write_all(b".")?;
    } else {
        for (i, v) in r.variants.iter().enumerate() {
            if i > 0 {
                w.write_all(b",")?;
            }
            w.write_all(v.as_bytes())?;
        }
    }
    writeln!(
        w,
        "\t{}\t{}",
        r.spans_repeat,
        r.molecule.as_deref().unwrap_or(".")
    )
}

fn write_opt_u64(w: &mut impl Write, v: Option<u64>) -> io::Result<()> {
    match v {
        Some(n) => write!(w, "{n}"),
        None => w.write_all(b"."),
    }
}

struct OpenWriters {
    r1: FastqSink,
    r2: Option<FastqSink>,
    manifest: BufWriter<File>,
}

/// Streams R1, optional R2, and `manifest.tsv` to sibling `.tmp` files and atomically renames them
/// on [`Self::finish`]. Dropping without `finish` removes all temporary files.
pub(super) struct ReadStream {
    writers: Option<OpenWriters>,
    r1_buf: Vec<u8>,
    r2_buf: Vec<u8>,
    man_buf: Vec<u8>,
    renames: Vec<(PathBuf, PathBuf)>,
    fastq_names: Vec<String>,
    base: String,
    committed: bool,
}

impl ReadStream {
    pub(super) fn open(dir: &Path, base: &str, paired: bool, gz: bool) -> Res<Self> {
        let reads_dir = dir.join("reads");
        let ext = if gz { "fastq.gz" } else { "fastq" };
        let r1_name = format!("{base}.R1.{ext}");
        let r1_tmp = reads_dir.join(format!(".{r1_name}.tmp"));
        let r1_dst = reads_dir.join(&r1_name);

        let mut stream = Self {
            writers: None,
            r1_buf: Vec::with_capacity(CHUNK_BYTES),
            r2_buf: if paired {
                Vec::with_capacity(CHUNK_BYTES)
            } else {
                Vec::new()
            },
            man_buf: Vec::with_capacity(64 * 1024),
            renames: vec![(r1_tmp.clone(), r1_dst)],
            fastq_names: vec![r1_name.clone()],
            base: base.to_owned(),
            committed: false,
        };
        let r1 = FastqSink::open(&r1_tmp, gz).map_err(ctx(&r1_name))?;
        let r2 = if paired {
            let r2_name = format!("{base}.R2.{ext}");
            let r2_tmp = reads_dir.join(format!(".{r2_name}.tmp"));
            let r2_dst = reads_dir.join(&r2_name);
            stream.renames.push((r2_tmp.clone(), r2_dst));
            stream.fastq_names.push(r2_name.clone());
            Some(FastqSink::open(&r2_tmp, gz).map_err(ctx(&r2_name))?)
        } else {
            None
        };
        let man_name = format!("{base}.manifest.tsv");
        let man_tmp = reads_dir.join(format!(".{man_name}.tmp"));
        let man_dst = reads_dir.join(&man_name);
        stream.renames.push((man_tmp.clone(), man_dst));
        let mut manifest = BufWriter::new(File::create(&man_tmp).map_err(ctx(base))?);
        manifest.write_all(MANIFEST_HEADER).map_err(ctx(base))?;
        stream.writers = Some(OpenWriters { r1, r2, manifest });
        Ok(stream)
    }

    pub(super) fn push(
        &mut self,
        name: &str,
        r1: &FastqRecord,
        r2: Option<&FastqRecord>,
        row: &ManifestRow,
    ) -> Res<()> {
        let Some(w) = self.writers.as_ref() else {
            return Err(format!("{}: stream already closed", self.base));
        };
        write_named_fastq(&mut self.r1_buf, name, r1).map_err(ctx(&self.base))?;
        if let Some(mate) = r2 {
            if w.r2.is_none() {
                return Err(format!("{}: unexpected R2 record", self.base));
            }
            write_named_fastq(&mut self.r2_buf, name, mate).map_err(ctx(&self.base))?;
        }
        write_manifest_row(&mut self.man_buf, row).map_err(ctx(&self.base))?;
        if self.r1_buf.len() >= CHUNK_BYTES {
            self.flush_chunk()?;
        }
        Ok(())
    }

    fn flush_chunk(&mut self) -> Res<()> {
        if self.r1_buf.is_empty() && self.r2_buf.is_empty() && self.man_buf.is_empty() {
            return Ok(());
        }
        let Some(w) = self.writers.as_mut() else {
            return Err(format!("{}: stream already closed", self.base));
        };
        let (r1_bytes, r2_bytes, man_bytes) = (
            self.r1_buf.as_slice(),
            self.r2_buf.as_slice(),
            self.man_buf.as_slice(),
        );
        let (first, second, manifest) = std::thread::scope(|s| {
            let h2 =
                w.r2.as_mut()
                    .map(|sink| s.spawn(|| sink.write_bytes(r2_bytes)));
            let hm = s.spawn(|| w.manifest.write_all(man_bytes));
            let r1 = w.r1.write_bytes(r1_bytes);
            let r2 = h2
                .map(|h| h.join().unwrap_or_else(|p| std::panic::resume_unwind(p)))
                .transpose();
            let rm = hm.join().unwrap_or_else(|p| std::panic::resume_unwind(p));
            (r1, r2, rm)
        });
        first.map_err(ctx(&self.base))?;
        second.map_err(ctx(&self.base))?;
        manifest.map_err(ctx(&self.base))?;
        self.r1_buf.clear();
        self.r2_buf.clear();
        self.man_buf.clear();
        Ok(())
    }

    pub(super) fn finish(mut self) -> Res<Vec<String>> {
        self.flush_chunk()?;
        if let Some(mut w) = self.writers.take() {
            let (first, second, manifest) = std::thread::scope(|s| {
                let h2 = w.r2.map(|sink| s.spawn(|| sink.finish()));
                let hm = s.spawn(|| w.manifest.flush());
                let r1 = w.r1.finish();
                let r2 = h2
                    .map(|h| h.join().unwrap_or_else(|p| std::panic::resume_unwind(p)))
                    .transpose();
                let rm = hm.join().unwrap_or_else(|p| std::panic::resume_unwind(p));
                (r1, r2, rm)
            });
            first.map_err(ctx(&self.base))?;
            second.map_err(ctx(&self.base))?;
            manifest.map_err(ctx(&self.base))?;
        }
        for (tmp, dst) in &self.renames {
            fs::rename(tmp, dst).map_err(ctx(dst.display()))?;
        }
        self.committed = true;
        Ok(std::mem::take(&mut self.fastq_names))
    }
}

impl Drop for ReadStream {
    fn drop(&mut self) {
        if !self.committed {
            let _ = self.writers.take();
            for (tmp, _) in &self.renames {
                let _ = fs::remove_file(tmp);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::{tests::TempDir, write_fastq_file};
    use tralala_core::truth::manifest_tsv;

    fn sample_rec(name: &str, seq: &[u8], tags: &str) -> FastqRecord {
        FastqRecord {
            name: name.to_owned(),
            seq: seq.to_vec(),
            qual: vec![b'I'; seq.len()],
            tags: tags.to_owned(),
        }
    }

    fn sample_row(id: &str, vars: Vec<&str>, mol: Option<&str>) -> ManifestRow {
        ManifestRow {
            read_id: id.to_owned(),
            hap: "H1".to_owned(),
            orig_name: "nb1".to_owned(),
            hap_start: Some(10),
            hap_end: Some(25),
            strand: Some('+'),
            first_unit: Some("rep:1:CAG".to_owned()),
            last_unit: Some("rep:3:CAG".to_owned()),
            variants: vars.into_iter().map(str::to_owned).collect(),
            spans_repeat: true,
            molecule: mol.map(str::to_owned),
        }
    }

    #[test]
    fn stream_matches_buffered_fastq_gz_and_manifest_byte_for_byte() {
        let dir = TempDir::new("stream-parity");
        fs::create_dir_all(dir.0.join("reads")).unwrap();
        let r1s = vec![
            sample_rec("tll:x:H1:1", b"ACGTACGT", ""),
            sample_rec("tll:x:H1:2", b"TTGGCCAA", "rq:f:0.999"),
        ];
        let r2s = vec![
            sample_rec("tll:x:H1:1", b"TGCATGCA", ""),
            sample_rec("tll:x:H1:2", b"CCAATTGG", "rq:f:0.999"),
        ];
        let rows = vec![
            sample_row("tll:x:H1:1", vec![], None),
            sample_row("tll:x:H1:2", vec!["v1", "v2"], Some("stutter")),
        ];
        for gz in [false, true] {
            let base = if gz { "L0.gz" } else { "L0.plain" };
            let mut s = ReadStream::open(&dir.0, base, true, gz).unwrap();
            for ((r1, r2), row) in r1s.iter().zip(&r2s).zip(&rows) {
                s.push(&row.read_id, r1, Some(r2), row).unwrap();
            }
            let names = s.finish().unwrap();
            let ext = if gz { "fastq.gz" } else { "fastq" };
            assert_eq!(
                names,
                vec![format!("{base}.R1.{ext}"), format!("{base}.R2.{ext}")]
            );
            let ref_r1 = dir.0.join(format!("ref.R1.{ext}"));
            let ref_r2 = dir.0.join(format!("ref.R2.{ext}"));
            write_fastq_file(&ref_r1, &r1s, gz).unwrap();
            write_fastq_file(&ref_r2, &r2s, gz).unwrap();
            assert_eq!(
                fs::read(dir.0.join("reads").join(&names[0])).unwrap(),
                fs::read(&ref_r1).unwrap()
            );
            assert_eq!(
                fs::read(dir.0.join("reads").join(&names[1])).unwrap(),
                fs::read(&ref_r2).unwrap()
            );
            assert_eq!(
                fs::read_to_string(dir.0.join("reads").join(format!("{base}.manifest.tsv")))
                    .unwrap(),
                manifest_tsv(&rows)
            );
        }
    }

    #[test]
    fn dropped_stream_cleans_up_temp_files() {
        let dir = TempDir::new("stream-drop");
        fs::create_dir_all(dir.0.join("reads")).unwrap();
        {
            let mut s = ReadStream::open(&dir.0, "L0.abort", true, true).unwrap();
            let rec = sample_rec("r1", b"ACGT", "");
            let row = sample_row("r1", vec![], None);
            s.push("r1", &rec, Some(&rec), &row).unwrap();
        }
        assert_eq!(fs::read_dir(dir.0.join("reads")).unwrap().count(), 0);
    }
}
