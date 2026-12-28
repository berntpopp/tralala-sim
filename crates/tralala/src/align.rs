//! Alignment stage: one (library, adapter) FASTQ set → `reads/L{lib}.{adapter}.bam` + `.bai`.
//!
//! Region mode (default) writes the loci ± pad as a small FASTA into the job directory, runs
//! the aligner's `index` steps on it, aligns, and lifts the SAM to genome coordinates with the
//! genome's `@SQ` header (`sam.rs`). Genome mode aligns against the prebuilt whole-genome index
//! and never builds one. Both then run the `post` steps (sort, index) on the rewritten SAM.
//!
//! ponytail: region mode cannot mismap reads to paralogs or off-target copies outside the
//! region (e.g. NOTCH2NLC, GOLGA8A); upgrade: `[reference.<build>] align = "genome"` for those.

use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufReader, BufWriter, Read};
use std::path::{Path, PathBuf};

use serde_json::{Value, json};
use tralala_core::adapter::Determinism;
use tralala_core::aligner::{AlignerDef, IndexFormat, minimap2_preset};
use tralala_core::config::{AlignTo, Reference, RunConfig};

use crate::external::Cmd;
use crate::io::{IndexedFasta, fai_contigs, write_fasta};

mod sam;

type Res<T> = Result<T, String>;

/// One genome interval the aligner sees as its own record (region mode).
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Piece {
    pub(crate) chrom: String,
    pub(crate) start0: u64,
    pub(crate) end: u64,
}

impl Piece {
    /// `[start0 - pad, end + pad)` clamped to the contig.
    pub(crate) fn around(chrom: &str, start0: u64, end: u64, pad: u64, len: u64) -> Self {
        Self {
            chrom: chrom.to_string(),
            start0: start0.saturating_sub(pad),
            end: end.saturating_add(pad).min(len),
        }
    }
}

/// The reference side of an alignment job.
#[derive(Debug)]
pub(crate) struct Target<'a> {
    pub(crate) fasta: &'a Path,
    pub(crate) mode: AlignTo,
    /// Region mode: merged, sorted intervals.
    pub(crate) pieces: &'a [Piece],
    pub(crate) mmi: Option<&'a Path>,
}

/// One alignment job; every path is absolute.
#[derive(Debug)]
pub(crate) struct Job<'a> {
    /// Fresh job directory (must not exist or be empty).
    pub(crate) work: PathBuf,
    pub(crate) r1: &'a Path,
    pub(crate) r2: Option<&'a Path>,
    pub(crate) output: &'a Path,
    pub(crate) read_group: String,
    pub(crate) threads: u32,
    /// Reads (pairs) in the FASTQ input.
    pub(crate) reads: usize,
    pub(crate) hp: &'a BTreeMap<String, u8>,
}

/// What ran, for provenance.
#[derive(Debug)]
pub(crate) struct Info {
    pub(crate) determinism: Determinism,
    pub(crate) json: Value,
}

/// `dir/aligners/{id}.toml`, parsed and validated; the id must match the file name.
pub(crate) fn load(dir: &Path, id: &str) -> Res<AlignerDef> {
    let path = dir.join("aligners").join(format!("{id}.toml"));
    let text = fs::read_to_string(&path).map_err(|e| format!("{}: {e}", path.display()))?;
    let def = AlignerDef::from_toml(&text).map_err(|e| format!("{}: {e}", path.display()))?;
    if def.id != id {
        return Err(format!(
            "{}: id {:?} does not match file name",
            path.display(),
            def.id
        ));
    }
    Ok(def)
}

/// The run's aligners and what all its alignment jobs share.
#[derive(Debug)]
pub(crate) struct Stage {
    /// Aligner id → definition, for every id a library's `align` names.
    pub(crate) defs: BTreeMap<String, AlignerDef>,
    adapters_dir: PathBuf,
    sample: String,
    fasta: PathBuf,
    mode: AlignTo,
    mmi: Option<PathBuf>,
    threads: u32,
}

/// The alignment stage of `cfg`, or `None` when no library aligns. Checks that every `align`
/// key is one of its library's adapters and that `sample.name` is a safe `SM` value.
pub(crate) fn stage(cfg: &RunConfig, adapters_dir: &Path) -> Res<Option<Stage>> {
    let mut defs = BTreeMap::new();
    for (i, lib) in cfg.library.iter().enumerate() {
        let (adapters, align) = lib.adapters();
        for (adapter, aligner) in align {
            if !adapters.contains(adapter) {
                return Err(format!(
                    "library {i}: align names adapter {adapter:?}, which is not in its adapters"
                ));
            }
            if !defs.contains_key(aligner) {
                defs.insert(aligner.clone(), load(adapters_dir, aligner)?);
            }
        }
    }
    if defs.is_empty() {
        return Ok(None);
    }
    let sample = cfg
        .sample
        .name
        .clone()
        .ok_or("config: a library aligns, so sample.name (the @RG SM tag) is required")?;
    let safe = |c: char| c.is_ascii_alphanumeric() || "._-".contains(c);
    if sample.is_empty() || !sample.chars().all(safe) {
        return Err(format!(
            "config: sample.name {sample:?} must be non-empty [A-Za-z0-9._-]"
        ));
    }
    let build = &cfg.sample.build;
    let r = cfg
        .reference
        .get(build)
        .ok_or_else(|| format!("config: no [reference.{build}]"))?;
    // Absolute but not canonical: aligner indexes sit next to the path as given, which may be a
    // symlink into a shared reference directory without them.
    let abs = |p: &str| match std::path::absolute(p) {
        Ok(a) if a.is_file() => Ok(a),
        Ok(_) => Err(format!("{p}: not a file")),
        Err(e) => Err(format!("{p}: {e}")),
    };
    Ok(Some(Stage {
        defs,
        adapters_dir: adapters_dir.to_path_buf(),
        sample,
        fasta: abs(&r.fasta)?,
        mode: r.align,
        mmi: r.mmi.as_deref().map(abs).transpose()?,
        threads: cfg.run.threads,
    }))
}

/// Where one (library, adapter) read set is and what to call it.
#[derive(Debug)]
pub(crate) struct ReadSet<'a> {
    /// Run output directory (holds `reads/`).
    pub(crate) dir: &'a Path,
    /// `L{lib}.{adapter}`: read group ID and BAM base name.
    pub(crate) base: &'a str,
    /// FASTQ file names in `reads/`: R1, then R2 when paired.
    pub(crate) fastq: &'a [String],
    pub(crate) platform: &'a str,
    /// Reads (pairs) written to the FASTQ: an aligner must return records for them.
    pub(crate) reads: usize,
    /// Root of the run's alignment job directories.
    pub(crate) work: &'a Path,
}

impl Stage {
    /// Align one read set with `aligner` into `reads/{base}.bam`; the job runs in `work/{base}`. `hp`: read name ->
    /// `HP:i` (library `haplotag`), added to mapped records.
    pub(crate) fn run(
        &self,
        aligner: &str,
        loci: Vec<Piece>,
        set: &ReadSet<'_>,
        hp: &BTreeMap<String, u8>,
    ) -> Res<Info> {
        let def = &self.defs[aligner];
        let reads = fs::canonicalize(set.dir.join("reads"))
            .map_err(|e| format!("{}: {e}", set.dir.display()))?;
        let fq: Vec<PathBuf> = set.fastq.iter().map(|f| reads.join(f)).collect();
        let output = reads.join(format!("{}.bam", set.base));
        let pieces = merge(loci);
        let target = Target {
            fasta: &self.fasta,
            mode: self.mode,
            pieces: &pieces,
            mmi: self.mmi.as_deref(),
        };
        let job = Job {
            work: set.work.join(set.base),
            r1: &fq[0],
            r2: fq.get(1).map(PathBuf::as_path),
            output: &output,
            read_group: format!(
                "@RG\\tID:{}\\tSM:{}\\tPL:{}",
                set.base,
                self.sample,
                sam_platform(set.platform)?
            ),
            threads: self.threads,
            reads: set.reads,
            hp,
        };
        let mut info = align(def, &self.adapters_dir, &target, &job)?;
        info.json["file"] = json!(format!("{}.bam", set.base));
        Ok(info)
    }
}

/// Sort and merge overlapping or touching intervals, so no base is in two records.
fn merge(mut v: Vec<Piece>) -> Vec<Piece> {
    v.sort_by(|a, b| (&a.chrom, a.start0).cmp(&(&b.chrom, b.start0)));
    let mut out: Vec<Piece> = Vec::new();
    for p in v {
        match out.last_mut() {
            Some(last) if last.chrom == p.chrom && p.start0 <= last.end => {
                last.end = last.end.max(p.end);
            }
            _ => out.push(p),
        }
    }
    out
}

/// `@RG` platform for an adapter platform (SAM spec PL values).
pub(crate) fn sam_platform(platform: &str) -> Res<&'static str> {
    match platform {
        "illumina" => Ok("ILLUMINA"),
        "ont" => Ok("ONT"),
        "pacbio" => Ok("PACBIO"),
        p => Err(format!("no SAM PL value for platform {p:?}")),
    }
}

/// Create the fresh job directory and run the version probes.
fn prepare(def: &AlignerDef, cmd: &Cmd<'_>, work: &Path) -> Res<BTreeMap<String, String>> {
    fs::create_dir_all(work).map_err(|err| io_err(work, &err))?;
    let mut entries = fs::read_dir(work).map_err(|err| io_err(work, &err))?;
    if entries.next().is_some() {
        return Err(format!("{} is not empty", work.display()));
    }
    def.versions
        .iter()
        .map(|p| {
            Cmd::version(&cmd.resolve(&p.cmd[0]), &p.cmd[1..], p.line.as_deref())
                .map(|v| (p.cmd[0].clone(), v))
        })
        .collect()
}

/// Region-mode pad around a locus: `align_pad_bp`, default `flank + 10000`, at least `flank`.
pub(crate) fn pad(r: &Reference, flank: u64) -> Res<u64> {
    let pad = r.align_pad_bp.unwrap_or(flank + 10_000);
    if pad < flank {
        return Err(format!(
            "align_pad_bp {pad} is below the locus flank_bp {flank}"
        ));
    }
    Ok(pad)
}

fn io_err(p: &Path, e: &std::io::Error) -> String {
    format!("{}: {e}", p.display())
}

/// Aligners emit every read (unmapped too): no records from a non-empty FASTQ means lost output.
fn records_present(records: u64, reads: usize, r1: &Path) -> Res<()> {
    if records == 0 && reads > 0 {
        return Err(format!(
            "0 alignment records for {reads} reads in {} (aligner output lost?)",
            r1.display()
        ));
    }
    Ok(())
}

/// Run one alignment job with the aligner in `dir/aligners` (relative executables resolve there).
pub(crate) fn align(def: &AlignerDef, dir: &Path, t: &Target<'_>, job: &Job<'_>) -> Res<Info> {
    let e = |m: String| format!("aligner {}: {m}", def.id);
    let cmd = Cmd {
        dir: &dir.join("aligners"),
        timeout_s: def.timeout_s,
    };
    let versions = prepare(def, &cmd, &job.work).map_err(e)?;
    let fai = PathBuf::from(format!("{}.fai", t.fasta.display()));
    let contigs = fai_contigs(&fai).map_err(|err| e(err.to_string()))?;
    let (reference, map, regions) = match t.mode {
        AlignTo::Region => {
            let region = job.work.join("region.fa");
            let (map, regions) = write_region(t, &fai, &region).map_err(e)?;
            (region, map, regions)
        }
        AlignTo::Genome => {
            let map = contigs
                .iter()
                .map(|(n, _)| (n.clone(), (n.clone(), 0)))
                .collect();
            let target = genome_index(def, t, contigs.len()).map_err(e)?;
            (target, map, Vec::new())
        }
    };
    let plan = Plan::render(def, &cmd, t.mode, job, &reference).map_err(e)?;
    for (i, a) in plan.index.iter().enumerate() {
        cmd.run(a, &job.work, &format!("tralala.index{i}"))
            .map_err(e)?;
    }
    if def.index_format == IndexFormat::Bwa {
        bwa_index_present(&reference, t.mode).map_err(e)?;
    }
    cmd.run(&plan.args, &job.work, "tralala.align").map_err(e)?;
    let records = lift_in_place(&job.work, &contigs, &map, job.hp).map_err(e)?;
    records_present(records, job.reads, job.r1).map_err(e)?;
    for (i, a) in plan.post.iter().enumerate() {
        cmd.run(a, &job.work, &format!("tralala.post{i}"))
            .map_err(e)?;
    }
    let argv: Vec<&Vec<String>> = plan
        .index
        .iter()
        .chain([&plan.args])
        .chain(&plan.post)
        .collect();
    let bai = PathBuf::from(format!("{}.bai", job.output.display()));
    for p in [job.output, bai.as_path()] {
        if !p.is_file() {
            return Err(e(format!("post steps did not write {}", p.display())));
        }
    }
    cleanup_work(&job.work);
    Ok(Info {
        determinism: def.determinism,
        json: json!({
            "aligner": def.id, "reference": t.mode, "target": reference, "regions": regions,
            "read_group": job.read_group, "records": records, "versions": versions,
            "argv": argv, "determinism": def.determinism,
        }),
    })
}

/// Every command of one job, rendered before anything runs.
#[derive(Debug)]
pub(crate) struct Plan {
    /// Region mode only.
    pub(crate) index: Vec<Vec<String>>,
    pub(crate) args: Vec<String>,
    pub(crate) post: Vec<Vec<String>>,
}

impl Plan {
    /// Render `def` for `job`; `{r2}` (a whole token, validated) is dropped for single-end reads.
    pub(crate) fn render(
        def: &AlignerDef,
        cmd: &Cmd<'_>,
        mode: AlignTo,
        job: &Job<'_>,
        reference: &Path,
    ) -> Res<Self> {
        let sam = job.work.join(SAM);
        let path = |p: &Path| {
            p.to_str()
                .map(String::from)
                .ok_or_else(|| format!("non-UTF-8 path {}", p.display()))
        };
        let mut v = BTreeMap::from([
            ("reference".to_string(), path(reference)?),
            ("out_dir".into(), path(&job.work)?),
            ("threads".into(), job.threads.to_string()),
            ("read_group".into(), job.read_group.clone()),
            ("sam".into(), path(&sam)?),
            ("output".into(), path(job.output)?),
            ("r1".into(), path(job.r1)?),
        ]);
        if let Some(r2) = job.r2 {
            v.insert("r2".into(), path(r2)?);
        }
        if let Some(p) = &def.preset {
            v.insert("preset".into(), p.clone());
        }
        let args: Vec<String> = std::iter::once(def.executable.clone())
            .chain(
                def.args
                    .iter()
                    .filter(|a| job.r2.is_some() || *a != "{r2}")
                    .cloned(),
            )
            .collect();
        let steps = |list: &[Vec<String>], what: &str| {
            list.iter()
                .enumerate()
                .map(|(i, s)| cmd.render_all(s, &v, &format!("{what}[{i}]")))
                .collect::<Res<Vec<_>>>()
        };
        Ok(Self {
            index: match mode {
                AlignTo::Region => steps(&def.index, "index")?,
                AlignTo::Genome => Vec::new(),
            },
            args: cmd.render_all(&args, &v, "args")?,
            post: steps(&def.post, "post")?,
        })
    }
}

/// The aligner's SAM in the job directory (`{sam}`).
const SAM: &str = "aligned.sam";

/// Lift `{sam}` to genome coordinates (`sam.rs`), replacing it; returns the record count.
fn lift_in_place(
    work: &Path,
    contigs: &[(String, u64)],
    map: &sam::LiftMap,
    hp: &BTreeMap<String, u8>,
) -> Res<u64> {
    let (sam_path, lifted) = (work.join(SAM), work.join("aligned.lifted.sam"));
    let input = File::open(&sam_path).map_err(|err| io_err(&sam_path, &err))?;
    let out = File::create(&lifted).map_err(|err| io_err(&lifted, &err))?;
    let n = sam::lift(BufReader::new(input), BufWriter::new(out), contigs, map, hp)
        .map_err(|m| format!("{}: {m}", sam_path.display()))?;
    fs::rename(&lifted, &sam_path).map_err(|err| io_err(&sam_path, &err))?;
    Ok(n)
}

/// Remove large alignment intermediates (`aligned.sam`, `tralala.tmp/`, intermediate `*.bam`)
/// after the final output `.bam` + `.bai` are verified, keeping small `*.log` files.
fn cleanup_work(work: &Path) {
    let _ = fs::remove_file(work.join(SAM));
    let _ = fs::remove_dir_all(work.join("tralala.tmp"));
    if let Ok(entries) = fs::read_dir(work) {
        for entry in entries.flatten() {
            let p = entry.path();
            if p.extension().is_some_and(|ext| ext == "bam") {
                let _ = fs::remove_file(p);
            }
        }
    }
}

/// Write the pieces as `tll_region{i}`; returns the lift map and a provenance list.
fn write_region(t: &Target<'_>, fai: &Path, out: &Path) -> Res<(sam::LiftMap, Vec<Value>)> {
    let mut fa =
        IndexedFasta::open(t.fasta, fai).map_err(|err| format!("{}: {err}", t.fasta.display()))?;
    let mut buf = Vec::new();
    let (mut map, mut regions) = (BTreeMap::new(), Vec::new());
    for (i, p) in t.pieces.iter().enumerate() {
        let name = format!("tll_region{i}");
        let seq = fa.fetch(&p.chrom, p.start0, p.end).map_err(|err| {
            format!(
                "{}:{}:{}-{}: {err}",
                t.fasta.display(),
                p.chrom,
                p.start0,
                p.end
            )
        })?;
        write_fasta(&mut buf, &name, &seq).map_err(|err| err.to_string())?;
        regions.push(json!({"name": name, "chrom": p.chrom, "start0": p.start0, "end": p.end}));
        map.insert(name, (p.chrom.clone(), p.start0));
    }
    fs::write(out, buf).map_err(|err| format!("{}: {err}", out.display()))?;
    Ok((map, regions))
}

/// bwa's five index files next to `prefix`; their absence is a hard error with the fix.
fn bwa_index_present(prefix: &Path, mode: AlignTo) -> Res<()> {
    let missing: Vec<String> = ["amb", "ann", "bwt", "pac", "sa"]
        .iter()
        .filter(|ext| !Path::new(&format!("{}.{ext}", prefix.display())).is_file())
        .map(|ext| format!(".{ext}"))
        .collect();
    if missing.is_empty() {
        return Ok(());
    }
    let fix = match mode {
        AlignTo::Genome => format!(
            "build it once with `bwa index {}` (tralala never indexes a whole genome)",
            prefix.display()
        ),
        AlignTo::Region => "the aligner's index steps did not build it".into(),
    };
    Err(format!(
        "no bwa index for {} (missing {}); {fix}",
        prefix.display(),
        missing.join(" ")
    ))
}

/// Genome mode target: the FASTA (bwa: index prefix) or a `.mmi` matching the preset.
fn genome_index(def: &AlignerDef, t: &Target<'_>, n_seq: usize) -> Res<PathBuf> {
    if def.index_format == IndexFormat::Bwa {
        return Ok(t.fasta.to_path_buf());
    }
    let preset = def.preset.as_deref().unwrap_or_default();
    let fasta = t.fasta.display();
    let candidates = match t.mmi {
        Some(m) => vec![m.to_path_buf()],
        None => vec![
            PathBuf::from(format!("{fasta}.{preset}.mmi")),
            PathBuf::from(format!("{fasta}.mmi")),
        ],
    };
    let mut rejected = Vec::new();
    for c in candidates {
        if t.mmi.is_none() && !c.is_file() {
            continue;
        }
        match mmi_usable(&c, preset, n_seq, t.fasta) {
            Ok(()) => return Ok(c),
            Err(why) => rejected.push(format!("{}: {why}", c.display())),
        }
    }
    let why = if rejected.is_empty() {
        "none found".into()
    } else {
        rejected.join("; ")
    };
    Err(format!(
        "no usable minimap2 index for preset {preset} ({why}); build it once with \
         `minimap2 -x {preset} -d {fasta}.{preset}.mmi {fasta}` (tralala never indexes a whole \
         genome)"
    ))
}

/// A `.mmi` is usable when its header (magic, w, k, b, `n_seq`, flag) matches the preset's k, w
/// and homopolymer compression and the FASTA's record count, and it is not older than the FASTA.
fn mmi_usable(mmi: &Path, preset: &str, n_seq: usize, fasta: &Path) -> Res<()> {
    let (k, w, hpc) = minimap2_preset(preset).ok_or(format!("unknown preset {preset}"))?;
    let mut h = [0u8; 24];
    File::open(mmi)
        .and_then(|mut f| f.read_exact(&mut h))
        .map_err(|err| err.to_string())?;
    if &h[..4] != b"MMI\x02" {
        return Err("not a minimap2 index".into());
    }
    let u = |i: usize| u32::from_le_bytes([h[i], h[i + 1], h[i + 2], h[i + 3]]);
    let (got_w, got_k, got_n, got_hpc) = (u(4), u(8), u(16), u(20) & 1 == 1);
    if (got_k, got_w, got_hpc) != (k, w, hpc) {
        return Err(format!(
            "built with k={got_k} w={got_w} hpc={got_hpc}, preset {preset} needs k={k} w={w} hpc={hpc}"
        ));
    }
    if usize::try_from(got_n).ok() != Some(n_seq) {
        return Err(format!("{got_n} sequences, the .fai has {n_seq}"));
    }
    let mtime = |p: &Path| {
        fs::metadata(p)
            .and_then(|m| m.modified())
            .map_err(|err| err.to_string())
    };
    if mtime(mmi)? < mtime(fasta)? {
        return Err("older than the FASTA".into());
    }
    Ok(())
}

#[cfg(test)]
mod tests;
