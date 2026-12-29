//! Running one adapter over a library's jobs: rename, annotate and write the reads.

use std::collections::BTreeMap;
use std::fs;
use std::io::Write as _;
use std::path::Path;

use tralala_core::adapter::{
    AdapterDef, AdapterKind, Determinism, FastqRecord, HaploidJob, Quantity, ReadSimulator,
    SimReads, SimTemplates, SlipModel, slip_model, slip_read,
};
use tralala_core::config::RunConfig;
use tralala_core::rng::Stream;
use tralala_core::truth::{ManifestRow, annotate, manifest_tsv};

#[path = "stream.rs"]
mod stream;

use super::jobs::JobOut;
use super::libjobs::{Job, Template};
use super::meth;
use super::{ReadsInfo, Res, conversion, ctx, simulate_jobs};
use crate::io::write_fastq_file;
use stream::ReadStream;

pub(super) struct RunCtx<'a> {
    pub(super) cfg: &'a RunConfig,
    pub(super) run8: &'a str,
    pub(super) lib: usize,
    pub(super) adapter: &'a str,
}

pub(super) fn simulate_adapter(
    dir: &Path,
    c: &RunCtx<'_>,
    (def, sim): (&AdapterDef, &dyn ReadSimulator),
    jobs: &[Job<'_>],
    meth: &BTreeMap<String, f64>,
) -> Res<ReadsInfo> {
    let base = format!("L{}.{}", c.lib, c.adapter);
    if let Some(note) = short_windows(def, jobs) {
        let _ = writeln!(std::io::stderr(), "tralala: note: {}: {note}", c.adapter);
    }
    if jobs.is_empty() {
        return empty_reads_info(dir, c, def, sim, &base);
    }
    let (mut argv, mut version, mut paired) = (Vec::new(), String::new(), None);
    let (mut post_argv, mut conversions) = (Vec::new(), Vec::new());
    let mut state = StreamState::new(meth);
    let chunk_size = (c.cfg.run.threads.max(1) as usize).saturating_mul(2);
    for chunk in jobs.chunks(chunk_size) {
        let outs = simulate_jobs(c, def, sim, chunk);
        for (job, out) in chunk.iter().zip(outs) {
            conversions.extend(conversion(def, job).map_err(ctx(c.adapter))?);
            let (mut out, indices) = match out.map_err(ctx(c.adapter))? {
                JobOut::Haploid(r) => (r, None),
                JobOut::Templates(SimTemplates { reads, templates }) => (reads, Some(templates)),
            };
            let has_r2 = out.r2.is_some();
            check_paired(c, &mut paired, has_r2)?;
            if state.sink.is_none() {
                state.sink = Some(ReadStream::open(dir, &base, has_r2, c.cfg.run.gzip)?);
            }
            argv.push(std::mem::take(&mut out.argv));
            post_argv.push(std::mem::take(&mut out.post_argv));
            version = std::mem::take(&mut out.tool_version);
            match indices {
                None => collect_reads(c, job, out, &mut state)?,
                Some(idx) => collect_templates(c, &job.templates, out, &idx, &mut state)?,
            }
        }
    }
    let fastq = match state.sink {
        Some(s) => s.finish()?,
        None => return Err(format!("{}: no jobs produced output", c.adapter)),
    };
    Ok(ReadsInfo {
        file: base,
        adapter: c.adapter.to_owned(),
        determinism: adapter_determinism(def),
        tool_version: version,
        argv,
        post_argv,
        reads: state.next_id,
        conversions,
        fastq,
        alignment: None,
        hp: state.hp,
    })
}

fn empty_reads_info(
    dir: &Path,
    c: &RunCtx<'_>,
    def: &AdapterDef,
    sim: &dyn ReadSimulator,
    base: &str,
) -> Res<ReadsInfo> {
    let (is_paired, version) = probe_empty(def, sim, c.adapter)?;
    let fastq = write_empty_outputs(dir, base, is_paired, c.cfg.run.gzip)?;
    Ok(ReadsInfo {
        file: base.to_owned(),
        adapter: c.adapter.to_owned(),
        determinism: adapter_determinism(def),
        tool_version: version,
        argv: Vec::new(),
        post_argv: Vec::new(),
        reads: 0,
        conversions: Vec::new(),
        fastq,
        alignment: None,
        hp: BTreeMap::new(),
    })
}

fn check_paired(c: &RunCtx<'_>, paired: &mut Option<bool>, has_r2: bool) -> Res<()> {
    if *paired.get_or_insert(has_r2) != has_r2 {
        return Err(format!(
            "{}: mixed single- and paired-end output",
            c.adapter
        ));
    }
    if has_r2 && c.cfg.library[c.lib].adaptive().is_some() {
        return Err(format!(
            "{}: adaptive sampling needs single-end reads (ONT), got paired-end",
            c.adapter
        ));
    }
    Ok(())
}

/// Determine `(paired, tool_version)` when a library has 0 jobs (e.g. `copies = 0` or chrY in XX).
fn probe_empty(def: &AdapterDef, sim: &dyn ReadSimulator, adapter: &str) -> Res<(bool, String)> {
    let q = if def.kind == AdapterKind::Native || def.quantity.iter().any(|x| x == "reads") {
        Quantity::Reads(0)
    } else {
        Quantity::Coverage(0.0)
    };
    let out = sim
        .simulate(&HaploidJob {
            record: "empty",
            sequence: b"A",
            quantity: q,
            seed: 0,
            threads: 1,
        })
        .map_err(ctx(adapter))?;
    Ok((out.r2.is_some(), out.tool_version))
}

/// Record one read's `HP` tag (stream `haplotag/{lib}/{adapter}/{read}`, order-independent).
fn record_haplotag(c: &RunCtx<'_>, r: &ManifestRow, hp: &mut BTreeMap<String, u8>) {
    let Some(t) = c.cfg.library[c.lib].haplotag() else {
        return;
    };
    let path = format!("haplotag/{}/{}/{}", c.lib, c.adapter, r.read_id);
    if let Some(tag) = t.hp(
        &r.hap,
        r.molecule.as_deref(),
        &mut Stream::new(c.cfg.run.seed, &path),
    ) {
        hp.insert(r.read_id.clone(), tag);
    }
}

/// Native single-end reads (`read_len_sd`, no `fragment_mean`) on haplotype windows shorter than `read_len` are cut to
/// the window, every read starting and ending at its edges: the windows, the shortest and the fix, else `None`.
fn short_windows(def: &AdapterDef, jobs: &[Job<'_>]) -> Option<String> {
    let p = |k: &str| def.params.get(k).and_then(|v| v.parse::<u64>().ok());
    if def.kind != AdapterKind::Native
        || p("read_len_sd").unwrap_or(0) == 0
        || def.params.contains_key("fragment_mean")
    {
        return None;
    }
    let rl = p("read_len")?;
    let short: Vec<_> = jobs
        .iter()
        .filter(|j| j.templates.is_empty() && (j.len as u64) < rl)
        .collect();
    let min = short.iter().min_by_key(|j| j.len)?;
    Some(format!(
        "{} of {} haplotype windows are shorter than read_len {rl} (shortest {} at {} bp): reads there are cut to the \
         window and all start and end at its edges; set flank_bp (or pad background intervals) past the read length",
        short.len(),
        jobs.len(),
        min.asm.name,
        min.len
    ))
}

fn adapter_determinism(def: &AdapterDef) -> Determinism {
    match def.kind {
        AdapterKind::Native => Determinism::Exact,
        AdapterKind::Command => def
            .seed
            .as_ref()
            .map_or(Determinism::None, |s| s.determinism),
    }
}

struct StreamState<'a> {
    sink: Option<ReadStream>,
    next_id: usize,
    hp: BTreeMap<String, u8>,
    meth: &'a BTreeMap<String, f64>,
}

impl<'a> StreamState<'a> {
    const fn new(meth: &'a BTreeMap<String, f64>) -> Self {
        Self {
            sink: None,
            next_id: 0,
            hp: BTreeMap::new(),
            meth,
        }
    }

    fn emit(
        &mut self,
        c: &RunCtx<'_>,
        r1: &FastqRecord,
        r2: Option<&FastqRecord>,
        row: &ManifestRow,
    ) -> Res<()> {
        record_haplotag(c, row, &mut self.hp);
        let Some(sink) = self.sink.as_mut() else {
            return Err(format!("{}: output stream not opened", c.adapter));
        };
        sink.push(&row.read_id, r1, r2, row)
    }
}

/// Thin one haplotype's templates (capture/GC/insert/probes, stream `thin/{lib}/{adapter}/{hap}`;
/// mates share the decision), cut adaptive-sampling rejects (stream `adaptive/{lib}/{adapter}/{hap}`), then
/// rename the kept reads `tll:{run8}:{hap}:{n}` (dense `n`), annotate and stream them out.
#[expect(
    clippy::too_many_lines,
    reason = "thinning, adaptive cut, background slips and naming are one pass over a job's reads"
)]
fn collect_reads(
    c: &RunCtx<'_>,
    job: &Job<'_>,
    out: SimReads,
    st: &mut StreamState<'_>,
) -> Res<()> {
    let mut mates = out.r2.unwrap_or_default().into_iter();
    let mut slips = background_slips(c, job);
    let thin = c.cfg.library[c.lib].thinning();
    let path = format!("thin/{}/{}/{}", c.lib, c.adapter, job.asm.name);
    let mut rng = Stream::new(c.cfg.run.seed, &path);
    let adaptive = c.cfg.library[c.lib].adaptive();
    let path = format!("adaptive/{}/{}/{}", c.lib, c.adapter, job.asm.name);
    let mut arng = Stream::new(c.cfg.run.seed, &path);
    for (i, mut rec) in out.r1.into_iter().enumerate() {
        let mut mate = mates.next();
        let base = job.offset as u64;
        let mut span = out
            .origins
            .get(i)
            .copied()
            .flatten()
            .map(|(s, e, st)| (s + base, e + base, st));
        if thin.is_some_and(|t| {
            !t.keep(
                &job.asm,
                (&job.probes, job.target),
                span.map(|(s, e, _)| (s, e)),
                &mut rng,
            )
        }) {
            continue;
        }
        let mut rejected = false;
        if let Some(a) = adaptive {
            let n = rec.seq.len();
            let target = if a.unplaceable(&rec.seq) {
                None
            } else {
                job.target
            };
            let Some(k) = a.keep_len(target, span, n, &mut arng) else {
                continue;
            };
            if k < n {
                (rejected, span) = (true, span.map(|o| eject(o, k as u64)));
                rec.seq.truncate(k);
                rec.qual.truncate(k);
            }
        }
        slip_pair(&mut slips, &mut rec, mate.as_mut());
        st.next_id += 1;
        let name = format!("tll:{}:{}:{}", c.run8, job.asm.name, st.next_id);
        let mut row = annotate(&job.asm, &name, &rec.name, span, pair(&rec, mate.as_ref()));
        if let Some((parent, label)) = &job.artefact {
            row.hap.clone_from(parent);
            row.molecule = Some(if rejected {
                format!("{label}+adaptive_reject")
            } else {
                label.clone()
            });
        } else if rejected {
            row.molecule = Some("adaptive_reject".into());
        }
        stamp_meth(
            c,
            st.meth,
            (&job.asm, &row.hap, &name, span),
            (&mut rec, mate.as_mut()),
        );
        st.emit(c, &rec, mate.as_ref(), &row)?;
    }
    Ok(())
}

/// Background / paralog haplotypes (WGS jobs without a locus target or artefact) under library `background_slips`
/// (validated with the config): the model and its stream `bgslip/{lib}/{adapter}/{hap}`.
fn background_slips(c: &RunCtx<'_>, job: &Job<'_>) -> Option<(SlipModel, Stream)> {
    let m = (job.target.is_none() && job.artefact.is_none())
        .then(|| c.cfg.library[c.lib].background_slips())
        .flatten()
        .and_then(|b| slip_model(b).ok())?;
    let path = format!("bgslip/{}/{}/{}", c.lib, c.adapter, job.asm.name);
    Some((m, Stream::new(c.cfg.run.seed, &path)))
}

/// Whole-unit slips on a kept read and its mate (bases and qualities together); `None`: no slips, no draws.
fn slip_pair(
    slips: &mut Option<(SlipModel, Stream)>,
    rec: &mut FastqRecord,
    mate: Option<&mut FastqRecord>,
) {
    let Some((m, rng)) = slips.as_mut() else {
        return;
    };
    (rec.seq, rec.qual) = slip_read(&rec.seq, &rec.qual, m, rng);
    if let Some(mate) = mate {
        (mate.seq, mate.qual) = slip_read(&mate.seq, &mate.qual, m, rng);
    }
}

fn collect_templates(
    c: &RunCtx<'_>,
    templates: &[Template<'_>],
    out: SimReads,
    indices: &[usize],
    st: &mut StreamState<'_>,
) -> Res<()> {
    let mut mates = out.r2.unwrap_or_default().into_iter();
    for (i, (mut rec, &idx)) in out.r1.into_iter().zip(indices).enumerate() {
        let mut mate = mates.next();
        let tpl = &templates[idx];
        let base = tpl.offset as u64 + tpl.ref_offset;
        let span = out
            .origins
            .get(i)
            .copied()
            .flatten()
            .map(|(s, e, st)| (s + base, e + base, st));
        st.next_id += 1;
        let name = format!("tll:{}:{}:{}", c.run8, tpl.asm.name, st.next_id);
        let mut row = annotate(&tpl.asm, &name, &rec.name, span, pair(&rec, mate.as_ref()));
        if let Some((parent, label)) = &tpl.artefact {
            row.hap.clone_from(parent);
            row.molecule = Some(label.clone());
        }
        stamp_meth(
            c,
            st.meth,
            (&tpl.asm, &row.hap, &name, span),
            (&mut rec, mate.as_mut()),
        );
        st.emit(c, &rec, mate.as_ref(), &row)?;
    }
    Ok(())
}

/// Stamp post-error `CpG` `MM`/`ML`/`MN` tags when `hap` carries a configured methylation level.
fn stamp_meth(
    c: &RunCtx<'_>,
    meth: &BTreeMap<String, f64>,
    (asm, hap, read_id, span): (
        &tralala_core::allele::Assembled,
        &str,
        &str,
        Option<(u64, u64, char)>,
    ),
    reads: (&mut FastqRecord, Option<&mut FastqRecord>),
) {
    if let Some(&locus_p) = meth.get(hap) {
        let key = (c.cfg.run.seed, c.lib, c.adapter, read_id);
        meth::stamp_pair(key, asm, locus_p, span, reads);
    }
}

/// R1 and R2 lengths of a pair, for `annotate`'s sequenced intervals.
fn pair(r1: &FastqRecord, r2: Option<&FastqRecord>) -> Option<(u64, u64)> {
    r2.map(|m| (r1.seq.len() as u64, m.seq.len() as u64))
}

/// The origin of a read cut to its first `k` bases: they come from the start of `[s, e)` on the
/// `+` strand, from its end on `-`.
fn eject((s, e, strand): (u64, u64, char), k: u64) -> (u64, u64, char) {
    if strand == '-' {
        (e.saturating_sub(k).max(s), e, strand)
    } else {
        (s, s.saturating_add(k).min(e), strand)
    }
}

/// Write empty R1 (and R2 when paired) and header-only `manifest.tsv` for a 0-job library.
fn write_empty_outputs(dir: &Path, base: &str, paired: bool, gz: bool) -> Res<Vec<String>> {
    let ext = if gz { "fastq.gz" } else { "fastq" };
    let reads_dir = dir.join("reads");
    let mut names = Vec::new();
    for mate in ["R1", "R2"].iter().take(1 + usize::from(paired)) {
        let file_name = format!("{base}.{mate}.{ext}");
        write_fastq_file(&reads_dir.join(&file_name), &[], gz).map_err(ctx(&file_name))?;
        names.push(file_name);
    }
    fs::write(
        reads_dir.join(format!("{base}.manifest.tsv")),
        manifest_tsv(&[]),
    )
    .map_err(ctx(base))?;
    Ok(names)
}
