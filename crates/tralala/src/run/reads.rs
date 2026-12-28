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

use super::jobs::JobOut;
use super::libjobs::{Job, Template};
use super::{ReadsInfo, Res, conversion, ctx, simulate_jobs};
use crate::io::write_fastq_file;

pub(super) struct RunCtx<'a> {
    pub(super) cfg: &'a RunConfig,
    pub(super) run8: &'a str,
    pub(super) lib: usize,
    pub(super) adapter: &'a str,
}

pub(super) fn simulate_adapter(
    dir: &Path,
    c: &RunCtx<'_>,
    def: &AdapterDef,
    sim: &dyn ReadSimulator,
    jobs: &[Job<'_>],
) -> Res<ReadsInfo> {
    let (mut r1, mut r2, mut rows) = (Vec::new(), Vec::new(), Vec::<ManifestRow>::new());
    let (mut argv, mut version, mut paired) = (Vec::new(), String::new(), None);
    let mut post_argv = Vec::new();
    let mut conversions = Vec::new();
    if let Some(note) = short_windows(def, jobs) {
        let _ = writeln!(std::io::stderr(), "tralala: note: {}: {note}", c.adapter);
    }
    if jobs.is_empty() {
        let (is_paired, ver) = probe_empty(def, sim, c.adapter)?;
        (paired, version) = (Some(is_paired), ver);
    }
    let outs = simulate_jobs(c, def, sim, jobs);
    for (job, out) in jobs.iter().zip(outs) {
        conversions.extend(conversion(def, job).map_err(ctx(c.adapter))?);
        let (mut out, indices) = match out.map_err(ctx(c.adapter))? {
            JobOut::Haploid(r) => (r, None),
            JobOut::Templates(SimTemplates { reads, templates }) => (reads, Some(templates)),
        };
        check_paired(c, &mut paired, out.r2.is_some())?;
        argv.push(std::mem::take(&mut out.argv));
        post_argv.push(std::mem::take(&mut out.post_argv));
        version = std::mem::take(&mut out.tool_version);
        match indices {
            None => collect_reads(c, job, out, (&mut r1, &mut r2, &mut rows)),
            Some(idx) => {
                collect_templates(c, &job.templates, out, &idx, (&mut r1, &mut r2, &mut rows));
            }
        }
    }
    let hp = haplotags(c, &rows);
    let base = format!("L{}.{}", c.lib, c.adapter);
    let fastq = write_lib_reads(dir, &base, [&r1, &r2], paired == Some(true), c.cfg.run.gzip)?;
    fs::write(
        dir.join("reads").join(format!("{base}.manifest.tsv")),
        manifest_tsv(&rows),
    )
    .map_err(ctx(&base))?;
    Ok(ReadsInfo {
        file: base,
        adapter: c.adapter.to_owned(),
        determinism: adapter_determinism(def),
        tool_version: version,
        argv,
        post_argv,
        reads: rows.len(),
        conversions,
        fastq,
        alignment: None,
        hp,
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

/// Library `haplotag`: each read's `HP` (stream `haplotag/{lib}/{adapter}/{read}`, so any order gives the same tags).
fn haplotags(c: &RunCtx<'_>, rows: &[ManifestRow]) -> BTreeMap<String, u8> {
    let Some(t) = c.cfg.library[c.lib].haplotag() else {
        return BTreeMap::new();
    };
    rows.iter()
        .filter_map(|r| {
            let path = format!("haplotag/{}/{}/{}", c.lib, c.adapter, r.read_id);
            let hp = t.hp(
                &r.hap,
                r.molecule.as_deref(),
                &mut Stream::new(c.cfg.run.seed, &path),
            )?;
            Some((r.read_id.clone(), hp))
        })
        .collect()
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

type Sinks<'s> = (
    &'s mut Vec<FastqRecord>,
    &'s mut Vec<FastqRecord>,
    &'s mut Vec<ManifestRow>,
);

/// Thin one haplotype's templates (capture/GC/insert/probes, stream `thin/{lib}/{adapter}/{hap}`;
/// mates share the decision), cut adaptive-sampling rejects (stream `adaptive/{lib}/{adapter}/{hap}`), then
/// rename the kept reads `tll:{run8}:{hap}:{n}` (dense `n`) and annotate them.
#[expect(
    clippy::too_many_lines,
    reason = "thinning, adaptive cut, background slips and naming are one pass over a job's reads"
)]
fn collect_reads(c: &RunCtx<'_>, job: &Job<'_>, out: SimReads, (r1, r2, rows): Sinks<'_>) {
    let mut mates = out.r2.unwrap_or_default();
    let mut slips = background_slips(c, job);
    let thin = c.cfg.library[c.lib].thinning();
    let path = format!("thin/{}/{}/{}", c.lib, c.adapter, job.asm.name);
    let mut rng = Stream::new(c.cfg.run.seed, &path);
    let adaptive = c.cfg.library[c.lib].adaptive();
    let path = format!("adaptive/{}/{}/{}", c.lib, c.adapter, job.asm.name);
    let mut arng = Stream::new(c.cfg.run.seed, &path);
    for (i, mut rec) in out.r1.into_iter().enumerate() {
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
        slip_pair(&mut slips, &mut rec, mates.get_mut(i));
        let name = format!("tll:{}:{}:{}", c.run8, job.asm.name, rows.len() + 1);
        let mut row = annotate(&job.asm, &name, &rec.name, span, pair(&rec, mates.get(i)));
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
        rows.push(row);
        if let Some(m) = mates.get(i) {
            r2.push(FastqRecord {
                name: name.clone(),
                ..m.clone()
            });
        }
        r1.push(FastqRecord { name, ..rec });
    }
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
    (r1, r2, rows): Sinks<'_>,
) {
    let mates = out.r2.unwrap_or_default();
    for (i, (rec, &idx)) in out.r1.into_iter().zip(indices).enumerate() {
        let tpl = &templates[idx];
        let base = tpl.offset as u64 + tpl.ref_offset;
        let span = out
            .origins
            .get(i)
            .copied()
            .flatten()
            .map(|(s, e, st)| (s + base, e + base, st));
        let name = format!("tll:{}:{}:{}", c.run8, tpl.asm.name, rows.len() + 1);
        let mut row = annotate(&tpl.asm, &name, &rec.name, span, pair(&rec, mates.get(i)));
        if let Some((parent, label)) = &tpl.artefact {
            row.hap.clone_from(parent);
            row.molecule = Some(label.clone());
        }
        rows.push(row);
        if let Some(m) = mates.get(i) {
            r2.push(FastqRecord {
                name: name.clone(),
                ..m.clone()
            });
        }
        r1.push(FastqRecord { name, ..rec });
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

/// Writes `name`, or `name.gz` when `gz`.
/// Write R1 (and R2 when paired); returns the file names as written, for the aligner.
fn write_lib_reads(
    dir: &Path,
    base: &str,
    reads: [&[FastqRecord]; 2],
    paired: bool,
    gz: bool,
) -> Res<Vec<String>> {
    let ext = if gz { "fastq.gz" } else { "fastq" };
    let mut names = Vec::new();
    for (mate, recs) in ["R1", "R2"].iter().zip(reads).take(1 + usize::from(paired)) {
        write_reads(dir, &format!("{base}.{mate}.fastq"), recs, gz)?;
        names.push(format!("{base}.{mate}.{ext}"));
    }
    Ok(names)
}

fn write_reads(dir: &Path, name: &str, recs: &[FastqRecord], gz: bool) -> Res<()> {
    let file_name = if gz {
        format!("{name}.gz")
    } else {
        name.to_owned()
    };
    write_fastq_file(&dir.join("reads").join(&file_name), recs, gz).map_err(ctx(&file_name))
}
