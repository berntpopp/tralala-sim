//! `tralala simulate`: run config → haplotypes → reads → truth → provenance.
//!
//! The only module that combines file I/O, processes and the pure core. Output bytes depend on
//! the config, packs, adapters and reference only; never on the clock or thread count.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};

use serde_json::{Value, json};
use tralala_core::adapter::{
    AdapterDef, AdapterKind, Determinism, NativeBasic, Quantity, ReadSimulator,
};
use tralala_core::allele::{Assembled, RefSlices, assemble};
use tralala_core::config::{LocusSpec, Reference, RunConfig};
use tralala_core::fingerprint::{fingerprint, sha256_hex};
use tralala_core::pack::Pack;
use tralala_core::rng::derive_seed;
use tralala_core::sample::{
    Haplotype, copy_number, locus_copies, paralog_scale, resolve, wildtype_twin,
};
use tralala_core::snp::{Snp, SnpSpec};
use tralala_core::sweep::Child;

use crate::align::{self, Piece};
use crate::external::{CommandAdapter, tool_quantity};
use crate::io::{IndexedFasta, write_fasta};

mod bgtruth;
mod fingerprint;
mod jobs;
mod libjobs;
mod meth;
mod offtarget;
mod pedigree;
mod probes;
mod reads;
mod snps;
mod sweep;
mod truth;
use fingerprint::run_fingerprint;
use jobs::simulate_jobs;
use libjobs::{Job, library_jobs};
use reads::{RunCtx, simulate_adapter};
use truth::truth_json;

/// Bin-level errors are messages with their context already attached.
pub(crate) type Res<T> = Result<T, String>;

fn ctx<E: std::fmt::Display>(what: impl std::fmt::Display) -> impl FnOnce(E) -> String {
    move |e| format!("{what}: {e}")
}

/// One locus after resolution and assembly.
#[derive(Clone)]
struct Locus {
    pack: Pack,
    build: String,
    flank5: Vec<u8>,
    flank3: Vec<u8>,
    /// Reference contig (after `chrom_alias`), its length, and `[start0 - 1, end)`.
    chrom: String,
    chrom_len: u64,
    ref_padded: Vec<u8>,
    copies: u32,
    /// Paralog background coverage factor (`paralog_copies`; 1 when unset).
    paralog_scale: f64,
    haps: Vec<Haplotype>,
    asm: Vec<Assembled>,
    /// SNPs applied to each `asm` entry (same order).
    snps: Vec<Vec<Snp>>,
    /// The locus ± `align_pad_bp` on the reference, aligned against in region mode.
    piece: Piece,
    /// Paralog background haplotypes; loaded only when some library sets `paralogs = true`.
    paralogs: Vec<(String, Assembled)>,
}

/// Options from the command line.
#[derive(Debug)]
pub(crate) struct Opts {
    pub(crate) config: PathBuf,
    pub(crate) adapters: PathBuf,
    pub(crate) force: bool,
}

/// Run a simulation (or a sweep of them); returns the output directory and any pack warnings.
pub(crate) fn simulate(opts: &Opts) -> Res<(PathBuf, Vec<String>)> {
    let text = fs::read_to_string(&opts.config).map_err(ctx(opts.config.display()))?;
    let cfg = RunConfig::from_toml(&text).map_err(ctx(opts.config.display()))?;
    let kids = tralala_core::sweep::expand(&cfg).map_err(ctx(opts.config.display()))?;
    check_haplotypes(&cfg, &kids)?;
    if cfg.pedigree.is_some() {
        return pedigree::run(&cfg, opts);
    }
    if kids.is_empty() {
        return simulate_one(&cfg, opts).map(|(out, warnings, _)| (out, warnings));
    }
    sweep::run(&cfg, &kids, opts)
}

/// Resolve the haplotypes of the run (or of every sweep child) against their packs, so a bad
/// sweep point fails before any child runs, and `validate` catches it. Same seeds as the run;
/// packs only, no reference.
pub(crate) fn check_haplotypes(cfg: &RunConfig, kids: &[Child]) -> Res<()> {
    if cfg.pedigree.is_some() {
        return pedigree::check_haplotypes(cfg);
    }
    let runs: Vec<(String, &RunConfig)> = if kids.is_empty() {
        vec![(String::new(), cfg)]
    } else {
        kids.iter()
            .map(|k| (format!("sweep-{:04}: ", k.index), &k.config))
            .collect()
    };
    let mut cache: BTreeMap<&str, Pack> = BTreeMap::new();
    for (name, c) in runs {
        let mut ids = BTreeSet::new();
        for spec in &c.locus {
            if !cache.contains_key(spec.pack.as_str()) {
                let text = fs::read_to_string(&spec.pack).map_err(ctx(&spec.pack))?;
                let (pack, _) = Pack::from_json(&text).map_err(ctx(&spec.pack))?;
                cache.insert(spec.pack.as_str(), pack);
            }
            let pack = &cache[spec.pack.as_str()];
            if !ids.insert(pack.id.clone()) {
                return Err(format!("{name}duplicate locus pack id {:?}", pack.id));
            }
            let at = || ctx(format!("{name}{}", pack.id));
            let seed = locus_seed(c, &pack.id);
            resolve(pack, &c.sample, &spec.haplotype, seed).map_err(at())?;
            let default = copy_number(pack, &c.sample).map_err(at())?;
            locus_copies(pack, default, spec).map_err(at())?;
            paralog_scale(pack, default, spec).map_err(at())?;
        }
    }
    Ok(())
}

/// One run; returns its output directory, pack warnings and fingerprint.
fn simulate_one(cfg: &RunConfig, opts: &Opts) -> Res<(PathBuf, Vec<String>, String)> {
    let out = PathBuf::from(&cfg.run.out_dir);
    prepare_out_dir(&out, opts.force)?;

    let mut warnings = Vec::new();
    let mut loci = Vec::new();
    let mut inputs = BTreeMap::new();
    let mut fasta_handle: Option<IndexedFasta> = None;
    let snp_specs = snps::read_file(cfg, &mut inputs)?;
    for (i, spec) in cfg.locus.iter().enumerate() {
        let (locus, locus_inputs, warn) = load_locus(cfg, i, &snp_specs, &mut fasta_handle)?;
        inputs.extend(locus_inputs);
        warnings.extend(warn.into_iter().map(|w| format!("{}: {w}", spec.pack)));
        loci.push(locus);
    }
    snps::check_names(
        &snp_specs,
        loci.iter()
            .flat_map(|l| l.haps.iter().map(|h| h.name.as_str())),
    )?;
    let fp = simulate_loaded(cfg, loci, inputs, opts)?;
    Ok((out, warnings, fp))
}

fn simulate_loaded(
    cfg: &RunConfig,
    loci: Vec<Locus>,
    mut inputs: BTreeMap<String, Value>,
    opts: &Opts,
) -> Res<String> {
    let out = PathBuf::from(&cfg.run.out_dir);
    // Tools run inside their job directory, so every path handed to them must be absolute.
    let abs = |p: &Path| fs::canonicalize(p).map_err(ctx(p.display()));
    let work_root = abs(&out)?.join("work");
    let sims = load_adapters(cfg, &abs(&opts.adapters)?, &work_root)?;
    libjobs::check_libraries(cfg, &loci, &sims)?;
    let beds = probes::load(cfg, &loci, &mut inputs)?;
    for (id, (def, _)) in &sims {
        if def.kind != AdapterKind::Command {
            continue;
        }
        for (k, v) in &def.params {
            if v.contains(['/', '\\']) && Path::new(v).is_file() {
                let bytes = fs::read(v).map_err(ctx(v))?;
                inputs.insert(
                    format!("adapter/{id}/{k}"),
                    Value::String(sha256_hex(&bytes)),
                );
            }
        }
    }
    let stage = align::stage(cfg, &abs(&opts.adapters)?)?;
    let fp = run_fingerprint(cfg, &loci, &sims, &inputs)?;
    // Alignment post-processes the reads, so it stays out of the fingerprint (and the read names);
    // provenance records each aligner definition's hash with the other inputs instead.
    for (id, d) in stage.iter().flat_map(|s| &s.defs) {
        let v = serde_json::to_value(d).map_err(ctx(id))?;
        inputs.insert(format!("aligner/{id}"), Value::String(fingerprint(&v)));
    }
    let align_work = work_root.join("align");
    // The twin reuses haplotype names, so its command adapters get their own job directories.
    let twin_sims = (cfg.emit.wildtype_twin)
        .then(|| load_adapters(cfg, &abs(&opts.adapters)?, &work_root.join("wildtype")))
        .transpose()?;
    let mut runs = vec![(out.clone(), loci, align_work.clone(), &sims)];
    if let Some(ts) = &twin_sims {
        let twin = runs[0].1.iter().map(twin_locus).collect::<Res<Vec<_>>>()?;
        runs.push((out.join("wildtype"), twin, align_work.join("wildtype"), ts));
    }
    for (dir, loci, work, sims) in &runs {
        let align = stage.as_ref().map(|s| (s, work.as_path()));
        let reads = write_run(dir, cfg, loci, sims, &fp, align, &beds)?;
        write_provenance(dir, cfg, &fp, &inputs, &reads)?;
    }
    Ok(fp)
}

fn prepare_out_dir(out: &Path, force: bool) -> Res<()> {
    let non_empty = fs::read_dir(out).is_ok_and(|mut d| d.next().is_some());
    if non_empty && !force {
        return Err(format!(
            "{}: output directory is not empty (use --force)",
            out.display()
        ));
    }
    // `work/` holds simulator scratch that tralala itself created; clear it on --force so
    // command adapters get the empty job directories they require. Nothing else is deleted.
    let work = out.join("work");
    if force && work.is_dir() {
        fs::remove_dir_all(&work).map_err(ctx(work.display()))?;
    }
    fs::create_dir_all(out.join("reads")).map_err(ctx(out.display()))
}

/// The reference contig name for a pack chrom (after `chrom_alias`) and its `.fai` length.
fn contig(reference: &Reference, fa: &IndexedFasta, chrom: &str) -> Res<(String, u64)> {
    let chrom = reference
        .chrom_alias
        .get(chrom)
        .map_or(chrom, String::as_str);
    let len = fa
        .len(chrom)
        .ok_or_else(|| format!("{}.fai: no chrom {chrom:?}", reference.fasta))?;
    Ok((chrom.to_string(), len))
}

/// A loaded locus, its fingerprint inputs (region hash, paralogs) and the pack warnings.
type Loaded = (Locus, libjobs::Inputs, Vec<String>);

/// Each locus gets its own master seed so two loci never share a stream (shared with the
/// up-front check, whose resolve must draw exactly what the run draws).
fn locus_seed(cfg: &RunConfig, pack_id: &str) -> u64 {
    derive_seed(cfg.run.seed, &format!("locus/{pack_id}"))
}

/// Haplotypes and copy count of one locus; a `copies` override (deletion carrier) drops the removed
/// copies, so they get no reads and no truth.
fn locus_haps(
    pack: &Pack,
    cfg: &RunConfig,
    spec: &LocusSpec,
    master: u64,
) -> tralala_core::Result<(Vec<Haplotype>, u32, f64)> {
    let default = copy_number(pack, &cfg.sample)?;
    let copies = locus_copies(pack, default, spec)?;
    let haps = resolve(pack, &cfg.sample, &spec.haplotype, master)?;
    Ok((
        haps.into_iter().filter(|h| h.copy <= copies).collect(),
        copies,
        paralog_scale(pack, default, spec)?,
    ))
}

fn open_ref<'a>(
    reference: &Reference,
    slot: &'a mut Option<IndexedFasta>,
) -> Res<&'a mut IndexedFasta> {
    if slot.is_none() {
        let fasta = Path::new(&reference.fasta);
        let fai = PathBuf::from(format!("{}.fai", reference.fasta));
        *slot = Some(IndexedFasta::open(fasta, &fai).map_err(ctx(&reference.fasta))?);
    }
    slot.as_mut().ok_or_else(|| "unreachable".into())
}

fn load_locus(
    cfg: &RunConfig,
    i: usize,
    snp_specs: &[SnpSpec],
    fasta_slot: &mut Option<IndexedFasta>,
) -> Res<Loaded> {
    let spec = &cfg.locus[i];
    let text = fs::read_to_string(&spec.pack).map_err(ctx(&spec.pack))?;
    let (pack, report) = Pack::from_json(&text).map_err(ctx(&spec.pack))?;
    let build_name = &cfg.sample.build;
    let build = pack.builds.get(build_name).ok_or_else(|| {
        format!(
            "{}: pack {} has no build {build_name:?}",
            spec.pack, pack.id
        )
    })?;
    let reference = cfg.reference.get(build_name).ok_or_else(|| {
        format!("config: sample.build {build_name:?} has no [reference.{build_name}] table")
    })?;
    let fa = open_ref(reference, fasta_slot)?;
    let (chrom, chrom_len) = contig(reference, fa, &build.chrom)?;
    let flank = spec.flank_bp.or(pack.flank_bp).unwrap_or(0);
    let f5_start = build.start0.saturating_sub(flank);
    let f3_end = build.end.saturating_add(flank).min(chrom_len);
    let mut get = |a: u64, b: u64| -> Res<Vec<u8>> {
        if a == b {
            return Ok(Vec::new());
        }
        fa.fetch(&chrom, a, b)
            .map_err(ctx(format!("{}:{chrom}:{a}-{b}", reference.fasta)))
    };
    let (flank5, flank3) = (get(f5_start, build.start0)?, get(build.end, f3_end)?);
    let pad = align::pad(reference, flank).map_err(ctx(format!("config: {}", pack.id)))?;
    let piece = Piece::around(&chrom, build.start0, build.end, pad, chrom_len);
    let no_pad = || format!("{}: locus at position 0 has no VCF padding base", pack.id);
    let ref_padded = get(build.start0.checked_sub(1).ok_or_else(no_pad)?, build.end)?;
    let region = [flank5.as_slice(), &ref_padded[1..], &flank3].concat();

    let master = locus_seed(cfg, &pack.id);
    let (haps, copies, ps) = locus_haps(&pack, cfg, spec, master).map_err(ctx(&pack.id))?;
    let refs = RefSlices {
        flank5: &flank5,
        body: &ref_padded[1..],
        flank3: &flank3,
    };
    let mut asm = assemble_all(&pack, &haps, build_name, &refs)?;
    let snps = snps::place(cfg, master, &mut asm, snp_specs).map_err(ctx(&pack.id))?;
    let (paralogs, mut inputs) = libjobs::load_paralogs(cfg, &pack, reference, fa, flank)?;
    inputs.push((format!("region/{}", pack.id), json!(sha256_hex(&region))));
    let locus = Locus {
        pack,
        build: build_name.clone(),
        flank5,
        flank3,
        chrom,
        chrom_len,
        ref_padded,
        copies,
        paralog_scale: ps,
        haps,
        asm,
        snps,
        piece,
        paralogs,
    };
    Ok((locus, inputs, report.warnings))
}

fn assemble_all(
    p: &Pack,
    haps: &[Haplotype],
    b: &str,
    refs: &RefSlices<'_>,
) -> Res<Vec<Assembled>> {
    let asm = haps.iter().map(|h| assemble(p, h, b, refs));
    asm.collect::<Result<_, _>>().map_err(ctx(&p.id))
}

fn twin_locus(l: &Locus) -> Res<Locus> {
    let haps = wildtype_twin(&l.pack, &l.haps);
    let refs = RefSlices {
        flank5: &l.flank5,
        body: &l.ref_padded[1..],
        flank3: &l.flank3,
    };
    let mut asm = assemble_all(&l.pack, &haps, &l.build, &refs)?;
    for (a, s) in asm.iter_mut().zip(&l.snps) {
        tralala_core::snp::apply(a, s).map_err(ctx(format!("wildtype twin {}", a.name)))?;
    }
    Ok(Locus {
        haps,
        asm,
        pack: l.pack.clone(),
        build: l.build.clone(),
        flank5: l.flank5.clone(),
        flank3: l.flank3.clone(),
        chrom: l.chrom.clone(),
        chrom_len: l.chrom_len,
        ref_padded: l.ref_padded.clone(),
        copies: l.copies,
        paralog_scale: l.paralog_scale,
        snps: l.snps.clone(),
        piece: l.piece.clone(),
        paralogs: l.paralogs.clone(),
    })
}

type Sims = BTreeMap<String, (AdapterDef, Box<dyn ReadSimulator>)>;

/// Adapters for one run; command adapters get job directories under `work/{id}/`.
fn load_adapters(cfg: &RunConfig, dir: &Path, work: &Path) -> Res<Sims> {
    let mut sims = Sims::new();
    for lib in &cfg.library {
        for id in lib.adapters().0 {
            if sims.contains_key(id) {
                continue;
            }
            let path = dir.join(format!("{id}.toml"));
            let text = fs::read_to_string(&path).map_err(ctx(path.display()))?;
            let def = AdapterDef::from_toml(&text).map_err(ctx(path.display()))?;
            if &def.id != id {
                return Err(format!(
                    "{}: id {:?} does not match file name",
                    path.display(),
                    def.id
                ));
            }
            let sim: Box<dyn ReadSimulator> = match def.kind {
                AdapterKind::Native => Box::new(NativeBasic::from_def(&def).map_err(ctx(id))?),
                AdapterKind::Command => Box::new(
                    CommandAdapter::new(def.clone(), dir, &work.join(id)).map_err(ctx(id))?,
                ),
            };
            sims.insert(id.clone(), (def, sim));
        }
    }
    Ok(sims)
}

/// Per (library, adapter): what was run, for provenance.
struct ReadsInfo {
    file: String,
    adapter: String,
    determinism: Determinism,
    tool_version: String,
    argv: Vec<Vec<String>>,
    /// Per haplotype, the adapter's `post` commands as run.
    post_argv: Vec<Vec<Vec<String>>>,
    reads: usize,
    /// Jobs whose quantity was converted to the one the tool accepts.
    conversions: Vec<Value>,
    /// FASTQ file names written to `reads/`: R1, then R2 when paired.
    fastq: Vec<String>,
    alignment: Option<align::Info>,
    /// Read name -> `HP:i` for the aligner (library `haplotag`); untagged reads are absent.
    hp: BTreeMap<String, u8>,
}

/// Provenance record of a command job whose quantity the tool does not accept natively.
fn conversion(def: &AdapterDef, job: &Job<'_>) -> Result<Option<Value>, String> {
    let q = |q: Quantity| match q {
        Quantity::Coverage(c) => json!({ "coverage": c }),
        Quantity::Reads(n) => json!({ "reads": n }),
    };
    if def.kind != AdapterKind::Command || !job.templates.is_empty() {
        return Ok(None);
    }
    let (passed, bases) = tool_quantity(def, job.quantity, job.len)?;
    Ok(bases.map(|b| {
        json!({
            "haplotype": job.asm.name, "requested": q(job.quantity), "passed": q(passed),
            "bases_per_read": b,
        })
    }))
}

fn write_haplotypes_and_truth(dir: &Path, cfg: &RunConfig, loci: &[Locus], fp: &str) -> Res<()> {
    fs::create_dir_all(dir.join("reads")).map_err(ctx(dir.display()))?;
    let mut fa = Vec::new();
    for a in loci.iter().flat_map(|l| &l.asm) {
        write_fasta(&mut fa, &a.name, &a.sequence).map_err(ctx("haplotypes.fa"))?;
    }
    fs::write(dir.join("haplotypes.fa"), fa).map_err(ctx(dir.display()))?;
    let truth: Vec<Value> = loci
        .iter()
        .flat_map(|l| {
            l.haps
                .iter()
                .zip(&l.asm)
                .zip(&l.snps)
                .map(|((h, a), s)| truth_json(l, h, a, s))
        })
        .collect();
    write_json(&dir.join("truth.json"), &Value::Array(truth))?;
    truth::write_caller_truth(dir, cfg, loci, fp)
}

#[expect(
    clippy::too_many_arguments,
    reason = "one past the limit; a struct would only rename the arguments"
)]
fn write_run(
    dir: &Path,
    cfg: &RunConfig,
    loci: &[Locus],
    sims: &Sims,
    fp: &str,
    align: Option<(&align::Stage, &Path)>,
    beds: &probes::Beds,
) -> Res<Vec<ReadsInfo>> {
    write_haplotypes_and_truth(dir, cfg, loci, fp)?;
    let meth_by_hap = meth_map(loci);
    let run8 = fp
        .trim_start_matches("sha256:")
        .get(..8)
        .unwrap_or("00000000");
    let mut infos = Vec::new();
    for (li, lib) in cfg.library.iter().enumerate() {
        let jobs = library_jobs(lib, li, cfg.run.seed, loci, beds)?;
        let tag = if cfg.library.len() > 1 {
            format!("{run8}.L{li}")
        } else {
            run8.to_owned()
        };
        for id in lib.adapters().0 {
            let (def, sim) = &sims[id];
            let ctx_info = RunCtx {
                cfg,
                run8: &tag,
                lib: li,
                adapter: id,
            };
            let mut info =
                simulate_adapter(dir, &ctx_info, (def, sim.as_ref()), &jobs, &meth_by_hap)?;
            if let Some((stage, work)) = align
                && let Some(aligner) = lib.adapters().1.get(id)
            {
                let set = align::ReadSet {
                    dir,
                    base: &info.file,
                    fastq: &info.fastq,
                    platform: &def.platform,
                    reads: info.reads,
                    work,
                };
                let pieces = loci.iter().map(|l| l.piece.clone()).collect();
                let mut a = stage.run(aligner, pieces, &set, &info.hp)?;
                // A BAM is no more reproducible than the reads it aligns.
                a.determinism = a.determinism.min(info.determinism);
                a.json["determinism"] = json!(a.determinism);
                info.alignment = Some(a);
            }
            infos.push(info);
        }
    }
    Ok(infos)
}

fn meth_map(loci: &[Locus]) -> BTreeMap<String, f64> {
    loci.iter()
        .flat_map(|l| l.haps.iter())
        .filter_map(|h| h.methylation.map(|p| (h.name.clone(), p)))
        .collect()
}

fn write_json(path: &Path, v: &Value) -> Res<()> {
    let text = serde_json::to_string_pretty(v).map_err(ctx(path.display()))?;
    fs::write(path, text + "\n").map_err(ctx(path.display()))
}

fn write_provenance(
    dir: &Path,
    cfg: &RunConfig,
    fp: &str,
    inputs: &BTreeMap<String, Value>,
    reads: &[ReadsInfo],
) -> Res<()> {
    let weakest = reads
        .iter()
        .flat_map(|r| {
            [
                Some(r.determinism),
                r.alignment.as_ref().map(|a| a.determinism),
            ]
        })
        .flatten()
        .min()
        .unwrap_or(Determinism::Exact);
    let mut prov = json!({
        "tralala": env!("CARGO_PKG_VERSION"),
        "fingerprint": fp,
        "seed": cfg.run.seed,
        "determinism": weakest,
        "inputs": inputs,
        "reads": reads.iter().map(|r| {
            let mut v = json!({
                "file": r.file, "adapter": r.adapter, "reads": r.reads, "determinism": r.determinism,
                "tool_version": r.tool_version, "argv": r.argv, "conversions": r.conversions,
            });
            if r.post_argv.iter().any(|p| !p.is_empty()) {
                v["post_argv"] = json!(r.post_argv);
            }
            if let Some(a) = &r.alignment {
                v["alignment"] = a.json.clone();
            }
            v
        }).collect::<Vec<_>>(),
    });
    if cfg.run.gzip {
        prov["gzip"] = json!(true); // only when set, so plain runs keep their provenance bytes
    }
    // Paths under the run's out_dir are recorded relative to it, the root once (issue #38).
    let root = fs::canonicalize(&cfg.run.out_dir).map_err(ctx(&cfg.run.out_dir))?;
    relativize(&mut prov, &format!("{}/", root.display()));
    prov["out_dir"] = json!(root.display().to_string());
    write_json(&dir.join("provenance.json"), &prov)
}

/// Strip `prefix` (an absolute directory ending in `/`) from every string that starts with it.
fn relativize(v: &mut Value, prefix: &str) {
    match v {
        Value::String(s) => {
            if let Some(rest) = s.strip_prefix(prefix) {
                *s = rest.to_string();
            }
        }
        Value::Array(a) => a.iter_mut().for_each(|x| relativize(x, prefix)),
        Value::Object(o) => o.values_mut().for_each(|x| relativize(x, prefix)),
        _ => {}
    }
}
