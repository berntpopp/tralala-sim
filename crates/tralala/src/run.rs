//! `tralala simulate`: run config → haplotypes → reads → truth → provenance.
//!
//! The only module that combines file I/O, processes and the pure core. Output bytes depend on
//! the config, packs, adapters and reference only; never on the clock or thread count.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use serde_json::{Value, json};
use tralala_core::adapter::{
    AdapterDef, AdapterKind, Determinism, FastqRecord, HaploidJob, NativeBasic, Quantity,
    ReadSimulator, SimReads,
};
use tralala_core::allele::{Assembled, MapKind, assemble};
use tralala_core::config::{Library, RunConfig};
use tralala_core::fingerprint::{fingerprint, sha256_hex};
use tralala_core::library;
use tralala_core::pack::Pack;
use tralala_core::rng::derive_seed;
use tralala_core::sample::{Haplotype, copy_number, resolve, wildtype_twin};
use tralala_core::truth::{ManifestRow, annotate, manifest_tsv};

use crate::align::{self, Piece};
use crate::external::{CommandAdapter, tool_quantity};
use crate::io::{fetch, gzip, read_fai, write_fasta, write_fastq};

/// Bin-level errors are messages with their context already attached.
pub(crate) type Res<T> = Result<T, String>;

fn ctx<E: std::fmt::Display>(what: impl std::fmt::Display) -> impl FnOnce(E) -> String {
    move |e| format!("{what}: {e}")
}

/// One locus after resolution and assembly.
struct Locus {
    pack: Pack,
    build: String,
    flank5: Vec<u8>,
    flank3: Vec<u8>,
    copies: u32,
    haps: Vec<Haplotype>,
    asm: Vec<Assembled>,
    /// The locus ± `align_pad_bp` on the reference, aligned against in region mode.
    piece: Piece,
}

/// Options from the command line.
#[derive(Debug)]
pub(crate) struct Opts {
    pub(crate) config: PathBuf,
    pub(crate) adapters: PathBuf,
    pub(crate) force: bool,
}

/// Run a simulation; returns the output directory and any pack warnings.
pub(crate) fn simulate(opts: &Opts) -> Res<(PathBuf, Vec<String>)> {
    let text = fs::read_to_string(&opts.config).map_err(ctx(opts.config.display()))?;
    let cfg = RunConfig::from_toml(&text).map_err(ctx(opts.config.display()))?;
    if !cfg.sweep.is_empty() {
        // ponytail: sweeps are specified (config-schema.md) but not run in v0.1; upgrade: expand
        // the Cartesian product into child runs with seed H(seed, "sweep", i).
        return Err("[sweep] is not implemented in v0.1".into());
    }
    let out = PathBuf::from(&cfg.run.out_dir);
    prepare_out_dir(&out, opts.force)?;

    let mut warnings = Vec::new();
    let mut loci = Vec::new();
    let mut inputs = BTreeMap::new();
    for (i, spec) in cfg.locus.iter().enumerate() {
        let (locus, region_sha, warn) = load_locus(&cfg, i)?;
        inputs.insert(
            format!("region/{}", locus.pack.id),
            Value::String(region_sha),
        );
        warnings.extend(warn.into_iter().map(|w| format!("{}: {w}", spec.pack)));
        loci.push(locus);
    }
    // Tools run inside their job directory, so every path handed to them must be absolute.
    let abs = |p: &Path| fs::canonicalize(p).map_err(ctx(p.display()));
    let work_root = abs(&out)?.join("work");
    let sims = load_adapters(&cfg, &abs(&opts.adapters)?, &work_root)?;
    for (id, (def, _)) in &sims {
        for (k, v) in &def.params {
            if Path::new(v).is_file() {
                let bytes = fs::read(v).map_err(ctx(v))?;
                inputs.insert(
                    format!("adapter/{id}/{k}"),
                    Value::String(sha256_hex(&bytes)),
                );
            }
        }
    }
    let stage = align::stage(&cfg, &abs(&opts.adapters)?)?;
    let fp = run_fingerprint(&cfg, &loci, &sims, &inputs)?;
    // Alignment post-processes the reads, so it stays out of the fingerprint (and the read names);
    // provenance records each aligner definition's hash with the other inputs instead.
    for (id, d) in stage.iter().flat_map(|s| &s.defs) {
        let v = serde_json::to_value(d).map_err(ctx(id))?;
        inputs.insert(format!("aligner/{id}"), Value::String(fingerprint(&v)));
    }
    let align_work = work_root.join("align");
    // The twin reuses haplotype names, so its command adapters get their own job directories.
    let twin_sims = (cfg.emit.wildtype_twin)
        .then(|| load_adapters(&cfg, &abs(&opts.adapters)?, &work_root.join("wildtype")))
        .transpose()?;
    let mut runs = vec![(out.clone(), loci, align_work.clone(), &sims)];
    if let Some(ts) = &twin_sims {
        let twin = runs[0].1.iter().map(twin_locus).collect::<Res<Vec<_>>>()?;
        runs.push((out.join("wildtype"), twin, align_work.join("wildtype"), ts));
    }
    for (dir, loci, work, sims) in &runs {
        let align = stage.as_ref().map(|s| (s, work.as_path()));
        let reads = write_run(dir, &cfg, loci, sims, &fp, align)?;
        write_provenance(dir, &cfg, &fp, &inputs, &reads)?;
    }
    Ok((out, warnings))
}

/// Fingerprint of everything that determines the simulated reads (and so the read names).
fn run_fingerprint(
    cfg: &RunConfig,
    loci: &[Locus],
    sims: &Sims,
    inputs: &BTreeMap<String, Value>,
) -> Res<String> {
    Ok(fingerprint(&json!({
        "config": content_config(cfg)?,
        "packs": loci.iter().map(|l| serde_json::to_value(&l.pack).map(|v| (l.pack.id.clone(), v)))
            .collect::<Result<BTreeMap<_, _>, _>>().map_err(ctx("pack"))?,
        "adapters": sims.iter().map(|(id, (d, _))| serde_json::to_value(d).map(|v| (id.clone(), v)))
            .collect::<Result<BTreeMap<_, _>, _>>().map_err(ctx("adapter"))?,
        "inputs": inputs,
        "tralala": env!("CARGO_PKG_VERSION"),
    })))
}

/// The config as it affects the simulated reads: `run.threads`, `run.out_dir`, `run.gzip` (a
/// container format) and every alignment setting (`reference.*.align|align_pad_bp|mmi`,
/// `library[].align`, `sample.name`, which only feeds the BAM read group) are excluded, so they
/// change neither the fingerprint nor the read names derived from it. Provenance records them.
fn content_config(cfg: &RunConfig) -> Res<Value> {
    let mut v = serde_json::to_value(cfg).map_err(ctx("config"))?;
    let strip = |v: &mut Value, keys: &[&str]| {
        if let Some(o) = v.as_object_mut() {
            for k in keys {
                o.remove(*k);
            }
        }
    };
    strip(&mut v["run"], &["threads", "out_dir", "gzip"]);
    strip(&mut v["sample"], &["name"]);
    if let Some(refs) = v.get_mut("reference").and_then(Value::as_object_mut) {
        for r in refs.values_mut() {
            strip(r, &["align", "align_pad_bp", "mmi"]);
        }
    }
    if let Some(libs) = v.get_mut("library").and_then(Value::as_array_mut) {
        for l in libs {
            strip(l, &["align"]);
        }
    }
    Ok(v)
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

fn load_locus(cfg: &RunConfig, i: usize) -> Res<(Locus, String, Vec<String>)> {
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
    let fasta = Path::new(&reference.fasta);
    let fai = PathBuf::from(format!("{}.fai", reference.fasta));
    let chrom = reference
        .chrom_alias
        .get(&build.chrom)
        .unwrap_or(&build.chrom);
    let chrom_len = read_fai(&fai)
        .map_err(ctx(fai.display()))?
        .get(chrom)
        .map(|e| e.len)
        .ok_or_else(|| format!("{}: no chrom {chrom:?}", fai.display()))?;
    let flank = spec.flank_bp.or(pack.flank_bp).unwrap_or(0);
    let f5_start = build.start0.saturating_sub(flank);
    let f3_end = build.end.saturating_add(flank).min(chrom_len);
    let get = |a: u64, b: u64| -> Res<Vec<u8>> {
        if a == b {
            return Ok(Vec::new());
        }
        fetch(fasta, &fai, chrom, a, b).map_err(ctx(format!("{}:{chrom}:{a}-{b}", fasta.display())))
    };
    let (flank5, flank3) = (get(f5_start, build.start0)?, get(build.end, f3_end)?);
    let pad = align::pad(reference, flank).map_err(ctx(format!("config: {}", pack.id)))?;
    let piece = Piece::around(chrom, build.start0, build.end, pad, chrom_len);
    let region = [flank5.as_slice(), &get(build.start0, build.end)?, &flank3].concat();

    // Each locus gets its own master seed so two loci never share a stream.
    let master = derive_seed(cfg.run.seed, &format!("locus/{}", pack.id));
    let haps = resolve(&pack, &cfg.sample, &spec.haplotype, master).map_err(ctx(&pack.id))?;
    let copies = copy_number(&pack, &cfg.sample).map_err(ctx(&pack.id))?;
    let asm = haps
        .iter()
        .map(|h| assemble(&pack, h, build_name, &flank5, &flank3))
        .collect::<Result<Vec<_>, _>>()
        .map_err(ctx(&pack.id))?;
    let locus = Locus {
        pack,
        build: build_name.clone(),
        flank5,
        flank3,
        copies,
        haps,
        asm,
        piece,
    };
    Ok((locus, sha256_hex(&region), report.warnings))
}

fn twin_locus(l: &Locus) -> Res<Locus> {
    let haps = wildtype_twin(&l.pack, &l.haps);
    let asm = haps
        .iter()
        .map(|h| assemble(&l.pack, h, &l.build, &l.flank5, &l.flank3))
        .collect::<Result<Vec<_>, _>>()
        .map_err(ctx(&l.pack.id))?;
    Ok(Locus {
        haps,
        asm,
        pack: l.pack.clone(),
        build: l.build.clone(),
        flank5: l.flank5.clone(),
        flank3: l.flank3.clone(),
        copies: l.copies,
        piece: l.piece.clone(),
    })
}

type Sims = BTreeMap<String, (AdapterDef, Box<dyn ReadSimulator>)>;

/// Adapters for one run; command adapters get job directories under `work/{id}/`.
fn load_adapters(cfg: &RunConfig, dir: &Path, work: &Path) -> Res<Sims> {
    let mut sims = Sims::new();
    for lib in &cfg.library {
        let ids = match lib {
            Library::Wgs { adapters, .. } | Library::Amplicon { adapters, .. } => adapters,
        };
        for id in ids {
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
}

/// Provenance record of a command job whose quantity the tool does not accept natively.
fn conversion(def: &AdapterDef, job: &Job<'_>) -> Result<Option<Value>, String> {
    let q = |q: Quantity| match q {
        Quantity::Coverage(c) => json!({ "coverage": c }),
        Quantity::Reads(n) => json!({ "reads": n }),
    };
    if def.kind != AdapterKind::Command {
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
) -> Res<Vec<ReadsInfo>> {
    fs::create_dir_all(dir.join("reads")).map_err(ctx(dir.display()))?;
    let mut fa = Vec::new();
    for a in loci.iter().flat_map(|l| &l.asm) {
        write_fasta(&mut fa, &a.name, &a.sequence).map_err(ctx("haplotypes.fa"))?;
    }
    fs::write(dir.join("haplotypes.fa"), fa).map_err(ctx(dir.display()))?;
    let truth: Vec<Value> = loci
        .iter()
        .flat_map(|l| l.haps.iter().zip(&l.asm).map(|(h, a)| truth_json(l, h, a)))
        .collect();
    write_json(&dir.join("truth.json"), &Value::Array(truth))?;

    let run8 = fp
        .trim_start_matches("sha256:")
        .get(..8)
        .unwrap_or("00000000");
    let mut infos = Vec::new();
    for (li, lib) in cfg.library.iter().enumerate() {
        let jobs = library_jobs(lib, loci)?;
        let ids = match lib {
            Library::Wgs { adapters, .. } | Library::Amplicon { adapters, .. } => adapters,
        };
        for id in ids {
            let (def, sim) = &sims[id];
            let ctx_info = RunCtx {
                cfg,
                run8,
                lib: li,
                adapter: id,
            };
            let mut info = simulate_adapter(dir, &ctx_info, def, sim.as_ref(), &jobs)?;
            if let Some((stage, work)) = align
                && let Some(aligner) = lib.adapters().1.get(id)
            {
                let set = align::ReadSet {
                    dir,
                    base: &info.file,
                    fastq: &info.fastq,
                    platform: &def.platform,
                    work,
                };
                let pieces = loci.iter().map(|l| l.piece.clone()).collect();
                let mut a = stage.run(aligner, pieces, &set)?;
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

/// One haplotype's input to a simulator: which assembled haplotype, the slice simulated
/// (whole haplotype for WGS, the amplicon otherwise) and how much.
struct Job<'a> {
    asm: &'a Assembled,
    offset: usize,
    len: usize,
    quantity: Quantity,
}

fn library_jobs<'a>(lib: &Library, loci: &'a [Locus]) -> Res<Vec<Job<'a>>> {
    let mut jobs = Vec::new();
    match lib {
        Library::Wgs { coverage, .. } => {
            for l in loci {
                let fractions: Vec<f64> = l.haps.iter().map(|h| h.fraction).collect();
                let cov = library::wgs_coverages(*coverage, l.copies, &fractions);
                for (a, c) in l.asm.iter().zip(cov) {
                    jobs.push(Job {
                        asm: a,
                        offset: 0,
                        len: a.sequence.len(),
                        quantity: Quantity::Coverage(c),
                    });
                }
            }
        }
        Library::Amplicon {
            assay, reads, pcr, ..
        } => {
            let l = loci
                .iter()
                .find(|l| l.pack.assays.amplicon.iter().any(|x| &x.name == assay))
                .ok_or_else(|| format!("library: no pack defines amplicon assay {assay:?}"))?;
            let def = l
                .pack
                .assays
                .amplicon
                .iter()
                .find(|x| &x.name == assay)
                .ok_or("unreachable")?;
            let params = pcr
                .or(def.pcr_bias)
                .ok_or_else(|| format!("library {assay}: no pcr parameters in config or pack"))?;
            let spans = l
                .asm
                .iter()
                .map(|a| {
                    library::find_amplicon(
                        &a.sequence,
                        &def.forward_primer,
                        &def.reverse_primer,
                        assay,
                    )
                })
                .collect::<Result<Vec<_>, _>>()
                .map_err(ctx(&l.pack.id))?;
            let lens: Vec<usize> = spans.iter().map(|(s, e)| e - s).collect();
            let fractions: Vec<f64> = l.haps.iter().map(|h| h.fraction).collect();
            let counts = library::pcr_counts(&lens, &fractions, *reads, &params);
            for ((a, (s, e)), n) in l.asm.iter().zip(spans).zip(counts) {
                jobs.push(Job {
                    asm: a,
                    offset: s,
                    len: e - s,
                    quantity: Quantity::Reads(n),
                });
            }
        }
    }
    Ok(jobs)
}

struct RunCtx<'a> {
    cfg: &'a RunConfig,
    run8: &'a str,
    lib: usize,
    adapter: &'a str,
}

fn simulate_adapter(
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
    // ponytail: haplotypes run sequentially (run.threads is passed to the tool only);
    // upgrade: std::thread::scope over jobs, output kept in job order.
    for job in jobs {
        let seed = derive_seed(
            c.cfg.run.seed,
            &format!("reads/{}/{}/{}", c.lib, c.adapter, job.asm.name),
        );
        let slice = &job.asm.sequence[job.offset..job.offset + job.len];
        let hj = HaploidJob {
            record: &job.asm.name,
            sequence: slice,
            quantity: job.quantity,
            seed,
            threads: c.cfg.run.threads,
        };
        conversions.extend(conversion(def, job).map_err(ctx(c.adapter))?);
        let mut out: SimReads = sim.simulate(&hj).map_err(ctx(c.adapter))?;
        if *paired.get_or_insert(out.r2.is_some()) != out.r2.is_some() {
            return Err(format!(
                "{}: mixed single- and paired-end output",
                c.adapter
            ));
        }
        argv.push(std::mem::take(&mut out.argv));
        post_argv.push(std::mem::take(&mut out.post_argv));
        version = std::mem::take(&mut out.tool_version);
        collect_reads(c, job, out, (&mut r1, &mut r2, &mut rows));
    }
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
    })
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

/// Rename one haplotype's reads `tll:{run8}:{hap}:{n}` and annotate them against the map.
fn collect_reads(c: &RunCtx<'_>, job: &Job<'_>, out: SimReads, (r1, r2, rows): Sinks<'_>) {
    let mates = out.r2.unwrap_or_default();
    for (i, rec) in out.r1.into_iter().enumerate() {
        let name = format!("tll:{}:{}:{}", c.run8, job.asm.name, rows.len() + 1);
        let span = out
            .origins
            .get(i)
            .copied()
            .flatten()
            .map(|(s, e, st)| (s + job.offset as u64, e + job.offset as u64, st));
        rows.push(annotate(job.asm, &name, &rec.name, span));
        if let Some(m) = mates.get(i) {
            r2.push(FastqRecord {
                name: name.clone(),
                ..m.clone()
            });
        }
        r1.push(FastqRecord { name, ..rec });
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
    let mut buf = Vec::new();
    write_fastq(&mut buf, recs).map_err(ctx(name))?;
    let (name, buf) = if gz {
        (format!("{name}.gz"), gzip(&buf).map_err(ctx(name))?)
    } else {
        (name.to_owned(), buf)
    };
    fs::write(dir.join("reads").join(&name), buf).map_err(ctx(&name))
}

fn write_json(path: &Path, v: &Value) -> Res<()> {
    let text = serde_json::to_string_pretty(v).map_err(ctx(path.display()))?;
    fs::write(path, text + "\n").map_err(ctx(path.display()))
}

fn truth_json(l: &Locus, h: &Haplotype, a: &Assembled) -> Value {
    let segments: Vec<Value> = h
        .segments
        .iter()
        .map(|s| {
            json!({
                "id": s.id, "repeat": s.repeat, "units": s.units.len(),
                "chain": s.units.iter().map(|u| u.symbol.as_str()).collect::<Vec<_>>(),
                "variants": s.units.iter().enumerate()
                    .filter_map(|(i, u)| u.variant.as_ref().map(|v| json!({"unit": i + 1, "name": v})))
                    .collect::<Vec<_>>(),
            })
        })
        .collect();
    let map: Vec<Value> = a
        .map
        .iter()
        .map(|r| match &r.kind {
            MapKind::Flank { ref_start0 } => json!({"hap": [r.hap_start, r.hap_end], "flank_ref_start0": ref_start0}),
            MapKind::Unit { segment, index, symbol, variant } => {
                json!({"hap": [r.hap_start, r.hap_end], "segment": segment, "unit": index, "symbol": symbol, "variant": variant})
            }
        })
        .collect();
    json!({
        "haplotype": h.name, "locus": l.pack.id, "copy": h.copy, "fraction": h.fraction,
        "class": h.class, "length_bp": a.sequence.len(), "segments": segments, "map": map,
    })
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
    write_json(&dir.join("provenance.json"), &prov)
}
