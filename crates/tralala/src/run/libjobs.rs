//! Library stage in the binary: which slice of which haplotype each simulator job gets.

use std::borrow::Cow;
use std::collections::BTreeSet;
use std::ops::Deref;
use std::sync::Arc;

use serde_json::{Value, json};
use tralala_core::adapter::Quantity;
use tralala_core::allele::{Assembled, MapKind, MapRecord};
use tralala_core::artefact::{Molecule, Products};
use tralala_core::capture::{Bed, hap_spans};
use tralala_core::config::{AlignTo, Library, Reference, RunConfig};
use tralala_core::fingerprint::sha256_hex;
use tralala_core::pack::{Pack, Segment};
use tralala_core::rng::Stream;
use tralala_core::{cas9, library};

use super::{Locus, Res, Sims, contig, ctx};
use crate::io::IndexedFasta;

/// Fingerprint inputs: name → value.
pub(super) type Inputs = Vec<(String, Value)>;

/// When some library sets `paralogs = true`: the pack's `paralogs[]` of the sample build, each
/// ± `flank` bp (clamped to the contig), as background haplotypes `{pack}.paralog{i}` (1-based)
/// whose single flank record maps them back to the reference, each with its contig. Each
/// extraction is a fingerprint input (chrom, interval, SHA-256).
pub(super) fn load_paralogs(
    cfg: &RunConfig,
    pack: &Pack,
    reference: &Reference,
    fa: &mut IndexedFasta,
    flank: u64,
) -> Res<(Vec<(String, Assembled)>, Inputs)> {
    let (mut haps, mut inputs) = (Vec::new(), Vec::new());
    if !cfg.library.iter().any(Library::paralogs) {
        return Ok((haps, inputs));
    }
    let build = &cfg.sample.build;
    for (i, p) in pack
        .paralogs
        .iter()
        .filter(|p| &p.build == build)
        .enumerate()
    {
        let (chrom, len) = contig(reference, fa, &p.chrom)?;
        let (a, b) = (
            p.start0.saturating_sub(flank),
            p.end.saturating_add(flank).min(len),
        );
        let name = format!("{}.paralog{}", pack.id, i + 1);
        let sequence = fa
            .fetch(&chrom, a, b)
            .map_err(ctx(format!("{name}: {}:{chrom}:{a}-{b}", reference.fasta)))?;
        inputs.push((
            format!("paralog/{name}"),
            json!({ "chrom": chrom, "start0": a, "end": b, "sha256": sha256_hex(&sequence) }),
        ));
        let map = vec![MapRecord {
            hap_start: 0,
            hap_end: b - a,
            kind: MapKind::Flank { ref_start0: a },
        }];
        let hap = Assembled {
            name,
            sequence,
            map,
        };
        haps.push((chrom, hap));
    }
    Ok((haps, inputs))
}

/// Library checks that need the packs and adapters (all hard errors).
pub(super) fn check_libraries(cfg: &RunConfig, loci: &[Locus], sims: &Sims) -> Res<()> {
    // `reference` segments are map flanks without units: thinning keys cannot name them.
    let ids = |reference: bool| -> BTreeSet<&str> {
        loci.iter()
            .flat_map(|l| {
                let classes = l.pack.allele_classes.iter().flat_map(|c| &c.segments);
                l.pack.segments.iter().chain(classes)
            })
            .filter(|s| matches!(s, Segment::Reference { .. }) == reference)
            .map(Segment::id)
            .collect()
    };
    let (reference, segments) = (ids(true), ids(false));
    let genome = cfg
        .reference
        .get(&cfg.sample.build)
        .is_some_and(|r| r.align == AlignTo::Genome);
    for (i, lib) in cfg.library.iter().enumerate() {
        check_one_library(
            lib,
            i,
            &cfg.sample.build,
            genome,
            (&segments, &reference, sims),
        )?;
    }
    Ok(())
}

fn check_one_library(
    lib: &Library,
    i: usize,
    build: &str,
    genome: bool,
    (segments, reference, sims): (&BTreeSet<&str>, &BTreeSet<&str>, &Sims),
) -> Res<()> {
    let (adapters, align) = lib.adapters();
    if let Some(t) = lib.thinning() {
        let problems = t.check(segments, reference);
        if !problems.is_empty() {
            return Err(format!("config: library {i}: {}", problems.join("; ")));
        }
    }
    if lib.thinning().is_some() || lib.adaptive().is_some() {
        let blind = adapters.iter().find(|id| {
            sims[*id]
                .0
                .origin
                .as_ref()
                .is_some_and(|o| o.kind == "haplotype_only")
        });
        if let Some(id) = blind {
            return Err(format!(
                "config: library {i}: capture/gc/insert/span_weight thinning and adaptive \
                 sampling need read origins, but adapter {id} only knows the haplotype"
            ));
        }
    }
    if matches!(lib, Library::Cas9 { .. })
        && let Some(id) = adapters.iter().find(|id| !sims[*id].0.supports_templates())
    {
        return Err(format!(
            "config: library {i}: cas9 needs an adapter with multi-record template mapping \
             ([template] with truth origins), which adapter {id} lacks"
        ));
    }
    let cas9_off = matches!(
        lib,
        Library::Cas9 {
            off_target_fraction,
            ..
        } if *off_target_fraction > 0.0
    );
    let background = lib.paralogs() || lib.background().is_some() || cas9_off;
    if background && !align.is_empty() && !genome {
        return Err(format!(
            "config: library {i}: paralogs, background or cas9 off-target reads with align need \
             [reference.{build}] align = \"genome\" (region mode covers only the loci)"
        ));
    }
    Ok(())
}

/// Borrowed locus haplotype or refcounted stutter molecule shared across Cas9 template reads.
pub(super) enum AsmRef<'a> {
    Borrowed(&'a Assembled),
    Shared(Arc<Assembled>),
}

impl Deref for AsmRef<'_> {
    type Target = Assembled;

    fn deref(&self) -> &Assembled {
        match self {
            Self::Borrowed(a) => a,
            Self::Shared(a) => a,
        }
    }
}

/// One excised molecule in a multi-record template job (`cas9`).
pub(super) struct Template<'a> {
    pub(super) asm: AsmRef<'a>,
    pub(super) offset: usize,
    pub(super) len: usize,
    pub(super) ref_offset: u64,
    pub(super) artefact: Option<(String, String)>,
}

/// One haplotype's input to a simulator: which assembled haplotype (or artefact molecule), the
/// slice simulated (whole haplotype for WGS, the amplicon otherwise) and how much; or, when
/// `templates` is non-empty (`cas9`), one multi-record template job over `templates`.
pub(super) struct Job<'a> {
    pub(super) asm: Cow<'a, Assembled>,
    pub(super) offset: usize,
    pub(super) len: usize,
    pub(super) quantity: Quantity,
    /// An artefact molecule's (parent haplotype, manifest `molecule` label).
    pub(super) artefact: Option<(String, String)>,
    /// Multi-record template molecules (`cas9`); empty for single-haplotype jobs.
    pub(super) templates: Vec<Template<'a>>,
    /// The locus interval on `asm` (between the flanks) for adaptive sampling; `None` for
    /// background haplotypes (paralogs, `background`) and non-WGS jobs.
    pub(super) target: Option<(u64, u64)>,
    /// Probe spans on `asm` (`capture::hap_spans`); empty without `probes`.
    pub(super) probes: Vec<(u64, u64)>,
}

/// Stutter splits a WGS coverage by carving this many shares (parts per million) per haplotype.
const SHARES: u64 = 1_000_000;

/// WGS: each component at its share of `coverage`, each paralog (when opted in) at `coverage`;
/// with thinning, M times more, since a template is kept with probability weight / M. With
/// `stutter`, a component's coverage splits over it and its ±1-unit variants (streams
/// `artefact/{li}/...`), each variant a job right after its parent; paralogs never stutter.
#[expect(
    clippy::too_many_lines,
    reason = "one pass builds the clean, stutter and paralog jobs of each locus"
)]
fn wgs_jobs<'a>(
    lib: &Library,
    li: usize,
    seed: u64,
    loci: &'a [Locus],
    bed: Option<&Bed>,
) -> Res<Vec<Job<'a>>> {
    let Library::Wgs { coverage, .. } = lib else {
        return Err("unreachable: not a wgs library".into());
    };
    let m = lib.thinning().map_or(1.0, |t| t.max_weight())
        * lib.adaptive().map_or(1.0, |a| a.enrichment);
    let mut jobs = Vec::new();
    for l in loci {
        let fractions: Vec<f64> = l.haps.iter().map(|h| h.fraction).collect();
        let cov = library::wgs_coverages(*coverage, l.copies, &fractions);
        let target = |a: &Assembled, h| {
            let (s, e) = a.body(h, (l.flank5.len(), l.flank3.len()));
            Some((s as u64, e as u64))
        };
        let probes = |a: &Assembled, chrom: &str, repeat| {
            bed.map(|b| hap_spans(&a.map, b.get(chrom).map_or(&[], Vec::as_slice), repeat))
                .unwrap_or_default()
        };
        let repeat = l.pack.builds.get(&l.build).map(|b| (b.start0, b.end));
        let carved = match lib.artefacts() {
            Some(a) => {
                let spans: Vec<(usize, usize)> =
                    l.asm.iter().map(|a| (0, a.sequence.len())).collect();
                let products = Products {
                    haps: &l.asm,
                    spans: &spans,
                    counts: &vec![SHARES; l.asm.len()],
                    repeats: &repeat_ids(&l.pack),
                };
                a.carve(&products, seed, &format!("artefact/{li}"))
                    .map_err(ctx(&l.pack.id))?
            }
            None => l.asm.iter().map(|_| (SHARES, Vec::new())).collect(),
        };
        #[expect(clippy::cast_precision_loss, reason = "shares are at most 10^6")]
        let share = |n: u64| n as f64 / SHARES as f64;
        for (((a, c), (clean, mols)), h) in l.asm.iter().zip(cov).zip(carved).zip(&l.haps) {
            jobs.push(Job {
                asm: Cow::Borrowed(a),
                offset: 0,
                len: a.sequence.len(),
                quantity: Quantity::Coverage(c * share(clean) * m),
                artefact: None,
                templates: Vec::new(),
                target: target(a, h),
                probes: probes(a, &l.chrom, repeat),
            });
            jobs.extend(mols.into_iter().map(|mol| Job {
                target: target(&mol.asm, h),
                probes: probes(&mol.asm, &l.chrom, repeat),
                offset: mol.offset,
                len: mol.len,
                quantity: Quantity::Coverage(c * share(mol.reads) * m),
                artefact: Some((mol.parent, mol.label)),
                templates: Vec::new(),
                asm: Cow::Owned(mol.asm),
            }));
        }
        // ponytail: a paralog takes the locus copy number and is one haploid job at the library
        // coverage (the diploid total); upgrade: a chrom_class per paralog.
        let background = l.paralogs.iter().filter(|_| lib.paralogs() && l.copies > 0);
        let pc = coverage * m * l.paralog_scale; // a deletion spanning the paralog (paralog_copies)
        jobs.extend(
            background
                .filter(|_| pc > 0.0)
                .map(|(chrom, p)| reference_job(chrom, p, bed, pc)),
        );
    }
    Ok(jobs)
}

/// Segment ids whose units can slip: `repeat` and `array` segments, base or allele class.
fn repeat_ids(pack: &Pack) -> BTreeSet<&str> {
    let classes = pack.allele_classes.iter().flat_map(|c| &c.segments);
    pack.segments
        .iter()
        .chain(classes)
        .filter(|s| matches!(s, Segment::Repeat { .. } | Segment::Array { .. }))
        .map(Segment::id)
        .collect()
}

/// PCR read split per product, after the optional size selection.
fn amplicon_counts(
    lens: &[usize],
    fractions: &[f64],
    reads: u64,
    pcr: &tralala_core::pack::PcrParams,
    size_select: Option<&library::SizeSelect>,
) -> Vec<u64> {
    let mut weights = library::pcr_weights(lens, fractions, pcr);
    if let Some(s) = size_select {
        s.apply(lens, &mut weights);
    }
    library::largest_remainder(&weights, reads)
}

/// Genome `background`: one haploid job per interval (two half-coverage copies with `background_alleles`) at the library coverage (× `M` as in
/// [`wgs_jobs`]), like a paralog: thinned, never stuttered, always off-target when adaptive.
fn background_jobs<'a>(lib: &Library, li: usize, beds: &'a super::probes::Beds) -> Vec<Job<'a>> {
    let Library::Wgs { coverage, .. } = lib else {
        return Vec::new();
    };
    let m = lib.thinning().map_or(1.0, |t| t.max_weight())
        * lib.adaptive().map_or(1.0, |a| a.enrichment);
    let bed = beds.probes.get(&li);
    // ponytail: background ignores the sample sex (an interval on a contig the sample lacks
    // still gets reads); upgrade: a chrom_class per interval, as for loci.
    // `background_alleles` makes each interval two copies, each at half the coverage.
    let per_copy = if lib.background_alleles().is_some() {
        0.5
    } else {
        1.0
    };
    let bg = beds.background.get(&li).into_iter().flatten();
    bg.map(|(chrom, p)| reference_job(chrom, p, bed, coverage * m * per_copy))
        .collect()
}

/// A whole reference haplotype (paralog or `background`) on `chrom` as one haploid job at
/// `coverage`: no locus target, no artefact, probe spans mapped 1:1.
fn reference_job<'a>(chrom: &str, p: &'a Assembled, bed: Option<&Bed>, coverage: f64) -> Job<'a> {
    Job {
        probes: bed
            .map(|b| hap_spans(&p.map, b.get(chrom).map_or(&[], Vec::as_slice), None))
            .unwrap_or_default(),
        asm: Cow::Borrowed(p),
        offset: 0,
        len: p.sequence.len(),
        quantity: Quantity::Coverage(coverage),
        artefact: None,
        templates: Vec::new(),
        target: None,
    }
}

/// Library `li`'s jobs. Amplicon artefacts (streams `artefact/{li}/...`) follow their parent.
pub(super) fn library_jobs<'a>(
    lib: &Library,
    li: usize,
    seed: u64,
    loci: &'a [Locus],
    beds: &'a super::probes::Beds,
) -> Res<Vec<Job<'a>>> {
    match lib {
        Library::Wgs { .. } => {
            let mut jobs = wgs_jobs(lib, li, seed, loci, beds.probes.get(&li))?;
            jobs.extend(background_jobs(lib, li, beds));
            Ok(jobs)
        }
        Library::Amplicon {
            assay,
            reads,
            pcr,
            size_select,
            ..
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
            let counts = amplicon_counts(&lens, &fractions, *reads, &params, size_select.as_ref());
            let products = Products {
                haps: &l.asm,
                spans: &spans,
                counts: &counts,
                repeats: &repeat_ids(&l.pack),
            };
            let carved = match lib.artefacts() {
                Some(a) => a
                    .carve(&products, seed, &format!("artefact/{li}"))
                    .map_err(ctx(&l.pack.id))?,
                None => counts.iter().map(|&n| (n, Vec::new())).collect(),
            };
            Ok(amplicon_jobs(&l.asm, &spans, carved))
        }
        Library::Cas9 { .. } => cas9_jobs(lib, li, seed, loci, beds),
    }
}

fn hap_cuts(
    guides: Option<&[String; 2]>,
    cut_beds: Option<&[(u64, u64)]>,
    idx: usize,
    l: &Locus,
    a: &Assembled,
) -> Res<[cas9::Cut; 2]> {
    match (guides, cut_beds) {
        (Some(gs), None) => {
            let cut = |g: &str| cas9::find_cut(&a.sequence, g, &a.name).map_err(ctx(&l.pack.id));
            Ok([cut(&gs[0])?, cut(&gs[1])?])
        }
        (None, Some(pairs)) => {
            let b = &l.pack.builds[&l.build];
            cas9::map_cuts(&a.map, pairs[idx], (b.start0, b.end), &a.name).map_err(ctx(&l.pack.id))
        }
        _ => Err("unreachable: cas9 needs guides or cuts".into()),
    }
}

/// Cas9: `reads` split into on- and off-target; on-target split over haplotypes by fraction
/// (streams `cas9/{li}/{hap}`), off-target from genome-wide reference intervals (`cas9/{li}/off_target`).
///
/// ponytail: `guides` gives one guide pair for all loci of the run (use `cuts` for multi-locus
/// panels); upgrade: guide pairs per pack.
#[expect(
    clippy::too_many_lines,
    reason = "one pass builds the clean and stutter molecules of each haplotype"
)]
fn cas9_jobs<'a>(
    lib: &Library,
    li: usize,
    seed: u64,
    loci: &'a [Locus],
    beds: &'a super::probes::Beds,
) -> Res<Vec<Job<'a>>> {
    let Library::Cas9 {
        guides,
        mode,
        length,
        reads,
        off_target_fraction,
        off_target_length,
        ..
    } = lib
    else {
        return Err("unreachable: not a cas9 library".into());
    };
    let design = cas9::Design {
        mode: *mode,
        length: *length,
        off_target_fraction: *off_target_fraction,
        off_target_length: *off_target_length,
    };
    let cut_beds = beds.cuts.get(&li).map(Vec::as_slice);
    let haps: Vec<(usize, &Locus, &Assembled, f64)> = loci
        .iter()
        .enumerate()
        .flat_map(|(idx, l)| {
            l.asm
                .iter()
                .zip(&l.haps)
                .map(move |(a, h)| (idx, l, a, h.fraction))
        })
        .collect();
    let (on_reads, _) = cas9::split_reads(*reads, *off_target_fraction);
    let weights: Vec<f64> = haps.iter().map(|h| h.3).collect();
    let counts = library::largest_remainder(&weights, on_reads);
    let mut jobs = Vec::new();
    for ((idx, l, a, _), n) in haps.into_iter().zip(counts) {
        // Stutter carves each haplotype's on-target reads like an amplicon parent's (same
        // `artefact/{li}/{hap}/...` streams); no `stutter` keeps every read clean.
        let (clean, mols) = match lib.artefacts() {
            Some(art) => {
                let products = Products {
                    haps: std::slice::from_ref(a),
                    spans: &[(0, a.sequence.len())],
                    counts: &[n],
                    repeats: &repeat_ids(&l.pack),
                };
                art.carve(&products, seed, &format!("artefact/{li}"))
                    .map_err(ctx(&l.pack.id))?
                    .remove(0)
            }
            None => (n, Vec::new()),
        };
        let cuts = hap_cuts(guides.as_ref(), cut_beds, idx, l, a)?;
        let mut rng = Stream::new(seed, &format!("cas9/{li}/{}", a.name));
        let pieces = cas9::molecules(a.sequence.len(), cuts, &design, clean, &mut rng)
            .map_err(ctx(&a.name))?;
        let mut templates = pieces_to_templates(a, pieces);
        // A stutter molecule is cut at the BED / guide sites mapped onto its own sequence.
        for mol in mols {
            let cuts = hap_cuts(guides.as_ref(), cut_beds, idx, l, &mol.asm)?;
            let mut rng = Stream::new(seed, &format!("cas9/{li}/{}", mol.asm.name));
            let pieces =
                cas9::molecules(mol.asm.sequence.len(), cuts, &design, mol.reads, &mut rng)
                    .map_err(ctx(&mol.asm.name))?;
            let artefact = Some((mol.parent, mol.label));
            let shared = Arc::new(mol.asm);
            templates.extend(pieces.into_iter().flat_map(|p| {
                let shared = Arc::clone(&shared);
                let artefact = artefact.clone();
                (0..p.reads).map(move |_| Template {
                    asm: AsmRef::Shared(Arc::clone(&shared)),
                    offset: p.start,
                    len: p.end - p.start,
                    ref_offset: 0,
                    artefact: artefact.clone(),
                })
            }));
        }
        if !templates.is_empty() {
            jobs.push(template_job(Cow::Borrowed(a), templates));
        }
    }
    if let Some(off) = beds.off_targets.get(&li).filter(|v| !v.is_empty()) {
        jobs.extend(off_target_jobs(off));
    }
    Ok(jobs)
}

fn pieces_to_templates(a: &Assembled, pieces: Vec<cas9::Piece>) -> Vec<Template<'_>> {
    pieces
        .into_iter()
        .flat_map(|p| {
            (0..p.reads).map(move |_| Template {
                asm: AsmRef::Borrowed(a),
                offset: p.start,
                len: p.end - p.start,
                ref_offset: 0,
                artefact: None,
            })
        })
        .collect()
}

/// Batch genome-wide off-target templates into fixed-size chunks so external tools (`pbsim` +
/// `ccs`) scale across `run.threads` while keeping job count and seeds independent of `threads`.
const OFF_TARGET_BATCH: usize = 256;

fn off_target_jobs(off: &[super::offtarget::OffWindow]) -> Vec<Job<'_>> {
    let mut templates: Vec<Template<'_>> = off
        .iter()
        .flat_map(|w| {
            (0..w.reads).map(move |_| Template {
                asm: AsmRef::Borrowed(&w.asm),
                offset: 0,
                len: w.asm.sequence.len(),
                ref_offset: w.start0,
                artefact: Some((w.asm.name.clone(), "off_target".to_owned())),
            })
        })
        .collect();
    if templates.len() <= OFF_TARGET_BATCH {
        let tag = Assembled {
            name: "off_target".to_owned(),
            sequence: Vec::new(),
            map: Vec::new(),
        };
        return vec![template_job(Cow::Owned(tag), templates)];
    }
    let mut jobs = Vec::new();
    let mut bi = 0_usize;
    while !templates.is_empty() {
        let rest = templates.split_off(OFF_TARGET_BATCH.min(templates.len()));
        let chunk = std::mem::replace(&mut templates, rest);
        let tag = Assembled {
            name: format!("off_target.{bi}"),
            sequence: Vec::new(),
            map: Vec::new(),
        };
        jobs.push(template_job(Cow::Owned(tag), chunk));
        bi += 1;
    }
    jobs
}

fn template_job<'a>(asm: Cow<'a, Assembled>, templates: Vec<Template<'a>>) -> Job<'a> {
    Job {
        asm,
        offset: 0,
        len: 0,
        quantity: Quantity::Reads(templates.len() as u64),
        artefact: None,
        templates,
        target: None,
        probes: Vec::new(),
    }
}

/// Each haplotype's clean amplicon job, followed by its artefact molecules' jobs.
fn amplicon_jobs<'a>(
    haps: &'a [Assembled],
    spans: &[(usize, usize)],
    carved: Vec<(u64, Vec<Molecule>)>,
) -> Vec<Job<'a>> {
    let mut jobs = Vec::new();
    for ((a, (s, e)), (n, mols)) in haps.iter().zip(spans).zip(carved) {
        jobs.push(Job {
            asm: Cow::Borrowed(a),
            offset: *s,
            len: e - s,
            quantity: Quantity::Reads(n),
            artefact: None,
            templates: Vec::new(),
            target: None,
            probes: Vec::new(),
        });
        jobs.extend(mols.into_iter().map(|m| Job {
            asm: Cow::Owned(m.asm),
            offset: m.offset,
            len: m.len,
            quantity: Quantity::Reads(m.reads),
            artefact: Some((m.parent, m.label)),
            templates: Vec::new(),
            target: None,
            probes: Vec::new(),
        }));
    }
    jobs
}
