//! Genome-wide off-target molecules for `cas9` libraries (`off_target_fraction > 0`).

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::Path;

use serde_json::Value;
use tralala_core::allele::Assembled;
use tralala_core::cas9::{MoleculeLength, draw_off_target, has_acgt, split_reads};
use tralala_core::config::{Library, RunConfig};
use tralala_core::fingerprint::sha256_hex;
use tralala_core::rng::Stream;

use super::{Res, ctx};
use crate::io::IndexedFasta;

const MAX_TRIES: usize = 10_000;

/// One sampled genome-wide off-target interval `[start0, start0 + len)` on `asm.name` (`chrom`).
pub(super) struct OffWindow {
    pub(super) asm: Assembled,
    pub(super) start0: u64,
    pub(super) reads: u64,
}

/// Library index → sampled genome-wide off-target windows.
pub(super) type OffTargets = BTreeMap<usize, Vec<OffWindow>>;

struct RefSampler<'a> {
    fasta: &'a Path,
    fa: &'a mut IndexedFasta,
    contigs: &'a [(String, u64)],
    lens: Vec<u64>,
    weights: Vec<f64>,
    model: MoleculeLength,
}

/// Sample and fetch genome-wide off-target intervals for every `cas9` library with
/// `off_target_fraction > 0`, recording `inputs["cas9_off_target/{i}"]`.
///
/// ponytail: windows are drawn uniformly across `.fai` contigs weighted by length; upgrade:
/// optional BED/weights of near-cognate Cas9 cleavage hotspots.
pub(super) fn load(cfg: &RunConfig, inputs: &mut BTreeMap<String, Value>) -> Res<OffTargets> {
    let mut out = OffTargets::new();
    for (i, lib) in cfg.library.iter().enumerate() {
        let Library::Cas9 {
            reads,
            off_target_fraction,
            off_target_length: Some(model),
            ..
        } = lib
        else {
            continue;
        };
        let (_, off_reads) = split_reads(*reads, *off_target_fraction);
        if off_reads == 0 {
            continue;
        }
        let (windows, digest) = sample_library(cfg, i, off_reads, *model)?;
        inputs.insert(format!("cas9_off_target/{i}"), Value::String(digest));
        out.insert(i, windows);
    }
    Ok(out)
}

#[expect(
    clippy::cast_precision_loss,
    reason = "contig lengths are far below 2^53"
)]
fn sample_library(
    cfg: &RunConfig,
    li: usize,
    off_reads: u64,
    model: MoleculeLength,
) -> Res<(Vec<OffWindow>, String)> {
    let build = &cfg.sample.build;
    let reference = cfg
        .reference
        .get(build)
        .ok_or_else(|| format!("config: sample.build {build:?} has no reference"))?;
    let fasta = Path::new(&reference.fasta);
    let fai = format!("{}.fai", reference.fasta);
    let mut fa = IndexedFasta::open(fasta, Path::new(&fai)).map_err(ctx(&fai))?;
    let non_empty: Vec<(String, u64)> = fa
        .index()
        .iter()
        .filter(|(_, e)| e.len > 0)
        .map(|(c, e)| (c.clone(), e.len))
        .collect();
    if non_empty.is_empty() {
        return Err(format!("{fai}: no non-empty contigs"));
    }
    let lens: Vec<u64> = non_empty.iter().map(|(_, l)| *l).collect();
    let weights: Vec<f64> = lens.iter().map(|&l| l as f64).collect();
    let mut sampler = RefSampler {
        fasta,
        fa: &mut fa,
        contigs: &non_empty,
        lens,
        weights,
        model,
    };
    let mut rng = Stream::new(cfg.run.seed, &format!("cas9/{li}/off_target"));
    let mut grouped = BTreeMap::<(usize, u64, u64), (Vec<u8>, u64)>::new();
    for _ in 0..off_reads {
        sampler.draw_one(&mut rng, &mut grouped)?;
    }
    Ok(finish_windows(&non_empty, grouped))
}

fn finish_windows(
    contigs: &[(String, u64)],
    grouped: BTreeMap<(usize, u64, u64), (Vec<u8>, u64)>,
) -> (Vec<OffWindow>, String) {
    let mut hash_buf = String::new();
    let mut windows = Vec::with_capacity(grouped.len());
    for ((ci, s, e), (sequence, reads)) in grouped {
        let chrom = contigs[ci].0.clone();
        let _ = writeln!(
            hash_buf,
            "{chrom}\t{s}\t{e}\t{reads}\t{}",
            sha256_hex(&sequence)
        );
        let asm = Assembled {
            name: chrom,
            sequence,
            map: Vec::new(),
        };
        windows.push(OffWindow {
            asm,
            start0: s,
            reads,
        });
    }
    (windows, sha256_hex(hash_buf.as_bytes()))
}

impl RefSampler<'_> {
    fn draw_one(
        &mut self,
        rng: &mut Stream,
        grouped: &mut BTreeMap<(usize, u64, u64), (Vec<u8>, u64)>,
    ) -> Res<()> {
        for _ in 0..MAX_TRIES {
            let (ci, s, e) = draw_off_target(&self.lens, &self.weights, self.model, rng)
                .ok_or_else(|| {
                    format!("{}: failed to draw off-target window", self.fasta.display())
                })?;
            if let Some((_, count)) = grouped.get_mut(&(ci, s, e)) {
                *count += 1;
                return Ok(());
            }
            let chrom = &self.contigs[ci].0;
            let seq = self
                .fa
                .fetch(chrom, s, e)
                .map_err(ctx(format!("{}:{chrom}:{s}-{e}", self.fasta.display())))?;
            if has_acgt(&seq) {
                grouped.insert((ci, s, e), (seq, 1));
                return Ok(());
            }
        }
        Err(format!(
            "{}: no non-N off-target window found in {MAX_TRIES} tries",
            self.fasta.display()
        ))
    }
}
