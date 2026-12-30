//! `[pedigree]` orchestration: resolve founders and children in topological order, transmit
//! founder flank SNPs IBD with distinct per-member read seeds, write `<out>/<member>/`, and emit
//! `<out>/pedigree_truth.tsv`.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use serde_json::Value;
use tralala_core::allele::RefSlices;
use tralala_core::config::RunConfig;
use tralala_core::meiosis::{
    MeiosisEvent, ParentLocus, ParentalAllele, TransmitReq, counted_units, transmit_locus,
};
use tralala_core::pack::Pack;
use tralala_core::pedigree::{MemberSpec, ParentSide, Pedigree};
use tralala_core::rng::derive_seed;
use tralala_core::sample::{copy_number, locus_copies, paralog_scale, resolve};
use tralala_core::snp::{Snp, Target};

use super::{
    Locus, Opts, Res, assemble_all, ctx, load_locus, locus_seed, prepare_out_dir, simulate_loaded,
    snps,
};
use crate::io::IndexedFasta;

/// Validate all founder haplotype specs for a `[pedigree]` config (used by `validate` and `simulate`).
pub(super) fn check_haplotypes(cfg: &RunConfig) -> Res<()> {
    let Some(ped) = &cfg.pedigree else {
        return Ok(());
    };
    let mut packs: BTreeMap<&str, Pack> = BTreeMap::new();
    for spec in &cfg.locus {
        if !packs.contains_key(spec.pack.as_str()) {
            let text = fs::read_to_string(&spec.pack).map_err(ctx(&spec.pack))?;
            let (pack, _) = Pack::from_json(&text).map_err(ctx(&spec.pack))?;
            packs.insert(spec.pack.as_str(), pack);
        }
    }
    for m in ped.member.iter().filter(|m| m.is_founder()) {
        let mcfg = member_config(cfg, m, Path::new(&cfg.run.out_dir), &packs)?;
        for spec in &mcfg.locus {
            let pack = &packs[spec.pack.as_str()];
            let at = || ctx(format!("pedigree.{}/{}", m.id, pack.id));
            let seed = locus_seed(&mcfg, &pack.id);
            resolve(pack, &mcfg.sample, &spec.haplotype, seed).map_err(at())?;
            let default = copy_number(pack, &mcfg.sample).map_err(at())?;
            locus_copies(pack, default, spec).map_err(at())?;
            paralog_scale(pack, default, spec).map_err(at())?;
        }
    }
    Ok(())
}

/// Run a `[pedigree]` simulation: emit `<out>/<member>/` and `<out>/pedigree_truth.tsv`.
pub(super) fn run(cfg: &RunConfig, opts: &Opts) -> Res<(PathBuf, Vec<String>)> {
    let Some(ped) = &cfg.pedigree else {
        return Err("pedigree::run called without [pedigree]".into());
    };
    let out = PathBuf::from(&cfg.run.out_dir);
    if fs::read_dir(&out).is_ok_and(|mut d| d.next().is_some()) && !opts.force {
        return Err(format!(
            "{}: output directory is not empty (use --force)",
            out.display()
        ));
    }
    fs::create_dir_all(&out).map_err(ctx(out.display()))?;

    let order = ped.topo_order().map_err(ctx("pedigree"))?;
    let mut packs: BTreeMap<&str, Pack> = BTreeMap::new();
    for spec in &cfg.locus {
        if !packs.contains_key(spec.pack.as_str()) {
            let text = fs::read_to_string(&spec.pack).map_err(ctx(&spec.pack))?;
            let (pack, _) = Pack::from_json(&text).map_err(ctx(&spec.pack))?;
            packs.insert(spec.pack.as_str(), pack);
        }
    }

    let mut member_slots: BTreeMap<String, Vec<Vec<ParentalAllele>>> = BTreeMap::new();
    let mut scaffold: Option<(Vec<Locus>, BTreeMap<String, Value>)> = None;
    let mut events: Vec<MeiosisEvent> = Vec::new();
    let mut warnings: Vec<String> = Vec::new();

    for idx in order {
        let member = &ped.member[idx];
        let mcfg = member_config(cfg, member, &out, &packs)?;
        prepare_out_dir(Path::new(&mcfg.run.out_dir), opts.force)?;
        let (loci, inputs, warn) = if member.is_founder() {
            let loaded = load_founder(&mcfg, member, &mut events)?;
            let slots = extract_founder_slots(&mcfg, &loaded.0)?;
            member_slots.insert(member.id.clone(), slots);
            if scaffold.is_none() {
                scaffold = Some((loaded.0.clone(), loaded.1.clone()));
            }
            loaded
        } else {
            let (base_loci, base_inputs) = scaffold
                .as_ref()
                .ok_or_else(|| "pedigree: no founder loaded before child".to_owned())?;
            let (loci, slots) = build_child_loci(
                (cfg.run.seed, ped),
                member,
                base_loci,
                &member_slots,
                &mut events,
            )?;
            member_slots.insert(member.id.clone(), slots);
            (loci, base_inputs.clone(), Vec::new())
        };
        for w in warn {
            if !warnings.contains(&w) {
                warnings.push(w);
            }
        }
        simulate_loaded(&mcfg, loci, inputs, opts)?;
    }

    write_pedigree_truth(&out, &events)?;
    Ok((out, warnings))
}

fn member_config(
    cfg: &RunConfig,
    member: &MemberSpec,
    out_root: &Path,
    packs: &BTreeMap<&str, Pack>,
) -> Res<RunConfig> {
    let mut mcfg = cfg.clone();
    mcfg.pedigree = None;
    mcfg.run.out_dir = out_root.join(&member.id).display().to_string();
    mcfg.run.seed = derive_seed(cfg.run.seed, &format!("pedigree/member/{}", member.id));
    mcfg.sample.sex.clone_from(&member.sex);
    mcfg.sample.name = Some(member.id.clone());
    for ov in &member.locus {
        let matched = mcfg.locus.iter_mut().find(|l| {
            l.pack == ov.pack || packs.get(l.pack.as_str()).is_some_and(|p| p.id == ov.pack)
        });
        let Some(target) = matched else {
            return Err(format!(
                "pedigree.{}: locus override {:?} matches no [[locus]] entry",
                member.id, ov.pack
            ));
        };
        target.copies = ov.copies;
        target.haplotype.clone_from(&ov.haplotype);
    }
    Ok(mcfg)
}

type FounderLoaded = (Vec<Locus>, BTreeMap<String, Value>, Vec<String>);

fn load_founder(
    mcfg: &RunConfig,
    member: &MemberSpec,
    events: &mut Vec<MeiosisEvent>,
) -> Res<FounderLoaded> {
    let mut warnings = Vec::new();
    let mut loci = Vec::with_capacity(mcfg.locus.len());
    let mut inputs = BTreeMap::new();
    let mut fasta_handle: Option<IndexedFasta> = None;
    let snp_specs = snps::read_file(mcfg, &mut inputs)?;
    for (i, spec) in mcfg.locus.iter().enumerate() {
        let (locus, locus_inputs, warn) = load_locus(mcfg, i, &snp_specs, &mut fasta_handle)?;
        inputs.extend(locus_inputs);
        warnings.extend(warn.into_iter().map(|w| format!("{}: {w}", spec.pack)));
        record_founder_events(mcfg, member, &locus, events)?;
        loci.push(locus);
    }
    snps::check_names(
        &snp_specs,
        loci.iter()
            .flat_map(|l| l.haps.iter().map(|h| h.name.as_str())),
    )?;
    Ok((loci, inputs, warnings))
}

fn record_founder_events(
    mcfg: &RunConfig,
    member: &MemberSpec,
    locus: &Locus,
    events: &mut Vec<MeiosisEvent>,
) -> Res<()> {
    let default = copy_number(&locus.pack, &mcfg.sample).map_err(ctx(&locus.pack.id))?;
    for copy in 1..=default {
        if copy > locus.copies {
            events.push(MeiosisEvent {
                member_id: member.id.clone(),
                sex: member.sex.clone(),
                locus_id: locus.pack.id.clone(),
                child_copy: 0,
                parent_id: ".".into(),
                parent_side: None,
                parent_copy: None,
                parent_units: 0,
                child_units: 0,
                delta: 0,
                dropped_interruptions: 0,
                methylation: None,
                null_allele: true,
            });
            continue;
        }
        if let Some(h) = locus.haps.iter().find(|h| h.copy == copy) {
            let u = counted_units(&locus.pack, h);
            events.push(MeiosisEvent {
                member_id: member.id.clone(),
                sex: member.sex.clone(),
                locus_id: locus.pack.id.clone(),
                child_copy: copy,
                parent_id: ".".into(),
                parent_side: None,
                parent_copy: None,
                parent_units: u,
                child_units: u,
                delta: 0,
                dropped_interruptions: 0,
                methylation: h.methylation,
                null_allele: false,
            });
        }
    }
    Ok(())
}

fn extract_founder_slots(mcfg: &RunConfig, loci: &[Locus]) -> Res<Vec<Vec<ParentalAllele>>> {
    loci.iter()
        .map(|l| {
            let default = copy_number(&l.pack, &mcfg.sample).map_err(ctx(&l.pack.id))?;
            let mut slots = Vec::with_capacity(default as usize);
            for copy in 1..=default {
                if copy > l.copies {
                    slots.push(ParentalAllele {
                        source_copy: None,
                        components: Vec::new(),
                        flank_snps: Vec::new(),
                    });
                    continue;
                }
                let mut components = Vec::new();
                let mut flank_snps = Vec::new();
                for (h, s) in l.haps.iter().zip(&l.snps) {
                    if h.copy == copy {
                        if flank_snps.is_empty() {
                            flank_snps.extend(
                                s.iter()
                                    .filter(|x| matches!(x.target, Target::Flank { .. }))
                                    .cloned(),
                            );
                        }
                        components.push(h.clone());
                    }
                }
                slots.push(ParentalAllele {
                    source_copy: Some(copy),
                    components,
                    flank_snps,
                });
            }
            Ok(slots)
        })
        .collect()
}

fn build_child_loci(
    (root_seed, ped): (u64, &Pedigree),
    member: &MemberSpec,
    base_loci: &[Locus],
    all_slots: &BTreeMap<String, Vec<Vec<ParentalAllele>>>,
    events: &mut Vec<MeiosisEvent>,
) -> Res<(Vec<Locus>, Vec<Vec<ParentalAllele>>)> {
    let mom_id = member
        .mother
        .as_deref()
        .ok_or_else(|| format!("pedigree.{}: missing mother", member.id))?;
    let dad_id = member
        .father
        .as_deref()
        .ok_or_else(|| format!("pedigree.{}: missing father", member.id))?;
    let (mom_loci, dad_loci) = (&all_slots[mom_id], &all_slots[dad_id]);
    let mut out_loci = Vec::with_capacity(base_loci.len());
    let mut out_slots = Vec::with_capacity(base_loci.len());
    for (i, base) in base_loci.iter().enumerate() {
        let m_rule = ped.matching_rule(&member.id, &base.pack.id, ParentSide::Maternal);
        let p_rule = ped.matching_rule(&member.id, &base.pack.id, ParentSide::Paternal);
        let mseed = derive_seed(
            root_seed,
            &format!("pedigree/meiosis/{}/{}", member.id, base.pack.id),
        );
        let inherited = transmit_locus(&TransmitReq {
            pack: &base.pack,
            child_id: &member.id,
            child_sex: &member.sex,
            mother: ParentLocus {
                id: mom_id,
                slots: &mom_loci[i],
            },
            father: ParentLocus {
                id: dad_id,
                slots: &dad_loci[i],
            },
            maternal_rule: m_rule,
            paternal_rule: p_rule,
            master_seed: mseed,
        })
        .map_err(ctx(format!("pedigree.{}/{}", member.id, base.pack.id)))?;
        let (locus, slots, ev) = assemble_child_locus(base, inherited)?;
        events.extend(ev);
        out_slots.push(slots);
        out_loci.push(locus);
    }
    Ok((out_loci, out_slots))
}

fn assemble_child_locus(
    base: &Locus,
    inherited: tralala_core::meiosis::InheritedLocus,
) -> Res<(Locus, Vec<ParentalAllele>, Vec<MeiosisEvent>)> {
    let refs = RefSlices {
        flank5: &base.flank5,
        body: &base.ref_padded[1..],
        flank3: &base.flank3,
    };
    let mut asm = assemble_all(&base.pack, &inherited.haplotypes, &base.build, &refs)?;
    let mut applied_snps: Vec<Vec<Snp>> = Vec::with_capacity(asm.len());
    for (a, raw) in asm.iter_mut().zip(inherited.flank_snps) {
        let kept: Vec<Snp> = raw
            .into_iter()
            .filter(|s| tralala_core::snp::position(a, &s.target).is_some())
            .collect();
        tralala_core::snp::apply(a, &kept).map_err(ctx(&a.name))?;
        applied_snps.push(kept);
    }
    let locus = Locus {
        pack: base.pack.clone(),
        build: base.build.clone(),
        flank5: base.flank5.clone(),
        flank3: base.flank3.clone(),
        chrom: base.chrom.clone(),
        chrom_len: base.chrom_len,
        ref_padded: base.ref_padded.clone(),
        copies: inherited.copies,
        paralog_scale: base.paralog_scale,
        haps: inherited.haplotypes,
        asm,
        snps: applied_snps,
        piece: base.piece.clone(),
        paralogs: base.paralogs.clone(),
    };
    Ok((locus, inherited.slots, inherited.events))
}

fn write_pedigree_truth(out: &Path, events: &[MeiosisEvent]) -> Res<()> {
    let mut tsv = String::from(
        "member\tsex\tlocus\tcopy\tparent\tparent_side\tparent_copy\tparent_units\tchild_units\tdelta\tdropped_interruptions\tmethylation\tnull_allele\n",
    );
    for e in events {
        let side = e.parent_side.map_or(".", ParentSide::as_str);
        let pcopy = e
            .parent_copy
            .map_or_else(|| ".".to_owned(), |c| c.to_string());
        let meth = e
            .methylation
            .map_or_else(|| ".".to_owned(), |m| format!("{m:.4}"));
        let _ = writeln!(
            tsv,
            "{}\t{}\t{}\t{}\t{}\t{side}\t{pcopy}\t{}\t{}\t{}\t{}\t{meth}\t{}",
            e.member_id,
            e.sex,
            e.locus_id,
            e.child_copy,
            e.parent_id,
            e.parent_units,
            e.child_units,
            e.delta,
            e.dropped_interruptions,
            e.null_allele
        );
    }
    fs::write(out.join("pedigree_truth.tsv"), tsv).map_err(ctx(out.display()))
}
