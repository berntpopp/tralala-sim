#!/usr/bin/env python3
"""Build tralala locus packs (tralala-locus-pack/1) from merged drafts (tralala-locus-draft/1).

    python3 -I tools/build_pack.py --genome hg19=hg19.fa --genome hg38=hg38.fa --genome t2t=hs1.fa \
        [--builds hg38,...] [--out packs] [--check] ID...

The reference genome is the arbiter: each build's body interval is read from the FASTA (.fai seek)
and parsed in reference orientation into whole units; the draft's reference copies, motifs and
structures must agree with it. Identifiers are checked against tools/genefoundry-lookups.json.
Every pack field carries the provenance of the draft field it came from. Any problem is a hard
error; nothing is written unless every requested locus builds. --check compares instead of writing.
Supported draft classes: pure_str (batch 1) and interrupted_str (batch 2: chain fitted from the
reference alleles; batch 3: polyalanine GCN codon loci, tools/pack_codon.py) and motif_replacement
(batch 4: the reference allele plus allele classes, tools/pack_classes.py; interrupted_str loci with a
curated class map get opt-in classes the same way, issue #54), and any draft with a curated motifs.segments
(batch 5, complex/vntr and counted fixed spacers: tools/pack_segments.py). Others stop with
"class X not supported yet"; loci held back by maintainer decision are listed in EXCLUDED.
MONDO policy: each draft OMIM phenotype is kept on its OMIM exactMatch MONDO term, unless MONDO marks
that term obsoletion_candidate (then a reviewed exception in genefoundry-lookups.json "accepted", as GLS).
"""
import argparse
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I does not add the script dir
from pack_seq import (BuildError, Fasta, check_flank_codons, codon_structure, expand, fit_chain,  # noqa: E402,F401
                      parse_body, parse_codons, revcomp, rotations, split_literals, structure, tokenize)
from pack_draft import (CHAIN_NOTE, COMMIT, UCSC_DB, assays, attribution, clinvar, documented_units, genome_cite,  # noqa: E402,F401
                        interval, note, overlay_prov, population_chain, population_length, population_structure,
                        prov, value)
from pack_codon import codon_region, is_codon_locus  # noqa: E402
from pack_classes import base_length, class_ranges, floor_normal, has_classes, motif_classes, risk_zygosity, seg_id  # noqa: E402
import pack_segments  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
PLACEHOLDER = "ponytail: placeholder uniform over the normal band; replace with population pmf (issue #10)"
INHERITANCE = {"AD", "AR", "XD", "XR"}
CATEGORY_LABEL = {"normal": "normal", "intermediate": "intermediate", "pathogenic": "pathogenic",
                  "reduced_penetrance": "reduced_penetrance", "uncertain": "uncertain",
                  "questionable": "uncertain", "mutable_normal": "intermediate",
                  "full_penetrance": "pathogenic", "intermediate_reduced_penetrance": "reduced_penetrance",
                  "intermediate_incomplete_penetrance": "reduced_penetrance", "full_penetrance_pure": "pathogenic",
                  "intermediate_pure": "intermediate", "premutation": "premutation",
                  "contraction_pathogenic": "contraction_pathogenic", "risk": "risk",
                  # a second band of one label needs its own key (v0.2.0 design 4.2: DM2, FRDA)
                  "uncertain_normal_mutable": "uncertain", "uncertain_premutation_pathogenic": "uncertain",
                  "borderline": "intermediate"}
# Conditional or overlapping categories a band list cannot express; left out and reported.
CATEGORY_DROP = {"rule", "sex_rule", "normal_if_cat_interrupted", "als_risk_tag", "recessive_homozygous"}
# Loci held back by maintainer decision: no pack until the reason is resolved.
EXCLUDED = {"CPEO_POLG": "held back (issue #53): evidence Disputed, no inheritance, no pathogenic range, and the "
                         "only normal length is 10; no pack until real length or disease data exists"}
REGION_TYPE = [(r"^Coding(,| )", "coding_exon"), (r"^5' UTR$", "five_prime_utr"), (r"^3' UTR$", "three_prime_utr"),
               (r"^Intron \d+$", "intron"), (r"^Exon \d+ of lncRNA", "noncoding_exon")]
# model.engine_features: prefix -> pack field it is normalised into, or None (no schema field yet).
FEATURES = {
    "sex_dependent_copy_number": "chrom_class", "label_set_refuted": "diseases/association+bands",
    "biallelic_genotype_preset": "ranges/zygosity_rule", "categorical_length_model": "segments/length",
    "frame_rule_classification": "ranges/bands", "bidirectional_length_model": "ranges/bands",
    "phenotype_by_length_lookup": "ranges/bands/phenotype", "gene_strand_minus": "identity/strand",
    "segment_grammar": None, "methylation": None, "mosaicism": None, "somatic_mosaicism": None,
    "protein_consequence": None, "diploid_genotype_classification": None, "gc_bias_coverage": None,
    "gc_extreme_coverage_bias": None, "very_long_alleles": None, "large_expansion_lengths": None,
    "strand_aware_motif": None, "antisense_transcript_annotation": None,
    "paralog_aware_background": None, "reduced_penetrance_label": None,
    "optional_interruption_state": None, "x_linked_ploidy": "chrom_class",
    "biallelic_genotype_label": "ranges/zygosity_rule", "per_build_reference_allele": "builds/reference_allele",
    "risk_allele_label": None, "variant_catalog_in_unit_snv": None, "germline_instability": None,
    "allele_level_interruption_flag": None, "paternal_expansion_bias": None, "x_inactivation_skew_metadata": None,
    "interruption_states": None, "homopolymer_adjacent_flank": None, "ordered_segments": None,
    "allele_class_level": None, "methylation_attribute": None, "somatic_mosaicism_mixture": None, "gc_bias": None,
    "allele_motif_class": None, "penetrance_depends_on_motif": None, "purity_dependent_classification": None,
    "somatic_instability": None, "gc_bias_in_amplicon_model": None, "interruption_loss_class": None,
    "anticipation": None, "two_state_markov": None, "phase_shift_fragments": None, "label_set_limited": None,
    "codon_alphabet": "units", "in_frame_dup_of_ref_window": None, "zygosity_dependent_pathogenicity": None,
    "sub_unit_frameshift_indels": None, "multi_tract_locus": None, "genotype_dependent_label": None,
    "x_inactivation_skew": None, "build_dependent_strand": "builds/reverse",
    "per_class_unit_length": "allele_classes/segments", "per_class_length_model": "allele_classes/segments/length",
    "ancestry_keyed_class_priors": "allele_classes/weight", "recessive_genotype_rule": "ranges/zygosity_rule",
    "multi_state_segment": None, "strand_aware_segment_order": "allele_classes/segments",
    "motif_specific_instability": None, "maternal_expansion_bias": None, "micro_rearrangement": None,
    "fixed_position_interruption": "segments/chain", "variable_unit_length interruption": None,
    "build_specific_reference_length": "builds/reference_allele", "reference_interruptions_by_position": "segments/chain",
    "rare insertion segments": None, "build_specific_reference_structure": "builds/reference_allele",
    "purity_based_labelling": None, "somatic_mosaic_interruptions": None, "flank_haplotype_variation": None,
    "insertion_segment_grammar": "allele_classes/segments", "kb_scale_length_model": None,
    "paternal_instability": None, "linker_segment": None, "paralog_mappability": None, "biallelic_expansion": None,
} | pack_segments.FEATURES


class Lookups:
    def __init__(self, path):
        self.by_key = {}
        for e in json.loads(Path(path).read_text())["lookups"]:
            a = e["arguments"]
            self.by_key[(e["tool"], a.get("query", a.get("term")))] = e
        self.exceptions = {(x["locus"], x["omim"]): x for x in json.loads(Path(path).read_text()).get("accepted", [])}
        for x in self.exceptions.values():
            if not x.get("reason") or not x.get("evidence"):
                raise BuildError(f"accepted exception for {x['locus']} needs a reason and evidence")

    def accepted(self, locus, omim):
        return self.exceptions.get((locus, omim))

    def get(self, tool, query):
        e = self.by_key.get((tool, query))
        if not e or "error_code" in e["result"]:
            raise BuildError(f"GeneFoundry lookup {tool}({query}) missing from tools/genefoundry-lookups.json")
        res = e["result"]
        p = {"source": "GeneFoundry/" + tool.split("_")[0], "tool": tool, "id": res.get("hgnc_id") or res.get("mondo_id"),
             "request_id": e["request_id"], "date": e["date"]}
        return res, dict(p, mondo_version=res["mondo_version"]) if "mondo_version" in res else p


def build_identity(d, oid, lk, P):
    gene, pg = value(d, "identity.gene")
    hgnc, ph = value(d, "identity.hgnc_id")
    strand, ps = value(d, "identity.gene_strand")
    res, gf = lk.get("hgnc_resolve_symbol", gene)
    if res["approved_symbol"] != gene or res["hgnc_id"] != hgnc:
        raise BuildError(f"identity: draft {gene}/{hgnc} != GeneFoundry {res['approved_symbol']}/{res['hgnc_id']}")
    omim_gene, _ = value(d, "identity.omim_gene")
    xref, _ = lk.get("hgnc_get_gene_cross_references", hgnc)
    if sorted(omim_gene) != sorted(xref["omim_id"]):  # verified only: the schema has no gene OMIM field
        raise BuildError(f"identity.omim_gene {omim_gene} != GeneFoundry {xref['omim_id']}")
    if strand not in ("+", "-"):
        raise BuildError(f"identity: strand {strand!r}")
    ident = {"gene": gene, "hgnc_id": hgnc, "strand": strand}
    P["/identity/gene"], P["/identity/hgnc_id"], P["/identity/strand"] = pg + [gf], ph + [gf], ps
    mane, pm = value(d, "identity.mane_select")
    if mane is None:
        P["/identity"] = pm + [note("tralala build_pack", "no MANE Select transcript; mane_select omitted")]
    else:
        ids = list(mane.values()) if isinstance(mane, dict) else list(mane)
        ens = [i for i in ids if i.startswith("ENST")]
        ref = [i for i in ids if i.startswith("NM_") or i.startswith("NR_")]
        if len(ens) != 1 or len(ref) != 1 or len(ids) != 2:
            raise BuildError(f"identity.mane_select: cannot split {mane!r} into one ENST and one RefSeq id")
        ident["mane_select"], ident["refseq_select"] = ens[0], ref[0]
        P["/identity/mane_select"] = P["/identity/refseq_select"] = pm
    loc, pl = value(d, "identity.location_in_gene")
    conflict = any(c.get("path") == "identity.location_in_gene" for c in d.get("conflicts") or [])
    rt = next((t for rx, t in REGION_TYPE if re.search(rx, loc)), None)
    if rt and not conflict and " or " not in loc:
        ident["region_type"] = rt
        P["/identity/region_type"] = pl + [note("tralala build_pack", f"mapped from location_in_gene {loc!r}")]
    return ident


def build_diseases(d, oid, lk, P):
    name, pname = value(d, "disease.disease")
    mondos, pmo = value(d, "disease.mondo") if d["disease"].get("mondo", {}).get("value") else ([], [])
    omims, pom = value(d, "disease.omim") if d["disease"].get("omim", {}).get("value") else ([], [])
    evidence, pe = value(d, "disease.evidence")
    assoc_t, pa = value(d, "disease.association_type")
    ev = {"Refuted": "refuted", "Disputed": "disputed"}.get(evidence[0] if len(evidence) == 1 else None)
    # A risk-only locus (STRchive association Risk, no Mendelian disease) carries no inheritance: "unknown".
    assoc = ev or ("mendelian" if "Mendelian" in assoc_t else "risk" if assoc_t == ["Risk"] else None)
    if not assoc:
        raise BuildError(f"disease association {assoc_t!r} / evidence {evidence!r} not supported")
    moi, pi = (["unknown"], pa + [note("tralala build_pack", "risk, no inheritance in the draft: unknown")]) \
        if assoc == "risk" and "inheritance" not in d["disease"] else value(d, "disease.inheritance")
    if not moi or len(moi) != 1 or moi[0] not in INHERITANCE | {"unknown"} or (moi[0] == "unknown" and assoc != "risk"):
        raise BuildError(f"disease.inheritance {moi!r}: exactly one of {sorted(INHERITANCE)} supported")
    mondo_ids = [f"MONDO:{m}" for m in mondos]
    if omims and not mondo_ids:
        raise BuildError("disease: OMIM without MONDO")
    terms = {m: lk.get("mondo_get_disease", m) for m in mondo_ids}
    omim_of = {}
    for o in omims:  # each draft OMIM must be an exactMatch xref of exactly one draft MONDO term
        hits = [m for m, (res, _) in terms.items() if o in res["omim_exact_match"]]
        acc = lk.accepted(oid, o)  # reviewed exception: OMIM kept on a non-exactMatch MONDO term
        if not hits and acc and acc["mondo"] in terms:
            hits = [acc["mondo"]]
        if len(hits) != 1:
            raise BuildError(f"disease: OMIM:{o} is an exactMatch xref of {hits or 'none'} of the draft MONDO "
                             f"terms {mondo_ids} (GeneFoundry mondo_get_disease)")
        omim_of[hits[0]] = o
    out = []
    for i, m in enumerate(mondo_ids or [None]):
        base = f"/diseases/{i}"
        entry = {"inheritance": moi[0], "association": assoc}
        if m:
            res, gf = terms[m]
            entry["mondo"] = m
            P[base + "/mondo"] = pmo + [gf]
            if len(mondo_ids) > 1:  # STRchive gives one combined name; use the MONDO label per disease
                entry["name"] = res["name"]
                P[base + "/name"] = [gf, note("tralala build_pack", f"STRchive name {name!r} covers {len(mondo_ids)} MONDO terms")]
            if m in omim_of:
                entry["omim"] = omim_of[m]
                acc = lk.accepted(oid, omim_of[m])
                why = f"accepted exception: {acc['reason']} Evidence: {'; '.join(acc['evidence'])}" if acc else f"OMIM:{omim_of[m]} exactMatch xref of {m}"
                P[base + "/omim"] = pom + [dict(gf, note=why)]
        if "name" not in entry:
            entry["name"] = name
            P[base + "/name"] = pname
        P[base + "/inheritance"] = pi
        P[base + "/association"] = pa + pe + ([note("tralala build_pack", f"STRchive evidence {evidence[0]}: association {assoc}")] if ev else [])
        out.append(entry)
    out += extra_diseases(d, lk, P, out)
    return out, moi[0], ev, "/".join(evidence)


def extra_diseases(d, lk, P, prior):
    """Curated further disease entries (overlay disease.additional: mondo, inheritance, association,
    optional omim). The name is the MONDO label from GeneFoundry, or the name of an earlier entry with
    the same MONDO (one disease with a second inheritance, e.g. AD and AR OPMD); never free text."""
    if "additional" not in d["disease"]:
        return []
    extra, px = value(d, "disease.additional")
    out = []
    for i, e in enumerate(extra, len(prior)):
        if not {"mondo", "inheritance", "association"} <= set(e) <= {"mondo", "inheritance", "association", "omim"} \
                or e["inheritance"] not in INHERITANCE | {"unknown"} or e["association"] not in ("mendelian", "risk", "modifier"):
            raise BuildError(f"disease.additional entry {e!r}: needs mondo, inheritance and association (omim optional)")
        res, gf = lk.get("mondo_get_disease", e["mondo"])
        if "omim" in e and e["omim"] not in res["omim_exact_match"]:
            raise BuildError(f"disease.additional: OMIM:{e['omim']} is not an exactMatch xref of {e['mondo']}")
        same = [x for x in prior + out if x.get("mondo") == e["mondo"]]
        if any(x["inheritance"] == e["inheritance"] for x in same):
            raise BuildError(f"disease.additional: {e['mondo']} with {e['inheritance']} is already an entry")
        out.append({"name": same[0]["name"] if same else res["name"], "mondo": e["mondo"],
                    **({"omim": e["omim"]} if "omim" in e else {}), "inheritance": e["inheritance"],
                    "association": e["association"]})
        if "omim" in e:
            P[f"/diseases/{i}/omim"] = px + [dict(gf, note=f"OMIM:{e['omim']} exactMatch xref of {e['mondo']}")]
        for k in ("name", "mondo"):
            P[f"/diseases/{i}/{k}"] = px + [gf]
        P[f"/diseases/{i}/inheritance"] = P[f"/diseases/{i}/association"] = px
    return out


def check_motifs(d, unit, strand, cls=None):
    """Draft motif strings (some in gene orientation) must be rotations of the parsed reference unit.
    motif_replacement: pathogenic motifs differ from the reference unit; pack_classes checks them."""
    k = len(unit)
    mlen, _ = value(d, "motifs.motif_len")
    if mlen != k:
        raise BuildError(f"motifs.motif_len {mlen} != parsed unit length {k}")
    gene_unit = unit if strand == "+" else revcomp(unit)
    if cls == "motif_replacement":
        return gene_unit
    for field, want in (("pathogenic_motif_reference_orientation", unit),
                        ("pathogenic_motif_gene_orientation", gene_unit)):
        got, _ = value(d, "motifs." + field)
        if len(got) != 1 or got[0] not in rotations(want):
            raise BuildError(f"motifs.{field} {got!r} is not a rotation of {want} (strand {strand})")
    return gene_unit


def build_coords(d, oid, b, fa, motif, alphabet, P):
    """Parse one build's interval; returns (build block, unit, copies, trimmed bases, genome cite)."""
    chrom, s, e, p = interval(d, oid, b)
    k = len(motif)
    seq = fa.fetch(chrom, s, e)
    try:
        unit, n, toks, tl, tr = parse_body(seq, fa.fetch(chrom, s - 2 * k, s), fa.fetch(chrom, e, e + 2 * k), motif,
                                           alphabet)
    except BuildError as err:
        raise BuildError(f"{b} {chrom}:{s}-{e}: {err}") from None
    s2, e2 = s + tl, e - tr
    gcite = genome_cite(b, fa, chrom, s2, e2)
    if tl or tr:
        p.append(note("tralala build_pack", f"trimmed {s}-{e} to whole {unit} units {s2}-{e2}; partial unit "
                      f"bases {seq[:tl]!r} (left) and {seq[len(seq) - tr:]!r} (right) stay in the reference flank"))
    P[f"/builds/{b}"] = p + [gcite]
    return {"chrom": chrom, "start0": s2, "end": e2}, unit, n, toks, tl + tr, gcite


def check_ref_allele(d, oid, b, unit, n, toks, trimmed, strand, normal_band, gcite, P, mode=None):
    """n = counted copies (pure units, or all units when mode is 'total'). mode None = pure_str."""
    ra = (d.get("reference_alleles") or {}).get(b)
    if not ra:
        raise BuildError(f"{b}: reference_alleles.{b} missing in draft")
    errs = []
    k, draft, struct = len(unit), ra.get("copies"), structure(unit, toks)
    pure = len(toks) == 1
    counted = {"total": "all units", "pure": f"pure {unit} units", None: f"{unit} units"}[mode]
    partial = bool(trimmed) and draft is not None and abs(draft - (n + trimmed / k)) < 0.01
    if draft != n and not partial:
        errs.append(f"{b}: reference copies draft {draft} != genome {n} counted {counted} ({struct})")
    if mode is None and ra.get("interruptions") and pure:  # literals depend on the unit phase, so check presence only
        errs.append(f"{b}: draft interruptions {ra.get('interruptions')} vs genome {struct}")
    m = re.match(r"\(([ACGT]+)\)(\d+)", ra.get("structure", ""))
    if pure and m and (int(m[2]) != n or (m[1] != unit and revcomp(m[1]) != unit)):
        errs.append(f"{b}: draft structure {ra['structure']!r} disagrees with genome {struct}")
    lo, hi = normal_band or (None, None)
    normal = lo <= n <= hi if normal_band else ra.get("normal")
    if normal is None:
        errs.append(f"{b}: no normal band and no draft reference_alleles.{b}.normal")
    elif ra.get("normal") is not None and ra["normal"] != normal:
        errs.append(f"{b}: draft normal={ra['normal']} but {n} is {'in' if normal else 'outside'} "
                    f"the normal band {lo}-{hi}")
    if errs:
        raise BuildError("\n  ".join(errs))
    out = {"copies": n, "normal": normal, "structure": struct}
    if not pure and mode is None:  # pure_str: the pure chain cannot reach this reference
        out["tiles_cleanly"] = False
        out["note"] = "interrupted reference allele; copies count the pure units; the simulated chain is pure"
    gene = f"; gene orientation {structure(revcomp(unit), [t if isinstance(t, int) else revcomp(t) for t in toks[::-1]])}" \
        if strand == "-" else ""
    P[f"/builds/{b}/reference_allele"] = [
        dict(gcite, note=f"parsed {struct} in reference orientation{gene}" + (f"; copies = {counted}" if mode else "")),
        dict(overlay_prov(oid, f"reference_alleles.{b}"),
             note=f"draft copies {draft}" + (" (includes a partial unit, trimmed)" if partial else ""))]
    return out


def length_model(d, P):
    pop = population_length(d, P, ["body"])  # segment 0 is 'body' on this path
    if pop:
        return pop[1]
    lo, plo = value(d, "length_model.benign_min")
    hi, phi = value(d, "length_model.benign_max")
    P["/segments/0/length"] = plo + phi + [note("tralala design", PLACEHOLDER)]
    if lo == 0:  # the normal band keeps 0; the engine samples at least one unit
        P["/segments/0/length"].append(note("tralala design", "sampling floor 1 unit: the band starts at 0, a repeat has at least 1 unit"))
        lo = 1
    return {"kind": "uniform", "min": lo, "max": hi}


def pair(d, a):
    have = [f"{a}_{x}" in d["length_model"] for x in ("min", "max")]
    if not any(have):
        return None
    if not all(have):
        raise BuildError(f"length_model has only one of {a}_min/{a}_max: a band needs both ends")
    lo, plo = value(d, f"length_model.{a}_min")
    hi, phi = value(d, f"length_model.{a}_max")
    return lo, hi, plo + phi


def build_bands(d, k, refuted, level, P, info):
    """Classification bands from length_model; returns (bands, (benign_min, benign_max))."""
    lm = d["length_model"]
    normal, path = pair(d, "benign"), pair(d, "pathogenic")
    bands = []  # [label, min, max, phenotype, provenance]
    if "categories" in lm:
        cats, pc = value(d, "length_model.categories")
        for key, rng in sorted(cats.items()):
            if key in CATEGORY_DROP:
                if key not in ("rule", "sex_rule"):
                    info.append(f"category {key} {rng} left out (conditional or overlapping)")
                continue
            if key not in CATEGORY_LABEL:
                raise BuildError(f"length_model.categories: unknown category {key!r}")
            label = CATEGORY_LABEL[key]
            bands.append([label, rng[0], rng[1], None,
                          pc + ([note("tralala build_pack", f"category {key!r} -> {label}")] if label != key else [])])
    elif "pathogenic_rule" in lm:
        rule, pr = value(d, "length_model.pathogenic_rule")
        want = f"((copies-{normal[0]})*{k}) % 3 != 0"
        if rule.get("class") != "frameshift_lof" or rule.get("when") != want or normal[0] != normal[1]:
            raise BuildError(f"length_model.pathogenic_rule {rule!r} not supported")
        bands.append(["normal", normal[0], normal[1], None, normal[2]])
        path = None
        for c in rule["observed_copies"]:
            if (c - normal[0]) * k % 3:
                bands.append(["pathogenic", c, c, "frameshift (loss of function)",
                              pr + [note("tralala build_pack", "frame rule applied to the observed copy numbers only")]])
    else:
        for label, a in (("contraction_pathogenic", "contraction_pathogenic"), ("normal", "benign"),
                         ("intermediate", "intermediate"), ("premutation", "premutation"), ("pathogenic", "pathogenic")):
            if pair(d, a):
                lo, hi, p = pair(d, a)
                bands.append([label, lo, hi, None, p])
    if "phenotype_by_length" in lm:
        pbl, pp = value(d, "length_model.phenotype_by_length")
        split = []
        for key, pheno in pbl.items():
            lo, hi = (int(x) for x in (key.split("-") if "-" in key else (key, key)))
            home = [b for b in bands if b[1] <= lo and hi <= b[2]]
            if len(home) != 1:
                raise BuildError(f"phenotype_by_length {key}: not inside exactly one band")
            split.append([home[0][0], lo, hi, None if pheno == "normal" else pheno, home[0][4] + pp])
        if sorted((b[0], n) for b in split for n in range(b[1], b[2] + 1)) != \
                sorted((b[0], n) for b in bands for n in range(b[1], b[2] + 1)):
            raise BuildError("phenotype_by_length does not tile the bands exactly")
        bands = split
    bands.sort(key=lambda b: b[1])
    for a, b in zip(bands, bands[1:]):
        if a[2] >= b[1]:
            raise BuildError(f"bands overlap: {a[:3]} and {b[:3]}")
    if not any(b[0] == "normal" and (b[1], b[2]) == normal[:2] for b in bands):
        raise BuildError(f"no normal band equal to benign_min/max {normal[:2]}")
    pb = [b for b in bands if b[0] == "pathogenic"]
    if not pb and "categories" in lm and bands[-1][1] > normal[1]:
        # Explicit categories without a pathogenic band (e.g. risk or reduced penetrance at the top): the highest
        # band is open-ended, as a pathogenic one would be.
        bands[-1][4] = bands[-1][4] + [note("tralala build_pack", f"open-ended top band; categories end at {bands[-1][2]}")]
        bands[-1][2] = None
    elif not pb or (path and pb[0][1] != path[0]):
        raise BuildError(f"lowest pathogenic band {pb[0][1] if pb else None} != pathogenic_min {path and path[0]}")
    if path and pb and pb[-1][1] > normal[1]:  # STRchive pathogenic_max is the largest reported allele, not a limit
        pb[-1][4] = pb[-1][4] + [note("tralala build_pack", f"open-ended; reported pathogenic_max {pb[-1][2]}")]
        pb[-1][2] = None
    for b in pb:
        b[4] = b[4] + [note("tralala build_pack", f"STRchive evidence level {level}")]
        if refuted:
            b[0] = "uncertain"
            b[4] = b[4] + [note("tralala build_pack", f"reported label pathogenic; evidence {level}, so not emitted")]
    for b in pb:  # same label as COMP's explicit contraction band, whatever the draft calls it
        if b[0] == "pathogenic" and b[2] is not None and b[2] < normal[0]:
            b[0] = "contraction_pathogenic"
            b[4] = b[4] + [note("tralala build_pack", "reported as pathogenic; below the normal band, so contraction_pathogenic")]
    for a, b in list(zip(bands, bands[1:])):  # never invent a boundary inside a gap
        if b[1] > a[2] + 1:
            bands.append(["uncertain", a[2] + 1, b[1] - 1, None, [note("tralala build_pack", "gap between reported ranges")]])
    bands.sort(key=lambda b: b[1])
    out = []
    for i, (label, lo, hi, pheno, p) in enumerate(bands):
        out.append({"label": label, "min": lo, "max": hi, **({"phenotype": pheno} if pheno else {})})
        P[f"/ranges/bands/{i}"] = p
    return out, normal[:2]


def engine_features(d):
    kept, dropped = [], []
    for f in d["model"].get("engine_features", []):
        key = f.split("(")[0].strip()
        if key not in FEATURES:
            raise BuildError(f"model.engine_features {f!r} is not classified in build_pack.FEATURES")
        if FEATURES[key]:
            kept.append(f"{f} -> {FEATURES[key]}")
        else:
            dropped.append(f)
    return kept, dropped


def build_pack(oid, d, genomes, builds, lk):
    if d.get("schema") != "tralala-locus-draft/1" or d.get("strchive_id") != oid:
        raise BuildError("not a tralala-locus-draft/1 for this id")
    if oid in EXCLUDED:
        raise BuildError(f"excluded from the catalogue: {EXCLUDED[oid]}")
    if oid in pack_segments.STOPPED:
        raise BuildError(f"not buildable yet: {pack_segments.STOPPED[oid]}")
    cls = d["model"]["class"]
    if "segments" in d["motifs"]:
        return segmented_pack(oid, d, cls, genomes, builds, lk)
    if cls not in ("pure_str", "interrupted_str", "motif_replacement"):
        raise BuildError(f"class {cls} not supported yet")
    motif, pmotif = value(d, "motifs.reference_motif_reference_orientation")
    codon = cls == "interrupted_str" and is_codon_locus(d, motif)
    if cls != "pure_str":
        class_stops(d, codon, builds)
    if len(motif) != 1 or not re.fullmatch("[ACGTN]+" if codon else "[ACGT]+", motif[0]):
        raise BuildError(f"reference motif {motif!r}: one ACGT motif expected")
    features, info = engine_features(d), []
    P = {"/id": value(d, "identity.id")[1], "/repeat_class": [overlay_prov(oid, "model.class")]}
    omitted_builds(d, oid, builds, P)
    ident = build_identity(d, oid, lk, P)
    diseases, moi, refuted, level = build_diseases(d, oid, lk, P)
    banded = cls != "motif_replacement" or one_motif_classes(d, motif[0])
    bands, normal_band = build_bands(d, len(motif[0]), refuted, level, P, info) if banded else \
        (None, pair(d, "benign") and pair(d, "benign")[:2])
    missing = sorted(set(builds) - set(genomes)) + [f"coordinates.{b}" for b in builds if b not in d["coordinates"]]
    if missing:
        raise BuildError(f"no --genome or draft {missing}")
    if codon:
        blocks, chain, used, conv_default = codon_region(d, oid, builds, genomes, ident["strand"], normal_band, pmotif, P, info)
        mode = None
    else:
        blocks, chain, used, conv_default, mode = str_region(d, oid, cls, motif, pmotif, builds, genomes, ident,
                                                             normal_band, P, info)
    chroms = {blk["chrom"] for blk in blocks.values()}
    if len(chroms) != 1:
        raise BuildError(f"builds on different chromosomes {sorted(chroms)}")
    chrom = chroms.pop().removeprefix("chr")
    chrom_class = {"X": "X", "Y": "Y", "M": "MT", "MT": "MT"}.get(chrom, "autosome")
    P["/chrom_class"] = [note("tralala build_pack", f"from chromosome chr{chrom} of every build")]
    seg = {"id": "body", "kind": "repeat", "length": length_model(d, P) if normal_band else base_length(d, blocks, P),
           "chain": chain}
    segs, classes, ids = [seg], [], ["body"]
    if cls == "motif_replacement" or (cls == "interrupted_str" and has_classes(d)):
        unit = next(iter(chain["start"]))  # every reference allele starts with a whole reference unit
        classes, n_seg, cused = motif_classes(d, unit, motif[0], ident["strand"], P, info, seg["length"],
                                              bands is not None)
        used |= cused
        ids = [seg_id(i) for i in range(n_seg)]
        for i in range(1, n_seg):
            segs.append({"id": ids[i], "kind": "fixed", "sequence": ""})
            P[f"/segments/{i}"] = [note("tralala build_pack", f"empty placeholder; allele classes with {n_seg} ordered "
                                        "segments replace it")]
    conv_field = next((f for f in ("count_convention", "counting_convention") if f in d["length_model"]), None)
    if conv_field:
        conv, P["/count_convention"] = value(d, f"length_model.{conv_field}")
    else:
        conv, P["/count_convention"] = conv_default, list(pmotif)
    if mode:
        P["/count_convention"] = P["/count_convention"] + [note("tralala build_pack", f"reference copies count {mode} units")]
    if "zygosity_rule" in d["length_model"]:  # curated: a risk locus with no inheritance (one allele confers risk)
        if (zyg := value(d, "length_model.zygosity_rule"))[0] not in ("monoallelic", "biallelic"):
            raise BuildError(f"length_model.zygosity_rule {zyg[0]!r}: monoallelic or biallelic")
        zyg, P["/ranges/zygosity_rule"] = zyg
    else:
        zyg = "monoallelic" if moi in ("AD", "XD") else "biallelic"
        P["/ranges/zygosity_rule"] = [note("tralala build_pack", f"{moi} -> {zyg}" + (
            "; X-linked recessive: every X copy (one in XY)" if moi == "XR" else ""))] + P["/diseases/0/inheritance"]
    P["/ranges/counted_segments"] = [note("tralala design", "single repeat segment")] if ids == ["body"] else \
        [note("tralala build_pack", "every segment id: the bands count the total units of the allele, every class")]
    ranges = {"bands": bands, "counted_segments": ids, "zygosity_rule": zyg} if bands is not None else \
        class_ranges(d, classes, unit, ids, zyg, P, seg["length"])
    ranges = risk_zygosity(d, ranges, P)
    if classes:
        conv += f"; allele classes replace {ids} with their own units"
    P["/flank_bp"] = [note("tralala design", "1 kb default; run config may override")]
    P["/unit_orientation"] = [note("tralala build_pack", "units in reference orientation, verified against the genome")]
    cv, am = clinvar(d, P), assays(d, P, genomes, blocks, 1000)
    pack = {
        "schema": "tralala-locus-pack/1", "id": oid, "version": "0.1.0", "licence": "CC-BY-4.0",
        "attribution": attribution(oid, P), **({"clinvar": cv} if cv else {}),
        "repeat_class": cls, "identity": ident, "diseases": diseases, "chrom_class": chrom_class,
        "count_convention": conv, "unit_orientation": "reference", "builds": blocks, "flank_bp": 1000,
        "units": {u: u for u in sorted(used)}, "segments": segs, **({"allele_classes": classes} if classes else {}),
        "ranges": ranges, **({"assays": am} if am else {}), "provenance": P,
    }
    return pack, features, info


def segmented_pack(oid, d, cls, genomes, builds, lk):
    """complex / vntr loci (and STRs with a counted fixed spacer) from motifs.segments: tools/pack_segments.py."""
    features, info = engine_features(d), []
    P = {"/id": value(d, "identity.id")[1], "/repeat_class": [overlay_prov(oid, "model.class")]}
    omitted_builds(d, oid, builds, P)
    ident = build_identity(d, oid, lk, P)
    diseases, moi, refuted, level = build_diseases(d, oid, lk, P)
    bands, normal_band = build_bands(d, 3, refuted, level, P, info)
    pack = pack_segments.build(oid, d, cls, genomes, builds, P, info, ident, diseases, moi, bands, normal_band)
    return pack, features, info


def one_motif_classes(d, motif):
    """Length bands apply to a motif_replacement locus only if every draft class uses the reference
    motif alone (then the draft ranges count the same units as segment 'body')."""
    acs = d["motifs"].get("allele_classes", {}).get("value")
    units = {s.get("unit") for c in (acs.values() if isinstance(acs, dict) else []) for s in c.get("segments", [])}
    return bool(units) and units <= set(rotations(motif) + rotations(revcomp(motif))) and pair(d, "benign") is not None


def str_region(d, oid, cls, motif, pmotif, builds, genomes, ident, normal_band, P, info):
    """pure_str / interrupted_str body: parse every build into motif units; returns (blocks, chain,
    used units, count convention default, count mode)."""
    documented = documented_units(d, ident["strand"]) if cls != "pure_str" else {}
    parsed, errs = {}, []
    for b in builds:
        try:
            parsed[b] = build_coords(d, oid, b, genomes[b], motif[0], set(documented) if documented or
                                     cls != "pure_str" else None, P)
        except BuildError as e:
            errs.append(str(e))
    if errs:
        raise BuildError("\n  ".join(errs))
    units = {u for _, u, _, _, _, _ in parsed.values()}
    if len(units) != 1:
        raise BuildError(f"builds parse to different unit phases {sorted(units)}")
    unit = units.pop()
    mode = count_mode(d, unit, parsed) if cls != "pure_str" else None
    blocks = {}
    for b, (blk, _, n, toks, trimmed, gcite) in parsed.items():
        copies = len(expand(unit, toks)) if mode == "total" else n
        try:
            blk["reference_allele"] = check_ref_allele(d, oid, b, unit, copies, toks, trimmed, ident["strand"],
                                                       normal_band, gcite, P, mode)
        except BuildError as e:
            errs.append(str(e))
        blocks[b] = blk
    if errs:
        raise BuildError("\n  ".join(errs))
    gene_unit = check_motifs(d, unit, ident["strand"], cls)
    P["/units"] = pmotif + [note("tralala build_pack", f"reference orientation; gene orientation {gene_unit}")]
    if unit != motif[0]:
        P["/units"].append(note("tralala build_pack", f"{unit} is the rotation of {motif[0]} that tiles the interval"))
    if cls == "pure_str" or (cls == "motif_replacement" and all(len(p[3]) == 1 for p in parsed.values())):
        chain, used = {"start": {unit: 1.0}, "transitions": {unit: {unit: 1.0}}, "end_states": [unit]}, {unit}
        P["/segments/0"] = pmotif + [note("tralala build_pack", f"pure {unit} self-loop")]
    else:
        seqs = {b: expand(unit, p[3]) for b, p in sorted(parsed.items())}
        chain, used = fit_chain(list(seqs.values())), {u for s in seqs.values() for u in s}
        r = rotations(motif[0]).index(unit)
        doc_used = sorted(a for a in documented if {a, a[r:] + a[:r]} & (used - {unit}))
        for a in sorted(set(documented) - set(doc_used) - {motif[0], unit}):
            info.append(f"documented unit {a} is in no reference allele: no transition (candidate zero-weight allele class)")
        P["/segments/0"] = pmotif + [q for a in doc_used for q in documented[a]] + [
            note("tralala build_pack", CHAIN_NOTE),
            note("tralala build_pack", "fitted from " + "; ".join(f"{b} {structure(unit, parsed[b][3])}" for b in sorted(parsed)))
        ] + [parsed[b][5] for b in sorted(parsed)]
        P["/units"] += [q for a in doc_used for q in documented[a] if q not in P["/units"]]
    pc = population_chain(d, P, ["body"], used)
    if pc:
        chain = pc[1]
        P["/segments/0"] = [q for q in P["/segments/0"] if q.get("note") != CHAIN_NOTE] + [
            note("tralala build_pack", "chain from motifs.population_chain, replacing the reference fit")]
    ps_note = population_structure(d, P, sorted(blocks), used)
    for blk in blocks.values() if ps_note else ():
        ra = blk["reference_allele"]
        ra["note"] = "; ".join(x for x in (ra.get("note"), ps_note) if x)
    conv = f"pure {unit} units of segment 'body' (gene orientation {gene_unit})" if mode != "total" else \
        f"all units of segment 'body' ({unit} and interruptions; gene orientation {gene_unit})"
    return blocks, chain, used, conv, mode


def omitted_builds(d, oid, builds, P):
    """Record in /builds provenance why any draft build is absent from the requested builds (e.g. issue #6)."""
    caveat, pc = value(d, "notes.reference_caveats") if "reference_caveats" in d.get("notes", {}) else ({}, [])
    for b in sorted(set(d.get("coordinates") or {}) & set(UCSC_DB) - set(builds)):
        why = (caveat.get(b) if isinstance(caveat, dict) else None) or \
            ((d.get("reference_alleles") or {}).get(b) or {}).get("note") or "not requested in --builds"
        P.setdefault("/builds", []).extend(
            [note("tralala build_pack", f"{b} omitted (built for {','.join(builds)} only): {why}",
                  file=f"04-loci/overlays/{oid}.overlay.json")] + pc)


def class_stops(d, codon, builds):
    """interrupted_str loci this builder must not force (reported, built elsewhere or after curation)."""
    if any("build_dependent_strand" in f for f in d["model"].get("engine_features", [])) and \
            not (codon and "gene_strand_by_build" in d["identity"]):
        # ponytail: reverse builds are read for codon loci only; upgrade: revcomp in build_coords too
        raise BuildError("build-dependent strand: needs identity.gene_strand_by_build on a codon locus")
    refs = d.get("reference_alleles") or {}
    for b in builds:
        ra = refs.get(b) or {}
        if "paralog" in str(ra.get("note", "")):
            raise BuildError(f"{b} coordinates point at a paralog ({ra['note']}; issue #6)")


def count_mode(d, unit, parsed):
    """'total' or 'pure' units, from the draft count convention, else from the draft reference copies."""
    lm = d["length_model"]
    text = str((lm.get("count_convention") or lm.get("counting_convention") or {}).get("value", "")).lower()
    mode = "total" if "total" in text else "pure" if "pure" in text else None
    if mode is None:
        fits = set()
        for b, (_, _, n, toks, trimmed, _) in parsed.items():
            draft, k = d["reference_alleles"][b].get("copies"), len(unit)
            ok = {m for m, c in (("pure", n), ("total", len(expand(unit, toks))))
                  if draft is not None and abs(draft - c - (trimmed / k if draft != c else 0)) < 0.01}
            fits.add(frozenset(ok))
        common = frozenset.intersection(*fits) if fits else frozenset()
        mode = "total" if "total" in common else "pure" if "pure" in common else "total"  # mismatch reported later
    interrupted = any(isinstance(t, str) for p in parsed.values() for t in p[3])
    if mode == "pure" and interrupted:
        raise BuildError("count convention counts pure units, but the reference alleles are interrupted and the "
                         "engine counts every unit of segment 'body'")
    return mode


def dump(pack):
    return json.dumps(pack, indent=1, sort_keys=True) + "\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ids", nargs="+")
    ap.add_argument("--genome", action="append", default=[], metavar="BUILD=FASTA")
    ap.add_argument("--builds", default="hg19,hg38,t2t")
    ap.add_argument("--drafts", default=ROOT / ".planning/research/04-loci/merged", type=Path)
    ap.add_argument("--lookups", default=ROOT / "tools/genefoundry-lookups.json", type=Path)
    ap.add_argument("--out", default=ROOT / "packs", type=Path)
    ap.add_argument("--check", action="store_true", help="compare with existing packs, write nothing")
    a = ap.parse_args()
    genomes = {}
    for g in a.genome:
        b, _, path = g.partition("=")
        if b not in UCSC_DB or not path:
            sys.exit(f"--genome {g!r}: expected one of {sorted(UCSC_DB)}=FASTA")
        genomes[b] = Fasta(path)
    lk, built, bad = Lookups(a.lookups), {}, 0
    for oid in a.ids:
        try:
            draft = json.loads((a.drafts / f"{oid}.json").read_text())
            pack, (kept, dropped), info = build_pack(oid, draft, genomes, a.builds.split(","), lk)
            floor_normal(pack)
            if par := draft.get("paralogs"):  # curated in the overlay (pack_merge copies it): background copies for `paralogs = true`
                pack["paralogs"], pack["provenance"]["/paralogs"] = par["entries"], par["provenance"]
        except (BuildError, FileNotFoundError) as e:
            print(f"{oid}: ERROR: {e}")
            bad += 1
            continue
        built[oid] = dump(pack)
        print(f"{oid}: ok; engine_features normalised {kept or '-'}; dropped {dropped or '-'}")
        for line in info:
            print(f"  {oid}: {line}")
    if bad:
        sys.exit(f"{bad} locus/loci failed; nothing written")
    for oid, text in built.items():
        path = a.out / oid / "pack.json"
        if a.check:
            if not path.exists() or path.read_text() != text:
                sys.exit(f"{path}: differs from a fresh build")
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text)
    print(f"{len(built)} pack(s) {'match' if a.check else 'written'}")


if __name__ == "__main__":
    main()
