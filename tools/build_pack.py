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
reference alleles). Others stop with "class X not supported yet".
"""
import argparse
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # python3 -I does not add the script dir
from pack_seq import (BuildError, Fasta, expand, fit_chain, parse_body,  # noqa: E402,F401
                      revcomp, rotations, split_literals, structure, tokenize)

ROOT = Path(__file__).resolve().parent.parent
COMMIT = "84a798a36d63c9916faa7f6a47c683342c60ec85"
UCSC_DB = {"hg19": "hg19", "hg38": "hg38", "t2t": "hs1"}
GENOME_URL = {"hg19": "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.fa.gz",
              "hg38": "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz",
              "t2t": "https://hgdownload.soe.ucsc.edu/goldenPath/hs1/bigZips/hs1.fa.gz"}
PLACEHOLDER = "ponytail: placeholder uniform over the normal band; replace with population pmf (issue #10)"
INHERITANCE = {"AD", "AR", "XD", "XR"}
CATEGORY_LABEL = {"normal": "normal", "intermediate": "intermediate", "pathogenic": "pathogenic",
                  "reduced_penetrance": "reduced_penetrance", "uncertain": "uncertain",
                  "questionable": "uncertain", "mutable_normal": "intermediate",
                  "full_penetrance": "pathogenic", "intermediate_reduced_penetrance": "reduced_penetrance",
                  "intermediate_incomplete_penetrance": "reduced_penetrance", "full_penetrance_pure": "pathogenic",
                  "intermediate_pure": "intermediate"}
# Conditional or overlapping categories a band list cannot express; left out and reported.
CATEGORY_DROP = {"rule", "sex_rule", "normal_if_cat_interrupted", "als_risk_tag", "recessive_homozygous"}
CHAIN_NOTE = ("ponytail: transitions fitted from the 3 reference alleles (hg19 and hg38 often identical); "
              "replace with population structures (issue #11)")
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
}


def documented_units(d, strand):
    """Interruption units the draft documents, in reference orientation -> provenance of the field."""
    m, out = d["motifs"], {}

    def add(seqs, gene, field):
        for s in seqs:
            if isinstance(s, str) and re.fullmatch("[ACGT]+", s):
                out.setdefault(revcomp(s) if gene and strand == "-" else s, prov(m[field], f"motifs.{field}"))
    for field, gene in (("interruption_reference_orientation", False), ("interruption_gene_orientation", True)):
        if field in m:
            add(m[field]["value"], gene, field)
    ua = m.get("unit_alphabet", {}).get("value")
    if isinstance(ua, list):  # a bare list is in gene orientation (codons)
        add(ua, True, "unit_alphabet")
    elif isinstance(ua, dict):
        for key, val in sorted(ua.items()):
            if key in ("reference_orientation", "interruptions_reference_orientation"):
                add(val, False, "unit_alphabet")
            elif key in ("gene_orientation", "interruptions_gene_orientation"):
                add(val, True, "unit_alphabet")
            elif key == "units" and isinstance(val, dict):
                add(sorted(val), not str(ua.get("orientation", "")).startswith("reference"), "unit_alphabet")
            elif key == "units":
                add(val, True, "unit_alphabet")
    return out


def prov(field, what):
    """Provenance list of a draft field ({value, provenance, confirmed_by}); hard error if absent."""
    if not isinstance(field, dict) or not field.get("provenance"):
        raise BuildError(f"{what}: draft field has no provenance")
    out = []
    for p in ([field["provenance"]] if isinstance(field["provenance"], dict) else field["provenance"]) + \
            field.get("confirmed_by", []):
        if "source" not in p:
            raise BuildError(f"{what}: provenance entry {p} has no source")
        if p.get("source") == "STRchive" and p.get("commit") != COMMIT:
            raise BuildError(f"{what}: STRchive provenance at commit {p.get('commit')}, expected {COMMIT[:8]}")
        if p not in out:
            out.append(dict(p))
    return out


def value(d, path, what=None):
    node = d
    for p in path.split("."):
        if not isinstance(node, dict) or p not in node:
            raise BuildError(f"draft field {path} missing")
        node = node[p]
    return node["value"], prov(node, what or path)


def note(src, text, **kw):
    return {"source": src, "note": text, **kw}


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


def overlay_prov(oid, field):
    return {"source": "tralala curation", "file": f"04-loci/overlays/{oid}.overlay.json", "field": field}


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
    moi, pi = value(d, "disease.inheritance")
    mondos, pmo = value(d, "disease.mondo") if d["disease"].get("mondo", {}).get("value") else ([], [])
    omims, pom = value(d, "disease.omim") if d["disease"].get("omim", {}).get("value") else ([], [])
    evidence, pe = value(d, "disease.evidence")
    assoc_t, pa = value(d, "disease.association_type")
    if len(moi) != 1 or moi[0] not in INHERITANCE:
        raise BuildError(f"disease.inheritance {moi!r}: exactly one of {sorted(INHERITANCE)} supported")
    ev = {"Refuted": "refuted", "Disputed": "disputed"}.get(evidence[0] if len(evidence) == 1 else None)
    assoc = ev or ("mendelian" if "Mendelian" in assoc_t else None)
    if not assoc:
        raise BuildError(f"disease association {assoc_t!r} / evidence {evidence!r} not supported")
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
    return out, moi[0], ev, "/".join(evidence)


def check_motifs(d, unit, strand):
    """Draft motif strings (some in gene orientation) must be rotations of the parsed reference unit."""
    k = len(unit)
    mlen, _ = value(d, "motifs.motif_len")
    if mlen != k:
        raise BuildError(f"motifs.motif_len {mlen} != parsed unit length {k}")
    gene_unit = unit if strand == "+" else revcomp(unit)
    for field, want in (("pathogenic_motif_reference_orientation", unit),
                        ("pathogenic_motif_gene_orientation", gene_unit)):
        got, _ = value(d, "motifs." + field)
        if len(got) != 1 or got[0] not in rotations(want):
            raise BuildError(f"motifs.{field} {got!r} is not a rotation of {want} (strand {strand})")
    return gene_unit


def build_coords(d, oid, b, fa, motif, alphabet, P):
    """Parse one build's interval; returns (build block, unit, copies, trimmed bases, genome cite)."""
    c = d["coordinates"][b]
    v = c.get("value", c)
    chrom, s, e = v["chrom"], v["start0"], v["end"]
    if v.get("convention", "0-based half-open") != "0-based half-open" or s >= e:
        raise BuildError(f"{b}: bad interval {chrom}:{s}-{e}")
    k = len(motif)
    seq = fa.fetch(chrom, s, e)
    try:
        unit, n, toks, tl, tr = parse_body(seq, fa.fetch(chrom, s - 2 * k, s), fa.fetch(chrom, e, e + 2 * k), motif,
                                           alphabet)
    except BuildError as err:
        raise BuildError(f"{b} {chrom}:{s}-{e}: {err}") from None
    s2, e2 = s + tl, e - tr
    p = prov(c, f"coordinates.{b}")
    orig = c.get("replaces", v)
    if "replaces" in c:
        p += [note("tralala curation", c["reason"], file=f"04-loci/overlays/{oid}.overlay.json",
                   field=f"coordinates.{b}")]
        p += [dict(q, note="replaced value") for q in c["replaces"]["provenance"]]
    p.append(note("STRchive", f"original STRchive interval {orig['chrom']}:{orig['start0']}-{orig['end']} "
                  "(0-based half-open)", commit=COMMIT, file="data/STRchive-loci.json"))
    url = (f"https://api.genome.ucsc.edu/getData/sequence?genome={UCSC_DB[b]};chrom={chrom};"
           f"start={s2};end={e2}")
    gcite = {"source": f"UCSC {UCSC_DB[b]} sequence", "file": fa.path.name, "genome_url": GENOME_URL[b], "url": url}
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
    lo, hi = normal_band
    normal = lo <= n <= hi
    if ra.get("normal") is not None and ra["normal"] != normal:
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
    lm = d["length_model"]
    if "kind" in lm or "weights" in lm:
        kind, pk = value(d, "length_model.kind")
        weights, pw = value(d, "length_model.weights")
        if kind != "categorical":
            raise BuildError(f"length_model.kind {kind!r} not supported")
        P["/segments/0/length"] = pk + pw
        return {"kind": "empirical", "pmf": {str(int(c)): w for c, w in weights.items()}}
    lo, plo = value(d, "length_model.benign_min")
    hi, phi = value(d, "length_model.benign_max")
    P["/segments/0/length"] = plo + phi + [note("tralala design", PLACEHOLDER)]
    if lo == 0:  # the normal band keeps 0; the engine samples at least one unit
        P["/segments/0/length"].append(note("tralala design", "sampling floor 1 unit: the band starts at 0, a repeat has at least 1 unit"))
        lo = 1
    return {"kind": "uniform", "min": lo, "max": hi}


def pair(d, a):
    if f"{a}_min" not in d["length_model"]:
        return None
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
                         ("intermediate", "intermediate"), ("risk", "premutation"), ("pathogenic", "pathogenic")):
            if pair(d, a):
                lo, hi, p = pair(d, a)
                bands.append([label, lo, hi, a if a == "premutation" else None,
                              p + ([note("tralala build_pack", "premutation -> risk")] if a == "premutation" else [])])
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
    if not pb or (path and pb[0][1] != path[0]):
        raise BuildError(f"lowest pathogenic band {pb[0][1] if pb else None} != pathogenic_min {path and path[0]}")
    if path and pb[-1][1] > normal[1]:  # STRchive pathogenic_max is the largest reported allele, not a limit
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
    cls = d["model"]["class"]
    if cls not in ("pure_str", "interrupted_str"):
        raise BuildError(f"class {cls} not supported yet")
    motif, pmotif = value(d, "motifs.reference_motif_reference_orientation")
    if cls == "interrupted_str":
        class_stops(d, motif)
    if len(motif) != 1 or not re.fullmatch("[ACGT]+", motif[0]):
        raise BuildError(f"reference motif {motif!r}: one ACGT motif expected")
    features, info = engine_features(d), []
    P = {"/id": value(d, "identity.id")[1], "/repeat_class": [overlay_prov(oid, "model.class")]}
    ident = build_identity(d, oid, lk, P)
    diseases, moi, refuted, level = build_diseases(d, oid, lk, P)
    bands, normal_band = build_bands(d, len(motif[0]), refuted, level, P, info)
    documented = documented_units(d, ident["strand"]) if cls == "interrupted_str" else {}
    missing = sorted(set(builds) - set(genomes))
    if missing:
        raise BuildError(f"no --genome for build(s) {missing}")
    parsed, errs = {}, []
    for b in builds:
        if b not in d["coordinates"]:
            raise BuildError(f"draft has no coordinates for {b}")
        try:
            parsed[b] = build_coords(d, oid, b, genomes[b], motif[0], set(documented) if documented or
                                     cls == "interrupted_str" else None, P)
        except BuildError as e:
            errs.append(str(e))
    if errs:
        raise BuildError("\n  ".join(errs))
    units = {u for _, u, _, _, _, _ in parsed.values()}
    if len(units) != 1:
        raise BuildError(f"builds parse to different unit phases {sorted(units)}")
    unit = units.pop()
    mode = count_mode(d, unit, parsed) if cls == "interrupted_str" else None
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
    gene_unit = check_motifs(d, unit, ident["strand"])
    chroms = {blk["chrom"] for blk in blocks.values()}
    if len(chroms) != 1:
        raise BuildError(f"builds on different chromosomes {sorted(chroms)}")
    chrom = chroms.pop().removeprefix("chr")
    chrom_class = {"X": "X", "Y": "Y", "M": "MT", "MT": "MT"}.get(chrom, "autosome")
    P["/chrom_class"] = [note("tralala build_pack", f"from chromosome chr{chrom} of every build")]
    P["/units"] = pmotif + [note("tralala build_pack", f"reference orientation; gene orientation {gene_unit}")]
    if unit != motif[0]:
        P["/units"].append(note("tralala build_pack", f"{unit} is the rotation of {motif[0]} that tiles the interval"))
    if cls == "pure_str":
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
    seg = {"id": "body", "kind": "repeat", "length": length_model(d, P), "chain": chain}
    conv_field = next((f for f in ("count_convention", "counting_convention") if f in d["length_model"]), None)
    if conv_field:
        conv, P["/count_convention"] = value(d, f"length_model.{conv_field}")
    else:
        conv = f"pure {unit} units of segment 'body' (gene orientation {gene_unit})" if mode != "total" else \
            f"all units of segment 'body' ({unit} and interruptions; gene orientation {gene_unit})"
        P["/count_convention"] = list(pmotif)
    if mode:
        P["/count_convention"] = P["/count_convention"] + [note("tralala build_pack", f"reference copies count {mode} units")]
    zyg = "monoallelic" if moi in ("AD", "XD") else "biallelic"
    P["/ranges/zygosity_rule"] = [note("tralala build_pack", f"{moi} -> {zyg}" + (
        "; X-linked recessive: every X copy (one in XY)" if moi == "XR" else ""))] + P["/diseases/0/inheritance"]
    P["/ranges/counted_segments"] = [note("tralala design", "single repeat segment")]
    P["/flank_bp"] = [note("tralala design", "1 kb default; run config may override")]
    P["/unit_orientation"] = [note("tralala build_pack", "units in reference orientation, verified against the genome")]
    pack = {
        "schema": "tralala-locus-pack/1", "id": oid, "version": "0.1.0", "licence": "CC-BY-4.0",
        "attribution": [f"STRchive (https://strchive.org), CC BY 4.0, locus {oid} at commit {COMMIT[:8]}; "
                        "re-structured by tralala"],
        "repeat_class": cls, "identity": ident, "diseases": diseases, "chrom_class": chrom_class,
        "count_convention": conv, "unit_orientation": "reference", "builds": blocks, "flank_bp": 1000,
        "units": {u: u for u in sorted(used)}, "segments": [seg],
        "ranges": {"bands": bands, "counted_segments": ["body"], "zygosity_rule": zyg},
        "provenance": P,
    }
    return pack, features, info


def class_stops(d, motif):
    """interrupted_str loci this builder must not force (reported, built elsewhere or after curation)."""
    ua = d["motifs"].get("unit_alphabet", {}).get("value")
    if not re.fullmatch("[ACGT]+", motif[0]) or (isinstance(ua, dict) and ua.get("amino_acid") == "Ala"):
        raise BuildError("polyalanine / codon-based (GCN) locus: batch 3, not supported yet")
    if any("build_dependent_strand" in f for f in d["model"].get("engine_features", [])):
        raise BuildError("build-dependent strand: one unit orientation per pack cannot express it")
    for b, ra in sorted((d.get("reference_alleles") or {}).items()):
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
