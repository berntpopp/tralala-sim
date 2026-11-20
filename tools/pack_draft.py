"""Draft-field access and provenance helpers shared by tools/build_pack.py and tools/pack_codon.py (std only)."""
import re

from pack_seq import BuildError, revcomp

COMMIT = "84a798a36d63c9916faa7f6a47c683342c60ec85"
UCSC_DB = {"hg19": "hg19", "hg38": "hg38", "t2t": "hs1"}
GENOME_URL = {"hg19": "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.fa.gz",
              "hg38": "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz",
              "t2t": "https://hgdownload.soe.ucsc.edu/goldenPath/hs1/bigZips/hs1.fa.gz"}
CHAIN_NOTE = ("ponytail: transitions fitted from the 3 reference alleles (hg19 and hg38 often identical); "
              "replace with population structures (issue #11)")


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


def overlay_prov(oid, field):
    return {"source": "tralala curation", "file": f"04-loci/overlays/{oid}.overlay.json", "field": field}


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


def interval(d, oid, b):
    """One build's draft interval -> (chrom, start0, end, provenance incl. overlay replacement)."""
    c = d["coordinates"][b]
    v = c.get("value", c)
    chrom, s, e = v["chrom"], v["start0"], v["end"]
    if v.get("convention", "0-based half-open") != "0-based half-open" or s >= e:
        raise BuildError(f"{b}: bad interval {chrom}:{s}-{e}")
    p = prov(c, f"coordinates.{b}")
    orig = c.get("replaces", v)
    if "replaces" in c:
        p += [note("tralala curation", c["reason"], file=f"04-loci/overlays/{oid}.overlay.json",
                   field=f"coordinates.{b}")]
        p += [dict(q, note="replaced value") for q in c["replaces"]["provenance"]]
    p.append(note("STRchive", f"original STRchive interval {orig['chrom']}:{orig['start0']}-{orig['end']} "
                  "(0-based half-open)", commit=COMMIT, file="data/STRchive-loci.json"))
    return chrom, s, e, p


def genome_cite(b, fa, chrom, s, e):
    url = f"https://api.genome.ucsc.edu/getData/sequence?genome={UCSC_DB[b]};chrom={chrom};start={s};end={e}"
    return {"source": f"UCSC {UCSC_DB[b]} sequence", "file": fa.path.name, "genome_url": GENOME_URL[b], "url": url}


CLINVAR_PLP = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic", "Pathogenic; risk factor",
               "Likely pathogenic; risk factor"}


MASSES = ("below_band_mass", "above_band_mass", "dropped_mass")


def population_length(d, P, seg_ids):
    """Overlay length_model.kind 'categorical' + weights (+ target_segment, default 'body'; optional
    below/above_band_mass + dropped_mass, the source mass the pmf cut away, pass through and with the
    kept fraction from the weights note must sum to 1) -> (segment id,
    empirical length), provenance at /segments/<i>/length; None without a kind (other drafts' weights,
    e.g. per-class priors, are not a length model). Anything else is a hard error."""
    lm = d["length_model"]
    if "kind" not in lm or str(lm["kind"]["value"]).startswith("per_class"):
        return None
    kind, pk = value(d, "length_model.kind")
    weights, pw = value(d, "length_model.weights")
    target, pt = value(d, "length_model.target_segment") if "target_segment" in lm else ("body", [])
    if kind != "categorical":
        raise BuildError(f"length_model.kind {kind!r} not supported")
    if target not in seg_ids:
        raise BuildError(f"length_model.target_segment {target!r} is not one of the repeat segments {seg_ids}")
    if not weights or any(int(c) < 1 or not w > 0 for c, w in weights.items()):
        raise BuildError(f"length_model.weights {weights!r}: positive weights over lengths >= 1 expected")
    pmf = {str(int(c)): w for c, w in sorted(weights.items(), key=lambda x: int(x[0]))}
    length = {"kind": "empirical", "pmf": pmf}
    kept = [m for p in pw if (m := re.search(r"\((\d+)/(\d+) alleles kept\)", str(p.get("note"))))]
    for f in MASSES:  # source mass the pmf cut away; metadata, never sampled
        if f in lm:
            length[f], pf = value(d, f"length_model.{f}")
            if not isinstance(length[f], (int, float)) or not 0 <= length[f] <= 1:
                raise BuildError(f"length_model.{f} {length[f]!r}: a fraction in [0, 1] expected")
            pw += [p for p in pf if p not in pk + pw]
    if any(f in length for f in MASSES):
        if not all(f in length for f in MASSES) or not kept:
            raise BuildError(f"length_model: {', '.join(MASSES)} go together, with '(K/N alleles kept)' in the weights note")
        total = sum(length[f] for f in MASSES) + int(kept[0][1]) / int(kept[0][2])
        if abs(total - 1) > 2e-6:  # three values rounded to 6 dp
            raise BuildError(f"length_model: {', '.join(MASSES)} + kept {kept[0][1]}/{kept[0][2]} = {total:.7f}, not 1")
    if "above_band_artefact" in lm:  # curation flag: the above-band mass is a source artefact, not a tail
        length["above_band_artefact"], pf = value(d, "length_model.above_band_artefact")
        if length["above_band_artefact"] is not True or "above_band_mass" not in length:
            raise BuildError("length_model.above_band_artefact: true, with above_band_mass, expected")
        pw += [p for p in pf if p not in pk + pw]
    P[f"/segments/{seg_ids.index(target)}/length"] = pk + pw + pt
    return target, length


def population_chain(d, P, seg_ids, units):
    """Overlay motifs.population_chain {segment (default 'body'), start, transitions, end_states}: a chain
    fitted from population structures that replaces the reference-fitted chain of that repeat segment ->
    (segment id, chain), provenance at /segments/<i>/chain; None without the field. Every state must be a
    unit of the reference parses (`units`), and each row a positive distribution summing to 1."""
    if "population_chain" not in d["motifs"]:
        return None
    v, p = value(d, "motifs.population_chain")
    target = v.get("segment", "body")
    if not set(v) <= {"segment", "start", "transitions", "end_states"} or target not in seg_ids:
        raise BuildError(f"motifs.population_chain: keys segment/start/transitions/end_states, segment one of {seg_ids}")
    chain = {"start": v["start"], "transitions": v["transitions"], "end_states": sorted(v["end_states"])}
    rows = [chain["start"], *chain["transitions"].values()]
    states = {s for r in rows for s in r} | set(chain["transitions"]) | set(chain["end_states"])
    if not states <= set(units):
        raise BuildError(f"motifs.population_chain: units {sorted(states - set(units))} are in no reference allele")
    if not chain["end_states"] or any(not r or any(not w > 0 for w in r.values()) or abs(sum(r.values()) - 1) > 1e-9
                                      for r in rows):
        raise BuildError("motifs.population_chain: start and each transition row must be positive and sum to 1")
    P[f"/segments/{seg_ids.index(target)}/chain"] = p
    return target, chain


def population_structure(d, P, builds, units):
    """Overlay motifs.population_structure {structure, haplotypes, of}: the commonest population structure,
    noted next to every build's reference allele. None without the field."""
    if "population_structure" not in d["motifs"]:
        return None
    v, p = value(d, "motifs.population_structure")
    toks = re.findall(r"[ACGT]+", v.get("structure", ""))
    if set(v) != {"structure", "haplotypes", "of"} or not toks or not set(toks) <= set(units) \
            or not 0 < v["haplotypes"] <= v["of"]:
        raise BuildError(f"motifs.population_structure {v!r}: structure in pack units, 0 < haplotypes <= of")
    for b in builds:
        P[f"/builds/{b}/reference_allele"] = P.get(f"/builds/{b}/reference_allele", []) + p
    return f"commonest population structure {v['structure']} ({v['haplotypes']} of {v['of']} haplotypes)"


def attribution(oid, P):
    """The STRchive line, plus the `attribution` of every provenance entry that carries one (e.g. gnomAD)."""
    extra = sorted({q["attribution"] for ps in P.values() for q in ps if "attribution" in q})
    return [f"STRchive (https://strchive.org), CC BY 4.0, locus {oid} at commit {COMMIT[:8]}; "
            "re-structured by tralala"] + extra


def clinvar(d, P):
    """Overlay disease.clinvar -> pack `clinvar`: ClinVar pathogenic / likely pathogenic records
    {variation_id, classification, review_status, title}, sorted by id. Not the synthetic variant_catalog."""
    if "clinvar" not in d["disease"]:
        return None
    recs, p = value(d, "disease.clinvar")
    keys = {"variation_id", "classification", "review_status", "title"}
    for r in recs:
        if set(r) != keys or not isinstance(r["variation_id"], int) or r["variation_id"] < 1 \
                or r["classification"] not in CLINVAR_PLP or not r["review_status"] or not r["title"]:
            raise BuildError(f"disease.clinvar {r!r}: needs {sorted(keys)}, a positive id and a P/LP classification")
    ids = [r["variation_id"] for r in recs]
    if not recs or len(set(ids)) != len(ids):
        raise BuildError("disease.clinvar: empty, or duplicate variation ids")
    P["/clinvar"] = p
    return sorted(recs, key=lambda r: r["variation_id"])


def assays(d, P, genomes, blocks, flank_bp):
    """Overlay assays.amplicon -> pack `assays` {amplicon: [{name, forward_primer, reverse_primer}]}. The forward primer
    is the plus-strand left primer, the reverse primer is written minus-strand (what library::find_amplicon expects).
    Hard error unless, on every build, each primer has exactly one site in the body +- flank_bp window, outside the body."""
    if "amplicon" not in d.get("assays", {}):
        return None
    pairs, p = value(d, "assays.amplicon")
    keys = {"name", "forward_primer", "reverse_primer"}
    names = [a.get("name") for a in pairs] if isinstance(pairs, list) else []
    if not names or len(set(names)) != len(names):
        raise BuildError("assays.amplicon: empty, or duplicate names")
    for a in pairs:
        if set(a) != keys or not a["name"] or not all(re.fullmatch("[ACGT]+", a[k]) for k in keys - {"name"}):
            raise BuildError(f"assays.amplicon {a!r}: needs exactly {sorted(keys)} with ACGT primers")
        for b, blk in sorted(blocks.items()):
            fa, s, e = genomes[b], blk["start0"], blk["end"]
            w0 = max(0, s - flank_bp)
            win = fa.fetch(blk["chrom"], w0, min(fa.index[blk["chrom"]][0], e + flank_bp))
            hits = [[w0 + m.start() for m in re.finditer(f"(?={q})", win)]
                    for q in (a["forward_primer"], revcomp(a["reverse_primer"]))]
            if [len(h) for h in hits] != [1, 1] or hits[0][0] + len(a["forward_primer"]) > s or hits[1][0] < e:
                raise BuildError(f"assays.amplicon {a['name']} on {b}: forward/reverse sites {hits}; need exactly one "
                                 f"each, the forward before and the reverse after the body {s}-{e}")
    P["/assays/amplicon"] = p
    return {"amplicon": pairs}
