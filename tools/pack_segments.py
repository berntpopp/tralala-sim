"""Ordered-segment loci (complex, vntr; batch 5) for tools/build_pack.py (std only).

A draft opts in with the curated overlay field motifs.segments: the segments in reference orientation,
5'->3' on the reference, as in HD_HTT:
  {"id", "kind": "repeat", "units": [seq...] or {symbol: seq}, "length": spec, "edge": [symbol...]?,
   "counted": bool (default true), "chain": {start, transitions, end_states}? (curated; else fitted)}
  {"id", "kind": "fixed", "sequence": seq, "unit_bp": k?, "counted": bool}
Every build's interval (patched with motifs.patches where the build lacks the locus) must parse into exactly
one decomposition: fixed sequences as written, repeats as >= 1 units of their alphabet (first and last unit
in `edge` when given; exactly `value` units when the length is fixed). Each repeat chain is fitted from the
reference parses only; documented units no reference uses get no transition. Lengths: a class_length spec,
{"dist": "reference"} (the reference copies), or one {"dist": "from_total_length"} segment taking the normal
band minus the other counted segments. Opt-in allele classes (motifs.segment_classes, weight 0) replace
segments by id. The reference copies are the units of the counted segments (a fixed segment: its unit_bp
units, else one).
"""
import re
from functools import lru_cache

from pack_classes import bounds, class_bands, class_length, risk_zygosity
from pack_draft import (CHAIN_NOTE, assays, attribution, clinvar, genome_cite, interval, note, overlay_prov,
                        population_chain, population_length, value)
from pack_seq import BuildError, fit_chain

# model.engine_features of the batch-5 drafts -> pack field (build_pack.FEATURES), or None (no schema field yet).
FEATURES = {
    "unit_alphabet": "units", "categorical_literal_segments": "segments", "reference_patch": "builds/patches",
    "single_state_chain": "segments/chain", "per_unit_identity_in_truth": "segments/chain",
    "haplotype_class_level": "allele_classes", "reduced_penetrance_labels": "ranges/bands",
    "rare_interruption_states": None, "allele_conditional_segment": None, "amplicon_length_bias": None,
    "composition_classifier": None, "digenic_modifier_tag": None, "incomplete_penetrance": None,
    "interruption_state_conditional_on_length": None, "linked_snv": None, "parent_of_origin_instability": None,
    "mixture_length_model_with_forbidden_gaps": None,
}
# Batch-5 loci without a buildable pack (reported by build_pack instead of "class X not supported yet").
STOPPED = {
    "EPM_CSNK1E": "issue #14: two CCG tracts (8 and 9) with a 42-bp spacer; which one expands (and so what the bands "
                  "count) is unknown",
    "XDP_TAF1": "issue #13: the disease allele is an SVA insertion whose sequence, breakpoint and TSD are not retrieved; "
                "a reference-only pack has no pathogenic allele",
    "MODY8_CEL": "issue #15: pathogenic alleles are single-base deletions inside units and CEL-HYB hybrids (no engine "
                 "kind), no pathogenic length band exists, and the T2T reference is itself a +C insertion allele",
    "MRUPAV_PLIN4": "issue #16: disease alleles duplicate blocks of nearly unique 99-bp units; which blocks duplicate is "
                    "unknown and a chain fitted from 3 references cannot express it",
    "CPUM_TYMS": "no MONDO or OMIM disease id (GeneFoundry mondo_resolve_disease: only a fuzzy match to MONDO:0007771, a "
                 "different disease), and the reference holds phase-shift fragments (GATG, single-nt shifts)",
}
SEG_KEYS = {"repeat": {"id", "kind", "units", "length", "edge", "counted", "chain"},
            "fixed": {"id", "kind", "sequence", "unit_bp", "counted"}}
REF_NOTE = "ponytail: uniform over the reference alleles' copies (no population data, issue #10)"
REST_NOTE = ("ponytail: {id} takes the normal band {blo}-{bhi} minus the other counted segments: uniform {lo}-{hi} "
             "(placeholder, issue #10; the engine has no total-length constraint across segments)")


def specs(d):
    """motifs.segments -> (segments, units {symbol: seq}, provenance), validated."""
    segs, p = value(d, "motifs.segments")
    units, ids = {}, set()
    for i, s in enumerate(segs):
        k = s.get("kind")
        if k not in SEG_KEYS or not {"id", "kind"} <= set(s) <= SEG_KEYS[k] or s["id"] in ids:
            raise BuildError(f"motifs.segments[{i}] {s!r}: needs a new id and the keys of a {sorted(SEG_KEYS)} segment")
        ids.add(s["id"])
        if k == "fixed":
            if not re.fullmatch("[ACGT]*", s.get("sequence", "-")) or len(s["sequence"]) % s.get("unit_bp", 1):
                raise BuildError(f"motifs.segments[{i}]: fixed sequence must be ACGT, a multiple of unit_bp")
            continue
        u = s.get("units")
        u = {x: x for x in u} if isinstance(u, list) else u
        if not u or "length" not in s or any(not re.fullmatch("[ACGT]+", q) for q in u.values()):
            raise BuildError(f"motifs.segments[{i}]: a repeat needs units (ACGT) and a length")
        for sym, q in u.items():
            if units.setdefault(sym, q) != q:
                raise BuildError(f"unit {sym} has two sequences")
        if not set(s.get("edge", [])) <= set(u):
            raise BuildError(f"motifs.segments[{i}]: edge units not in its units")
        s["units"] = u
    return segs, units, p


def exact_len(s):
    ln = s.get("length", {})
    return ln.get("value") if ln.get("dist") == "fixed" else None


def parse(seq, segs):
    """All decompositions of seq into the segments (at most 2): a tuple per segment, of the unit symbols of a
    repeat and () for a fixed segment. A repeat starts with a unit of `first` and ends with one of `last`
    (both default to `edge`, then to every unit)."""
    n = len(seq)

    @lru_cache(maxsize=None)
    def at(i, pos):
        if i == len(segs):
            return ((),) if pos == n else ()
        s = segs[i]
        if s["kind"] == "fixed":
            q = s["sequence"]
            return tuple(((),) + r for r in at(i + 1, pos + len(q))) if seq.startswith(q, pos) else ()
        return run(i, pos, 0)

    @lru_cache(maxsize=None)
    def run(i, pos, k):  # parses where segment i continues at pos after k units
        s, out, want = segs[i], [], exact_len(segs[i])
        first, last = (set(s.get(x, s.get("edge", s["units"]))) for x in ("first", "last"))
        for sym, q in sorted(s["units"].items()):
            if not seq.startswith(q, pos) or (k == 0 and sym not in first):
                continue
            if sym in last and want in (None, k + 1):
                out += [((sym,),) + r for r in at(i + 1, pos + len(q))]
            if want is None or k + 1 < want:
                out += [((sym,) + r[0],) + r[1:] for r in run(i, pos + len(q), k + 1)]
            if len(out) > 1:
                break
        return tuple(out[:2])
    return at(0, 0)


def one_parse(seq, segs, before, after, where):
    got = parse(seq, segs)
    if len(got) != 1:
        raise BuildError(f"{where}: the interval ({len(seq)} bp) has {'no' if not got else 'more than one'} "
                         f"decomposition into segments {[s['id'] for s in segs]}")
    for s, tail, side in ((segs[0], before, "left"), (segs[-1], after, "right")):
        edge = s.get("first" if side == "left" else "last", s.get("edge")) if s["kind"] == "repeat" else []
        if s["kind"] == "repeat" and any((tail.endswith(q) if side == "left" else tail.startswith(q))
                                         for u, q in s["units"].items() if edge is None or u in edge):
            raise BuildError(f"{where}: segment {s['id']} continues into the {side} flank")
    return got[0]


def fixed_units(s):
    return 0 if not s["sequence"] else len(s["sequence"]) // s.get("unit_bp", len(s["sequence"]))


def copies(segs, p):
    return sum(len(u) if s["kind"] == "repeat" else fixed_units(s) for s, u in zip(segs, p) if s.get("counted", True))


def structure(segs, p):
    """'(CTG)8 | TTGCTGCTTTTGCTGCTG': runs of a symbol as (X)n, single units bare, segments split by |."""
    out = []
    for s, units in zip(segs, p):
        if s["kind"] == "fixed":
            out.append(s["sequence"] or "-")
            continue
        runs = []
        for u in units:
            if runs and runs[-1][0] == u:
                runs[-1][1] += 1
            else:
                runs.append([u, 1])
        out.append(" ".join(f"({u}){n}" if n > 1 else u for u, n in runs))
    return " | ".join(out)


def min_len(chain):
    """Fewest units of a chain from a start to an end state."""
    front, n = set(chain["start"]), 1
    while front and n < 10000:
        if front & set(chain["end_states"]):
            return n
        front, n = {t for f in front for t in chain["transitions"].get(f, {})}, n + 1
    raise BuildError(f"chain {chain} reaches no end state")


def region(d, oid, builds, genomes, P, info):
    """Parse every build -> (segments spec, units, {build: (block, parse, cite)}, provenance of the spec)."""
    segs, units, ps = specs(d)
    patches, pp = value(d, "motifs.patches") if "patches" in d["motifs"] else ({}, [])
    out, errs = {}, []
    for b in builds:
        chrom, s, e, p = interval(d, oid, b)
        fa, blk = genomes[b], {"chrom": chrom, "start0": s, "end": e}
        seq, gcite = fa.fetch(chrom, s, e), genome_cite(b, fa, chrom, s, e)
        if b in patches:
            src = patches[b]
            if set(src) != {"from", "reason"} or src["from"] not in genomes or src["from"] in patches:
                raise BuildError(f"motifs.patches.{b}: needs from (an unpatched build) and reason")
            pc, ps0, pe, _ = interval(d, oid, src["from"])
            seq = genomes[src["from"]].fetch(pc, ps0, pe)
            blk["patches"] = [{"start0": s, "end": e, "sequence": seq, "reason": src["reason"]}]
            gcite = genome_cite(src["from"], genomes[src["from"]], pc, ps0, pe)
            P[f"/builds/{b}/patches"] = pp + [gcite, note("tralala build_pack", f"{b} {chrom}:{s}-{e} holds "
                                                          f"{fa.fetch(chrom, s, e)!r}; replaced by the {src['from']} interval")]
        try:
            flanks = fa.fetch(chrom, max(0, s - 100), s), fa.fetch(chrom, e, min(fa.index[chrom][0], e + 100))
            parsed = one_parse(seq, segs, *flanks, f"{b} {chrom}:{s}-{e}")
        except BuildError as err:
            errs.append(str(err))
            continue
        P[f"/builds/{b}"] = p + [genome_cite(b, fa, chrom, s, e)]
        out[b] = (blk, parsed, gcite)
    if errs:
        raise BuildError("\n  ".join(errs))
    return segs, units, out, ps


def ref_alleles(d, oid, segs, parsed, normal_band, P):
    errs = []
    for b, (blk, p, gcite) in sorted(parsed.items()):
        ra, n = (d.get("reference_alleles") or {}).get(b) or {}, copies(segs, p)
        lo, hi = normal_band
        if ra.get("copies") != n:
            errs.append(f"{b}: reference copies draft {ra.get('copies')} != genome {n} ({structure(segs, p)})")
        if ra.get("normal") is not None and ra["normal"] != (lo <= n <= hi):
            errs.append(f"{b}: draft normal={ra['normal']} but {n} is outside/inside the normal band {lo}-{hi}")
        blk["reference_allele"] = {"copies": n, "normal": lo <= n <= hi, "structure": structure(segs, p)}
        counted = [s["id"] for s in segs if s.get("counted", True)]
        P[f"/builds/{b}/reference_allele"] = [
            dict(gcite, note=f"parsed {structure(segs, p)} in reference orientation; copies = units of {counted}"),
            dict(overlay_prov(oid, f"reference_alleles.{b}"), note=f"draft copies {ra.get('copies')}")]
    if errs:
        raise BuildError("\n  ".join(errs))


def curated_chain(s, seqs):
    """A draft's curated chain (population structures the reference lacks): its states are the segment's units
    and every reference parse must be a path through it."""
    c = s["chain"]
    st, tr, ends = c.get("start", {}), c.get("transitions", {}), c.get("end_states", [])
    states = set(st) | set(tr) | {v for row in tr.values() for v in row} | set(ends)
    if set(c) - {"start", "transitions", "end_states"} or not st or not ends or not states <= set(s["units"]):
        raise BuildError(f"segment {s['id']}: chain needs start, transitions and end_states over its units")
    edge = set(s.get("edge", [])) or set(s["units"])
    if not set(st) <= edge or not set(ends) <= edge:
        raise BuildError(f"segment {s['id']}: chain start/end states outside its edge units")
    for q in seqs:
        if st.get(q[0], 0) <= 0 or q[-1] not in ends or any(tr.get(a, {}).get(b, 0) <= 0 for a, b in zip(q, q[1:])):
            raise BuildError(f"segment {s['id']}: reference parse {q} is not a path of the curated chain")
    return {"start": st, "transitions": tr, "end_states": ends}


def segments(segs, units, parsed, normal_band, ps, P, info, pop=None):
    """Pack segments: fixed as written, repeats with chains fitted from the reference parses. pop =
    (segment id, length) from population data (build_pack.population_length) replaces that segment's spec."""
    out, used, rest = [], set(), None
    cites = [c for _, _, c in parsed.values()]
    for i, s in enumerate(segs):
        if s["kind"] == "fixed":
            out.append({"id": s["id"], "kind": "fixed", "sequence": s["sequence"],
                        **({"unit_bp": s["unit_bp"]} if "unit_bp" in s else {})})
            P[f"/segments/{i}"] = ps + [note("tralala build_pack", "identical in every build")] + cites
            continue
        seqs = [list(p[i]) for _, p, _ in parsed.values()]
        chain = curated_chain(s, seqs) if "chain" in s else fit_chain(seqs)
        tr = chain["transitions"]
        used |= {u for q in seqs for u in q} | set(chain["start"]) | set(tr) | {v for r in tr.values() for v in r} | set(
            chain.get("end_states", []))
        for u in sorted(set(s["units"]) - used):
            info.append(f"segment {s['id']}: documented unit {u} is in no reference allele: no transition")
        fits = "; ".join(f"{b} {structure([s], [p[i]])}" for b, (_, p, _) in sorted(parsed.items()))
        how = ("curated chain (draft motifs.segments); reference alleles checked as paths: " if "chain" in s
               else "fitted from ")
        P[f"/segments/{i}"] = ps + [note("tralala build_pack", "curated" if "chain" in s else CHAIN_NOTE),
                                    note("tralala build_pack", how + fits)] + cites
        spec = s["length"]
        if pop and pop[0] == s["id"]:
            length = pop[1]  # provenance set by population_length
        elif spec == {"dist": "from_total_length"}:
            if rest is not None:
                raise BuildError("motifs.segments: one from_total_length segment at most")
            rest = i
            length = None
        elif spec == {"dist": "reference"}:
            ns = sorted(len(q) for q in seqs)
            length = {"kind": "fixed", "value": ns[0]} if ns[0] == ns[-1] else {"kind": "uniform", "min": ns[0], "max": ns[-1]}
            P[f"/segments/{i}/length"] = ps + [note("tralala design", REF_NOTE + f": {ns}")]
        else:
            length, notes = class_length(spec, f"motifs.segments[{i}]")
            P[f"/segments/{i}/length"] = ps + [note("tralala build_pack", n) for n in notes]
        out.append({"id": s["id"], "kind": "repeat", "chain": chain, "length": length})
    if rest is not None:
        blo, bhi = normal_band
        other = [(fixed_units(s),) * 2 if s["kind"] == "fixed" else bounds(o["length"])
                 for j, (s, o) in enumerate(zip(segs, out)) if j != rest and s.get("counted", True)]
        floor = min_len(out[rest]["chain"])
        lo, hi = max(floor, blo - sum(a for a, _ in other)), bhi - sum(b for _, b in other)
        if lo > hi:
            raise BuildError(f"segment {segs[rest]['id']}: the other segments leave no room in the band {blo}-{bhi}")
        out[rest]["length"] = {"kind": "uniform", "min": lo, "max": hi}
        P[f"/segments/{rest}/length"] = ps + [note("tralala design", REST_NOTE.format(
            id=segs[rest]["id"], blo=blo, bhi=bhi, lo=lo, hi=hi) + (f"; at least {floor} units (chain)" if floor > 1 else ""))]
    return out, used


def classes(d, segs, units, P):
    """motifs.segment_classes {id: {label?, segments: [replacement by id]}} -> opt-in classes (weight 0)."""
    if "segment_classes" not in d["motifs"]:
        return [], set()
    acs, pa = value(d, "motifs.segment_classes")
    by_id, out, used = {s["id"]: s for s in segs}, [], set()
    for i, (cid, c) in enumerate(sorted(acs.items())):
        if not set(c) <= {"label", "segments", "bands"} or not c.get("segments"):
            raise BuildError(f"motifs.segment_classes.{cid}: label?, bands? and segments")
        repl = []
        for s in c["segments"]:
            base = by_id.get(s.get("id"))
            # an uncounted base may become a fixed literal (e.g. an absent prefix, ""): counts are unchanged
            if not base or (s.get("kind") != base["kind"] and (s.get("kind") != "fixed" or base.get("counted", True))):
                raise BuildError(f"motifs.segment_classes.{cid}: {s!r} must replace a base segment of the same kind "
                                 "(or an uncounted one by a fixed literal)")
            if s["kind"] == "fixed":
                if not re.fullmatch("[ACGT]*", s.get("sequence", "-")) or set(s) - {"id", "kind", "sequence", "unit_bp"}:
                    raise BuildError(f"motifs.segment_classes.{cid}: fixed {s!r}")
                repl.append(dict(s))
                continue
            us = s.get("units", [])
            if "chain" in s:  # a curated multi-unit structure (e.g. EIF4A3 C^n A), checked like a segment chain
                if not us or not set(us) <= set(units) or set(s) != {"id", "kind", "units", "length", "chain"}:
                    raise BuildError(f"motifs.segment_classes.{cid}: a chained repeat replacement is known units, "
                                     "a length and a chain")
                chain = curated_chain(s, [])
            elif len(us) == 1 and us[0] in units and set(s) == {"id", "kind", "units", "length"}:
                chain = {"start": {us[0]: 1.0}, "transitions": {us[0]: {us[0]: 1.0}}, "end_states": [us[0]]}
            else:
                raise BuildError(f"motifs.segment_classes.{cid}: a repeat replacement is one known unit and a length "
                                 "(or units, a length and a chain)")
            length, _ = class_length(s["length"], f"motifs.segment_classes.{cid}")
            # ponytail: only the shortest chain is checked against the max; upgrade: check every drawable length
            hi = length.get("max", length.get("value")) or max(map(int, length.get("pmf", {0: 0})))
            if min_len(chain) > hi:
                raise BuildError(f"motifs.segment_classes.{cid}: chain needs {min_len(chain)} units, length {length}")
            repl.append({"id": s["id"], "kind": "repeat", "length": length, "chain": chain})
            used |= set(us)
        bands = class_bands(c, f"motifs.segment_classes.{cid}")
        out.append({"id": cid, "weight": 0, **({"label": c["label"]} if "label" in c else {}), "segments": repl,
                    **({"bands": bands} if bands else {})})
        P[f"/allele_classes/{i}"] = pa
        if bands:
            P[f"/allele_classes/{i}/bands"] = pa + [note("tralala build_pack", f"class {cid} bands from the draft; "
                                                        "they replace ranges.bands for its alleles")]
        P[f"/allele_classes/{i}/weight"] = [note("tralala build_pack", "no class prior: weight 0 (only when requested)")]
    return out, used


def check_motif(d, segs, units):
    """The draft's reference motif (N = any base) is a rotation of a unit of a counted repeat segment."""
    (m,), _ = value(d, "motifs.reference_motif_reference_orientation")
    rx = re.compile(m.replace("N", "[ACGT]"))
    have = {units[u] for s in segs if s["kind"] == "repeat" and s.get("counted", True) for u in s["units"]}
    if not any(rx.fullmatch(q[r:] + q[:r]) for q in have for r in range(len(q)) if len(q) == len(m)):
        raise BuildError(f"reference motif {m} is no rotation of a counted repeat unit {sorted(have)}")


def build(oid, d, cls, genomes, builds, P, info, ident, diseases, moi, bands, normal_band):
    """The pack of a segmented locus; identity, diseases and bands come from build_pack."""
    missing = sorted(set(builds) - set(genomes)) + [f"coordinates.{b}" for b in builds if b not in d["coordinates"]]
    if missing:
        raise BuildError(f"no --genome or draft {missing}")
    segs, units, parsed, ps = region(d, oid, builds, genomes, P, info)
    check_motif(d, segs, units)
    ref_alleles(d, oid, segs, parsed, normal_band, P)
    pop = population_length(d, P, [s["id"] if s["kind"] == "repeat" else None for s in segs])
    seg_out, used = segments(segs, units, parsed, normal_band, ps, P, info, pop)
    pc = population_chain(d, P, [s["id"] if s["kind"] == "repeat" else None for s in segs], used)
    for i, s in enumerate(seg_out if pc else ()):
        if s["id"] == pc[0]:
            s["chain"] = pc[1]
            P[f"/segments/{i}"] = [q for q in P[f"/segments/{i}"] if q.get("note") != CHAIN_NOTE] + [
                note("tralala build_pack", "chain from motifs.population_chain, replacing the reference fit")]
    acs, cused = classes(d, segs, units, P)
    P["/units"] = ps + [note("tralala build_pack", "reference orientation; the units of the reference parses"
                             + (" and of the allele classes" if cused else ""))]
    blocks = {b: blk for b, (blk, _, _) in sorted(parsed.items())}
    chroms = {blk["chrom"] for blk in blocks.values()}
    if len(chroms) != 1:
        raise BuildError(f"builds on different chromosomes {sorted(chroms)}")
    chrom = chroms.pop().removeprefix("chr")
    chrom_class = {"X": "X", "Y": "Y", "M": "MT", "MT": "MT"}.get(chrom, "autosome")
    P["/chrom_class"] = [note("tralala build_pack", f"from chromosome chr{chrom} of every build")]
    counted = [s["id"] for s in segs if s.get("counted", True)]
    conv_field = next((f for f in ("count_convention", "counting_convention") if f in d["length_model"]), None)
    conv, P["/count_convention"] = value(d, f"length_model.{conv_field}") if conv_field else \
        (f"all units of segments {counted}", ps)
    P["/count_convention"] = P["/count_convention"] + [note("tralala build_pack", f"reference copies count the units of {counted}")]
    zyg = "monoallelic" if moi in ("AD", "XD") else "biallelic"
    P["/ranges/zygosity_rule"] = [note("tralala build_pack", f"{moi} -> {zyg}")] + P["/diseases/0/inheritance"]
    P["/ranges/counted_segments"] = ps + [note("tralala build_pack", "segments the count convention counts")]
    P["/flank_bp"] = [note("tralala design", "1 kb default; run config may override")]
    P["/unit_orientation"] = [note("tralala build_pack", "units in reference orientation, verified against the genome")]
    cv, am = clinvar(d, P), assays(d, P, genomes, blocks, 1000)
    pack = {
        "schema": "tralala-locus-pack/1", "id": oid, "version": "0.1.0", "licence": "CC-BY-4.0",
        "attribution": attribution(oid, P), **({"clinvar": cv} if cv else {}),
        "repeat_class": cls, "identity": ident, "diseases": diseases, "chrom_class": chrom_class,
        "count_convention": conv, "unit_orientation": "reference", "builds": blocks, "flank_bp": 1000,
        "units": {u: units[u] for u in sorted(used | cused)}, "segments": seg_out,
        **({"allele_classes": acs} if acs else {}),
        "ranges": risk_zygosity(d, {"bands": bands, "counted_segments": counted, "zygosity_rule": zyg}, P),
        **({"assays": am} if am else {}), "provenance": P,
    }
    return pack
