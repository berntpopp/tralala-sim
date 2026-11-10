"""Allele classes of motif_replacement loci for tools/build_pack.py (batch 4).

The base segments are the reference allele (segment 'body', parsed from the genome as for STR loci).
Each draft class in motifs.allele_classes becomes one pack allele class: its ordered segments replace
'body', 'body2', ... (in reference orientation; a class written in gene orientation is reversed and
reverse-complemented on a minus-strand gene), each a pure self-loop of one documented motif rotated to
the reference unit phase. Base segments 'body2'... are empty fixed placeholders. Weights come only from
length_model.class_priors (one ancestry); otherwise 0 (only when requested). Classes the draft cannot
support (no segments, placeholder-only chains, curated `stop`) are left out with their reason; a locus
with no buildable class stops. Malformed class data is a hard error.
"""
import re

from pack_draft import note, value
from pack_seq import BuildError, revcomp, rotations

PRIOR_NOTE = ("ponytail: class priors for {ancestry} only; other ancestries unknown (issue #17-style data gap); "
              "upgrade: per-ancestry weights in the run config")
LEN_NOTE = "ponytail: placeholder length model (issue #10); upgrade: population length distribution"
SIGNIFICANCE = {"benign": "benign", "pathogenic": "pathogenic", "pathogenic_reduced_penetrance": "pathogenic",
                "uncertain": "uncertain", "vus": "uncertain", "unclear": "uncertain", "risk": "risk"}
LENGTH_KEYS = {"uniform": {"min", "max"}, "fixed": {"value"}, "lognormal": {"p05", "p95", "max"},
               "normal": {"mean", "sd", "min", "max"}, "empirical": {"pmf"}}


class ClassStop(Exception):
    """The draft lacks what this class needs; the class is left out (reported), the build goes on."""


def seg_id(i):
    return "body" if i == 0 else f"body{i + 1}"


def label_of(sig):
    key = re.split(r"[ (]", str(sig).strip().lower())[0]
    if key not in SIGNIFICANCE:
        raise BuildError(f"allele class significance {sig!r} not mapped (benign, pathogenic, uncertain/VUS, risk)")
    return SIGNIFICANCE[key]


def documented_motifs(d, strand):
    """Every motif the draft documents (motifs.*_reference_orientation, *_gene_orientation, a
    unit_alphabet with an explicit reference_orientation list), in reference orientation."""
    out = set()
    for field, node in sorted(d["motifs"].items()):
        val = node.get("value") if isinstance(node, dict) else None
        gene = field.endswith("_gene_orientation")
        if field == "unit_alphabet" and isinstance(val, dict):
            val = val.get("reference_orientation")
        elif not (gene or field.endswith("_reference_orientation")):
            continue
        for s in val if isinstance(val, list) else []:
            if isinstance(s, str) and re.fullmatch("[ACGT]+", s):
                out.add(revcomp(s) if gene and strand == "-" else s)
    return out


def class_length(spec, where):
    """Draft length spec -> (pack length model, notes). Never a shape the draft does not give."""
    dist = spec.get("dist")
    if dist not in LENGTH_KEYS or not set(spec) - {"dist", "placeholder"} <= LENGTH_KEYS[dist]:
        raise BuildError(f"{where}: length {spec!r} not supported (dist one of {sorted(LENGTH_KEYS)} with "
                         f"its keys)")
    notes = [LEN_NOTE] if spec.get("placeholder") else []
    if dist == "fixed":
        out = {"kind": "fixed", "value": spec["value"]}
    elif dist == "empirical":
        out = {"kind": "empirical", "pmf": {str(int(k)): v for k, v in sorted(spec["pmf"].items(), key=lambda x: int(x[0]))}}
    elif dist == "uniform":
        out = {"kind": "uniform", "min": spec["min"], "max": spec["max"]}
    elif dist == "lognormal":
        out = {"kind": "uniform", "min": spec["p05"], "max": spec["p95"]}
        notes.append("ponytail: draft gives a lognormal by its 5th/95th percentiles; the pack has no lognormal, so "
                     "uniform over p05-p95" + (f" (reported maximum {spec['max']})" if "max" in spec else "") +
                     "; upgrade: lognormal length kind (issue #10)")
    else:
        lo, hi = spec.get("min"), spec.get("max")
        if lo is None or hi is None:
            notes.append("ponytail: draft gives mean and sd without bounds; truncated at mean -/+ 3 sd (at least 1); "
                         "upgrade: reported bounds (issue #10)")
        lo = max(1, round(spec["mean"] - 3 * spec["sd"])) if lo is None else lo
        hi = round(spec["mean"] + 3 * spec["sd"]) if hi is None else hi
        out = {"kind": "truncated_normal", "mean": spec["mean"], "sd": spec["sd"], "min": lo, "max": hi}
    lo, hi = bounds(out)
    if lo < 1 or lo > hi:
        raise BuildError(f"{where}: length {spec!r} gives {lo}-{hi} units (a repeat has at least 1)")
    return out, notes


def bounds(length):
    if length["kind"] == "fixed":
        return length["value"], length["value"]
    if length["kind"] == "empirical":
        ks = [int(k) for k, v in length["pmf"].items() if v > 0]
        return min(ks), max(ks)
    return length["min"], length["max"]


def class_label(c, segs, where):
    """Class label from the draft significance; by_length rules keep a label only when the class's whole
    sampled range falls in one rule interval, else uncertain."""
    sig = c.get("significance")
    if not isinstance(sig, dict):
        return label_of(sig), []
    if set(sig) != {"by_length"} or len(segs) != 1:
        raise BuildError(f"{where}: significance {sig!r}: by_length needs a single-segment class")
    lo, hi = bounds(segs[0]["length"])
    hit = sorted({label_of(r["label"]) for r in sig["by_length"]
                  if r.get("min", 0) <= hi and lo <= r.get("max", float("inf"))})
    label = hit[0] if len(hit) == 1 else "uncertain"
    return label, [f"significance by length {sig['by_length']}; sampled {lo}-{hi} units -> {label}"]


def one_class(cid, c, strand, r, k, doc, where):
    """One draft class -> (pack segments, label, notes); ClassStop when the draft cannot support it."""
    if "stop" in c:
        raise ClassStop(c["stop"])
    if not c.get("segments"):
        raise ClassStop("no segments in the draft (" + "; ".join(str(c.get(x)) for x in ("example", "examples", "structure")
                                                                if x in c) + ")")
    orient = c.get("orientation", "reference")
    if orient not in ("reference", "gene"):
        raise BuildError(f"{where}: orientation {orient!r}")
    flip = orient == "gene" and strand == "-"
    segs, notes = [], [f"orientation {orient}" + ("; reversed and reverse-complemented (minus strand)" if flip else "")]
    for j, s in enumerate(c["segments"][::-1] if flip else c["segments"]):
        if not set(s) <= {"unit", "unit_chain", "length"} or ("unit" in s) == ("unit_chain" in s):
            raise BuildError(f"{where}/segments/{j}: needs exactly one of unit or unit_chain, and length")
        if "unit_chain" in s:
            ch = s["unit_chain"]
            if not ch.get("placeholder") or not isinstance(ch.get("start"), str):
                raise ClassStop(f"unit_chain {ch!r} has no fitted transitions and no start unit")
            notes.append(f"placeholder unit_chain {ch.get('transitions')} not used (invented frequencies, issue #11): "
                         f"pure {ch['start']} self-loop")
            u = ch["start"]
        else:
            u = s["unit"]
        u = revcomp(u) if flip else u
        if not any(len(m) == len(u) and u in rotations(m) for m in doc):
            raise BuildError(f"{where}: unit {u} (reference orientation) is not a rotation of a documented motif "
                             f"{sorted(doc)}")
        if r and len(u) != k:
            raise BuildError(f"{where}: unit {u} cannot follow the reference phase rotation by {r}")
        ru = u[r:] + u[:r]
        if ru != u:
            notes.append(f"{u} rotated to {ru} (reference unit phase)")
        length, ln = class_length(s["length"], f"{where}/segments/{j}")
        notes += ln
        segs.append({"id": seg_id(j), "kind": "repeat", "length": length,
                     "chain": {"start": {ru: 1.0}, "transitions": {ru: {ru: 1.0}}, "end_states": [ru]}})
    label, ln = class_label(c, segs, where)
    return segs, label, notes + ln


def class_priors(d, ids, ref, stopped):
    """length_model.class_priors: at most one ancestry with values; -> ({class: weight}, ancestry, prov)."""
    if "class_priors" not in d["length_model"]:
        return {}, None, []
    pri, pp = value(d, "length_model.class_priors")
    have = {a: p for a, p in sorted(pri.items()) if p}
    if len(have) > 1:
        raise BuildError(f"length_model.class_priors given for {sorted(have)}: choose one ancestry (maintainer)")
    if not have:
        return {}, None, pp
    ancestry, p = next(iter(have.items()))
    bad = sorted(set(p) - set(ids) - {ref, "other"})
    if bad:
        raise BuildError(f"class_priors.{ancestry}: {bad} are not buildable classes" +
                         (f" (stopped: {[stopped[b] for b in bad if b in stopped]})" if set(bad) & set(stopped) else ""))
    w = {c: p[c] for c in ids if c in p}
    if sum(w.values()) > 1 + 1e-9:
        raise BuildError(f"class_priors.{ancestry} sum to {sum(w.values())} > 1")
    return w, ancestry, pp + [note("tralala build_pack", PRIOR_NOTE.format(ancestry=ancestry) +
                                   "; the base (reference) class weighs "
                              f"1 - {round(sum(w.values()), 6)} = {round(1 - sum(w.values()), 6)} (draft: {ref} "
                              f"{p.get(ref)}, other {p.get('other')})")]


def motif_classes(d, unit, motif, strand, P, info):
    """-> (allele_classes, number of segment ids, units used)."""
    acs, pac = value(d, "motifs.allele_classes")
    if not isinstance(acs, dict):
        raise BuildError("motifs.allele_classes must map class id -> {segments, significance} (curate in the overlay)")
    ref, pref = value(d, "motifs.reference_class") if "reference_class" in d["motifs"] else (None, [])
    if ref is not None and ref not in acs:
        raise BuildError(f"motifs.reference_class {ref!r} is not a draft class")
    r, k, doc = rotations(motif).index(unit), len(unit), documented_motifs(d, strand)
    built, stopped = {}, {}
    for cid, c in sorted(acs.items()):
        if cid == ref:
            info.append(f"class {cid} is the reference allele: the base segments")
            continue
        try:
            built[cid] = one_class(cid, c, strand, r, k, doc, f"motifs.allele_classes.{cid}")
        except ClassStop as e:
            stopped[cid] = str(e)
            info.append(f"class {cid} not built: {e}")
    if not built:
        raise BuildError("no allele class is buildable: " + "; ".join(f"{c}: {why}" for c, why in sorted(stopped.items())))
    weights, ancestry, pw = class_priors(d, built, ref, stopped)
    out, used = [], set()
    for i, (cid, (segs, label, notes)) in enumerate(built.items()):
        out.append({"id": cid, "weight": weights.get(cid, 0), "label": label, "segments": segs})
        used |= {u for s in segs for u in s["chain"]["start"]}
        P[f"/allele_classes/{i}"] = pac + [note("tralala build_pack", n) for n in notes]
        P[f"/allele_classes/{i}/weight"] = pw if cid in weights else \
            [note("tralala build_pack", "no class prior in the draft" + (f" for {ancestry}" if ancestry else "") +
                  ": weight 0 (only when requested)")]
        if ref:
            P[f"/allele_classes/{i}"] = P[f"/allele_classes/{i}"] + pref
    return out, max(len(c["segments"]) for c in out), used


def base_length(d, blocks, P):
    """Base length when the draft has no normal range: uniform over the reference alleles' copies."""
    ns = sorted(b["reference_allele"]["copies"] for b in blocks.values())
    P["/segments/0/length"] = [note("tralala build_pack", f"no normal range in the draft: uniform over the reference "
                                    f"alleles' copies {ns}"), note("tralala design", LEN_NOTE)]
    return {"kind": "uniform", "min": ns[0], "max": ns[-1]}


def class_ranges(d, classes, unit, ids, zyg, P):
    """Ranges without bands: the draft's length ranges count other motifs than the counted segments."""
    lm = d["length_model"]
    told = {k: lm[k]["value"] for k in sorted(lm) if re.fullmatch(r"(benign|intermediate|pathogenic)_(min|max)", k)
            and lm[k].get("value") is not None}
    units = sorted({u for c in classes for s in c["segments"] for u in s["chain"]["start"]} - {unit})
    P["/ranges/note"] = [note("tralala build_pack", f"draft ranges {told} count motif-specific units "
                              f"({unit} or {units}); a band list over the total of {ids} cannot express them")] + \
        [q for k in told for q in value(d, f"length_model.{k}")[1]]
    P["/ranges/counted_segments"] = [note("tralala build_pack", "every segment id: the total units of the allele")]
    return {"note": "motif-gated: classify by allele class label (allele_classes[].label); no length bands",
            "counted_segments": ids, "zygosity_rule": zyg}
