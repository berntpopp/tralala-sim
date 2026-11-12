#!/usr/bin/env python3
"""Validate tralala locus packs: JSON Schema + the semantic rules the schema cannot express.

    python3 -I validate_pack.py <schema.json> <pack.json>...      (needs python3-jsonschema)

This is the executable specification for tralala-core's `validate()`; Phase 4 ports it to Rust.
Errors fail (exit 1); warnings are printed.
"""
import json
import sys
from pathlib import Path

import jsonschema

SECTIONS = ["identity", "diseases", "builds", "units", "segments", "allele_classes", "ranges",
            "variants", "variant_rules", "assays", "modules", "paralogs", "clinvar"]


def reachable(chain):
    seen, todo = set(), list(chain["start"])
    while todo:
        s = todo.pop()
        if s not in seen:
            seen.add(s)
            todo += list(chain["transitions"].get(s, {}))
    return seen


def can_end(chain, lo, hi):
    """Is some chain of length L in [lo, hi] (counting units) ending in end_states possible?"""
    if not chain.get("end_states"):
        return True
    frontier = set(chain["start"])  # states possible as unit n
    for n in range(1, hi + 1):
        if n >= lo and frontier & set(chain["end_states"]):
            return True
        frontier = {t for s in frontier for t in chain["transitions"].get(s, {})}
        if not frontier:
            return False
    return False


def check_reference(pack, err):
    """`reference` segments (base or allele class): a non-empty span per build inside it; base ones in
    reference order, and no two overlapping on one class's haplotype; no count names a base one."""
    refs = [s for s in pack["segments"] if s["kind"] == "reference"]
    ref_ids = {s["id"] for s in refs}
    classes = pack.get("allele_classes", [])
    named = [("variant", v["segment"]) for v in pack.get("variants", {}).values()]
    named += [("variant_rule", v["segment"]) for v in pack.get("variant_rules", [])]
    named += [("ranges.counted_segments", s) for s in (pack.get("ranges") or {}).get("counted_segments", [])]
    for what, s in named:
        if s in ref_ids:
            err.append(f"{what}: {s} is a reference segment (it has no units)")
    for seg in refs + [s for ac in classes for s in ac["segments"] if s["kind"] == "reference"]:
        for b in sorted(set(seg["builds"]) - set(pack["builds"])):
            err.append(f"segment {seg['id']}: interval for unknown build {b}")
        for b, c in sorted(pack["builds"].items()):
            sp = seg["builds"].get(b)
            if sp is None:
                err.append(f"segment {seg['id']}: no interval for build {b}")
            elif not (c["start0"] <= sp["start0"] < sp["end"] <= c["end"]):
                err.append(f"segment {seg['id']}: builds.{b} [{sp['start0']}, {sp['end']}) is empty or outside "
                           f"the locus interval [{c['start0']}, {c['end']})")
            else:
                for p in c.get("patches", []):
                    if p["start0"] < sp["end"] and sp["start0"] < p["end"]:
                        err.append(f"builds.{b}: patch [{p['start0']}, {p['end']}) overlaps a reference segment")
    gene_minus = pack["unit_orientation"] == "gene" and pack["identity"]["strand"] == "-"
    for b, c in sorted(pack["builds"].items()):
        spans = [seg["builds"][b] for seg in refs if b in seg["builds"]]
        if gene_minus != bool(c.get("reverse")):
            spans.reverse()  # assembly flips the segment order
        if any(x["end"] > y["start0"] for x, y in zip(spans, spans[1:])):
            err.append(f"builds.{b}: reference segments overlap or are not in reference order")
    for i, ac in enumerate(classes):
        if not any(s["kind"] == "reference" for s in ac["segments"]):
            continue
        repl = {s["id"]: s for s in ac["segments"]}
        eff = [repl.get(s["id"], s) for s in pack["segments"]]
        for b in sorted(pack["builds"]):
            spans = sorted((s["builds"][b] for s in eff if s["kind"] == "reference" and b in s["builds"]),
                           key=lambda x: x["start0"])
            if any(x["end"] > y["start0"] for x, y in zip(spans, spans[1:])):
                err.append(f"allele_classes/{i} ({ac['id']}): builds.{b}: reference segments overlap")


def check_arrays(pack, err):
    """`array` segments name known units; a class `duplicate` names an array block and >= 1 copy."""
    classes = pack.get("allele_classes", [])
    for seg in pack["segments"] + [s for ac in classes for s in ac["segments"]]:
        if seg["kind"] == "array":
            if not seg["units"]:
                err.append(f"segment {seg['id']}: empty unit array")
            for u in seg["units"]:
                if u not in pack["units"]:
                    err.append(f"segment {seg['id']}: unit {u!r} has no unit sequence")
    for i, ac in enumerate(classes):
        d = ac.get("duplicate")
        if d is None:
            continue
        at = f"allele_classes/{i} ({ac['id']}): duplicate"
        seg = next((s for s in ac["segments"] + pack["segments"] if s["id"] == d["segment"]), None)
        if seg is None or seg["kind"] != "array":
            err.append(f"{at}: segment {d['segment']} is not an array segment")
            continue
        n = len(seg["units"])
        if not 1 <= d["start"] <= d["end"] <= n:
            err.append(f"{at}: units {d['start']}..={d['end']} outside 1..={n} of {d['segment']}")
        if not 1 <= d["copies"] <= 1000:
            err.append(f"{at}: copies must be in 1..=1000")


def check(pack):
    err, warn = [], []
    units = pack["units"]
    seg_ids = [s["id"] for s in pack["segments"]]
    if len(set(seg_ids)) != len(seg_ids):
        err.append("duplicate segment ids")
    if pack["builds"] and all(c.get("reverse") for c in pack["builds"].values()):
        err.append("builds: every build is reverse; write the units in their orientation instead")
    for b, c in pack["builds"].items():
        if c["start0"] >= c["end"]:
            err.append(f"builds.{b}: start0 >= end")
        for p in c.get("patches", []):
            if not (c["start0"] <= p["start0"] <= p["end"] <= c["end"]):
                err.append(f"builds.{b}: patch outside locus interval")
    check_reference(pack, err)
    check_arrays(pack, err)
    reach_all = set()
    for seg in pack["segments"] + [s for ac in pack.get("allele_classes", []) for s in ac["segments"]]:
        if seg["kind"] == "fixed" and len(seg["sequence"]) % seg.get("unit_bp", 1):
            err.append(f"segment {seg['id']}: unit_bp {seg['unit_bp']} does not divide the sequence length")
        if seg["kind"] == "array":
            reach_all |= set(seg["units"])
        if seg["kind"] != "repeat":
            continue
        ch, ln = seg["chain"], seg["length"]
        named = set(ch["start"]) | set(ch["transitions"]) | set(ch.get("end_states", []))
        named |= {t for row in ch["transitions"].values() for t in row}
        for s in sorted(named - set(units)):
            err.append(f"segment {seg['id']}: state {s!r} has no unit sequence")
        r = reachable(ch)
        reach_all |= r
        for s in sorted(r - set(ch["transitions"]) - set(ch.get("end_states", []))):
            err.append(f"segment {seg['id']}: reachable state {s!r} has no outgoing row and is not an end state")
        lo = ln.get("min", ln.get("value", 0))
        hi = ln.get("max", ln.get("value", lo))
        if ln["kind"] == "empirical":
            ks = [int(k) for k in ln["pmf"]]
            lo, hi = min(ks), max(ks)
        if lo > hi:
            err.append(f"segment {seg['id']}: length min > max")
        elif not can_end(ch, max(lo, 1), hi):
            err.append(f"segment {seg['id']}: no chain of allowed length reaches an end state")
    for u in sorted(set(units) - reach_all):
        warn.append(f"unit {u!r} is unreachable by any chain (only placeable via explicit structure)")
    for name, v in pack.get("variants", {}).items():
        if v["segment"] not in seg_ids:
            err.append(f"variant {name}: unknown segment {v['segment']}")
        missing = [u for u in v["allowed_units"] if u not in units]
        if missing:
            err.append(f"variant {name}: unknown units {missing}")
        if not set(v["allowed_units"]) & reach_all:
            warn.append(f"variant {name}: no allowed unit is reachable; random placement impossible")
        for u in set(v["allowed_units"]) & set(units):
            n = len(units[u])
            for e in v["edits"]:
                if e["start"] - 1 > n or e["start"] - 1 + e["del_len"] > n:
                    err.append(f"variant {name}: edit {e} exceeds unit {u} (len {n})")
                n += len(e["ins"]) - e["del_len"]
    for rule in pack.get("variant_rules", []):
        if rule["segment"] not in seg_ids:
            err.append(f"variant_rule {rule['id']}: unknown segment")
    for s in (pack.get("ranges") or {}).get("counted_segments", []):
        if s not in seg_ids:
            err.append(f"ranges.counted_segments: unknown segment {s}")
    ids = [c["variation_id"] for c in pack.get("clinvar", [])]
    if len(set(ids)) != len(ids):
        err.append("clinvar: duplicate variation_id")
    prov = pack["provenance"]
    for sec in SECTIONS:
        if pack.get(sec) and not any(k == f"/{sec}" or k.startswith(f"/{sec}/") for k in prov):
            err.append(f"provenance: section /{sec} has no provenance entry")
    for k in prov:
        node = pack
        for part in k.strip("/").split("/"):
            node = node[int(part)] if isinstance(node, list) and part.isdigit() else (
                node.get(part) if isinstance(node, dict) else None)
            if node is None:
                err.append(f"provenance key {k} points at nothing")
                break
    return err, warn


def main():
    schema = json.loads(Path(sys.argv[1]).read_text())
    jsonschema.Draft202012Validator.check_schema(schema)
    val = jsonschema.Draft202012Validator(schema)
    bad = 0
    for p in sys.argv[2:]:
        pack = json.loads(Path(p).read_text())
        errs = [f"schema: {'/'.join(map(str, e.absolute_path))}: {e.message[:200]}" for e in val.iter_errors(pack)]
        warns = []
        if not errs:
            e2, warns = check(pack)
            errs += e2
        for w in warns:
            print(f"{p}: warning: {w}")
        for e in errs:
            print(f"{p}: ERROR: {e}")
        print(f"{p}: {'FAIL' if errs else 'ok'} ({len(errs)} errors, {len(warns)} warnings)")
        bad += bool(errs)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
