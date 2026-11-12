"""Map gnomAD v3 STR allele-size histograms onto tralala pack segments (proposal only)."""
import json, re, sys, glob
from pathlib import Path
REPO, GN = Path(sys.argv[1]), Path(sys.argv[2])
gn = {}
for f in glob.glob(str(GN / "*.json")):
    if f.endswith("list.json"): continue
    d = json.load(open(f))["data"]["short_tandem_repeat"]; gn[d["id"]] = d
lst = {x["id"]: x for x in json.load(open(GN / "list.json"))["data"]["short_tandem_repeats"]}
def units(piece, ulen):
    n = 0
    for tok in piece.split():
        m = re.fullmatch(r"\(([A-Z]+)\)(\d+)", tok)
        if m: n += int(m.group(2)) * len(m.group(1)) // ulen
        elif re.fullmatch(r"[ACGT]+", tok): n += len(tok) // ulen
        else: return None
    return n
out = {}
for f in sorted(glob.glob(str(REPO / "packs/*/pack.json"))):
    p = json.load(open(f)); b = p["builds"]["hg38"]; chrom = b["chrom"].removeprefix("chr")
    hits = [g for g in lst.values() if g["main_reference_region"]["chrom"] == chrom
            and g["main_reference_region"]["start"] < b["end"] and g["main_reference_region"]["stop"] > b["start0"]]
    r = {"pack": p["id"], "gnomad_ids": [g["id"] for g in hits]}
    out[p["id"]] = r
    if len(hits) != 1: r["status"] = "no_gnomad" if not hits else "multiple_gnomad"; continue
    g = gn[hits[0]["id"]]; reg = hits[0]["main_reference_region"]; ru = g["reference_repeat_unit"]
    var = [i for i, s in enumerate(p["segments"]) if s.get("kind") == "repeat" and s["length"]["kind"] in ("uniform", "truncated_normal", "empirical")]
    reps = {x["repunit"] for x in g["allele_size_distribution"]}
    r.update(gnomad_region=f"chr{chrom}:{reg['start']}-{reg['stop']}", gnomad_unit=ru, gnomad_repunits=sorted(reps))
    if len(var) != 1: r["status"] = "multi_variable_segments"; continue
    if p.get("allele_classes"): r["class_pack"] = True
    seg = p["segments"][var[0]]; ulen = len(ru)
    struct = b["reference_allele"]["structure"]; pieces = struct.split(" | ")
    piece = pieces[var[0]] if len(pieces) == len(p["segments"]) else (struct if len(p["segments"]) == 1 else struct.split()[0])
    seg_ref = units(piece, ulen)
    glen = reg["stop"] - reg["start"]
    if seg_ref is None or glen % ulen: r["status"] = f"cannot_count (piece {piece!r}, gnomAD bp {glen})"; continue
    off = seg_ref - glen // ulen
    exact = (reg["start"], reg["stop"]) == (b["start0"], b["end"]) and len(p["segments"]) == 1
    h = {}
    main = ru if ru in reps else None
    for x in g["allele_size_distribution"]:
        if x["repunit"] != main: continue
        for y in x["distribution"]: h[y["repunit_count"] + off] = h.get(y["repunit_count"] + off, 0) + y["frequency"]
    lm = seg["length"]; lo, hi = lm.get("min"), lm.get("max")
    n = sum(h.values()); inb = {k: v for k, v in h.items() if lo is not None and lo <= k <= hi and k >= 1}
    m = sum(inb.values())
    r.update(status="ok" if exact else "offset_review", segment=seg["id"], segment_ref_units=seg_ref,
             gnomad_ref_units=glen // ulen, offset=off, placeholder={"min": lo, "max": hi, "kind": lm["kind"]},
             alleles_total=n, alleles_in_band=m, frac_outside_band=round(1 - m / n, 6) if n else None,
             counts_all={str(k): v for k, v in sorted(h.items())},
             pmf={str(k): round(v / m, 6) for k, v in sorted(inb.items())} if m else None,
             other_repunits_dropped=sorted(reps - {main}))
print(json.dumps(out, indent=1))
