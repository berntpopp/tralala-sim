#!/usr/bin/env python3
"""Port MucOneUp config.json (MUC1) to a tralala-locus-pack/1 JSON file, reproducibly.

    python3 -I port_muconeup.py <MucOneUp/config.json> <muconeup_commit> <out pack.json>

Reads data only, never MucOneUp code. Edit semantics are converted from MucOneUp's four change
types (spec: .planning/research/01-muconeup.md section 2.3) to one generic form:
    {start (1-based in the current unit), del_len, ins}, applied in order.
The script proves the conversion by applying both semantics to every catalogued variant on every
allowed unit and requiring identical output. It exits non-zero on any difference.

Four explicit corrections to the MucOneUp data (user-approved; evidence in
.planning/research/07-decisions/muc1.md, issues #1, #3, #19):
  1. Unit L gets A, not G, at position 49 (Wenzel 2018 Fig. 5). Parity fixtures keep MucOneUp's L.
  2. The default VNTR length model is a two-component normal mixture fitted by EM to the 37
     Wenzel 2018 allele lengths, discretised to an `empirical` pmf. MucOneUp's truncated normal
     stays available as the weight-0 allele class `muconeup_parity` (select it with
     `class = "muconeup_parity"` on a `[[locus.haplotype]]`).
  3. Olinger 2020 is PMID 32450155, not 32647000.
  4. dupC may sit in every unit with the 7-C tract at 53-59, not only X (v0.2.0 design 4.3; Kirby 2013,
     PMID:23396133; Saei 2023 Table S3, PMID:37456840).
"""
import json
import math
import re
import sys
from pathlib import Path

cfg_path, commit, out = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
cfg = json.loads(cfg_path.read_text())


def src(lines, note=None):
    p = {"source": "MucOneUp", "file": "config.json", "commit": commit, "lines": lines}
    return [p | ({"note": note} if note else {})]


def muconeup_apply(seq, changes):
    """MucOneUp change semantics, re-specified from 01-muconeup.md 2.3 (not copied code)."""
    for c in changes:
        s, e, ins, t = c["start"], c.get("end"), c.get("sequence", ""), c["type"]
        if t == "insert":
            seq = seq[: s - 1] + ins + seq[s - 1:]
        elif t == "delete":
            seq = seq[: s - 1] + seq[e:]
        elif t == "replace":
            seq = seq[: s - 1] + ins + seq[e:]
        elif t == "delete_insert":  # keep start and end; replace the bases strictly between
            seq = seq[:s] + ins + seq[e - 1:]
        else:
            raise SystemExit(f"unknown change type {t}")
    return seq


def to_edit(c):
    s, e, ins, t = c["start"], c.get("end"), c.get("sequence", ""), c["type"]
    return {"insert": {"start": s, "del_len": 0, "ins": ins},
            "delete": {"start": s, "del_len": e - s + 1, "ins": ""},
            "replace": {"start": s, "del_len": e - s + 1, "ins": ins},
            "delete_insert": {"start": s + 1, "del_len": e - s - 1, "ins": ins}}[t]


def edit_apply(seq, edits):
    for x in edits:
        i = x["start"] - 1
        assert 0 <= i <= len(seq) and i + x["del_len"] <= len(seq), (x, len(seq))
        seq = seq[:i] + x["ins"] + seq[i + x["del_len"]:]
    return seq


units = dict(cfg["repeats"])

# Correction 1 (#1): Wenzel et al. 2018, Sci Rep 8:4170, Fig. 5 (CC BY 4.0, PMC5843638) defines L as
# X + G18A + C55G. MucOneUp (since 0.50.1) and the Vrbacka dictionary carry an extra A49G.
WENZEL_L = "GCCCACGGTGTCACCTCAGCCCCGGACACCAGGCCGGCCCCGGGCTCCACCGCCGCCCCA"
MUCONEUP_L = WENZEL_L[:48] + "G" + WENZEL_L[49:]
if units["L"] not in (WENZEL_L, MUCONEUP_L):
    raise SystemExit(f"unit L is neither Wenzel 2018 nor the known MucOneUp variant: {units['L']}")
units["L"] = WENZEL_L


def olinger(citation):
    """Correction 3 (#19): MucOneUp cites Olinger 2020 with PMID 32647000 (an unrelated paper)."""
    return citation and re.sub(r"Olinger et al\. 2020, PMID:(32647000|32450155)",
                               "Olinger et al. 2020, Kidney Int 98(3):717-731, PMID:32450155", citation)

# Correction 4 (v0.2.0 design 4.3): dupC is the extra C of the 7-C tract at 53-59 (Kirby 2013), so every unit
# carrying that tract may take it; MucOneUp allows X only. Saei 2023 Table S3 calls dupC in motif 5 and W, too.
C7 = sorted(u for u, s in units.items() if s[52:59] == "C" * 7 and s[51] != "C" and s[59] != "C")
if "X" not in C7 or cfg["mutations"]["dupC"]["allowed_repeats"] != ["X"]:
    raise SystemExit(f"dupC: expected MucOneUp allowed_repeats [X] and X in the C7 units, got {C7}")
cfg["mutations"]["dupC"]["allowed_repeats"] = C7

variants, checked = {}, 0
for name, v in sorted(cfg["mutations"].items()):
    edits = [to_edit(c) for c in v["changes"]]
    for u in v["allowed_repeats"]:
        a, b = muconeup_apply(units[u], v["changes"]), edit_apply(units[u], edits)
        if a != b:
            raise SystemExit(f"semantic mismatch: {name} on unit {u}")
        checked += 1
    variants[name] = {
        "segment": "vntr", "allowed_units": v["allowed_repeats"], "edits": edits,
        "net_len": len(edit_apply(units[v["allowed_repeats"][0]], edits)) - len(units[v["allowed_repeats"][0]]),
        "kind": v.get("type", "real"), "citation": olinger(v.get("citation")),
        "strict": True,  # tralala default: no silent retargeting (01-muconeup.md A7)
    }

lm = cfg["length_model"]
LO, HI = lm["min_repeats"], lm["max_repeats"]

# Correction 2 (#3): allele lengths (units 1..9 inclusive) of the Wenzel 2018 Fig. 4 structures
# (CC BY 4.0), deduplicated by (family, structure): n = 37. Aggregate counts only, no structures.
WENZEL_LENGTHS = {42: 1, 43: 4, 44: 7, 46: 1, 50: 1, 51: 2, 52: 1, 69: 1, 70: 3, 75: 1, 76: 2,
                  77: 3, 78: 1, 79: 2, 80: 1, 82: 3, 83: 2, 85: 1}


def fit_mixture(counts, iters=2000):
    """Two-component normal mixture by EM (MLE variances), started at the split < 60 / >= 60."""
    xs = [x for x, n in counts.items() for _ in range(n)]
    comps = []
    for part in ([x for x in xs if x < 60], [x for x in xs if x >= 60]):
        m = sum(part) / len(part)
        comps.append([len(part) / len(xs), m, math.sqrt(sum((x - m) ** 2 for x in part) / len(part))])
    for _ in range(iters):
        dens = [[w * math.exp(-((x - m) / s) ** 2 / 2) / s for w, m, s in comps] for x in xs]
        resp = [[d / sum(row) for d in row] for row in dens]
        for j, c in enumerate(comps):
            r = [row[j] for row in resp]
            n = sum(r)
            m = sum(ri * x for ri, x in zip(r, xs)) / n
            c[:] = [n / len(xs), m, math.sqrt(sum(ri * (x - m) ** 2 for ri, x in zip(r, xs)) / n)]
    return comps


def discretise(comps, lo, hi):
    """Mass of [k - 0.5, k + 0.5) per integer k in [lo, hi], renormalised; < 1e-6 dropped."""
    def cdf(x, m, s):
        return 0.5 * (1 + math.erf((x - m) / (s * math.sqrt(2))))
    mass = {k: sum(w * (cdf(k + 0.5, m, s) - cdf(k - 0.5, m, s)) for w, m, s in comps)
            for k in range(lo, hi + 1)}
    total = sum(mass.values())
    return {str(k): round(v / total, 6) for k, v in mass.items() if v / total >= 1e-6}


MIXTURE = fit_mixture(WENZEL_LENGTHS)
(w1, m1, s1), (w2, m2, s2) = MIXTURE
# muc1.md #3 Option B: w 0.459/0.541, mean 45.41/77.50, sd 3.22/4.70
assert abs(w1 - 0.459) < 1e-3 and abs(m1 - 45.41) < 0.01 and abs(m2 - 77.50) < 0.01, MIXTURE
assert abs(s1 - 3.22) < 0.01 and abs(s2 - 4.70) < 0.01, MIXTURE
PMF = discretise(MIXTURE, LO, HI)
MIX_NOTE = (f"w {w1:.3f}/{w2:.3f}, mean {m1:.2f}/{m2:.2f}, sd {s1:.2f}/{s2:.2f}; per-unit mass on "
            f"[{LO}, {HI}], renormalised, < 1e-6 dropped, rounded to 6 dp")
chain = {"start": {"1": 1.0}, "end_states": ["9"],
         "transitions": {f: {t: w for t, w in row.items() if t != "END"}
                         for f, row in cfg["probabilities"].items()
                         if any(t != "END" for t in row)}}
pack = {
    "schema": "tralala-locus-pack/1",
    "id": "ADTKD_MUC1",
    "version": "0.2.0",
    "licence": "CC-BY-4.0",
    "repeat_class": "vntr",
    "attribution": [
        "STRchive (https://strchive.org), CC BY 4.0, locus ADTKD_MUC1 at commit 84a798a3",
        f"MucOneUp (https://github.com/berntpopp/MucOneUp) config.json at {commit}, MIT",
        "Wenzel et al. 2018, Sci Rep 8:4170, PMID 29520014, PMC5843638, CC BY 4.0 "
        "(unit L; VNTR length mixture)",
    ],
    "identity": {"gene": "MUC1", "hgnc_id": "HGNC:7508", "mane_select": None,
                 "refseq_select": "NM_001371720.2", "strand": "-", "region_type": "coding_exon"},
    "diseases": [{"name": "ADTKD-MUC1", "mondo": "MONDO:0020726", "omim": "174000",
                  "inheritance": "AD", "association": "mendelian"}],
    "chrom_class": "autosome",
    "count_convention": "60-bp MUC1 VNTR units, units 1..9 inclusive",
    "unit_orientation": "gene",
    "builds": {
        "hg38": {"chrom": "chr1", "start0": 155188486, "end": 155192239,
                 "reference_allele": {"tiles_cleanly": False, "normal": True}},
        "hg19": {"chrom": "chr1", "start0": 155160962, "end": 155162030,
                 "reference_allele": {"tiles_cleanly": False, "normal": True,
                                      "note": "hg19 reference carries a short (~18-unit) array"}},
        "t2t": {"chrom": "chr1", "start0": 154328102, "end": 154330802,
                "reference_allele": {"tiles_cleanly": True, "copies": 45, "normal": True}},
    },
    # MucOneUp stores flank *sequence*; packs store only a length, flanks come from the reference FASTA
    "flank_bp": len(cfg["constants"]["hg38"]["left"]),
    "units": units,
    "segments": [{"id": "vntr", "kind": "repeat", "chain": chain,
                  "length": {"kind": "empirical", "pmf": PMF}}],
    # MucOneUp's length model, for parity runs only (weight 0: never drawn unless requested).
    "allele_classes": [{"id": "muconeup_parity", "weight": 0, "segments": [{
        "id": "vntr", "kind": "repeat", "chain": chain,
        "length": {"kind": "truncated_normal", "mean": lm["mean_repeats"], "sd": (HI - LO) / 4,
                   "min": LO, "max": HI}}]}],
    "ranges": {"note": "MUC1 disease is caused by frameshifts, not length; no length ranges"},
    "variants": variants,
    "variant_rules": [{"id": "muc1_frameshift", "segment": "vntr", "net_len_mod3": 1,
                       "class": "pathogenic"}],
    # MucOneUp primes in MUC1 (minus-strand) orientation; tralala wants the + strand pair, so they swap.
    "assays": {"amplicon": [{"name": "wenzel2018_lr_pcr",
                             "forward_primer": cfg["amplicon_params"]["reverse_primer"],
                             "reverse_primer": cfg["amplicon_params"]["forward_primer"]}]},
    "modules": {
        # tralala-only keys: the primer MucOneUp picks by name (snapshot_validator.py) and the
        # ORF length floor of `muconeup analyze orfs --orf-min-aa` (default 100).
        "snapshot": {"module": "pcr-digest-snapshot/0", "params": {
            k: v | {"snapshot": v["snapshot"] | {"primary_primer": "primer_7c"}}
            for k, v in cfg["snapshot_validation"].items()}},
        "protein": {"module": "orf-motif-score/0",
                    "params": cfg["toxic_protein_detection"] | {"min_orf_aa": 100}},
    },
    "provenance": {
        "/identity": [{"source": "GeneFoundry", "tool": "hgnc_resolve_symbol", "id": "HGNC:7508"},
                      {"source": "04-loci/MUC1.md", "note": "RefSeq Select via NCBI Datasets"}],
        "/diseases/0": [{"source": "GeneFoundry", "tool": "mondo_resolve_disease", "id": "MONDO:0020726"}],
        "/builds/hg38": src("44", "0-based start = config start - 1; flank anchors verified on UCSC hg38"),
        "/builds/hg19": src("49", "flank anchors verified on UCSC hg19; short reference array"),
        "/builds/t2t": [{"source": "UCSC hs1", "note": "derived by flank anchoring; 45 clean units",
                         "file": "04-loci/MUC1.md"}],
        "/flank_bp": src("40-50"),
        "/units": src("2-39", "R and S match Wenzel 2018 Fig. 5; VNtyper's R and S differ by 1 bp "
                      "each (VNtyper wrong). L corrected, see /units/L"),
        "/units/L": [{"source": "Wenzel et al. 2018, Sci Rep 8:4170, Fig. 5", "id": "PMID:29520014",
                      "note": "CC BY 4.0, PMC5843638. X + G18A + C55G. MucOneUp (>= 0.50.1) and the "
                              "Vrbacka dictionary have G at position 49, VNtyper and Wenzel A; "
                              "tralala follows Wenzel, so MucOneUp parity differs for L"}],
        "/segments/0/chain": src("66-189", "MLE from Wenzel 2018 structures (PMID 29520014); "
                                 "END rows folded into end_states"),
        "/segments/0/length": [{"source": "Wenzel et al. 2018, Sci Rep 8:4170, Fig. 4",
                                "id": "PMID:29520014",
                                "note": "CC BY 4.0. Two-component normal mixture fitted by EM to the 37 "
                                        "allele lengths deduplicated by (family, structure): " + MIX_NOTE +
                                        ". European ADTKD families only"}],
        "/allele_classes": src("190-196", "muconeup_parity: MucOneUp's length model, "
                               "gauss(mean, (max-min)/4) rounded and truncated; chain as /segments/0"),
        "/ranges": [{"source": "GeneReviews", "id": "NBK153723",
                     "note": "ADTKD-MUC1 is frameshift-driven; VNTR length is not diagnostic"}],
        "/variants": src("197-502", "converted to {start, del_len, ins}; equivalence checked per unit; "
                         "Olinger 2020 PMID corrected from 32647000 to 32450155 (Europe PMC); "
                         "dupC allowed in every unit with the 7-C tract at 53-59 (" + ",".join(C7) + "; MucOneUp: X "
                         "only), Kirby 2013 PMID:23396133 and Saei 2023 PMID:37456840 Table S3 (dupC called in motifs "
                         "5 and W); ins25bp start 31 equals Saei Table S3 J/A/N POS 30 T>T+25 (reverse-complement "
                         "motif coordinates)"),
        "/variant_rules": [{"source": "04-loci/MUC1.md", "note": "net +1 (mod 3) indel in any unit"}],
        "/assays/amplicon": src("540-551", "PMID 29520014"),
        "/modules/snapshot": src("582-630"),
        "/modules/protein": src("631-645"),
    },
}
for k in ("forward_primer", "reverse_primer"):
    if k not in pack["assays"]["amplicon"][0]:
        raise SystemExit(f"amplicon_params lacks {k}; keys are {sorted(cfg['amplicon_params'])}")
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(pack, indent=1, sort_keys=True) + "\n")
print(f"wrote {out}: {len(units)} units, {len(variants)} variants, {checked} variant-unit "
      f"conversions verified identical")
