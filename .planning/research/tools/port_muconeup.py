#!/usr/bin/env python3
"""Port MucOneUp config.json (MUC1) to a tralala-locus-pack/1 JSON file, reproducibly.

    python3 -I port_muconeup.py <MucOneUp/config.json> <muconeup_commit> <out pack.json>

Reads data only, never MucOneUp code. Edit semantics are converted from MucOneUp's four change
types (spec: .planning/research/01-muconeup.md section 2.3) to one generic form:
    {start (1-based in the current unit), del_len, ins}, applied in order.
The script proves the conversion by applying both semantics to every catalogued variant on every
allowed unit and requiring identical output. It exits non-zero on any difference.
"""
import json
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


units = cfg["repeats"]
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
        "kind": v.get("type", "real"), "citation": v.get("citation"),
        "strict": True,  # tralala default: no silent retargeting (01-muconeup.md A7)
    }

lm = cfg["length_model"]
pack = {
    "schema": "tralala-locus-pack/1",
    "id": "ADTKD_MUC1",
    "version": "0.1.0",
    "licence": "CC-BY-4.0",
    "repeat_class": "vntr",
    "attribution": [
        "STRchive (https://strchive.org), CC BY 4.0, locus ADTKD_MUC1 at commit 84a798a3",
        f"MucOneUp (https://github.com/berntpopp/MucOneUp) config.json at {commit}, MIT",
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
    "segments": [{
        "id": "vntr", "kind": "repeat",
        "chain": {"start": {"1": 1.0}, "end_states": ["9"],
                  "transitions": {f: {t: w for t, w in row.items() if t != "END"}
                                  for f, row in cfg["probabilities"].items()
                                  if any(t != "END" for t in row)}},
        "length": {"kind": "truncated_normal", "mean": lm["mean_repeats"],
                   "sd": (lm["max_repeats"] - lm["min_repeats"]) / 4,
                   "min": lm["min_repeats"], "max": lm["max_repeats"]},
    }],
    "ranges": {"note": "MUC1 disease is caused by frameshifts, not length; no length ranges"},
    "variants": variants,
    "variant_rules": [{"id": "muc1_frameshift", "segment": "vntr", "net_len_mod3": 1,
                       "class": "pathogenic"}],
    "assays": {"amplicon": [{"name": "wenzel2018_lr_pcr", **{k: cfg["amplicon_params"][k]
                             for k in cfg["amplicon_params"] if k in ("forward_primer", "reverse_primer")}}]},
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
        "/units": src("2-39", "units L/R/S differ from VNtyper by 1 bp each (open gap)"),
        "/segments/0/chain": src("66-189", "MLE from Wenzel 2018 structures (PMID 29520014); "
                                 "END rows folded into end_states"),
        "/segments/0/length": src("190-196", "MucOneUp behaviour: gauss(mean, (max-min)/4) truncated; "
                                  "data are bimodal (gap)"),
        "/ranges": [{"source": "GeneReviews", "id": "NBK153723",
                     "note": "ADTKD-MUC1 is frameshift-driven; VNTR length is not diagnostic"}],
        "/variants": src("197-502", "converted to {start, del_len, ins}; equivalence checked per unit"),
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
