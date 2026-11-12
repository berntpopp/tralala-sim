#!/usr/bin/env python3
"""Copy accepted proposal fields into the curated overlays (issues #9 and #10), as decided by the maintainer.

    python3 -I ingest.py <repo> <ID>...      # the IDs the builder generates (Makefile GENERATED)

- length (#10): gnomAD v3.1 pooled counts (evidence.length.counts_all, already shifted to segment units), cut to
  the pack normal band (evidence.length.placeholder), bins with < 5 alleles dropped, renormalised, 6 dp.
  -> length_model.kind / .weights (+ .target_segment when the target is not 'body').
- ClinVar (#9): pathogenic / likely pathogenic records only -> disease.clinvar {variation_id, classification,
  review_status, title}.
- Every proposal's committed evidence.length.counts_all also loses its < 5 bins (maintainer decision Q2).
Re-running replaces these fields (idempotent). Hand-made packs (not in the ID list) are edited by hand.
"""
import json
import sys
from pathlib import Path

MIN_ALLELES = 5
PLP = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic", "Pathogenic; risk factor",
       "Likely pathogenic; risk factor"}
PAPER = "Rajan-Babu et al., Nat Commun 2026, PMID:42686677, doi:10.1038/s41467-026-75404-y"
ATTRIBUTION = ("gnomAD v3.1 short tandem repeat allele-size distributions (https://gnomad.broadinstitute.org), "
               f"CC0-1.0, attribution requested; {PAPER}; pooled across ancestries and sexes, cut to the normal band, "
               f"bins < {MIN_ALLELES} alleles dropped, re-structured by tralala")


def pmf(ev):
    lo, hi = ev["placeholder"]["min"], ev["placeholder"]["max"]
    kept = {int(k): n for k, n in ev["counts_all"].items() if lo <= int(k) <= hi and n >= MIN_ALLELES}
    if not kept:
        raise SystemExit(f"no bin with >= {MIN_ALLELES} alleles in the band {lo}-{hi}")
    tot = sum(kept.values())
    return {str(k): round(n / tot, 6) for k, n in sorted(kept.items())}, tot, lo, hi


def gnomad_prov(p, note):
    q = dict(p, dataset=p["dataset"].replace("Weisburd et al., Nat Commun 2026, PMID:42686677, "
                                             "doi:10.1038/s41467-026-75404-y", PAPER))
    return [dict(q, note=note, attribution=ATTRIBUTION) if note else q]


def fields(prop, ev):
    out = []
    by = {f["path"]: f for f in prop["fields"]}
    if "length_model.weights" in by:
        w = by["length_model.weights"]
        weights, tot, lo, hi = pmf(ev)
        p = w["provenance"][0]
        note = (f"all ancestries and both sexes pooled, all quality bins, repunit {ev['gnomad_unit']}; counts shifted by "
                f"{ev['offset']:+d} to segment '{w['target_segment']}' units; cut to the pack normal band {lo}-{hi}; bins "
                f"with < {MIN_ALLELES} alleles dropped ({tot}/{ev['alleles_total']} alleles kept); renormalised, 6 dp")
        out.append({"path": "length_model.kind", "action": "add", "value": "categorical",
                    "provenance": gnomad_prov(by["length_model.kind"]["provenance"][0], None)})
        out.append({"path": "length_model.weights", "action": "add", "value": weights, "provenance": gnomad_prov(p, note)})
        if w["target_segment"] != "body":
            out.append({"path": "length_model.target_segment", "action": "add", "value": w["target_segment"],
                        "provenance": [{"source": "tralala curation", "note": "segment the gnomAD counts were shifted "
                                        "to (proposal evidence.length.segment)"}]})
    if "disease.clinvar" in by:
        c = by["disease.clinvar"]
        recs = [{k: r[k] for k in ("variation_id", "classification", "review_status", "title")}
                for r in c["value"] if r["classification"] in PLP]
        if recs:
            prov = [dict(c["provenance"][0], filter=c["provenance"][0]["filter"] + "; classification pathogenic or "
                         "likely pathogenic only (maintainer decision, issue #9)")]
            out.append({"path": "disease.clinvar", "action": "add", "value": recs, "provenance": prov})
    return out


def write(path, obj, old):
    """Keep the file's own indent and final newline (the overlays mix both), so diffs show only the change."""
    indent = len(old.splitlines()[1]) - len(old.splitlines()[1].lstrip(" "))
    path.write_text(json.dumps(obj, indent=indent, ensure_ascii=False) + ("\n" if old.endswith("\n") else ""))


def main():
    repo, ids = Path(sys.argv[1]), set(sys.argv[2:])
    props = repo / ".planning/research/07-decisions/proposals"
    for f in sorted(props.glob("*.proposal.json")):
        prop = json.loads(f.read_text())
        ev = prop["evidence"].get("length")
        oid = prop["strchive_id"]
        if oid in ids:
            ov_path = repo / f".planning/research/04-loci/overlays/{oid}.overlay.json"
            old = ov_path.read_text()
            ov = json.loads(old)
            new = fields(prop, ev)
            ov["fields"] = [x for x in ov["fields"] if x["path"] not in {y["path"] for y in new}] + new
            write(ov_path, ov, old)
            print(oid, [x["path"] for x in new])
        if ev:  # Q2: committed evidence keeps no bin under MIN_ALLELES
            ev["counts_all"] = {k: n for k, n in ev["counts_all"].items() if n >= MIN_ALLELES}
            write(f, prop, f.read_text())


if __name__ == "__main__":
    main()
