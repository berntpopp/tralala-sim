#!/usr/bin/env python3
"""Reproducible STRchive -> tralala locus-seed importer (stdlib only).

    python3 -I strchive_import.py [--commit SHA] [--cache DIR] [--out DIR] [--offline]

1. Fetches the four STRchive data files at a pinned commit into --cache and
   verifies or records their SHA-256 in <out>/SOURCE.json (committed).
2. Writes one deterministic seed per locus to <out>/<STRchive id>.json. Every
   STRchive field is kept with provenance; nothing is curated here.
Curated research lives in separate overlay files (04-loci/*.md / *.overlay.*),
so re-running with a newer --commit refreshes seeds without touching curation.
Update flow: bump --commit, re-run, review `git diff` of the seeds.

ponytail: lives in .planning/ until Phase 4, then becomes `tralala pack import
strchive` in Rust or a tools/ script; the seed format is tralala-locus-seed/1.
"""
import argparse
import hashlib
import json
import sys
import urllib.request
from pathlib import Path

REPO = "dashnowlab/STRchive"
DEFAULT_COMMIT = "84a798a36d63c9916faa7f6a47c683342c60ec85"  # v2.28.0 data, 2026-10-29
FILES = ["STRchive-loci.json", "STRchive-loci.schema.json",
         "STRchive-citations.json", "criTRia-curations.json"]
LICENCE = "CC-BY-4.0"
ATTRIBUTION = ("STRchive (https://strchive.org) by Harriet Dashnow et al., CC BY 4.0; "
               "fields copied verbatim and re-structured by tralala.")

# pack section -> STRchive fields; anything not listed lands in "unmapped" so no field is lost
SECTIONS = {
    "identity": ["id", "gene", "gene_strand", "location_in_gene", "omim_gene", "year", "novel"],
    "disease": ["disease", "disease_id", "disease_description", "omim", "mondo", "orphanet",
                "medgen", "gard", "malacard", "inheritance", "mechanism", "mechanism_detail",
                "age_onset", "age_onset_min", "age_onset_max", "typ_age_onset_min",
                "typ_age_onset_max", "prevalence", "prevalence_details", "association_type",
                "evidence", "hpo_terms", "disease_tags"],
    "motifs": ["motif_len", "ref_copies", "locus_structure",
               "reference_motif_reference_orientation",
               "pathogenic_motif_reference_orientation", "pathogenic_motif_gene_orientation",
               "benign_motif_reference_orientation", "benign_motif_gene_orientation",
               "unknown_motif_reference_orientation", "unknown_motif_gene_orientation",
               "interruption_reference_orientation", "interruption_gene_orientation"],
    "length_model": ["benign_min", "benign_max", "intermediate_min", "intermediate_max",
                     "pathogenic_min", "pathogenic_max"],
    "notes": ["details", "detection", "locus_tags"],
    "links": ["references", "additional_literature", "genereviews", "stripy", "webstr_hg19",
              "webstr_hg38", "tr_atlas", "gnomad"],
}
COORD_FIELDS = {"chrom"} | {f"{e}_{b}" for e in ("start", "stop") for b in ("hg19", "hg38", "t2t")}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fetch(commit, cache, offline):
    cache.mkdir(parents=True, exist_ok=True)
    for name in FILES:
        dest = cache / commit / name
        if dest.exists():
            continue
        if offline:
            sys.exit(f"missing {dest} and --offline set")
        dest.parent.mkdir(parents=True, exist_ok=True)
        url = f"https://raw.githubusercontent.com/{REPO}/{commit}/data/{name}"
        with urllib.request.urlopen(url, timeout=60) as r:  # pinned commit, immutable content
            dest.write_bytes(r.read())
    return {n: cache / commit / n for n in FILES}


def check_manifest(out, commit, paths):
    manifest = out / "SOURCE.json"
    sums = {n: sha256(p) for n, p in paths.items()}
    if manifest.exists():
        old = json.loads(manifest.read_text())
        if old["commit"] == commit and old["sha256"] != sums:
            sys.exit(f"checksum mismatch for pinned commit {commit}: refusing to write seeds")
    manifest.write_text(json.dumps({"source": REPO, "commit": commit, "licence": LICENCE,
                                    "attribution": ATTRIBUTION, "sha256": sums},
                                   indent=1, sort_keys=True) + "\n")


def seed(locus, commit, citations, curations):
    lid = locus["id"]

    def prov(field):
        return {"source": "STRchive", "commit": commit, "file": "data/STRchive-loci.json",
                "field": field, "url": f"https://strchive.org/loci/{lid}", "licence": LICENCE}

    present = {k: v for k, v in locus.items() if v not in (None, "", [])}
    pack = {"schema": "tralala-locus-seed/1", "strchive_id": lid, "attribution": ATTRIBUTION}
    for sec, fields in SECTIONS.items():
        pack[sec] = {f: {"value": present[f], "provenance": prov(f)} for f in fields if f in present}
    mapped = COORD_FIELDS.union(*SECTIONS.values())
    pack["unmapped"] = {f: {"value": v, "provenance": prov(f)}
                        for f, v in sorted(present.items()) if f not in mapped}
    # STRchive stores BED-style 0-based half-open intervals; the locus page shows start0 as-is
    pack["coordinates"] = {
        b: {"chrom": locus.get("chrom"), "start0": locus[f"start_{b}"], "end": locus[f"stop_{b}"],
            "convention": "0-based half-open",
            "provenance": [prov("chrom"), prov(f"start_{b}"), prov(f"stop_{b}")]}
        for b in ("hg19", "hg38", "t2t") if locus.get(f"start_{b}") is not None}
    refs = list(dict.fromkeys((locus.get("references") or []) +
                              (locus.get("additional_literature") or [])))
    pack["citations"] = [
        {k: citations[r].get(k) for k in ("id", "title", "doi", "link", "type")
         if citations[r].get(k) is not None} if r in citations else {"id": r, "resolved": False}
        for r in refs]
    cur = curations.get(lid)
    if cur:
        pack["critria_curation"] = {"value": cur, "provenance": {
            "source": "STRchive criTRia", "commit": commit, "file": "data/criTRia-curations.json",
            "licence": LICENCE}}
    return pack


def main():
    ap = argparse.ArgumentParser()
    here = Path(__file__).resolve().parent
    ap.add_argument("--commit", default=DEFAULT_COMMIT)
    ap.add_argument("--cache", type=Path, default=here / ".cache")  # gitignored
    ap.add_argument("--out", type=Path, default=here.parent / "04-loci" / "strchive-seeds")
    ap.add_argument("--offline", action="store_true")
    a = ap.parse_args()

    paths = fetch(a.commit, a.cache, a.offline)
    a.out.mkdir(parents=True, exist_ok=True)
    check_manifest(a.out, a.commit, paths)
    loci = json.loads(paths["STRchive-loci.json"].read_text())
    ids = [x["id"] for x in loci]
    assert len(set(ids)) == len(ids), "duplicate STRchive ids"
    citations = {c["id"]: c for c in json.loads(paths["STRchive-citations.json"].read_text())}
    curations = {c["Locus_ID"]: c for c in json.loads(paths["criTRia-curations.json"].read_text())}

    stale = {p.stem for p in a.out.glob("*.json") if p.name != "SOURCE.json"} - set(ids)
    for s in sorted(stale):  # loci removed upstream: delete seed, curation overlays stay for review
        (a.out / f"{s}.json").unlink()
        print(f"removed seed {s} (no longer in STRchive {a.commit[:8]})")
    for x in loci:
        text = json.dumps(seed(x, a.commit, citations, curations), indent=1, sort_keys=True) + "\n"
        (a.out / f"{x['id']}.json").write_text(text)
    unresolved = sum(1 for x in loci for r in (x.get("references") or []) if r not in citations)
    print(f"{len(loci)} seeds from {REPO}@{a.commit[:8]}; {len(curations)} criTRia curations; "
          f"{unresolved} unresolved direct references")


if __name__ == "__main__":
    main()
