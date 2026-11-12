"""Write per-locus overlay proposals (tralala-locus-overlay-proposal/1) from pmf.json, primer_pairs.json, clinvar.json."""
# ponytail: research-time script, reads pmf.json/primer_pairs.json/clinvar/clinvar.json from the cwd; upgrade: fold into tools/build_pack.py overlay ingest
import json, sys
from pathlib import Path
REPO, OUT = Path(sys.argv[1]), Path(sys.argv[2])
DATE = "2026-11-12"
pmf = json.load(open("pmf.json")); pairs = json.load(open("primer_pairs.json")); cv = json.load(open("clinvar/clinvar.json"))
REJECT = {"CANVAS_RFC1": "motif-class locus: AAAAG-only histogram is not a per-class length model",
          "DBQD2_XYLT1": "gnomAD region is the 5-unit internal tract, not the pack 'body' segment (offset 11, 55% outside band)",
          "FAME1_SAMD12": "pentanucleotide class pack; no gnomAD allele falls in the segment band",
          "FAME3_MARCHF6": "pentanucleotide class pack; no gnomAD allele falls in the segment band",
          "FXS_FMR1": "gnomAD counts total CGG (ref 20); the pack 'body' segment is only the pre-AGG block (ref 10); needs AGG-class weights",
          "SCA27B_FGF14": "normal band reaches 249 units (747 bp); 150 bp short reads cannot size these; histogram is censored",
          "EPM1_CSTB": "already empirical", "HMNR7_VWA1": "already empirical"}
PAPER = {"PMC4733707": "PMID:26112709", "PMC10881568": "PMID:38383663", "PMC7274910": "PMID:32582864", "PMC3499739": "PMID:22643181",
         "PMC10149854": "PMID:37138766", "PMC11581763": "PMID:39574782", "PMC5934671": "PMID:29529236", "PMC8710471": "PMID:34966298",
         "PMC12524028": "PMID:41386846", "PMC12347110": "PMID:40806547"}
GN = lambda gid: {"source": "gnomAD", "dataset": "gnomad_r3 STR (v3.1; Weisburd et al., Nat Commun 2026, PMID:42686677, doi:10.1038/s41467-026-75404-y)", "id": gid,
                  "url": f"https://gnomad.broadinstitute.org/short-tandem-repeat/{gid}?dataset=gnomad_r3",
                  "api": "https://gnomad.broadinstitute.org/api short_tandem_repeat.allele_size_distribution",
                  "licence": "CC0-1.0 (gnomAD terms; attribution requested)", "retrieved": DATE}
written = []
loci = sorted(set(pmf) | {p["locus"] for p in pairs} | {k for k, v in cv.items() if v["records"]})
for oid in loci:
    pack = REPO / f"packs/{oid}/pack.json"
    pk = json.load(open(pack)) if pack.exists() else None
    fields, review, ev = [], [], {}
    m = pmf.get(oid)
    if m and m.get("pmf") and oid not in REJECT:
        ph = m["placeholder"]; single = ph["min"] == ph["max"]
        counts = {int(k): v for k, v in m["counts_all"].items()}
        below = sum(v for k, v in counts.items() if k < ph["min"]) / m["alleles_total"]
        above = sum(v for k, v in counts.items() if k > ph["max"]) / m["alleles_total"]
        ingest = "now" if pk and len(pk["segments"]) == 1 and not pk.get("allele_classes") else "needs_builder"
        ev["length"] = {k: m[k] for k in ("gnomad_ids", "gnomad_region", "gnomad_unit", "segment", "segment_ref_units", "gnomad_ref_units",
                                          "offset", "placeholder", "alleles_total", "alleles_in_band", "counts_all", "other_repunits_dropped")}
        ev["length"].update(frac_below_band=round(below, 6), frac_above_band=round(above, 6), ingest=ingest)
        if single:
            review.append(f"normal band is the single value {ph['min']}: the band-truncated pmf is trivial; gnomAD shows "
                          f"{round(100*(below+above), 2)}% of alleles at other lengths (see evidence.length.counts_all)")
        else:
            if m["offset"]:
                review.append(f"count offset {m['offset']:+d}: gnomAD counts {m['gnomad_ref_units']} units at the reference over "
                              f"{m['gnomad_region']}, the pack segment '{m['segment']}' {m['segment_ref_units']}")
            if m["status"] != "ok":
                review.append("gnomAD region differs from the pack body interval; mapping by unit offset")
            if below > 0.01:
                review.append(f"{round(100*below, 2)}% of gnomAD alleles lie below the pack normal band (band lower bound may be too high)")
            if ph["max"] * len(m["gnomad_unit"]) > 150:
                review.append("band upper end exceeds ~150 bp: gnomAD sizes there are short-read (ExpansionHunter) estimates")
            if ingest != "now":
                review.append(f"pack has {len(pk['segments'])} segment(s){' and allele classes' if pk.get('allele_classes') else ''}: build_pack.length_model only fills segments/0 of "
                              "single-body packs; target segment is " + m["segment"])
            fields += [{"path": "length_model.kind", "action": "add", "value": "categorical", "provenance": [GN(m["gnomad_ids"][0])]},
                       {"path": "length_model.weights", "action": "add", "value": m["pmf"], "target_segment": m["segment"],
                        "provenance": [dict(GN(m["gnomad_ids"][0]), note=(
                            f"all ancestries and both sexes pooled, all quality bins, repunit {m['gnomad_unit']}; counts shifted by "
                            f"{m['offset']:+d} to segment units; truncated to the pack normal band {ph['min']}-{ph['max']} "
                            f"({m['alleles_in_band']}/{m['alleles_total']} alleles); probabilities rounded to 6 dp"))]}]
    elif m and oid in REJECT:
        ev["length"] = {"rejected": REJECT[oid], **{k: m.get(k) for k in ("gnomad_ids", "gnomad_region", "offset", "counts_all") if k in m}}
    amps = []
    for p in (x for x in pairs if x["locus"] == oid):
        bad = [b for b, o in p["builds"].items() if "amplicon" not in o]
        inside = any(o.get("right_gap_bp", 0) < 0 or o.get("left_gap_bp", 0) < 0 for o in p["builds"].values())
        name = p["name"].replace("fan2015", "chen2015")
        refs = [PAPER.get(x, x) for x in p["evidence"]["verified_in"]]
        entry = {"name": name, "forward_primer": p["forward_primer"], "reverse_primer": p["reverse_primer"]}
        amps.append({"value": entry, "status": "reject" if inside else ("review" if bad else "ok"),
                     "why": ("reverse primer anneals inside the pack body (over the CAG/CAA/CCG junction); find_amplicon fails on LOI/CCG-variant alleles"
                             if inside else (f"no unique exact match on {bad}" if bad else None)),
                     "provenance": [{"source": "PubMed", "id": r} for r in refs] + [
                         {"source": "literature", "note": p["evidence"]["original"] + ("; " + p["evidence"]["note"] if "note" in p["evidence"] else "")},
                         {"source": "UCSC sequence (in-silico check)", "note": "; ".join(
                             f"{b}: " + (f"{o['amplicon']} ({o['ref_product_bp']} bp at reference)" if "amplicon" in o else
                                         f"forward hits {o['forward_hits']}, reverse hits {o['reverse_hits']}") for b, o in p["builds"].items())}]})
    ok = [a for a in amps if a["status"] != "reject"]
    if ok:
        fields.append({"path": "assays.amplicon", "action": "add", "value": [a["value"] for a in ok],
                       "provenance": [q for a in ok for q in a["provenance"]],
                       "note": "forward_primer is the + strand (left) primer, reverse_primer as written (- strand, right): the orientation library::find_amplicon expects; pcr_bias not proposed (config)"})
        review += [f"amplicon {a['value']['name']}: {a['why']}" for a in ok if a["why"]]
    if amps: ev["amplicons"] = amps
    c = cv.get(oid)
    if c and c["records"]:
        recs = sorted(c["records"], key=lambda r: r["variation_id"])
        fields.append({"path": "disease.clinvar", "action": "add",
                       "value": [{"vcv": r["vcv"], "variation_id": r["variation_id"], "title": r["title"], "classification": r["classification"],
                                  "review_status": r["review_status"]} for r in recs],
                       "provenance": [{"source": "ClinVar (NCBI E-utilities esearch/esummary)", "query": f'{c["gene"]}[gene] AND "microsatellite"[Type of variation]',
                                       "filter": "GRCh38 location overlaps the pack hg38 body +/- 50 bp", "retrieved": DATE,
                                       "licence": "public domain (NCBI data, no use restrictions; cite ClinVar)"}],
                       "note": "new key: overlay disease.variant_catalog already holds tralala's synthetic benchmark genotypes"})
    if not fields and not ev: continue
    prop = {"schema": "tralala-locus-overlay-proposal/1", "strchive_id": oid, "proposed_by": "research-agent", "proposed_on": DATE,
            "applies_to": f"04-loci/overlays/{oid}.overlay.json", "fields": fields, "review": review, "evidence": ev}
    (OUT / f"{oid}.proposal.json").write_text(json.dumps(prop, indent=1, sort_keys=False) + "\n")
    written.append((oid, [f["path"] for f in fields], len(review)))
for w in written: print(*w)
print(len(written))
