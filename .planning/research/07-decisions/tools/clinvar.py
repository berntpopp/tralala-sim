"""ClinVar microsatellite records overlapping each pack's hg38 body (NCBI E-utilities)."""
import json, sys, time, glob, urllib.request, urllib.parse
from pathlib import Path
REPO, OUT = Path(sys.argv[1]), Path(sys.argv[2])
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def get(ep, **q):
    q.update(retmode="json", tool="tralala-research")
    for i in range(4):
        try:
            with urllib.request.urlopen(E + ep + "?" + urllib.parse.urlencode(q), timeout=60) as r:
                return json.load(r)
        except Exception as e:
            err = e; time.sleep(3)
    raise SystemExit(f"{ep} {q}: {err}")
packs = {}
for f in sorted(glob.glob(str(REPO / "packs/*/pack.json"))):
    p = json.load(open(f)); packs[p["id"]] = p
for extra in ("MODY8_CEL", "MRUPAV_PLIN4", "SCA31_BEAN1", "XDP_TAF1", "NIID_NOTCH2NLC", "EPM_CSNK1E", "OPDM_TBC1D7",
              "FAME2_STARD7", "FAME4_YEATS2", "FAME6_TNRC6A", "FAME7_RAPGEF2", "CPEO_POLG", "CPUM_TYMS", "aFTLD-U_GOLGA8A"):
    m = REPO / f".planning/research/04-loci/merged/{extra}.json"
    if m.exists() and extra not in packs:
        d = json.load(open(m)); c = d.get("coordinates", {}).get("hg38", {}); c = c.get("value", c)
        g = d.get("identity", {}).get("gene", {}); g = g.get("value") if isinstance(g, dict) else g
        packs[extra] = {"id": extra, "identity": {"gene": g or extra.split("_")[-1]},
                        "builds": {"hg38": {"chrom": c.get("chrom"), "start0": c.get("start0"), "end": c.get("end")}}}
res = {}
for oid, p in packs.items():
    gene, b = p["identity"]["gene"], p["builds"]["hg38"]
    ids = get("esearch.fcgi", db="clinvar", term=f'{gene}[gene] AND "microsatellite"[Type of variation]', retmax=500)["esearchresult"]["idlist"]
    time.sleep(0.4)
    rows = []
    for i in range(0, len(ids), 150):
        s = get("esummary.fcgi", db="clinvar", id=",".join(ids[i:i+150]))["result"]; time.sleep(0.4)
        for uid in s.get("uids", []):
            r = s[uid]
            loc = [l for v in r.get("variation_set", []) for l in v.get("variation_loc", []) if l.get("assembly_name") == "GRCh38"]
            hit = any(b.get("start0") is not None and l.get("chr") == str(b["chrom"]).removeprefix("chr")
                      and int(l["start"]) <= b["end"] + 50 and int(l["stop"]) >= b["start0"] - 50 for l in loc)
            gc = r.get("germline_classification", {})
            rows.append({"variation_id": int(uid), "vcv": r.get("accession"), "title": r.get("title"),
                         "classification": gc.get("description"), "review_status": gc.get("review_status"),
                         "traits": sorted({t.get("trait_name") for t in gc.get("trait_set", [])}),
                         "grch38": [f'{l["chr"]}:{l["start"]}-{l["stop"]}' for l in loc], "in_body": hit})
    res[oid] = {"gene": gene, "hg38": b, "n_microsatellite_in_gene": len(ids), "records": [r for r in rows if r["in_body"]]}
    print(oid, gene, len(ids), sum(r["in_body"] for r in rows), flush=True)
(OUT / "clinvar.json").write_text(json.dumps(res, indent=1, sort_keys=True))
