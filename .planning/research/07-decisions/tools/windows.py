"""hg38 windows (body +/- 1500 bp) per pack from the UCSC REST API."""
import json, sys, glob, time, urllib.request
from pathlib import Path
REPO, OUT = Path(sys.argv[1]), Path(sys.argv[2])
F = 1500
for f in sorted(glob.glob(str(REPO / "packs/*/pack.json"))):
    p = json.load(open(f)); b = p["builds"]["hg38"]; o = OUT / f"{p['id']}.json"
    if o.exists(): continue
    s, e = b["start0"] - F, b["end"] + F
    url = f"https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom={b['chrom']};start={s};end={e}"
    with urllib.request.urlopen(url, timeout=60) as r:
        seq = json.load(r)["dna"].upper()
    o.write_text(json.dumps({"id": p["id"], "chrom": b["chrom"], "win_start0": s, "body": [b["start0"], b["end"]], "dna": seq}))
    time.sleep(0.3)
