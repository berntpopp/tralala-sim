"""Find primer-like sequences in full texts and locate them in the hg38 locus windows."""
import json, re, sys, glob
from pathlib import Path
win = [json.load(open(f)) for f in sorted(glob.glob(sys.argv[1] + "/*.json"))]
RC = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(RC)[::-1]
out = []
for f in sys.argv[2:]:
    raw = open(f, encoding="utf-8", errors="replace").read()
    t = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", raw))
    for m in re.finditer(r"(?<![A-Za-z])((?:[ACGTacgt] ?){16,60})(?![A-Za-z])", t):
        s = m.group(1).replace(" ", "").upper()
        if len(s) < 16 or len(set(s)) < 3: continue
        for w in win:
            for strand, q in (("+", s), ("-", rc(s))):
                i = w["dna"].find(q)
                if i >= 0:
                    g = w["win_start0"] + i
                    out.append({"paper": Path(f).stem, "locus": w["id"], "seq": s, "strand": strand, "start0": g, "end": g + len(s),
                                "rel_body": "left" if g + len(s) <= w["body"][0] else "right" if g >= w["body"][1] else "inside",
                                "context": t[max(0, m.start() - 160): m.end() + 40]})
seen = set()
for o in out:
    k = (o["locus"], o["seq"])
    if k in seen: continue
    seen.add(k); print(json.dumps(o))
