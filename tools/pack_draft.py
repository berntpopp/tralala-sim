"""Draft-field access and provenance helpers shared by tools/build_pack.py and tools/pack_codon.py (std only)."""
import re

from pack_seq import BuildError, revcomp

COMMIT = "84a798a36d63c9916faa7f6a47c683342c60ec85"
UCSC_DB = {"hg19": "hg19", "hg38": "hg38", "t2t": "hs1"}
GENOME_URL = {"hg19": "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.fa.gz",
              "hg38": "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz",
              "t2t": "https://hgdownload.soe.ucsc.edu/goldenPath/hs1/bigZips/hs1.fa.gz"}
CHAIN_NOTE = ("ponytail: transitions fitted from the 3 reference alleles (hg19 and hg38 often identical); "
              "replace with population structures (issue #11)")


def prov(field, what):
    """Provenance list of a draft field ({value, provenance, confirmed_by}); hard error if absent."""
    if not isinstance(field, dict) or not field.get("provenance"):
        raise BuildError(f"{what}: draft field has no provenance")
    out = []
    for p in ([field["provenance"]] if isinstance(field["provenance"], dict) else field["provenance"]) + \
            field.get("confirmed_by", []):
        if "source" not in p:
            raise BuildError(f"{what}: provenance entry {p} has no source")
        if p.get("source") == "STRchive" and p.get("commit") != COMMIT:
            raise BuildError(f"{what}: STRchive provenance at commit {p.get('commit')}, expected {COMMIT[:8]}")
        if p not in out:
            out.append(dict(p))
    return out


def value(d, path, what=None):
    node = d
    for p in path.split("."):
        if not isinstance(node, dict) or p not in node:
            raise BuildError(f"draft field {path} missing")
        node = node[p]
    return node["value"], prov(node, what or path)


def note(src, text, **kw):
    return {"source": src, "note": text, **kw}


def overlay_prov(oid, field):
    return {"source": "tralala curation", "file": f"04-loci/overlays/{oid}.overlay.json", "field": field}


def documented_units(d, strand):
    """Interruption units the draft documents, in reference orientation -> provenance of the field."""
    m, out = d["motifs"], {}

    def add(seqs, gene, field):
        for s in seqs:
            if isinstance(s, str) and re.fullmatch("[ACGT]+", s):
                out.setdefault(revcomp(s) if gene and strand == "-" else s, prov(m[field], f"motifs.{field}"))
    for field, gene in (("interruption_reference_orientation", False), ("interruption_gene_orientation", True)):
        if field in m:
            add(m[field]["value"], gene, field)
    ua = m.get("unit_alphabet", {}).get("value")
    if isinstance(ua, list):  # a bare list is in gene orientation (codons)
        add(ua, True, "unit_alphabet")
    elif isinstance(ua, dict):
        for key, val in sorted(ua.items()):
            if key in ("reference_orientation", "interruptions_reference_orientation"):
                add(val, False, "unit_alphabet")
            elif key in ("gene_orientation", "interruptions_gene_orientation"):
                add(val, True, "unit_alphabet")
            elif key == "units" and isinstance(val, dict):
                add(sorted(val), not str(ua.get("orientation", "")).startswith("reference"), "unit_alphabet")
            elif key == "units":
                add(val, True, "unit_alphabet")
    return out


def interval(d, oid, b):
    """One build's draft interval -> (chrom, start0, end, provenance incl. overlay replacement)."""
    c = d["coordinates"][b]
    v = c.get("value", c)
    chrom, s, e = v["chrom"], v["start0"], v["end"]
    if v.get("convention", "0-based half-open") != "0-based half-open" or s >= e:
        raise BuildError(f"{b}: bad interval {chrom}:{s}-{e}")
    p = prov(c, f"coordinates.{b}")
    orig = c.get("replaces", v)
    if "replaces" in c:
        p += [note("tralala curation", c["reason"], file=f"04-loci/overlays/{oid}.overlay.json",
                   field=f"coordinates.{b}")]
        p += [dict(q, note="replaced value") for q in c["replaces"]["provenance"]]
    p.append(note("STRchive", f"original STRchive interval {orig['chrom']}:{orig['start0']}-{orig['end']} "
                  "(0-based half-open)", commit=COMMIT, file="data/STRchive-loci.json"))
    return chrom, s, e, p


def genome_cite(b, fa, chrom, s, e):
    url = f"https://api.genome.ucsc.edu/getData/sequence?genome={UCSC_DB[b]};chrom={chrom};start={s};end={e}"
    return {"source": f"UCSC {UCSC_DB[b]} sequence", "file": fa.path.name, "genome_url": GENOME_URL[b], "url": url}
