"""Spike-in: put a run's simulated reads into a real background BAM/CRAM (`bench.py call --background`).

Method of ExpansionHunter Denovo (Dolzhenko et al. 2020, Methods): simulate reads around the repeat, drop the
real reads in the same region, merge the two. Windows are every truth locus's simulated span (truth.json flank
records: locus ± flank_bp) plus each paralog interval (provenance.json). Every background read overlapping a
window is removed by name, so both mates go and no orphan is left. The simulated BAM is kept whole.

Only the background around the windows is copied (± PAD bp, mates fetched with `samtools view -P`), never the
whole genome: ExpansionHunter in seeking mode (the default) reads the locus ± --region-extension-length
(1000 bp) plus catalogue OfftargetRegions, and their mates. tralala catalogues are `Repeat` entries without
OfftargetRegions, so the subset holds every read EH looks at and the call equals the one on a full merge.
ponytail: subset merge, equivalent only for seeking-mode callers reading locus ± < PAD and no OfftargetRegions
(checked: an EH catalogue with OfftargetRegions is a hard error). `--background-extra BED` widens it for callers that
rescue mates and sweep sink tracts (tralala-caller): the BED regions whole plus mate +- MATE_PAD windows, two hops;
still not a full merge (a mate window's own mates are not followed further); upgrade: full-genome merge
(`samtools merge` of background-minus-windows and the simulated BAM) for streaming mode or genome-wide tools.
"""
import json
import re
import shlex
import subprocess
import sys
from pathlib import Path

PAD = 10_000  # background copied around each window; > EH's 1000 bp region extension + a fragment
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
SKIP_DEPTH = 0x904 | 0x400 | 0x200  # unmapped, secondary, supplementary, duplicate, QC fail
MATE_PAD = 1000  # --background-extra: background copied around each outside mate (a caller's 2 kb rescue window)


def windows(truth_haps, truth_vcf_records, provenance):
    """Simulated spans -> sorted [(chrom, start0, end)]: per locus the min/max reference position of its flank
    records over every haplotype (chrom from truth.vcf), plus every `paralog/*` input interval."""
    span = {}
    for h in truth_haps:
        for m in h["map"]:
            if "flank_ref_start0" in m:
                a = m["flank_ref_start0"]
                b = a + m["hap"][1] - m["hap"][0]
                lo, hi = span.get(h["locus"], (a, b))
                span[h["locus"]] = (min(lo, a), max(hi, b))
    out = []
    for locus, (a, b) in span.items():
        if locus not in truth_vcf_records:
            sys.exit(f"spike: locus {locus} is in truth.json but not in truth.vcf")
        out.append((truth_vcf_records[locus][0], a, b))
    out += [(v["chrom"], v["start0"], v["end"]) for k, v in provenance.get("inputs", {}).items()
            if k.startswith("paralog/")]
    return sorted(out)


def flank_mids(truth_haps, truth_vcf_records):
    """Middle half [(chrom, a, b)] of every locus flank record (reference coordinates): where simulated depth is flat,
    away from the window edges (fragment ramp) and the repeat (expansion, GC and mapping effects)."""
    out = set()
    for h in truth_haps:
        for m in h["map"]:
            if "flank_ref_start0" in m and h["locus"] in truth_vcf_records:
                a, n = m["flank_ref_start0"], m["hap"][1] - m["hap"][0]
                out.add((truth_vcf_records[h["locus"]][0], a + n // 4, a + 3 * n // 4))
    return sorted(out)


def ref_len(cigar):
    """Reference bases an alignment covers (M D N = X); `*` (unmapped mate placed at its mate) -> 1."""
    n = sum(int(k) for k, op in CIGAR.findall(cigar) if op in "MDN=X")
    return n or 1


def overlaps(fields, wins):
    """A SAM record (split fields) overlaps any window [start0, end) on its contig."""
    chrom, pos = fields[2], int(fields[3])
    if chrom == "*" or pos == 0:
        return False
    a = pos - 1
    b = a + ref_len(fields[5])
    return any(c == chrom and a < e and s < b for c, s, e in wins)


def drop_windows(sam_lines, wins):
    """Background SAM records (no header) -> those whose read name has no record in a window. Removing by name
    drops both mates (and supplementary pieces) of every pair that touches a window."""
    recs = [ln.split("\t", 11) for ln in sam_lines]
    gone = {f[0] for f in recs if overlaps(f, wins)}
    return [ln for ln, f in zip(sam_lines, recs) if f[0] not in gone]


def read_bed(path):
    """BED -> [(chrom, start0, end)]; blank and # lines skipped, a malformed line is a hard error."""
    out = []
    for i, ln in enumerate(Path(path).read_text().splitlines(), 1):
        if not ln.strip() or ln.startswith(("#", "track", "browser")):
            continue
        f = ln.split("\t")
        try:
            c, a, b = f[0], int(f[1]), int(f[2])
        except (IndexError, ValueError):
            sys.exit(f"spike: {path}:{i}: not a BED line: {ln!r}")
        if a < 0 or b <= a:
            sys.exit(f"spike: {path}:{i}: empty or negative interval {c}:{a}-{b}")
        out.append((c, a, b))
    return out


def mate_windows(sam_lines, regions):
    """Paired records whose mapped mate lies outside every region -> [(chrom, start0, end)] of mate pos +- MATE_PAD
    (sorted, unique): the background a caller reads when it rescues those mates."""
    by = {}
    for c, a, b in regions:
        by.setdefault(c, []).append((a, b))
    out = set()
    for ln in sam_lines:
        f = ln.split("\t", 8)
        if int(f[1]) & 0x9 != 0x1:  # unpaired, or mate unmapped
            continue
        c, p = (f[2] if f[6] == "=" else f[6]), int(f[7]) - 1
        if c != "*" and p >= 0 and not any(a <= p < b for a, b in by.get(c, ())):
            out.add((c, max(0, p - MATE_PAD), p + MATE_PAD))
    return sorted(out)


def sq(header_lines):
    """@SQ lines -> {name: length} (insertion order = header order)."""
    out = {}
    for ln in header_lines:
        if ln.startswith("@SQ"):
            t = dict(x.split(":", 1) for x in ln.rstrip("\n").split("\t")[1:])
            out[t["SN"]] = int(t["LN"])
    return out


def check_headers(bg, sim, wins):
    """Hard error unless shared contigs have equal lengths and every window contig is in both. The background
    may hold more contigs (hs38DH alts, HLA, decoys vs the no-alt analysis set): only shared names are compared."""
    bad = [f"{c}: background {bg[c]}, simulated {sim[c]}" for c in sim if c in bg and bg[c] != sim[c]]
    missing = sorted({c for c, _, _ in wins if c not in bg or c not in sim})
    if bad or missing:
        sys.exit("spike: background and simulated BAM are not aligned to the same reference\n  "
                 + "\n  ".join(bad + [f"window contig {c} missing from a header" for c in missing]))


def merged_header(bg_hdr, sim_hdr, sample):
    """Background @HD and @SQ, then simulated-only @SQ, one @RG (ID spike, SM = sample); other lines dropped."""
    names = sq(bg_hdr)
    hd = [ln for ln in bg_hdr if ln.startswith("@HD")] or ["@HD\tVN:1.6\n"]
    out = [re.sub(r"\tSO:\S+", "", hd[0].rstrip("\n")) + "\n"]
    out += [ln for ln in bg_hdr if ln.startswith("@SQ")]
    out += [ln for ln in sim_hdr if ln.startswith("@SQ") and sq([ln]).keys().isdisjoint(names)]
    return out + [f"@RG\tID:spike\tSM:{sample}\n"]


def set_rg(line):
    """A SAM record with any RG tag replaced by RG:Z:spike."""
    f = line.rstrip("\n").split("\t")
    return "\t".join(f[:11] + [t for t in f[11:] if not t.startswith("RG:Z:")] + ["RG:Z:spike"]) + "\n"


def depth(sam_lines, chrom, a, b):
    """Mean aligned depth (M = X bases, primary non-duplicate reads) over [a, b) on chrom."""
    if b <= a:
        return 0.0
    n = 0
    for ln in sam_lines:
        f = ln.split("\t", 11)
        if f[2] != chrom or int(f[1]) & SKIP_DEPTH:
            continue
        p = int(f[3]) - 1
        for k, op in CIGAR.findall(f[5]):
            k = int(k)
            if op in "M=X":
                n += max(0, min(p + k, b) - max(p, a))
            if op in "MDN=X":
                p += k
    return n / (b - a)


def split(text):
    lines = text.splitlines(keepends=True)
    return [ln for ln in lines if ln[0] == "@"], [ln for ln in lines if ln[0] != "@"]


def sam(args):
    return subprocess.run(["samtools", "view", "-h", *map(str, args)], capture_output=True, text=True,
                          check=True).stdout


def spike(run_dir, bam, background, reference, prefix, threads, records, extra=None):
    """Merge `bam` (one library of run_dir) into `background` -> path of the indexed spike BAM. With `extra` (a
    BED), also copy those regions whole and the background around every mate outside the copied regions, of the
    simulated reads and of the background reads near a locus (two hops): the reads a caller sees that rescues mates
    and sweeps sink tracts (pileups in chrM, decoys, satellites), not only the locus +- PAD; those are streamed by
    samtools (minus every read name already in the locus subset) and merged. A BED contig the background lacks is a
    hard error."""
    d = Path(run_dir)
    eh = json.loads((d / "catalogs" / "expansionhunter.json").read_text())
    if "OfftargetRegions" in json.dumps(eh):
        sys.exit("spike: the EH catalogue has OfftargetRegions; the subset merge would miss reads there (see spike.py)")
    haps = json.loads((d / "truth.json").read_text())
    wins = windows(haps, records, json.loads((d / "provenance.json").read_text()))
    mids = flank_mids(haps, records)
    bed = Path(f"{prefix}.bed")
    near = [(c, max(0, s - PAD), e + PAD) for c, s, e in wins]
    bed.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in sorted(set(near))))
    sim_hdr, sim = split(sam([bam]))
    bg_hdr, bg = split(sam(["-T", reference, "-P", "-L", bed, background]))  # locus +- PAD: small, held in Python
    check_headers(sq(bg_hdr), sq(sim_hdr), wins)
    kept = drop_windows(bg, wins)
    for c, s, e in wins:  # coverage of the background next to the window vs the simulated flank
        bg_dp = (depth(kept, c, max(0, s - 5000), s) + depth(kept, c, e, e + 5000)) / 2
        probes = [(a, b) for mc, a, b in mids if mc == c and s <= a and b <= e and a < b]
        if not probes:  # paralog windows have no flank record
            continue
        sim_dp = sum(depth(sim, c, a, b) for a, b in probes) / len(probes)
        if sim_dp and abs(bg_dp - sim_dp) > 0.2 * sim_dp:
            print(f"spike: warning: {c}:{s}-{e} background depth {bg_dp:.1f}x vs simulated {sim_dp:.1f}x "
                  f"(> 20 %; simulate with `bench.py config --coverage {bg_dp:.0f}`)", file=sys.stderr)
    sample = (d / "truth.vcf").read_text().split("\n#CHROM")[1].split("\n")[0].split("\t")[-1]
    text = "".join(merged_header(bg_hdr, sim_hdr, sample) + [set_rg(ln) for ln in kept + sim])
    out, n_extra = f"{prefix}.bam", 0
    subprocess.run(["samtools", "sort", "-@", str(threads), "-o", out, "-"], input=text, text=True, check=True)
    if extra:  # pileups can be millions of reads: samtools streams them, Python sees only names and small sets
        ex = read_bed(extra)
        missing = sorted({c for c, _, _ in ex if c not in sq(bg_hdr)})
        if missing:  # samtools skips an unknown region with a warning only
            sys.exit(f"spike: --background-extra contig(s) not in the background: {', '.join(missing)}")
        regions = ex + mate_windows(sim, near + ex)
        regions += mate_windows([ln for ln in kept if overlaps(ln.split("\t", 11), near)], near + regions)
        xbed, names, xbam = Path(f"{prefix}.extra.bed"), Path(f"{prefix}.names"), f"{prefix}.extra.bam"
        xbed.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in sorted(set(regions))))
        names.write_text("".join(sorted({ln.split("\t", 1)[0] + "\n" for ln in bg})))  # already placed or dropped
        rg = f"@RG\\tID:spike\\tSM:{sample}"
        q = shlex.quote
        sh = (f"samtools view -u -P -T {q(str(reference))} -L {q(str(xbed))} -N {q('^' + str(names))}"
              f" {q(str(background))}"
              f" | samtools addreplacerg -u -m overwrite_all -r {q(rg)} -"
              f" | samtools sort -@ {threads} -o {q(xbam)} -")
        subprocess.run(["bash", "-o", "pipefail", "-c", sh], check=True)
        n_extra = int(subprocess.run(["samtools", "view", "-c", xbam], capture_output=True, text=True,
                                     check=True).stdout)
        both = f"{prefix}.merged.bam"  # merge translates contigs by name; a re-sort restores the order
        subprocess.run(["bash", "-o", "pipefail", "-c", f"samtools merge -u -c -p -o - {q(out)} {q(xbam)}"
                        f" | samtools sort -@ {threads} -o {q(both)} -"], check=True)
        Path(both).replace(out)
        for f in (xbam, names):
            Path(f).unlink()
    subprocess.run(["samtools", "index", out], check=True)
    print(f"spike: {bam}: {len(bg) - len(kept)} of {len(bg)} background records removed, {len(sim)} simulated "
          f"added, {n_extra} extra-region records -> {out}", file=sys.stderr)
    return out
