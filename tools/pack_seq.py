"""Sequence logic for tools/build_pack.py: .fai access, unit parsing, chain fitting (std only).

Pure functions on strings; unit tests in tools/test_build_pack.py run without genomes.
"""
from collections import Counter
from pathlib import Path

COMP = str.maketrans("ACGT", "TGCA")


class BuildError(Exception):
    pass


def revcomp(s):
    return s.translate(COMP)[::-1]


def rotations(s):
    return [s[i:] + s[:i] for i in range(len(s))]


class Fasta:
    """Random access through the .fai index; never reads the whole file."""

    def __init__(self, path):
        self.path = Path(path)
        self.index = {}
        for line in Path(str(path) + ".fai").read_text().splitlines():
            name, length, offset, linebases, linewidth = line.split("\t")[:5]
            self.index[name] = tuple(map(int, (length, offset, linebases, linewidth)))

    def fetch(self, chrom, start, end):
        if chrom not in self.index:
            raise BuildError(f"{self.path.name}: no sequence {chrom}")
        length, offset, lb, lw = self.index[chrom]
        if not 0 <= start < end <= length:
            raise BuildError(f"{self.path.name}: {chrom}:{start}-{end} outside 0-{length}")
        a, b = offset + start // lb * lw + start % lb, offset + (end - 1) // lb * lw + (end - 1) % lb
        with open(self.path, "rb") as f:
            f.seek(a)
            raw = f.read(b - a + 1)
        return raw.decode("ascii").replace("\n", "").replace("\r", "").upper()


def tokenize(seq, unit):
    """Greedy scan: runs of unit become ints, anything else accumulates into literal strings."""
    k, toks, i = len(unit), [], 0
    while i < len(seq):
        tok = 1 if seq[i:i + k] == unit else seq[i]
        i += k if tok == 1 else 1
        if toks and type(toks[-1]) is type(tok):
            toks[-1] += tok
        else:
            toks.append(tok)
    return toks


def split_literals(toks, k, allowed):
    """Strict mode: every literal must be whole units of `allowed`; returns tokens with one unit per
    literal token, or None. Lenient mode (allowed None): literals stay as they are."""
    if allowed is None:
        return toks
    out = []
    for t in toks:
        if isinstance(t, int):
            out.append(t)
            continue
        chunks = [t[i:i + k] for i in range(0, len(t), k)]
        if len(t) % k or any(c not in allowed for c in chunks):
            if t not in allowed:  # a documented unit of another length (e.g. a truncated TTA unit)
                return None
            chunks = [t]
        out += chunks
    return out


def parse_body(seq, before, after, motif, alphabet=None):
    """Describe seq in reference orientation as partial + unit runs (with interruptions) + partial.
    alphabet None (pure_str): interruptions are only described. alphabet = set of documented
    interruption units (interrupted_str): every non-motif stretch must split into those units, each
    taken as written or rotated like the motif (a unit of another length only as written, whole).
    Picks the rotation of motif and the left trim with the most units, then the most motif units, then the fewest literal bases (ties: motif itself).
    Partial ends must be pieces of the unit (< k bases), the body must start with a whole motif unit,
    and the run must not continue into the flanks.
    Returns (unit, copies, tokens, trim_left, trim_right); tokens are int runs and literal strings."""
    k, best = len(motif), None
    for r, unit in enumerate(rotations(motif)):
        allowed = None if alphabet is None else \
            {x for a in alphabet if len(a) == k for x in (a, a[r:] + a[:r])} - {unit} | \
            {a for a in alphabet if len(a) != k}  # other lengths only as written
        for off in range(k):
            if seq[:off] != unit[k - off:]:
                continue
            toks = tokenize(seq[off:], unit)
            tail = 0
            if toks and isinstance(toks[-1], str):
                last = toks[-1]
                tail = len(last) if allowed is None else len(last) % k
                if tail and (tail >= k or not unit.startswith(last[len(last) - tail:])):
                    continue
                toks = toks[:-1] + ([last[:len(last) - tail]] if len(last) > tail else [])
            toks = split_literals(toks, k, allowed)
            if not toks or not isinstance(toks[0], int):
                continue
            n = sum(t for t in toks if isinstance(t, int))
            literals = [t for t in toks if isinstance(t, str)]
            cand = (n + (len(literals) if allowed is not None else 0), n, -sum(map(len, literals)), r == 0, unit, off, tail, toks)
            best = max(best, cand) if best else cand
    if not best:
        raise BuildError(f"interval {seq[:60]!r}{'...' if len(seq) > 60 else ''} ({len(seq)} bp) is not a run of {motif} (or a rotation)")
    _, n, _, _, unit, off, tail, toks = best
    if (before + seq[:off])[-k:] == unit or (seq[len(seq) - tail:] + after)[:k] == unit:
        raise BuildError(f"the {unit} run continues past the interval ({before[-k:]}|{seq}|{after[:k]})")
    return unit, n, toks, off, tail


def structure(unit, toks):
    return " ".join(f"({unit}){t}" if isinstance(t, int) else t for t in toks)


def expand(unit, toks):
    """Token list -> unit sequence (one symbol per unit)."""
    return [u for t in toks for u in ([unit] * t if isinstance(t, int) else [t])]


def fit_chain(seqs):
    """First-order chain from observed unit sequences: start, transition and end counts, normalised."""
    start, trans, ends = Counter(), {}, set()
    for s in seqs:
        start[s[0]] += 1
        ends.add(s[-1])
        for a, b in zip(s, s[1:]):
            trans.setdefault(a, Counter())[b] += 1

    def norm(c):
        total = sum(c.values())
        return {k: v / total for k, v in sorted(c.items())}
    return {"start": norm(start), "transitions": {a: norm(c) for a, c in sorted(trans.items())},
            "end_states": sorted(ends)}


def is_ala(codon, strand):
    """GCN in gene orientation; on a minus-strand gene the reference shows its reverse complement NGC."""
    return len(codon) == 3 and set(codon) <= set("ACGT") and (codon[:2] == "GC" if strand == "+" else codon[1:] == "GC")


def parse_codons(seq, strand):
    """In-frame polyalanine tract (in the pack's unit orientation): the interval starts on a codon
    boundary and every codon encodes Ala. Returns the codons."""
    if len(seq) % 3:
        raise BuildError(f"interval is {len(seq)} bp, not whole codons")
    codons = [seq[i:i + 3] for i in range(0, len(seq), 3)]
    bad = sorted({c for c in codons if not is_ala(c, strand)})
    if bad:
        raise BuildError(f"codons {bad} in {seq!r} do not encode Ala (strand {strand})")
    return codons


def check_flank_codons(before, after, alphabet, strand):
    """The codon on either side of the tract must not be a unit of the alphabet (the run would continue
    past the interval). Another Ala codon there is allowed (the counted run sits inside a longer Ala
    stretch, e.g. NIPA1's (GCG)n) and returned as a note."""
    notes = []
    for side, c in (("left", before[-3:]), ("right", after[:3])):
        if c in alphabet:
            raise BuildError(f"the tract continues past the interval ({side} flank codon {c} is in the alphabet)")
        if is_ala(c, strand):
            notes.append(f"{side} flank codon {c} also encodes Ala but is not a tract unit")
    return notes


def codon_structure(codons):
    """['CGC', 'CGC', 'GGC'] -> '(CGC)2 GGC': runs of one codon as (X)n, single codons bare."""
    runs = []
    for c in codons:
        if runs and runs[-1][0] == c:
            runs[-1][1] += 1
        else:
            runs.append([c, 1])
    return " ".join(f"({c}){n}" if n > 1 else c for c, n in runs)
