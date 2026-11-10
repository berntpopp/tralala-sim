"""Polyalanine (GCN codon) loci for tools/build_pack.py (batch 3).

The body is an in-frame Ala tract read from the genome in reference orientation; one unit is one
codon (one alanine). The unit alphabet is the codons present in the reference alleles, and the chain
is fitted from those alleles, so no frequency is invented.
"""
from pack_draft import CHAIN_NOTE, documented_units, genome_cite, interval, note, overlay_prov, value
from pack_seq import BuildError, check_flank_codons, codon_structure, fit_chain, parse_codons, revcomp, rotations

ALA = {"+": "GCN", "-": "NGC"}  # reference-orientation pattern of an Ala codon


def is_codon_locus(d, motif):
    ua = d["motifs"].get("unit_alphabet", {}).get("value")
    units = ua.get("units") if isinstance(ua, dict) else None
    return any("N" in m for m in motif) or (isinstance(ua, dict) and ua.get("amino_acid") == "Ala") or \
        (isinstance(units, dict) and set(units.values()) == {"Ala"})


def uniq(items):
    out = []
    for q in items:
        if q not in out:
            out.append(q)
    return out


def gene_codons(codons, strand):
    return [revcomp(c) for c in reversed(codons)] if strand == "-" else list(codons)


def check_codon_motifs(d, strand, used):
    """Draft motifs: the Ala pattern (GCN, or NGC in reference orientation on a minus strand) or a
    rotation of a reference codon, in the orientation the field names."""
    mlen, _ = value(d, "motifs.motif_len")
    if mlen != 3:
        raise BuildError(f"motifs.motif_len {mlen} != 3 (codon locus)")
    gene = {revcomp(c) for c in used} if strand == "-" else set(used)
    for field, want, present in (("reference_motif_reference_orientation", ALA[strand], used),
                                 ("pathogenic_motif_reference_orientation", ALA[strand], used),
                                 ("pathogenic_motif_gene_orientation", "GCN", gene)):
        got, _ = value(d, "motifs." + field)
        if len(got) != 1 or not (got[0] == want or any(got[0] in rotations(c) for c in present)):
            raise BuildError(f"motifs.{field} {got!r}: expected {want} or a rotation of a reference codon "
                             f"{sorted(present)} (strand {strand})")


def reverse_builds(d, builds, strand, P):
    """Builds whose reference reads the other strand of the gene (overlay identity.gene_strand_by_build,
    e.g. a segment inverted between assemblies). The genome then confirms it: those builds must parse
    as Ala codons in the pack orientation only after reverse-complementing."""
    if "gene_strand_by_build" not in d["identity"]:
        return set()
    by_build, pb = value(d, "identity.gene_strand_by_build")
    if set(by_build) != set(builds) or not set(by_build.values()) <= {"+", "-"} or strand not in by_build.values():
        raise BuildError(f"identity.gene_strand_by_build {by_build!r}: needs + or - for every build {builds}, "
                         f"and at least one build on the pack strand {strand}")
    out = {b for b in builds if by_build[b] != strand}
    for b in sorted(out):
        P[f"/builds/{b}/reverse"] = pb + [note("tralala build_pack", f"gene on strand {by_build[b]} in {b} but "
                                               f"{strand} in the pack: the body is inserted reverse-complemented")]
    return out


def check_codon_allele(d, oid, b, codons, strand, normal_band, gcite, P, reverse=False):
    ra = (d.get("reference_alleles") or {}).get(b)
    if not ra:
        raise BuildError(f"{b}: reference_alleles.{b} missing in draft")
    n, gene = len(codons), gene_codons(codons, strand)
    struct, lo, hi = codon_structure(codons), *normal_band
    normal, errs = lo <= n <= hi, []
    if ra.get("copies") != n:
        errs.append(f"{b}: reference copies draft {ra.get('copies')} != genome {n} Ala codons ({struct})")
    if ra.get("codons") not in (None, "".join(gene)):
        errs.append(f"{b}: draft codons {ra['codons']} != genome {''.join(gene)} (gene orientation)")
    if ra.get("normal") is not None and ra["normal"] != normal:
        errs.append(f"{b}: draft normal={ra['normal']} but {n} is {'in' if normal else 'outside'} the normal band {lo}-{hi}")
    if errs:
        raise BuildError("\n  ".join(errs))
    orient = f"; gene orientation {codon_structure(gene)}" if strand == "-" else ""
    where = "the reverse complement of the reference (pack orientation)" if reverse else "reference orientation"
    P[f"/builds/{b}/reference_allele"] = [
        dict(gcite, note=f"parsed {struct} in {where}{orient}; copies = Ala codons"),
        dict(overlay_prov(oid, f"reference_alleles.{b}"), note=f"draft copies {ra['copies']}")]
    return {"copies": n, "normal": normal, "structure": struct}


def codon_region(d, oid, builds, genomes, strand, normal_band, pmotif, P, info):
    """Parse every build; returns (build blocks, chain, used codons, count convention default)."""
    parsed, errs, flanks = {}, [], {}
    reverse = reverse_builds(d, builds, strand, P)
    for b in builds:
        try:
            chrom, s, e, p = interval(d, oid, b)
            fa = genomes[b]
            seq, left, right = fa.fetch(chrom, s, e), fa.fetch(chrom, s - 3, s), fa.fetch(chrom, e, e + 3)
            if b in reverse:  # read the build in the pack's unit orientation
                seq, left, right = revcomp(seq), revcomp(right), revcomp(left)
            codons = parse_codons(seq, strand)
            flanks[b] = (left, right)
            gcite = genome_cite(b, fa, chrom, s, e)
            P[f"/builds/{b}"] = p + [gcite]
            ra = check_codon_allele(d, oid, b, codons, strand, normal_band, gcite, P, b in reverse)
            parsed[b] = ({"chrom": chrom, "start0": s, "end": e, "reference_allele": ra,
                          **({"reverse": True} if b in reverse else {})}, codons, gcite)
        except BuildError as err:
            errs.append(f"{b}: {err}")
    if errs:
        raise BuildError("\n  ".join(errs))
    used = sorted({c for _, cs, _ in parsed.values() for c in cs})
    outside = sorted({n for b in flanks for n in check_flank_codons(*flanks[b], set(used), strand)})
    info += outside
    check_codon_motifs(d, strand, set(used))
    documented = documented_units(d, strand)
    undocumented = [c for c in used if c not in documented]
    if undocumented:
        raise BuildError(f"reference codons {undocumented} are not in the draft motifs.unit_alphabet")
    for c in sorted(set(documented) - set(used)):
        info.append(f"documented codon {c} is in no reference allele: not in the alphabet (candidate zero-weight unit)")
    seqs = [parsed[b][1] for b in sorted(parsed)]
    doc_prov = uniq(q for c in used for q in documented[c])
    P["/units"] = uniq(pmotif + doc_prov) + [
        note("tralala build_pack", f"Ala codons present in the reference alleles, reference orientation "
             f"({ALA[strand]}); gene orientation {sorted(gene_codons(used, strand))}")]
    P["/segments/0"] = uniq(pmotif + doc_prov) + [
        note("tralala build_pack", CHAIN_NOTE),
        note("tralala build_pack", "fitted from " + "; ".join(f"{b} {parsed[b][0]['reference_allele']['structure']}"
                                                              for b in sorted(parsed)))] + [parsed[b][2] for b in sorted(parsed)]
    conv = (f"Ala codons of segment 'body': one unit is one alanine codon (GCN in gene orientation, "
            f"{ALA[strand]} in reference orientation)" +
            (f"; only {'/'.join(used)} units are counted: {', '.join(outside)}" if outside else ""))
    return {b: blk for b, (blk, _, _) in parsed.items()}, fit_chain(seqs), set(used), conv
