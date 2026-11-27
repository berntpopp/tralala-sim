"""Unit tests for tools/build_pack.py on tiny synthetic sequences (no genomes needed).

    python3 -I -m unittest discover -s tools
"""
import copy
import json
import tempfile
import unittest
from pathlib import Path

import build_pack as bp

FLANK5 = "ACGTAACGTAACGTAACGTAACGTAACGTAACGTAACGTA"  # 40 bp, no CTG
FLANK3 = "ACAATCAATCAATCAATCAATCAATCAATCAATCAATCAA"
GENOME = FLANK5 + "G" + "CTG" * 10 + "C" + FLANK3  # interval 40-72: partial G, (CTG)10, partial C


def f(v):
    return {"value": v, "provenance": {"source": "STRchive", "commit": bp.COMMIT, "field": "x",
                                       "file": "data/STRchive-loci.json"}}


DRAFT = {
    "schema": "tralala-locus-draft/1", "strchive_id": "TOY_GENE1",
    "model": {"class": "pure_str", "engine_features": ["methylation", "sex_dependent_copy_number"]},
    "identity": {"id": f("TOY_GENE1"), "gene": f("GENE1"), "hgnc_id": f("HGNC:1"), "gene_strand": f("-"),
                 "mane_select": f({"ensembl": "ENST00000000001.1", "refseq": "NM_000001.1"}),
                 "location_in_gene": f("Intron 1"), "omim_gene": f(["100000"])},
    "disease": {"disease": f("Toy disease"), "inheritance": f(["AD"]), "mondo": f(["0000001"]),
                "omim": f(["100001"]), "evidence": f(["Definitive"]), "association_type": f(["Mendelian"])},
    "motifs": {"reference_motif_reference_orientation": f(["CTG"]), "motif_len": f(3),
               "pathogenic_motif_reference_orientation": f(["CTG"]),
               "pathogenic_motif_gene_orientation": f(["CAG"])},
    "length_model": {"benign_min": f(5), "benign_max": f(30), "pathogenic_min": f(40), "pathogenic_max": f(100)},
    "coordinates": {"hg38": {"chrom": "chr1", "start0": 40, "end": 72, "convention": "0-based half-open",
                             "provenance": [f(0)["provenance"]]}},
    "reference_alleles": {"hg38": {"copies": 10.67, "normal": True, "structure": "(CAG)10"}},
}
LOOKUPS = {"lookups": [
    {"tool": "hgnc_resolve_symbol", "arguments": {"query": "GENE1"}, "request_id": "r1", "date": "d",
     "result": {"hgnc_id": "HGNC:1", "approved_symbol": "GENE1"}},
    {"tool": "hgnc_get_gene_cross_references", "arguments": {"query": "HGNC:1"}, "request_id": "r2", "date": "d",
     "result": {"hgnc_id": "HGNC:1", "omim_id": ["100000"]}},
    {"tool": "mondo_get_disease", "arguments": {"term": "MONDO:0000001"}, "request_id": "r3", "date": "d",
     "result": {"mondo_id": "MONDO:0000001", "name": "toy disease", "mondo_version": "v",
                "omim_exact_match": ["100001"]}},
    {"tool": "mondo_get_disease", "arguments": {"term": "MONDO:0000002"}, "request_id": "r4", "date": "d",
     "result": {"mondo_id": "MONDO:0000002", "name": "toy susceptibility", "mondo_version": "v",
                "omim_exact_match": []}}]}
TRACT = "GCG" * 3 + "GCA" + "GCG" * 2  # 6 Ala codons (+ strand); flanks end GTA / start ACA (not Ala)


class ParseBody(unittest.TestCase):
    def test_exact(self):
        self.assertEqual(bp.parse_body("CAG" * 5, "TT", "TT", "CAG"), ("CAG", 5, [5], 0, 0))

    def test_partial_units_are_trimmed(self):
        self.assertEqual(bp.parse_body("G" + "CTG" * 4 + "C", "AA", "AA", "CTG"), ("CTG", 4, [4], 1, 1))

    def test_rotation_that_tiles_wins(self):  # G(CAG)3CA is (GCA)4: four whole units, not three
        self.assertEqual(bp.parse_body("GCA" * 4, "TT", "TT", "CAG"), ("GCA", 4, [4], 0, 0))

    def test_tie_prefers_reference_motif(self):
        self.assertEqual(bp.parse_body("G" + "CCG" * 7 + "C", "AA", "AA", "CCG"), ("CCG", 7, [7], 1, 1))

    def test_not_a_run(self):
        with self.assertRaisesRegex(bp.BuildError, "not a run"):
            bp.parse_body("TTTCAGTTTT", "", "", "CAG")

    def test_run_continuing_into_flank(self):
        with self.assertRaisesRegex(bp.BuildError, "continues past"):
            bp.parse_body("CAG" * 3, "TTCAG", "TT", "CAG")

    def test_interrupted_reference_is_described(self):
        unit, n, toks, tl, tr = bp.parse_body("CAG" * 3 + "CAC" + "CAG" * 2, "TT", "TT", "CAG")
        self.assertEqual((unit, n, tl, tr), ("CAG", 5, 0, 0))
        self.assertEqual(bp.structure(unit, toks), "(CAG)3 CAC (CAG)2")

    def test_revcomp(self):
        self.assertEqual(bp.revcomp("CAGT"), "ACTG")


class Interrupted(unittest.TestCase):
    """interrupted_str: documented alphabet, chain fitting, count convention."""

    def test_strict_alphabet_splits_interruptions(self):
        seq = "CAG" * 2 + "CAACAA" + "CAG" * 3 + "CA"
        unit, n, toks, tl, tr = bp.parse_body(seq, "TT", "TT", "CAG", {"CAA"})
        self.assertEqual((unit, n, toks, tl, tr), ("CAG", 5, [2, "CAA", "CAA", 3], 0, 2))
        self.assertEqual(bp.structure(unit, toks), "(CAG)2 CAA CAA (CAG)3")

    def test_undocumented_interruption_is_an_error(self):
        with self.assertRaisesRegex(bp.BuildError, "not a run"):
            bp.parse_body("CAG" * 2 + "CAT" + "CAG" * 2, "TT", "TT", "CAG", {"CAA"})

    def test_alphabet_picks_the_phase_whose_literals_are_documented(self):
        # CTG frame: (CTG)3 TTG (CTG)2; the TGC frame would need undocumented TGT
        unit, n, toks, _, _ = bp.parse_body("CTG" * 3 + "TTG" + "CTG" * 2, "AA", "AA", "CTG", {"TTG"})
        self.assertEqual((unit, toks), ("CTG", [3, "TTG", 2]))

    def test_interruptions_rotate_with_the_motif(self):  # motif CGG documented AGG; reference tiles as GCG/GAG
        unit, _, toks, _, _ = bp.parse_body("GCG" * 2 + "GAG" + "GCG" * 2, "TT", "TT", "CGG", {"AGG"})
        self.assertEqual((unit, toks), ("GCG", [2, "GAG", 2]))

    def test_fit_chain(self):
        a = ["CAG", "CAG", "CAA", "CAG"]
        b = ["CAG", "CAA", "CAG", "CAG", "CAG"]
        chain = bp.fit_chain([a, a, b])
        self.assertEqual(chain["start"], {"CAG": 1.0})
        self.assertEqual(chain["end_states"], ["CAG"])
        self.assertEqual(chain["transitions"]["CAA"], {"CAG": 1.0})
        self.assertEqual(chain["transitions"]["CAG"], {"CAA": 3 / 7, "CAG": 4 / 7})

    def test_expand(self):
        self.assertEqual(bp.expand("CAG", [2, "CAA", 1]), ["CAG", "CAG", "CAA", "CAG"])

    def test_documented_units_orientation(self):
        d = {"motifs": {"unit_alphabet": f(["CAG", "CAA"]), "interruption_reference_orientation": f(["TTG"])}}
        self.assertEqual(sorted(bp.documented_units(d, "-")), ["CTG", "TTG"])  # gene-orientation list reversed
        self.assertEqual(sorted(bp.documented_units(d, "+")), ["CAA", "CAG", "TTG"])

    def test_count_mode(self):
        toks = [3, "CAA", 2]
        parsed = {"hg38": ({}, "CAG", 5, toks, 0, {})}
        d = {"length_model": {}, "reference_alleles": {"hg38": {"copies": 6}}}
        self.assertEqual(bp.count_mode(d, "CAG", parsed), "total")
        d["length_model"]["count_convention"] = f("pure CAG count")
        with self.assertRaisesRegex(bp.BuildError, "pure units"):
            bp.count_mode(d, "CAG", parsed)


class Codons(unittest.TestCase):
    def test_parse(self):
        self.assertEqual(bp.parse_codons(TRACT, "+"), ["GCG"] * 3 + ["GCA"] + ["GCG"] * 2)
        self.assertEqual(bp.parse_codons(bp.revcomp(TRACT), "-")[0], "CGC")

    def test_errors(self):
        for seq, strand, msg in ((TRACT + "G", "+", "not whole codons"), (TRACT + "GGC", "+", "do not encode Ala"),
                                 (TRACT, "-", "do not encode Ala")):  # GCN read as NGC on a minus strand
            with self.assertRaisesRegex(bp.BuildError, msg):
                bp.parse_codons(seq, strand)

    def test_flanks(self):
        with self.assertRaisesRegex(bp.BuildError, "continues past the interval"):
            bp.check_flank_codons("GCG", "ACA", {"GCG", "GCA"}, "+")
        self.assertEqual(bp.check_flank_codons("GCA", "GCC", {"GCG"}, "+"),  # NIPA1: (GCG)n inside a longer Ala run
                         ["left flank codon GCA also encodes Ala but is not a tract unit",
                          "right flank codon GCC also encodes Ala but is not a tract unit"])

    def test_structure(self):
        self.assertEqual(bp.codon_structure(["CGC", "CGC", "GGC", "CGC"]), "(CGC)2 GGC CGC")


class Genome(unittest.TestCase):
    genome = GENOME
    extra = {}  # further builds: name -> chr1 sequence

    def setUp(self):
        tmp = Path(tempfile.mkdtemp())
        self.genomes = {}
        for b, g in {"hg38": self.genome, **self.extra}.items():
            fa = tmp / f"{b}.fa"
            lines = [g[i:i + 30] for i in range(0, len(g), 30)]  # multi-line FASTA
            fa.write_text(">chr1\n" + "\n".join(lines) + "\n")
            (tmp / f"{b}.fa.fai").write_text(f"chr1\t{len(g)}\t6\t30\t31\n")
            self.genomes[b] = bp.Fasta(fa)
        (tmp / "lk.json").write_text(json.dumps(LOOKUPS))
        self.lk = bp.Lookups(tmp / "lk.json")

    def build(self, draft):
        return bp.build_pack("TOY_GENE1", draft, self.genomes, sorted(self.genomes), self.lk)


class Builder(Genome):
    def test_fai_fetch(self):
        self.assertEqual(self.genomes["hg38"].fetch("chr1", 25, 45), GENOME[25:45])

    def test_pack(self):
        pack, (kept, dropped), _ = self.build(DRAFT)
        blk = pack["builds"]["hg38"]
        self.assertEqual((blk["start0"], blk["end"]), (41, 71))
        self.assertEqual(blk["reference_allele"], {"copies": 10, "normal": True, "structure": "(CTG)10"})
        self.assertEqual(pack["units"], {"CTG": "CTG"})
        self.assertEqual(pack["identity"]["region_type"], "intron")
        self.assertEqual([(b["label"], b["min"], b["max"]) for b in pack["ranges"]["bands"]],
                         [("normal", 5, 30), ("uncertain", 31, 39), ("pathogenic", 40, None)])
        self.assertEqual(pack["diseases"][0]["omim"], "100001")
        self.assertEqual(dropped, ["methylation"])
        self.assertEqual(kept, ["sex_dependent_copy_number -> chrom_class"])
        self.assertEqual(bp.dump(pack), bp.dump(self.build(copy.deepcopy(DRAFT))[0]))  # deterministic

    def test_copy_mismatch_is_an_error(self):
        d = copy.deepcopy(DRAFT)
        d["reference_alleles"]["hg38"]["copies"] = 12
        with self.assertRaisesRegex(bp.BuildError, "draft 12 != genome 10"):
            self.build(d)

    def test_refuted_has_no_pathogenic_band(self):
        d = copy.deepcopy(DRAFT)
        d["disease"]["evidence"] = f(["Refuted"])
        pack, _, _ = self.build(d)
        self.assertEqual([b["label"] for b in pack["ranges"]["bands"]], ["normal", "uncertain", "uncertain"])
        self.assertEqual(pack["diseases"][0]["association"], "refuted")

    def test_zero_band_start_samples_from_one(self):
        d = copy.deepcopy(DRAFT)
        d["length_model"]["benign_min"] = f(0)
        pack, _, _ = self.build(d)
        self.assertEqual(pack["segments"][0]["length"], {"kind": "uniform", "min": 1, "max": 30})
        self.assertEqual(pack["ranges"]["bands"][0]["min"], 0)

    def test_bare_pmid_provenance_is_an_error(self):
        d = copy.deepcopy(DRAFT)
        d["identity"]["gene"]["confirmed_by"] = [{"id": "PMID:1"}]
        with self.assertRaisesRegex(bp.BuildError, "has no source"):
            self.build(d)

    def test_pathogenic_below_normal_is_a_contraction(self):
        d = copy.deepcopy(DRAFT)
        d["length_model"]["pathogenic_min"], d["length_model"]["pathogenic_max"] = f(2), f(3)
        pack, _, _ = self.build(d)
        self.assertEqual([(b["label"], b["min"], b["max"]) for b in pack["ranges"]["bands"]],
                         [("contraction_pathogenic", 2, 3), ("uncertain", 4, 4), ("normal", 5, 30)])

    def test_unsupported_class(self):
        d = copy.deepcopy(DRAFT)
        d["model"]["class"] = "vntr"
        with self.assertRaisesRegex(bp.BuildError, "class vntr not supported yet"):
            self.build(d)

    def test_lookup_disagreement(self):
        d = copy.deepcopy(DRAFT)
        d["identity"]["hgnc_id"] = f("HGNC:2")
        with self.assertRaisesRegex(bp.BuildError, "GeneFoundry"):
            self.build(d)

    def test_missing_provenance(self):
        d = copy.deepcopy(DRAFT)
        d["identity"]["gene"] = {"value": "GENE1"}
        with self.assertRaisesRegex(bp.BuildError, "no provenance"):
            self.build(d)

    def test_premutation_band(self):
        d = copy.deepcopy(DRAFT)
        d["length_model"]["premutation_min"], d["length_model"]["premutation_max"] = f(31), f(39)
        pack, _, _ = self.build(d)
        self.assertEqual([(b["label"], b["min"], b["max"]) for b in pack["ranges"]["bands"]],
                         [("normal", 5, 30), ("premutation", 31, 39), ("pathogenic", 40, None)])

    def test_categories_without_pathogenic_open_the_top_band(self):
        d = copy.deepcopy(DRAFT)
        d["length_model"]["categories"] = f({"normal": [5, 30], "premutation": [35, 39], "risk": [40, 99]})
        pack, _, _ = self.build(d)
        self.assertEqual([(b["label"], b["min"], b["max"]) for b in pack["ranges"]["bands"]],
                         [("normal", 5, 30), ("uncertain", 31, 34), ("premutation", 35, 39), ("risk", 40, None)])

    def test_half_band_is_an_error(self):
        d = copy.deepcopy(DRAFT)
        d["length_model"]["contraction_pathogenic_max"] = f(2)
        with self.assertRaisesRegex(bp.BuildError, "only one of contraction_pathogenic_min"):
            self.build(d)

    def test_additional_disease(self):
        d = copy.deepcopy(DRAFT)
        d["disease"]["additional"] = f([{"mondo": "MONDO:0000002", "inheritance": "unknown", "association": "risk"}])
        pack, _, _ = self.build(d)
        self.assertEqual(pack["diseases"][1], {"name": "toy susceptibility", "mondo": "MONDO:0000002",
                                               "inheritance": "unknown", "association": "risk"})
        d["disease"]["additional"]["value"][0]["association"] = "pathogenic"
        with self.assertRaisesRegex(bp.BuildError, "disease.additional entry"):
            self.build(d)

    def test_risk_only_locus(self):  # GOLGA8A: STRchive association Risk, no inheritance, curated zygosity
        d = copy.deepcopy(DRAFT)
        del d["disease"]["inheritance"], d["disease"]["mondo"], d["disease"]["omim"]
        d["disease"]["association_type"] = f(["Risk"])
        d["length_model"]["zygosity_rule"] = f("monoallelic")
        pack, _, _ = self.build(d)
        self.assertEqual(pack["diseases"], [{"name": "Toy disease", "inheritance": "unknown", "association": "risk"}])
        self.assertEqual(pack["ranges"]["zygosity_rule"], "monoallelic")
        d["length_model"]["zygosity_rule"] = f("dominant")
        with self.assertRaisesRegex(bp.BuildError, "zygosity_rule 'dominant'"):
            self.build(d)
        d["disease"]["association_type"] = f(["Modifier"])
        with self.assertRaisesRegex(bp.BuildError, "association"):
            self.build(d)

    def test_same_disease_second_inheritance(self):  # OPMD: one MONDO, AD and AR
        d = copy.deepcopy(DRAFT)
        e = {"mondo": "MONDO:0000001", "omim": "100001", "inheritance": "AR", "association": "mendelian"}
        d["disease"]["additional"] = f([e])
        pack, _, _ = self.build(d)
        self.assertEqual(pack["diseases"][1], dict(e, name="Toy disease"))  # name of the first entry
        for bad, msg in (({"inheritance": "AD"}, "already an entry"), ({"omim": "100002"}, "not an exactMatch")):
            d["disease"]["additional"]["value"] = [dict(e, **bad)]
            with self.assertRaisesRegex(bp.BuildError, msg):
                self.build(d)

    def test_population_pmf_attribution_and_clinvar(self):
        d = copy.deepcopy(DRAFT)
        gn = {"source": "gnomAD", "attribution": "gnomAD toy line, CC0-1.0"}
        d["length_model"]["kind"] = {"value": "categorical", "provenance": [gn]}
        d["length_model"]["weights"] = {"value": {"10": 0.75, "6": 0.25}, "provenance": [gn]}
        rec = {"variation_id": 9, "classification": "Pathogenic", "review_status": "practice guideline", "title": "t"}
        d["disease"]["clinvar"] = {"value": [rec], "provenance": [{"source": "ClinVar"}]}
        pack, _, _ = self.build(d)
        self.assertEqual(pack["segments"][0]["length"], {"kind": "empirical", "pmf": {"6": 0.25, "10": 0.75}})
        self.assertEqual(pack["attribution"][1:], ["gnomAD toy line, CC0-1.0"])
        cut = {"source": "gnomAD", "note": "cut mass", "attribution": "gnomAD toy line, CC0-1.0"}
        m = copy.deepcopy(d)
        gk = dict(gn, note="cut to the band; bins with < 5 alleles dropped (6979/10000 alleles kept)")
        m["length_model"]["weights"]["provenance"] = [gk]
        m["length_model"]["below_band_mass"] = {"value": 0.3, "provenance": [cut]}
        m["length_model"]["above_band_mass"] = {"value": 0.0021, "provenance": [cut]}
        m["length_model"]["dropped_mass"] = {"value": 0, "provenance": [cut]}
        pack, _, _ = self.build(m)
        self.assertEqual(pack["segments"][0]["length"], {"kind": "empirical", "pmf": {"6": 0.25, "10": 0.75},
                                                         "below_band_mass": 0.3, "above_band_mass": 0.0021,
                                                         "dropped_mass": 0})
        self.assertEqual(pack["provenance"]["/segments/0/length"], [gn, gk, cut])  # kind, weights, masses
        for field, v, msg in (("dropped_mass", 1.5, "dropped_mass 1.5: a fraction"),
                              ("below_band_mass", 0.31, r"kept 6979/10000 = 1.0100000, not 1")):
            e = copy.deepcopy(m)
            e["length_model"][field]["value"] = v
            with self.assertRaisesRegex(bp.BuildError, msg):
                self.build(e)
        e = copy.deepcopy(m)
        del e["length_model"]["below_band_mass"]
        with self.assertRaisesRegex(bp.BuildError, "go together"):
            self.build(e)
        e = copy.deepcopy(m)
        e["length_model"]["weights"]["provenance"] = [gn]
        with self.assertRaisesRegex(bp.BuildError, "go together"):
            self.build(e)
        e = copy.deepcopy(m)
        e["length_model"]["above_band_artefact"] = {"value": True, "provenance": [cut]}
        pack_a, _, _ = self.build(e)
        self.assertIs(pack_a["segments"][0]["length"]["above_band_artefact"], True)
        e["length_model"]["above_band_artefact"]["value"] = "yes"
        with self.assertRaisesRegex(bp.BuildError, "above_band_artefact"):
            self.build(e)
        e = copy.deepcopy(d)  # no masses at all
        e["length_model"]["above_band_artefact"] = {"value": True, "provenance": [cut]}
        with self.assertRaisesRegex(bp.BuildError, "above_band_artefact"):
            self.build(e)
        self.assertEqual((pack["clinvar"], pack["provenance"]["/clinvar"]), ([rec], [{"source": "ClinVar"}]))
        for bad, msg in ((("length_model", "target_segment", "polyA"), "not one of the repeat segments"),
                         (("disease", "clinvar", [dict(rec, classification="Benign")]), "P/LP classification")):
            e = copy.deepcopy(d)
            e[bad[0]][bad[1]] = {"value": bad[2], "provenance": [gn]}
            with self.assertRaisesRegex(bp.BuildError, msg):
                self.build(e)

    def test_population_chain_and_structure(self):
        d = copy.deepcopy(DRAFT)
        hp = {"source": "HPRC release 2"}
        ch = {"start": {"CTG": 1.0}, "transitions": {"CTG": {"CTG": 1.0}}, "end_states": ["CTG"]}
        d["motifs"]["population_chain"] = {"value": ch, "provenance": [hp]}
        d["motifs"]["population_structure"] = {"value": {"structure": "(CTG)10", "haplotypes": 3, "of": 4},
                                               "provenance": [hp]}
        pack, _, _ = self.build(d)
        self.assertEqual(pack["segments"][0]["chain"], ch)
        self.assertEqual(pack["provenance"]["/segments/0/chain"], [hp])
        self.assertIn(hp, pack["provenance"]["/builds/hg38/reference_allele"])
        self.assertEqual(pack["builds"]["hg38"]["reference_allele"]["note"],
                         "commonest population structure (CTG)10 (3 of 4 haplotypes)")
        for field, v, msg in (("population_chain", dict(ch, start={"ATG": 1.0}), "in no reference allele"),
                              ("population_chain", dict(ch, transitions={"CTG": {"CTG": 0.5}}), "sum to 1"),
                              ("population_chain", dict(ch, segment="polyA"), "segment one of"),
                              ("population_structure", {"structure": "(CTG)10", "haplotypes": 5, "of": 4}, "haplotypes")):
            e = copy.deepcopy(d)
            e["motifs"][field] = {"value": v, "provenance": [hp]}
            with self.assertRaisesRegex(bp.BuildError, msg):
                self.build(e)

    def test_amplicon_assay(self):  # forward plus-strand left of the body, reverse written minus-strand right of it
        d, src = copy.deepcopy(DRAFT), [{"source": "PubMed", "id": "PMID:1"}]
        amp = {"name": "toy", "forward_primer": "ACGTAG", "reverse_primer": "ATTGTG"}
        d["assays"] = {"amplicon": {"value": [amp], "provenance": src}}
        pack, _, _ = self.build(d)
        self.assertEqual((pack["assays"], pack["provenance"]["/assays/amplicon"]), ({"amplicon": [amp]}, src))
        for bad, msg in (({"reverse_primer": "CACAAT"}, "need exactly one"),  # plus strand as written: no site
                         ({"forward_primer": "ACGTA"}, "need exactly one"),  # 8 sites
                         ({"forward_primer": "GCTGCT"}, "need exactly one"),  # inside the body
                         ({"pcr_bias": {}}, "needs exactly")):
            d["assays"]["amplicon"]["value"] = [dict(amp, **bad)]
            with self.assertRaisesRegex(bp.BuildError, msg):
                self.build(d)

    def test_excluded_locus(self):
        d = copy.deepcopy(DRAFT)
        d["strchive_id"] = "CPEO_POLG"
        with self.assertRaisesRegex(bp.BuildError, "excluded from the catalogue"):
            bp.build_pack("CPEO_POLG", d, self.genomes, ["hg38"], self.lk)

    def test_paralog_stop_filters_by_requested_builds(self):
        d = codon_draft()
        d["coordinates"]["hg19"] = dict(d["coordinates"]["hg38"], start0=10, end=28)
        d["reference_alleles"]["hg19"] = {"copies": 6, "normal": True, "note": "paralog proxy (NOTCH2NLA-type)"}
        d["notes"] = {"reference_caveats": f({"hg19": "primary hg19 maps to paralog NOTCH2NLA"})}
        g = dict(self.genomes, hg38=CodonBuilder_fa(self.genomes["hg38"].path.parent))
        with self.assertRaisesRegex(bp.BuildError, "hg19 coordinates point at a paralog"):
            bp.build_pack("TOY_GENE1", d, g, ["hg19", "hg38"], self.lk)
        with self.assertRaisesRegex(bp.BuildError, "hg19 coordinates point at a paralog"):
            bp.build_pack("TOY_GENE1", d, g, ["hg19"], self.lk)
        pack, _, _ = bp.build_pack("TOY_GENE1", d, g, ["hg38"], self.lk)
        self.assertEqual(sorted(pack["builds"]), ["hg38"])
        self.assertIn("NOTCH2NLA", pack["provenance"]["/builds"][0]["note"])


def CodonBuilder_fa(tmp):
    seq = FLANK5 + TRACT + FLANK3
    fa = tmp / "codon.fa"
    fa.write_text(f">chr1\n{seq}\n")
    (tmp / "codon.fa.fai").write_text(f"chr1\t{len(seq)}\t6\t{len(seq)}\t{len(seq) + 1}\n")
    return bp.Fasta(fa)


def codon_draft():
    d = copy.deepcopy(DRAFT)
    d["model"] = {"class": "interrupted_str", "engine_features": ["codon_alphabet"]}
    d["identity"]["gene_strand"] = f("+")
    d["motifs"] = {"reference_motif_reference_orientation": f(["GCN"]), "motif_len": f(3),
                   "pathogenic_motif_reference_orientation": f(["GCN"]),
                   "pathogenic_motif_gene_orientation": f(["GCN"]),
                   "unit_alphabet": f({"type": "codon", "amino_acid": "Ala", "units": ["GCA", "GCC", "GCG", "GCT"]})}
    d["length_model"] = {"benign_min": f(4), "benign_max": f(8), "pathogenic_min": f(12), "pathogenic_max": f(20)}
    d["coordinates"]["hg38"].update(start0=40, end=58)
    d["reference_alleles"] = {"hg38": {"copies": 6, "normal": True, "codons": TRACT}}
    return d


class CodonBuilder(Genome):
    genome = FLANK5 + TRACT + FLANK3

    def test_pack(self):
        pack, (kept, _), info = self.build(codon_draft())
        self.assertEqual(pack["units"], {"GCA": "GCA", "GCG": "GCG"})
        self.assertEqual(pack["builds"]["hg38"]["reference_allele"],
                         {"copies": 6, "normal": True, "structure": "(GCG)3 GCA (GCG)2"})
        self.assertEqual(pack["segments"][0]["chain"], {"start": {"GCG": 1.0}, "end_states": ["GCG"],
                         "transitions": {"GCA": {"GCG": 1.0}, "GCG": {"GCA": 0.25, "GCG": 0.75}}})
        self.assertTrue(pack["count_convention"].startswith("Ala codons"))
        self.assertEqual(kept, ["codon_alphabet -> units"])
        self.assertEqual(len([i for i in info if "documented codon" in i]), 2)  # GCC, GCT absent

    def test_minus_strand_needs_ngc_motif(self):
        d = codon_draft()
        d["identity"]["gene_strand"] = f("-")
        with self.assertRaisesRegex(bp.BuildError, "do not encode Ala"):  # GCN codons read as NGC
            self.build(d)

    def test_flank_codon_in_alphabet_is_an_error(self):
        d = codon_draft()
        d["coordinates"]["hg38"].update(start0=43)  # the first GCG becomes flank: still a tract unit
        d["reference_alleles"]["hg38"].update(copies=5, codons=TRACT[3:])
        with self.assertRaisesRegex(bp.BuildError, "continues past the interval"):
            self.build(d)

    def test_copy_mismatch_is_an_error(self):
        d = codon_draft()
        d["reference_alleles"]["hg38"]["copies"] = 7
        with self.assertRaisesRegex(bp.BuildError, "draft 7 != genome 6 Ala codons"):
            self.build(d)


class ReverseBuild(Genome):  # hg19 holds the same locus on the other strand (inverted assembly segment)
    genome = FLANK5 + TRACT + FLANK3
    extra = {"hg19": bp.revcomp(FLANK5 + TRACT + FLANK3)}

    def draft(self):
        d = codon_draft()
        n = len(self.genome)
        d["coordinates"]["hg19"] = dict(d["coordinates"]["hg38"], start0=n - 58, end=n - 40)
        d["reference_alleles"]["hg19"] = dict(d["reference_alleles"]["hg38"])
        d["identity"]["gene_strand_by_build"] = f({"hg19": "-", "hg38": "+"})
        return d

    def test_reverse_build(self):
        pack, _, _ = self.build(self.draft())
        self.assertEqual(pack["builds"]["hg19"]["reverse"], True)
        self.assertNotIn("reverse", pack["builds"]["hg38"])
        self.assertEqual(pack["builds"]["hg19"]["reference_allele"], pack["builds"]["hg38"]["reference_allele"])
        self.assertIn("/builds/hg19/reverse", pack["provenance"])

    def test_strand_map_must_cover_builds(self):
        d = self.draft()
        d["identity"]["gene_strand_by_build"] = f({"hg19": "-"})
        with self.assertRaisesRegex(bp.BuildError, "gene_strand_by_build"):
            self.build(d)
        del d["identity"]["gene_strand_by_build"]  # without it hg19 reads CGC: not Ala on the + strand
        with self.assertRaisesRegex(bp.BuildError, "do not encode Ala"):
            self.build(d)


if __name__ == "__main__":
    unittest.main()
