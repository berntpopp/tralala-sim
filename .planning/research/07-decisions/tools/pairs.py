"""Verify curated primer pairs against hg19/hg38/t2t windows of each pack (UCSC REST)."""
import json, sys, time, urllib.request
from pathlib import Path
REPO, OUT = Path(sys.argv[1]), Path(sys.argv[2])
RC = str.maketrans("ACGT", "TGCA"); rc = lambda s: s.translate(RC)[::-1]
DB = {"hg19": "hg19", "hg38": "hg38", "t2t": "hs1"}
# (locus, name, forward (+ strand, left), reverse (- strand, right, as written), evidence)
PAIRS = [
 ("FXS_FMR1", "fu1991_c_f", "GCTCAGCTCCGTTTCGGTTTCACTTCCGGT", "AGCCCCGCACTTCCACCACCAGCTCCTCCA",
  {"original": "Fu et al. 1991 Cell (PMID:1760838; primers c and f)", "verified_in": ["PMC8710471", "PMC12524028", "PMC12347110"]}),
 ("FXS_FMR1", "psu_primer3", "CAGCGTTGATCACGTGACGTGGTTTCAGTG", "GTGGGCTGCGGGCGCTCGAGG",
  {"original": "cited as ref 25 in PMC12347110 (FRAXA-PSU / Primer 3)", "verified_in": ["PMC12347110"]}),
 ("HD_HTT", "hd1_hd3", "ATGAAGGCCTTCGAGTCCCTCAAGTCCTTC", "GGCGGTGGCGGCTGTTGCTGCTGCTGC",
  {"original": "HD1/HD3 (Warner et al. 1993; cited as ref 30 in PMC10881568)", "verified_in": ["PMC10881568"]}),
 ("HD_HTT", "hu4_hu5", "ATGGCGACCCTGGAAAAGCTGATGAA", "GGCGGTGGCGGCTGTTGCTGCTGCTGCTGC",
  {"original": "Hu4/Hu5 (cited as refs 31,32 in PMC10881568)", "verified_in": ["PMC10881568"]}),
 ("CANVAS_RFC1", "cortese2019_flanking", "GTGGGAGACAGGCCAATCACTTCAG", "TCAAGTGATACTCCAGCTACACCGTTGC",
  {"original": "Cortese et al. 2019 Nat Genet (PMID:30926972), as cited (ref 9) in PMC7274910", "verified_in": ["PMC7274910"],
   "note": "paper names TCAAG... forward and GTGGG... reverse (gene orientation, RFC1 is on the minus strand); swapped here to reference orientation"}),
 ("DM1_DMPK", "emqn_copenhagen_pcr", "CTTCCCAGGCCTGCAGTTTGCCCATC", "GAACGGGGCTCGAAGGGTCCTTGTAGC",
  {"original": "Brook et al. 1992 primers 101/102 (PMID:1310900); EMQN DM best practice Table 2 (Kamsteeg et al. 2012, PMID:22643181)", "verified_in": ["PMC3499739"]}),
 ("DM1_DMPK", "emqn_nijmegen_lr_pcr", "CTGGCCGAAAGAAAGAAATG", "CCGTTGGAAGACTGAGTG",
  {"original": "EMQN DM best practice Table 2, Nijmegen long-range PCR (PMID:22643181)", "verified_in": ["PMC3499739"],
   "note": "table labels ctggcc... 'Reverse LR-PCR' and ccgttgg... 'Forward LR-PCR' (gene orientation, DMPK minus strand)"}),
 ("DM2_CNBP", "emqn_nijmegen_lr_pcr", "AGCCTAGGGGACAAAGTGAG", "TTGGACTTGGAATGAGTGAATG",
  {"original": "EMQN DM best practice Table 2, Nijmegen (PMID:22643181)", "verified_in": ["PMC3499739"],
   "note": "table labels agcctagg... 'Reverse LR-PCR/QP-PCR' and ttggactt... 'Forward PCR' (gene orientation, CNBP minus strand)"}),
 ("FTDALS1_C9orf72", "dejesus2011_flanking", "GCAGGCACCGCAACCGCAG", "CAAGGAGGGAAACAACCGCAGCC",
  {"original": "DeJesus-Hernandez et al. 2011 Neuron (PMID:21944778) flanking PCR, as used in PMC10149854", "verified_in": ["PMC10149854"],
   "note": "paper calls CAAGG... forward (gene orientation, C9orf72 minus strand)"}),
 ("FRDA_FXN", "setII_517F_629R", "GGCTTGAACTTCCCACACGTGTT", "AGGACCATCATGGCCACACTT",
  {"original": "517F/629R (Campuzano et al. 1996 lineage), as listed in PMC11581763 and PMC5934671", "verified_in": ["PMC11581763", "PMC5934671"]}),
 ("FRDA_FXN", "setI_long", "GGAGGGAACCGTCTGGGCAAAGG", "CAATCCAGGACAGTCAGGGCTTT",
  {"original": "FXN_SetI in PMC11581763", "verified_in": ["PMC11581763"]}),
 ("SCA27B_FGF14", "fgf14_F1_R1", "AGCAATCGTCAGTCAGTGTAAGC", "CAGTTCCTGCCCACATAGAGC",
  {"original": "Pellerin et al. (cited as ref 9 in PMC11581763)", "verified_in": ["PMC11581763"]}),
 ("SCA1_ATXN1", "fan2015", "AACTGGAAATGTGGACGTAC", "CAACATGGGCAGTCTGAG", {"original": "Table in PMC4733707", "verified_in": ["PMC4733707"]}),
 ("SCA2_ATXN2", "fan2015", "CGGGCTTGCGGACATTGG", "GGGCCCCTCACCATGTCG", {"original": "Table in PMC4733707", "verified_in": ["PMC4733707"]}),
 ("SCA3_ATXN3", "fan2015", "TGGCCTTTCACATGGATGTGAA", "CCAGTGACTACTTTGATTCG", {"original": "Table in PMC4733707", "verified_in": ["PMC4733707"]}),
 ("SCA7_ATXN7", "fan2015", "TGTTACATTGTAGGAGCGGAA", "CACGACTGTCCCAGCATCACTT", {"original": "Table in PMC4733707", "verified_in": ["PMC4733707"]}),
 ("SCA8_ATXN8OS", "fan2015", "GGTCCTTCATGTTAGAAAACCTGGCT", "TTTGAGAAAGGCTTGTGAGGACTGAGAATG", {"original": "Table in PMC4733707", "verified_in": ["PMC4733707"]}),
 ("SCA12_PPP2R2B", "fan2015", "GCCAGCGCACTCACCCTC", "TGCTGGGAAAGAGTCGTG", {"original": "Table in PMC4733707", "verified_in": ["PMC4733707"]}),
 ("SCA17_TBP", "fan2015", "CCTTATGGCACTGGACTGAC", "GTTCCCTGTGTTGCCTGCTG", {"original": "Table in PMC4733707", "verified_in": ["PMC4733707"]}),
 ("DRPLA_ATN1", "fan2015", "TAGCCAACAGCAATGCCCATCCAG", "TCAGAGACCCCAGGGAGGGAGACAT", {"original": "Table in PMC4733707", "verified_in": ["PMC4733707"]}),
]
res = []
for oid, name, fw, rv, ev in PAIRS:
    p = json.load(open(REPO / f"packs/{oid}/pack.json")); fb = p.get("flank_bp")
    r = {"locus": oid, "name": name, "forward_primer": fw, "reverse_primer": rv, "evidence": ev, "flank_bp": fb, "builds": {}}
    for b, db in DB.items():
        x = p["builds"].get(b)
        if not x: continue
        s, e = x["start0"] - 3000, x["end"] + 3000
        url = f"https://api.genome.ucsc.edu/getData/sequence?genome={db};chrom={x['chrom']};start={s};end={e}"
        with urllib.request.urlopen(url, timeout=60) as h: dna = json.load(h)["dna"].upper()
        time.sleep(0.3)
        if x.get("reverse"): dna_note = "build reverse flag set"
        nf = [i for i in range(len(dna)) if dna.startswith(fw, i)]; nr = [i for i in range(len(dna)) if dna.startswith(rc(rv), i)]
        o = {"forward_hits": len(nf) + dna.count(rc(fw)), "reverse_hits": len(nr) + dna.count(rv)}
        if len(nf) == 1 and len(nr) == 1:
            fs, re_ = s + nf[0], s + nr[0] + len(rv)
            o.update(amplicon=f"{x['chrom']}:{fs}-{re_}", ref_product_bp=re_ - fs,
                     left_gap_bp=x["start0"] - (fs + len(fw)), right_gap_bp=(re_ - len(rv)) - x["end"],
                     outer_within_flank=(x["start0"] - fs) <= fb and (re_ - x["end"]) <= fb if fb else None)
        r["builds"][b] = o
    res.append(r); print(oid, name, json.dumps(r["builds"]))
(OUT / "primer_pairs.json").write_text(json.dumps(res, indent=1))
