# STRchive upstream claims: verification (curation.md section 5)

Verified 2026-11-12 against `dashnowlab/STRchive` `main` = `84a798a36d63c9916faa7f6a47c683342c60ec85` (v2.28.0, still HEAD; nothing fixed upstream since)
and open PR #535 head `31e3033332a6913ee6faa1ea0e06552ee2df17b7`.
Coordinates are 0-based half-open (STRchive JSON == its BED catalogs; UCSC `getData/sequence` uses the same convention).

Method: raw `data/STRchive-loci.json`, `data/STRchive-citations.json`, `scripts/check-loci.py`, `scripts/run-manubot.py`, `data/catalogs/*hg38*` at that commit;
UCSC REST windows (locus +/-60 bp, hg38/hg19/hs1) and UCSC `getData/track` (ncbiRefSeq); NCBI E-utilities esummary/efetch.
Scripts (stdlib only): `/tmp/claude-1000/-home-bernt-popp-development-tralala-sim/0d4f7437-2be9-4090-b9a2-b921151833a9/scratchpad/strchive-verify/{seq,frame,codons,shift,cit}.py`.
GeneFoundry MCP was not connected, so GeneReviews range checks were not possible (claims that needed them were dropped).

Status keys: CONFIRMED, REFUTED, DUPLICATE (already upstream), DROPPED (true but a convention/editorial choice, or not verifiable here), CORRECTED (the issue is real but the draft stated it wrong; the filed text uses the verified version).

## 5.2 Comment on #340 (SBMA_AR)

| Claim | Status | Evidence |
|---|---|---|
| Interval starts 1 bp early on the 3rd base G of the last CTG (Leu) codon, all 3 builds | CONFIRMED | hg38 window: `...ttg ctg ctg ct[G CAG x22 CAA GAG ACT AGC CCC AGG CAG x6]`; translation frame 1 = `SLLLL QQQ...` |
| Codon-aligned 22-CAG tract: hg38 67545317-67545383, hg19 66765159-66765225, T2T 65975148-65975214 | CONFIRMED | flank-anchored search (`shift.py`): same 66 bp sequence in all three builds |
| `ref_copies: 34.0` (=103/3) | CONFIRMED | JSON value; 22 pure CAG in hg38 |
| Allele 35 sits in a gap (benign_max 34, intermediate_min 36) | DROPPED | data true, but GeneReviews NBK1333 thresholds could not be checked |
| Not a duplicate | n/a | #340 comment by a maintainer-adjacent user proposes 67545316-67545385, which still starts on the Leu G and ends 2 bp into CAA; the codon-aligned refinement is new |

## 5.3 Draft 1: coordinates

| Claim | Status | Evidence |
|---|---|---|
| NIID_NOTCH2NLC hg19 interval lies in NOTCH2NLA | CONFIRMED | UCSC hg19 ncbiRefSeq at chr1:145209323-145209354 = NOTCH2NLA (NM_203458.6 etc.); hg38 interval = NOTCH2NLC (NM_001364012.2). hg19 tract `(GGC)7(GGA)2GGCG` 31 bp, flank `accgagaagaTacccgcc...` vs hg38 40 bp, `...gaTGcccgcc...` |
| NOTCH2NLC sits on GRCh37 fix patch chr1_jh636052_fix:6206215-6206255 | DROPPED | not verifiable via UCSC hg19 REST (patch contigs not served) |
| FRA7A_ZNF713 T2T start 6 bp inside the repeat; should be 56047894 | CONFIRMED | hs1 pure (CGG) run starts 56047895 (14 units) vs STRchive start 56047900; hg38/hg19 intervals start 1 bp before the run, so equivalent hs1 start = 56047894 (45 bp) |
| DM2_CNBP T2T stops 1 bp short; should end 131917558 | REFUTED / CORRECTED | hs1 last CAGG ends at 131917554; STRchive stop 131917557 runs 3 bp into the downstream CAGA tract (hg38/hg19 stop exactly at the last CAGG). Correct hs1 interval: 131917482-131917554 (72 bp) |
| SCA36_NOP56 T2T 5-bp GCCTG prefix | DROPPED | true, but hg38 also starts with a 1-bp partial unit; partial-unit boundary is a convention |
| RCPS_EIF4A3 6-bp truncation | DROPPED | the left flank continues with further partial units; "complete units" depends on unit definition |
| SCA17_TBP starts 1 bp early (G of AGG Arg), stops 2 bp into the penultimate CAA; codon-aligned 38-codon tract hg38 170561907-170562021, hg19 170870995-170871109, T2T 171935459-171935573 | CONFIRMED | codons: `agg [CAG CAG CAG CAA CAA CAA ... CAG CA]a cag gca`; flank-anchored search on all builds |
| HDL2_JPH3 +5 bp GCTGC prefix | DROPPED | imperfect-unit inclusion; convention |
| CJD_PRNP JSON vs TRGT/EH span; T2T 3 octarepeats | DROPPED | span difference is by design (`locus_structure` flank_repeat); CHM13 1-OPRD is a reference polymorphism, not an error |
| CCHS_PHOX2B +1 bp out of frame (all builds) | CONFIRMED | gene-orientation frame 1 = 20 Ala; codon-aligned hg38 41745971-41746031, hg19 41747988-41748048, T2T 41719744-41719804 |
| HSAN-VIII_PRDM12 -1 bp out of frame (all builds) | CONFIRMED | starts on C of CTC (Leu); hg38 130681606-130681642, hg19 133556993-133557029, T2T 142886569-142886596 (9 Ala in CHM13) |
| BPES_FOXL2 extra genomic-5' base | CONFIRMED | `M + 14 Ala + G`; hg38 138946020-138946062, hg19 138664862-138664904, T2T 141687012-141687054 |
| HPE5_ZIC2 includes G of GTG (Val) | CONFIRMED | `SP + 15 Ala + V`; hg38 99985448-99985493, hg19 100637702-100637747, T2T 99196358-99196403 |
| OPMD_PABPN1 includes G of GGG (Gly) | CONFIRMED | `M + 10 Ala + G`; hg38 23321472-23321502, hg19 23790681-23790711, T2T 17522488-17522518 |
| ALS_NIPA1 frame errors | DROPPED | hg38 extra 2 bp belong to a GCC (Ala) codon; hg19 strand issue is #6 |
| (new) DRPLA_ATN1 stops 2 bp into the CAT (His) codon | CONFIRMED | `[CAG CAA CAG CAA (CAG)15 CA]t cac`; codon-aligned hg38 6936716-6936773, hg19 7045879-7045936 |

## 5.4 Draft 2: ref_copies

| Claim | Status | Evidence (hg38) |
|---|---|---|
| OPMD_PABPN1 7.0 vs 10 Ala | CONFIRMED | `(GCG)6(GCA)3GCG` |
| VACTERLX_ZIC3 9.0 vs 10 | CONFIRMED | `(GCC)8GCTGCC`, 30 bp exact |
| SPD1_HOXD13 14.0 vs 15 | CONFIRMED | 45 bp exact, `R + 15 Ala + S` |
| CCD_RUNX2 15.0 vs 17 | CONFIRMED | 51 bp exact, `E + 17 Ala + V` |
| EIEE1_ARX 14.7 vs 16 | CONFIRMED | 48 bp exact, 16 Ala |
| CCHS_PHOX2B 15.7 vs 20 | CONFIRMED | 60 bp, 20 Ala (after frame fix) |
| ALS_NIPA1 10.7 vs (GCG)8 | CONFIRMED | 26 bp = 8 GCG + 2 bp |
| MRUPAV_PLIN4 31.0 vs 29 units | DROPPED | not unit-counted here |
| OPDM1_LRP12 11.7 vs 29 bp (9.7) | CONFIRMED | 9 CCG + 2 bp |
| OPDM2_GIPC1 14.7 vs 34 bp (11.3) | CONFIRMED | 11 CCG + 1 bp |
| OPDM4_RILPL1 11.7 vs (GGC)10 | CONFIRMED | 30 bp exact |
| HD_HTT 21.3 / SCA36_NOP56 7.2 / FRAXE_AFF2 50.3 | DROPPED | values span the `locus_structure` flank repeats; a modelling choice |
| Minor: DMD 16.7 vs 16.0, BEAN1 14.4 vs 14.0, CNBP 20.8 vs 20.0, C9orf72 10.8 vs 10.3, RAPGEF2 17.4 vs 18.4, RAI1 20.8 vs 20.4, SAMD12 21.6 vs 21.2, ATXN7 10.7 vs 10.3, FGF14 50.3 vs 50.7 | CONFIRMED | `(stop_hg38-start_hg38)/motif_len` from JSON |
| aFTLD-U_GOLGA8A 6.75 vs 26 bp / TTTC = 6.5 | CONFIRMED | `(TTTC)6TT` |
| SCA37_DAB1 ref_copies 0.0 | DROPPED | counts pathogenic motif by design; locus_structure count is #341 |
| XDP_TAF1 4.0 | DUPLICATE | #281 |
| FXS_FMR1 20.6667, HDL2_JPH3 15.6667 (4 decimals) | CONFIRMED | JSON values |
| `null` with clean arrays: VWA1 2, CSTB 3.1, PRNP 4, FAM193B 14, MIR7-2 4.75, NAXE 3.6, EIF4A3 6.5 | CONFIRMED | span/motif_len |
| check-loci.py does not validate ref_copies | CONFIRMED | no `ref_copies` reference in `scripts/check-loci.py` |

## 5.5 Draft 3: motifs, interruptions, structure

| Claim | Status | Evidence |
|---|---|---|
| `standardise_motif` rotates any motif to min(rotation) | REFUTED | it only returns a schema `canonical_motifs` entry when one is a rotation, else the motif unchanged; `normalise_str` (min rotation) is not called |
| EDM1-PSACH_COMP pathogenic motif ACG/CGT vs GTC ref and `(GTC)6-7` details | CONFIRMED (data) | gene frame: `[GAC GAC GAC GAC GAC]` |
| SCA1_ATXN1 interruption ATC/GAT vs CAT in details | CONFIRMED (data); related to #203 | CAT codons in the gene frame of the hg38 tract |
| FAME8_RAI1 interruption ATGGG vs GGGAT in details | CONFIRMED (data) | |
| FAME8_RAI1 details "(TTTCA)16-20" in controls | CONFIRMED | contradicts the same sentence ("TTTCA repeats were absent"); PMID 37994247 abstract: TTTCA absent in 200 controls |
| Other pathogenic-motif vs locus_structure phase mismatches (DAB1, POLG, XYLT1, DMD, FXN, NOP56, PRNP, CEL) | DUPLICATE | #512 (maintainers already plan a review of all related loci) |
| Minus-strand polyAla `reference_motif_reference_orientation` GCN should be NGC | REFUTED | GCN is a rotation of NGC on the + strand (`...NGCNGC...` contains `GCN`); only phase convention |
| SCA3_ATXN3 interruptions CCT/AGG absent; reference has CAA + AAG | CONFIRMED | gene frame `[CAG CAG CAA AAG CAG CAA (CAG)8]`; no CCT in the tract |
| DRPLA_ATN1 interruptions empty though reference has CAA | CONFIRMED | `[CAG CAA CAG CAA (CAG)15]`; details mention CAA |
| NIID_NOTCH2NLC 22-mer is flank, not interruption | DROPPED | flank sequence is true, but the "proposed interruption" wording is the source's interpretation |
| FAME6_TNRC6A locus_structure count 10 vs 18 in hg38/hg19 (12 in T2T) | CONFIRMED | pure (TTTTA) runs: hg38 18, hg19 18, hs1 12 |
| SCA37_DAB1 locus_structure count 7 | DUPLICATE | #341 |
| FAME1_SAMD12 pathogenic_max 3680 vs details "105 to 3860" | CONFIRMED (internal mismatch) | which number is right was not checked |
| SCA8_ATXN8OS benign_max 50 = intermediate_min 50; CANVAS_RFC1 11 = 11 | CONFIRMED | only these two benign/intermediate overlaps in the file |
| SCA7_ATXN7 36 unassigned (int_max 35, path_min 37) | CONFIRMED | details give reduced penetrance 34-36 |
| SCA12_PPP2R2B gap at 50 | REFUTED | matches the ranges quoted in its details from PMID 37906407 |

## 5.6 Draft 4: citations

| Claim | Status | Evidence (esummary) |
|---|---|---|
| OPDM1_LRP12 pmid:2124290 | CONFIRMED | Takahashi 1990, "Prognosis of benign epilepsy of children with centro-temporal EEG foci" |
| SPD1_HOXD13 pmid:9223304 | CONFIRMED | McHugh 1997, "Molecular evidence that echiurans and pogonophorans are derived annelids" |
| FECD3_TCF4 pmid:1676829 | CONFIRMED | Jansen 1991, "Pharmacological profile of non-hydroxylated and ether derivatives of the potent D2-selective agonist N-0437" |
| DM1_DMPK pmid:31680381, pmid:28689059 | CONFIRMED | "The change of pain classes over time..." (2020); "Epigenetic modulations in nanoparticle-mediated toxicity" (2017) |
| SCA6_CACNA1A pmid:35573049 | CONFIRMED | Carrell 2022, SCA1 mouse AAV paper |
| OPDM_FAM193B year "2026 [@pmid:39868092]" | CONFIRMED | 39868092 = Danzi 2025 bioRxiv; no journal version in PubMed. Suggested replacement 2024/38297326 DROPPED (not verified as first report) |
| NBK535148 generic table / DMD_DMD -> NBK1119 | DROPPED | editorial choice |
| run-manubot maps genereviews/orphanet/gnomad to URLs | CONFIRMED | `database_urls` (line 15; the draft's name `prefix_to_url` was wrong) |
| `manubot_success = True` set unconditionally; `--append` keeps all such entries | CONFIRMED | lines 178, 242-258 |
| 20 genereviews reCAPTCHA titles at HEAD, 36 in PR #535 (16 newly overwritten) | CONFIRMED | `cit.py`; all 20 have manubot_success true |
| 41 mondo "Ontology Lookup Service (OLS)", 5 orphanet "Verification...", 4 gnomad "gnomAD" | CONFIRMED | |
| 43 pmid empty titles (45 in PR #535) | CONFIRMED | |
| Truncated titles 41229449 "Novel", 27695335 "Expanded", 36516086 "Deep Intronic", 42316301 "Intrathecal (G" | CONFIRMED | true titles from esummary |
| "139+ truncated titles"; Manubot XML-italics mechanism | DROPPED | not counted / not reproduced |
| Inline PMIDs without metadata | CONFIRMED (extended) | absent: 42326780, 42686677; title None: 25101480, 29939637, 39666847; empty: 32954321, 38149039, 39781475 |

## Filed upstream

- Comment on #340: https://github.com/dashnowlab/STRchive/issues/340#issuecomment-6829283261
- Coordinates: https://github.com/dashnowlab/STRchive/issues/537
- ref_copies: https://github.com/dashnowlab/STRchive/issues/538
- Motifs/interruptions/ranges: https://github.com/dashnowlab/STRchive/issues/539
- Citations + PR #535 titles: https://github.com/dashnowlab/STRchive/issues/540

Issue bodies: `/tmp/claude-1000/-home-bernt-popp-development-tralala-sim/0d4f7437-2be9-4090-b9a2-b921151833a9/scratchpad/strchive-verify/post/`.
