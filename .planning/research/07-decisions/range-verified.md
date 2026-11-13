# #8 range revisions: verified against sources, for expert sign-off (2026-11-13)

Gemini 4 Carbon (agy) checked each proposal from curation.md §4 against retrieved primary sources and quoted them;
every quote was then checked by script against the fetched source text (local GeneReviews NXML snapshot,
Europe PMC full text, PubMed abstracts): `qcheck_all.tsv`. A matching quote shows the source says it; it does
not show the boundary was converted correctly into the pack's counting convention. **Nothing is applied yet.**
Mark each row accept / reject / edit; accepted rows become `length_model.categories` overrides.

| Locus | Verdict | Quotes ok/partial/missing/fetch-fail | Current bands | Verified bands | Pack counts |
|---|---|---|---|---|---|
| ALS_NIPA1 | partly | 4/1/0/3 | normal 6–10; uncertain 11–∞ | normal 5–8; uncertain 9–∞ | Pure (GCG)n codon units of exon 1 segment body (hg19/hg38/t2t ref = 8), excludin |
| BPES_FOXL2 | partly | 8/0/0/0 | normal 14–14; pathogenic 15–∞ | uncertain 4–13; normal 14–14; uncertain 15–18; reduced_penetrance 19–19; uncertain 20–23; pathogenic 24–∞ | Total alanine codons (GCN in gene - orientation, NGC in + reference orientation) |
| CCHS_PHOX2B | confirmed | 6/0/0/0 | normal 7–20; intermediate 21–23; pathogenic 24–∞ | normal 7–20; uncertain 21–23; reduced_penetrance 24–25; pathogenic 26–∞ | Total alanine codons (GCN in gene - orientation, NGC in + reference orientation) |
| CJD_PRNP | partly | 9/0/0/0 | normal 3–4; pathogenic 5–∞ | contraction_pathogenic 2–2; normal 3–4; uncertain 5–7; reduced_penetrance 8–8; pathogenic 9–∞ | 24-bp octapeptide repeat units R2..R4 (counted_segments: body + r4), excluding t |
| DM2_CNBP | partly | 6/0/0/0 | normal 11–26; uncertain 27–29; premutation 30–54; uncertain 55–74; pathogenic 75–∞ | normal 11–26; uncertain 27–74; pathogenic 75–∞ | All tetranucleotide units of the intron 1 CCTG tract segment cctg (CAGG in + ref |
| DMD_DMD | partly | 5/1/2/0 | normal 16–33; uncertain 34–58; uncertain 59–∞ | normal 8–33; uncertain 34–∞ | Pure TTC units of intron 62 segment body (GAA/AAG in gene - orientation; hg19/hg |
| EIEE1_ARX | partly | 7/1/0/0 | normal 10–16; pathogenic 17–∞ | uncertain 12–15; normal 16–16; uncertain 17–22; pathogenic 23–∞ | Ala codons of segment 'body': one unit is one alanine codon (GCN in gene orienta |
| EPM1_CSTB | partly | 7/0/0/0 | normal 2–3; uncertain 4–29; pathogenic 30–∞ | normal 2–3; uncertain 4–29; pathogenic 30–∞ | number of 12-mer copies (CGCGGGGCGGGG in reference '+' orientation, CCCCGCCCCGCG |
| FECD3_TCF4 | partly | 10/0/0/0 | normal 10–39; intermediate 40–50; pathogenic 51–∞ | normal 11–39; uncertain 40–49; reduced_penetrance 50–∞ | pure GCA units of segment 'body' (gene orientation TGC); hg19/hg38 ref = 25 pure |
| FRA12A_DIP2B | partly | 6/0/0/1 | normal 6–23; uncertain 24–138; intermediate 139–206; uncertain 207–272; uncertain 273–∞ | normal 6–23; uncertain 24–∞ | pure CGG units of segment 'body' (gene orientation CGG); hg19/hg38/t2t ref = 7 c |
| FRA2A_AFF3 | confirmed | 2/0/0/4 | normal 3–20; uncertain 21–299; pathogenic 300–∞ | normal 3–38; uncertain 39–156; reduced_penetrance 157–∞ | pure CCG units of segment 'body' (gene orientation CGG); hg19/hg38 ref = 8 copie |
| FRDA_FXN | partly | 8/0/0/0 | normal 5–33; intermediate 34–55; pathogenic 56–∞ | normal 5–33; intermediate 34–43; reduced_penetrance 44–65; pathogenic 66–∞ | all units of segment 'body' (GAA and interruptions; gene orientation GAA; hg19/h |
| FTDALS1_C9orf72 | confirmed | 1/1/3/1 | normal 2–23; intermediate 24–30; pathogenic 31–∞ | normal 2–24; uncertain 25–60; pathogenic 61–∞ | pure GGCCCC units of segment 'body' (gene orientation GGGGCC; hg19/hg38 ref=3, t |
| HFG_HOXA13-III | confirmed | 4/0/0/0 | normal 8–18; uncertain 19–21; pathogenic 22–∞ | normal 8–18; uncertain 19–23; pathogenic 24–∞ | all units of segment 'body' (GCN Ala codons in gene orientation, NGC on '+' refe |
| JBS_CBL | partly | 5/0/0/1 | normal 5–79; intermediate 80–100; pathogenic 101–∞ | normal 6–52; uncertain 53–79; premutation 80–100; risk 101–∞ | pure CGG units of segment 'body' (gene orientation CGG; hg19/hg38/t2t ref=11; tr |
| CCD_RUNX2 | partly | 7/2/0/0 | normal 4–17; uncertain 18–19; pathogenic 20–∞ | normal 11–18; uncertain 19–19; reduced_penetrance 20–26; pathogenic 27–∞ | all units of segment 'polyA' (coding exon GCN Ala codons; hg19/hg38/t2t ref=17;  |
| DM1_DMPK | confirmed | 4/0/0/2 | normal 5–34; intermediate 35–49; pathogenic 50–∞ | normal 5–34; premutation 35–49; pathogenic 50–∞ | all units of segment 'body' (CAG and interruptions on '-' reference strand; gene |
| CANVAS_RFC1 | partly | 6/1/5/1 | — | normal 30–500; uncertain 501–599; pathogenic 600–∞ | all units of segment 'body' (AAAAG reference pentamer on '+' strand; gene orient |
| NIID_NOTCH2NLC | confirmed | 9/0/0/0 | normal 7–37; intermediate 38–65; pathogenic 66–∞ | normal 4–40; uncertain 41–59; reduced_penetrance 60–65; pathogenic 66–∞ | all units of segment 'body' (GGC and GGA interruptions; gene = reference orienta |
| OPDM1_LRP12 | partly | 12/0/0/0 | normal 2–45; uncertain 46–49; intermediate 50–84; pathogenic 85–∞ | normal 2–41; uncertain 42–49; reduced_penetrance 50–84; pathogenic 85–∞ | all units of segment 'body' (pure CCG run in + reference orientation, CGG in - g |
| OPDM4_RILPL1 | partly | 6/0/0/0 | normal 6–16; uncertain 17–119; pathogenic 120–∞ | normal 6–16; uncertain 17–119; pathogenic 120–∞ | all units of segment 'body' (GGC in + reference orientation, GCC in - gene orien |
| OPDM_FAM193B | partly | 6/0/0/0 | normal 0–50; uncertain 51–157; intermediate 158–158; uncertain 159–193; pathogenic 194–∞ | normal 0–49; uncertain 50–193; pathogenic 194–∞ | pure CGC units of segment 'body' (gene orientation GCG); hg19/hg38 ref = 14 ((CG |
| OPMD_PABPN1 | partly | 7/0/0/0 | normal 10–10; pathogenic 11–∞ | normal 10–10; reduced_penetrance 11–11; pathogenic 12–∞ | Ala codons of segment 'body': one unit is one alanine codon (GCN in gene and ref |
| OPML1_NUTM2B-AS1 | partly | 9/0/0/0 | normal 3–16; uncertain 17–160; pathogenic 161–∞ | normal 3–16; uncertain 17–160; pathogenic 161–∞ | pure GGC units of segment 'body' (gene orientation GGC; reference orientation GG |
| RCPS_EIF4A3 | confirmed | 6/0/0/0 | normal 2–12; intermediate 13–13; pathogenic 14–∞ | normal 2–12; uncertain 13–13; pathogenic 14–∞ | total 18-nt (CA-18nt, unit B) and 20-nt (CACA-20nt unit A, CGCA-20nt unit C) mot |
| SCA10_ATXN10 | partly | 6/0/0/0 | normal 10–32; reduced_penetrance 33–799; pathogenic 800–∞ | normal 9–32; uncertain 33–279; reduced_penetrance 280–850; pathogenic 851–∞ | all units of segment 'body' (total tandem pentanucleotide units: ATTCT and inter |
| SCA12_PPP2R2B | confirmed | 7/0/0/0 | normal 6–32; uncertain 33–39; intermediate 40–49; uncertain 50–50; pathogenic 51–∞ | normal 4–32; uncertain 33–42; reduced_penetrance 43–50; pathogenic 51–∞ | pure CTG units of segment 'body' in 5' UTR of PPP2R2B (reference orientation CTG |
| SCA27B_FGF14 | confirmed | 6/1/0/0 | normal 6–249; reduced_penetrance 250–300; pathogenic 301–∞ | normal 6–199; uncertain 200–249; reduced_penetrance 250–299; pathogenic 300–∞ | longest pure GAA tract in intron 1 of FGF14 (reference orientation GAA, gene ori |
| SCA36_NOP56 | confirmed | 7/1/0/0 | normal 3–14; intermediate 15–649; pathogenic 650–∞ | normal 3–14; uncertain 15–649; pathogenic 650–∞ | all units of segment 'body' in intron 1 of NOP56 (GGCCTG and internal interrupti |
| SCA4_ZFHX3 | partly | 6/1/0/0 | normal 14–26; intermediate 27–45; pathogenic 46–∞ | normal 11–31; uncertain 32–43; pathogenic 44–∞ | total codons in the coding polyGly tract of terminal exon of ZFHX3 including GGT |
| SCA6_CACNA1A | partly | 9/0/0/0 | normal 4–18; intermediate 19–20; pathogenic 21–∞ | normal 4–18; uncertain 19–19; reduced_penetrance 20–20; pathogenic 21–∞ | Pure coding CAG repeat units in exon 47 segment 'body' (CTG in plus-strand refer |
| SCA8_ATXN8OS | partly | 6/3/0/0 | normal 15–50; intermediate 51–70; pathogenic 71–∞ | normal 15–50; uncertain 51–70; reduced_penetrance 71–∞ | Combined 3' UTR (CTA)n + (CTG)n repeat units summed across segments ['cta', 'ctg |
| SPD1_HOXD13 | confirmed | 5/0/0/0 | normal 15–15; uncertain 16–21; pathogenic 22–∞ | normal 15–17; uncertain 18–21; pathogenic 22–∞ | Total exon 1 imperfect GCN polyalanine codons in segment 'body' (1 unit = 1 alan |
| XLID_SOX3 | partly | 7/0/0/0 | contraction_pathogenic 8–8; uncertain 9–14; normal 15–15; uncertain 16–21; pathogenic 22–∞ | uncertain 6–14; normal 15–15; uncertain 16–21; pathogenic 22–∞ | Total exon 1 first-polyalanine-tract GCN codons in segment 'body' (1 unit = 1 al |
| VACTERLX_ZIC3 | partly | 7/1/0/0 | normal 10–10; intermediate 11–11; pathogenic 12–∞ | normal 10–10; uncertain 11–∞ | Total exon 1 N-terminal polyalanine GCN codons in segment 'body' (1 unit = 1 ala |

Evidence (verbatim quotes, URLs, notes): `range-verify/B1.json` … `B6.json`.

## Decisions (maintainer, 2026-11-13)

- **Applied, round 1 (7525ed9):** BPES_FOXL2, CCHS_PHOX2B, CJD_PRNP, DM2_CNBP, FRDA_FXN, HFG_HOXA13-III,
  OPMD_PABPN1, FTDALS1_C9orf72, DM1_DMPK, RCPS_EIF4A3, SCA36_NOP56.
- **Applied, round 2 (verified bands as listed):** ALS_NIPA1, DMD_DMD, EIEE1_ARX, FECD3_TCF4, FRA12A_DIP2B,
  JBS_CBL, CCD_RUNX2, NIID_NOTCH2NLC, OPDM1_LRP12, OPDM_FAM193B, SCA12_PPP2R2B, SCA27B_FGF14, SCA4_ZFHX3,
  SCA6_CACNA1A, SCA8_ATXN8OS, and the four label changes VACTERLX_ZIC3 (no pathogenic band, ≥11 uncertain),
  XLID_SOX3 (no contraction_pathogenic band), FRA2A_AFF3 (≥157 reduced penetrance; single-trio boundary) and
  SCA10_ATXN10 (pathogenic from 851).
- **No change:** EPM1_CSTB, OPDM4_RILPL1, OPML1_NUTM2B-AS1 (verification kept the current bands, proposal rejected);
  CANVAS_RFC1 (motif-gated; the pack has no length bands per allele class, so AAAGG stays `uncertain`).
- **Round 3 (overlay conflicts never source-checked; `range-verify/B7.json`, 57/57 quotes script-checked):**
  applied DBQD2_XYLT1 pathogenic ≥120 (was 110 from STRipy; 21–119 uncertain) and SCA3_ATXN3 normal floor 12
  (GeneReviews NBK1196). Confirmed unchanged: OPDM_TBC1D7 (83–148), MRUPAV_PLIN4 (≥37), SCA2_ATXN2 (normal ≤31),
  FAME3_MARCHF6 (motif-gated). Rejected for now: SCA_EP400 pathogenic ≥44 (two preprints plus a count conversion;
  revisit once peer-reviewed), so ≥71 stays. Other overlay conflicts (coordinates, conventions) keep the curated choice.
