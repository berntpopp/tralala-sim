# Data gaps: ClinVar (#9), population length pmfs (#10), PCR primers (#12), held-back loci (#56)

Research pass, 2026-11-12. Nothing in `packs/`, overlays or code was changed. Machine-readable proposals are in
`proposals/<ID>.proposal.json` (72 files). The scripts that made them are in `tools/` (see "Reproduce").
Only public, aggregated data is used. There are no individual-level genotypes, sample IDs or patient records (AGENTS.md rule 5).

## Summary

| Issue | Obtainable now | Source and licence | Loci filled |
|---|---|---|---|
| #10 length pmf | Yes, for most pure-STR loci | gnomAD v3.1 STR allele-size histograms via the gnomAD GraphQL API. **CC0-1.0**; attribution requested; users must not attempt re-identification | 41 pmfs proposed: 34 ingestible by the current builder, 7 need builder support for non-`segments/0` or class packs. 12 have a single-value normal band, so no gain. 8 rejected (reasons below) |
| #9 ClinVar | Yes | NCBI E-utilities, `"microsatellite"[Type of variation]`. Public domain (NCBI; cite ClinVar) | 816 records overlapping a locus body at 59 loci |
| #12 primers | Yes, for 16 loci (21 pairs) | Primer sequences from open-access full texts (Europe PMC), each checked in silico on hg19, hg38 and T2T | 19 pairs proposed for 15 loci; 2 HTT pairs rejected |
| #56 held back | Mostly no | Needs full texts and sequences (see questions) | ClinVar only: FAME2_STARD7 (2 P), SCA31_BEAN1, MODY8_CEL |

## Proposal format (mirrors `tralala-locus-overlay/1`)

Each proposal has `fields[]` entries `{path, action, value, provenance}`, the same shape as overlay `fields`, so an entry can be
copied into `04-loci/overlays/<ID>.overlay.json`. `review[]` lists what a curator must decide before copying.
`evidence` holds the raw basis: the full shifted gnomAD histogram, rejected amplicons, and per-build primer hits.

- `length_model.kind = "categorical"` + `length_model.weights = {units: prob}`. This path already exists in
  `tools/build_pack.py::length_model()`, which turns it into `{"kind": "empirical", "pmf": ...}` on `segments/0`.
  `target_segment` names the segment the counts were shifted to. When it is not the only segment (`ingest: needs_builder`:
  CCD_RUNX2, DM1_DMPK, FRDA_FXN, HD_HTT, SCA1_ATXN1, SCA3_ATXN3, SCA37_DAB1), the builder (pack_classes / pack_segments /
  pack_codon) needs a way to take a pmf for a named segment. **Not verified:** whether codon-built single-segment packs
  (PHOX2B, ARX, HOXA13-III) pass `length_model()`; run `build_pack.py --check` after ingesting.
- `assays.amplicon = [{name, forward_primer, reverse_primer}]`. The keys follow the pack schema. The forward primer is the
  plus-strand left primer and the reverse primer is written minus-strand, which is what `library::find_amplicon` expects.
  Papers that name primers in gene orientation are swapped for minus-strand genes, and each such swap is noted in provenance.
  `pcr_bias` is not proposed; it comes from config. The builder reads this overlay path since 2026-11-13 (the MUC1
  primers in the hand-made pack were added by hand).
- `disease.clinvar = [{vcv, variation_id, title, classification, review_status}]`. This is a new key: overlay
  `disease.variant_catalog` already holds tralala's *synthetic benchmark genotypes*, and reusing that key would mix the two.
  The pack schema has no ClinVar field yet (decision Q5).

## #10 population length distributions

**Source.** `https://gnomad.broadinstitute.org/api`, query `short_tandem_repeat(id, dataset: gnomad_r3) { allele_size_distribution }`.
It covers 78 loci, about 16.3k genomes (32,652 autosomal alleles), from ExpansionHunter on 150 bp PCR-free short reads. Each
locus record carries `strchive_id`, but HOXA13_1/2/3 are all tagged HFG_HOXA13-III and ARX_1/2 are swapped, so the mapping
here goes by hg38 interval overlap. Citation: Rajan-Babu et al. (Weisburd third author), Nat Commun 2026, PMID:42686677 (checked in PubMed at ingest; the proposals say "Weisburd et al.", `tools/ingest.py` corrects it). Licence: gnomAD terms
(`broadinstitute/gnomad-browser browser/about/policies/terms.md` @ 86cc268): primary data under CC0, attribution
requested, no re-identification.

**Method** (`tools/pmf.py`):
1. Pool all ancestries, both sexes and all quality bins, for the reference repeat unit.
2. Shift counts by `offset = pack segment reference units - gnomAD reference units` (from the gnomAD interval length).
3. Truncate to the current placeholder band, which is the pack normal band in segment units.
4. Renormalise.

The full shifted histogram is kept in `evidence.length.counts_all`.

**Checks:** the modes match textbook common alleles, for example HTT 17, DMPK 5, C9orf72 2, ATXN2 22, ATXN1 30,
ATXN3 14/23 total (body 8/17), FXN 9 and AR 21.

**Rejected (8):**
- CANVAS_RFC1: motif classes.
- DBQD2_XYLT1: gnomAD covers only the internal tract.
- FAME1_SAMD12, FAME3_MARCHF6: no gnomAD allele falls in the segment band.
- FXS_FMR1: gnomAD counts total CGG, but the pack `body` is only the block before the first AGG. This needs AGG-class weights.
- SCA27B_FGF14: the normal band runs to 747 bp, beyond what short reads can size.
- EPM1_CSTB, HMNR7_VWA1: already empirical.

**Single-value normal band (12):** BPES_FOXL2, CHNG3_MIR7-2, EDM1-PSACH_COMP, HFG_HOXA13-I/II, HPE5_ZIC2, OPMD_PABPN1,
PRTS_ARX, SPD1_HOXD13, TOF_TBX1, VACTERLX_ZIC3, XLID_SOX3. The band-truncated pmf is `{ref: 1}`. gnomAD shows 0.1-8%
other lengths. HOXA13-I/II also show an impossible 52-80 unit mode, a short-read artefact.

**Needs adjudication** (see `review[]`):
- DMD_DMD: 30% of alleles lie below the pack normal band (16-33), with modes at 11-12. The STRchive band looks too narrow.
- Count offsets that need a second look: SCA_EP400 +8, OPMD_PABPN1 +4, CCD_RUNX2 +3, SCA3_ATXN3 -2, FRAXE_AFF2 -5,
  TCF4/PRDM12 +1, AR/ATXN1 -1.
- Upper bands above 150 bp (CBL, ABCD3, FAM193B, LRP12, ATXN10, DAB1, TCF4 ...): tails are short-read estimates.

**Better future sources** (not fetched; licences unchecked):
- Long-read population catalogues: HPRC/1000G ONT/PacBio, TRGT/LongTR calls, TRExplorer / the Weisburd AJHG 2026 catalogue
  (PMID:42025159).
- Per-ancestry gnomAD histograms; these are already in the API responses.
- STRchive `data/plots/gnomad.json`, which gives only the % in the pathogenic range, not histograms.

## #9 ClinVar

**Source.** NCBI `esearch` with `<GENE>[gene] AND "microsatellite"[Type of variation]`, then `esummary`. Records are kept when
their GRCh38 location overlaps the pack hg38 body ±50 bp (`tools/clinvar.py`). The GeneFoundry `clinvar_search_variants`
search worked this time, but a free-text "repeat" query falls back to OR-matching and returns irrelevant synonymous SNVs.
The E-utilities type filter is the reliable route.

**Result.** 816 records at 59 loci. Examples:
- DMPK: 196 records, 181 P/LP, per-length `CTG[n]` records.
- HTT: 33 records, including the classic VCV000000409.
- C9orf72: VCV000031151 and VCV001343330 (P), VCV000183033 (B).
- RFC1: VCV000986302 and VCV001333160 (P).
- STARD7: VCV000635132 `ATTTT[376]ATTTC[274]` (P).

There is nothing in the pack body for DMD (155 microsatellites, all exonic frameshifts elsewhere), AFF3, ZNF713, BCLAF3,
GIPC1, ABCD3, FAM193B, NUTM2B-AS1, DAB1, HOXA13-I/II, MIR7-2, MUC1 (the VNTR is not a ClinVar microsatellite), or most
held-back loci.

**Caveat.** Many records are length polymorphisms from a single lab, classified B/LB. Proposals keep all of them; filtering is
decision Q4.

## #12 PCR primers

**Method.** Candidate sequences were found by full-text search of Europe PMC open-access articles (`tools/primers.py` scans
every 16-60 nt DNA string), then located in the pack windows (`tools/pairs.py`). A pair is accepted only when each primer
has exactly one exact match per build on the expected strand, and the outer ends lie inside the pack `flank_bp`.

| Locus | Pair | hg38 product | Source (verified in) | Original |
|---|---|---|---|---|
| FXS_FMR1 | fu1991_c_f | 281 bp | PMID:34966298, 41386846, 40806547 | Fu 1991 (PMID:1760838) |
| FXS_FMR1 | psu_primer3 | 278 bp | PMID:40806547 | cited ref 25 there |
| CANVAS_RFC1 | cortese2019_flanking | 348 bp | PMID:32582864 | Cortese 2019 (PMID:30926972) |
| DM1_DMPK | emqn_copenhagen_pcr | 172 bp | EMQN DM guideline, PMID:22643181 Table 2 | Brook 1992 101/102 (PMID:1310900) |
| DM1_DMPK | emqn_nijmegen_lr_pcr | 288 bp | PMID:22643181 | |
| DM2_CNBP | emqn_nijmegen_lr_pcr | 217 bp | PMID:22643181 | |
| FTDALS1_C9orf72 | dejesus2011_flanking | 138 bp | PMID:37138766 | DeJesus-Hernandez 2011 (PMID:21944778) |
| FRDA_FXN | setII_517F_629R | 516 bp | PMID:39574782, 29529236 | Campuzano 1996 lineage. **No exact T2T match for 517F** |
| FRDA_FXN | setI_long | 1388 bp | PMID:39574782 | |
| SCA27B_FGF14 | fgf14_F1_R1 | 315 bp | PMID:39574782 | Pellerin et al. |
| SCA1/2/3/7/8/12/17, DRPLA | chen2015 | 130-308 bp | Chen et al. 2015, PMID:26112709 table | |

**Rejected:**
- HTT HD1/HD3 and Hu4/Hu5 (PMID:38383663). The reverse primers anneal over the CAG-CAA-CAG-CCG-CCA junction inside the pack
  body. They are real clinical primers, and their failure on LOI and CCG-variant alleles is a known sizing bias, but
  `find_amplicon` would error. An HTT pair flanking the CCG tract is still needed.
- SCA6 (PMID:26112709): the forward primer has no exact hg38 match.

**Still missing:** HTT (flanking pair), CEL, PLIN4, VWA1, MUC1 extras, and all polyalanine and FAME loci.

**Ingested (2026-11-13, 15 loci: the top 10, then the 5 further chen2015 loci).** `tools/build_pack.py` now reads overlay `assays.amplicon` (shared helper
`pack_draft.assays`, used by the STR and segmented builders) and writes pack `assays.amplicon` with provenance at
`/assays/amplicon`. The build stops unless, on every build, each primer has exactly one site in the body +- `flank_bp`
window (forward as written, reverse reverse-complemented) and the product holds the whole body. One pair per locus:

| Locus | Pair | Re-check |
|---|---|---|
| FXS_FMR1 | fu1991_c_f | both primers verbatim in PMID:34966298 and 41386846. PMID:40806547 prints primer c only (with a CCG-chimeric TP-PCR primer), so it was dropped from this pair's provenance |
| CANVAS_RFC1 | cortese2019_flanking | verbatim in PMID:32582864 |
| FTDALS1_C9orf72 | dejesus2011_flanking | verbatim in PMID:37138766 |
| DM1_DMPK | emqn_copenhagen_pcr | verbatim in PMID:22643181 (Brook 101/102) |
| DM2_CNBP | emqn_nijmegen_lr_pcr | verbatim in PMID:22643181 |
| SCA1_ATXN1, SCA2_ATXN2, SCA3_ATXN3, SCA7_ATXN7, SCA8_ATXN8OS, SCA12_PPP2R2B, SCA17_TBP, DRPLA_ATN1 | chen2015 | verbatim in PMID:26112709 table (first author Chen) |
| FRDA_FXN | setI_long | verbatim in PMID:39574782 |
| SCA27B_FGF14 | fgf14_F1_R1 | verbatim in PMID:39574782 |

Not ingested: FXS_FMR1 psu_primer3 (same CGG product as Fu c/f, so not a distinct assay); DM1_DMPK
emqn_nijmegen_lr_pcr (one lab's variant of the same product); FRDA_FXN setII_517F_629R (517F has no exact T2T match, Q8);
HTT HD1/HD3 and Hu4/Hu5 (rejected above); SCA6 (no exact hg38 match).

**Licence.** Oligo sequences are facts, cited by PMID. No article text is copied.

## #56 held-back loci

| Locus | Blocker | Obtainable from | Status |
|---|---|---|---|
| FAME2_STARD7 | linker sequence (#13) | Corbett 2019 Nat Commun (PMID:31664039, open access, not read). ClinVar VCV000635132 gives `ATTTT[376]ATTTC[274]` with no linker | full text |
| FAME4_YEATS2 | TTTTA block size, segment order | Yeetong 2019 Brain (PMID:31539032). gnomAD shows TGTTA as a common second repunit (24%) | full text |
| FAME6_TNRC6A, FAME7_RAPGEF2 | pathogenic block size | Ishiura 2018 Nat Genet (PMID:29507423, not open access) | full text |
| SCA31_BEAN1 | insertion layout (#13) | Sato 2009 AJHG (PMID:19878914) | full text |
| XDP_TAF1 | SVA sequence (#13) | Aneichyk 2018 Cell (PMID:29474918) / GenBank SVA accession | full text + accession |
| EPM_CSNK1E, OPDM_TBC1D7 | which tract expands (#14) | primary papers / preprint | full text. gnomAD CSNK1E histogram is available |
| NIID_NOTCH2NLC | hg19 paralog coordinate (#6) | UCSC fix patch / BLAT | gnomAD hg38 histogram available (GGC, 32,638 alleles) once the pack exists |
| CPEO_POLG, CPUM_TYMS, aFTLD-U_GOLGA8A | disease identity, no MONDO / inheritance | maintainer decision | 34 POLG ClinVar microsatellite records (1 P/LP), not resolving |
| MODY8_CEL, MRUPAV_PLIN4 | structure (#15/#16 closed, new kinds) | PMID:27802312 tables (CEL), PMID:32451610 (PLIN4) | full text |

## Prioritised plan

1. Ingest the 34 `ingest: now` pmfs whose `review[]` is empty or offset-free, after deciding Q1-Q3. Then
   `build_pack.py --check` and `make schemas`. This removes the issue #10 placeholder from about half the packs.
2. ~~Add a small builder path for `assays.amplicon` from overlays, and ingest the primer pairs (#12).~~ Done for 15 loci
   (see "#12 PCR primers").
3. Decide Q5 (ClinVar field) and ingest `disease.clinvar` (#9).
4. Builder support for segment-targeted pmfs (7 loci, including HTT and ATXN3). FMR1 AGG-class weights: done
   2026-11-13 from HPRC release 2 structures (`07-decisions/hprc/README.md`, "Applied").
5. Fetch the #56 full texts (Q6), then rebuild the held-back loci.
6. Later: replace short-read gnomAD with long-read population catalogues for loci above 150 bp (FGF14, DAB1, TCF4, CBL ...).

## Questions for the user

1. **Licence and attribution.** gnomAD is CC0 with attribution requested. Should pack `attribution` and `licence` carry
   "Includes data from gnomAD v3.1 (CC0)"? Do you accept that the "no re-identification" term is met by pooled counts?
2. **Rare bins.** `evidence.length.counts_all` holds pooled counts, including bins of 1-2 alleles in expanded ranges. They
   are public aggregate data, but do you want bins under 5 dropped from committed files?
3. **Band truncation.** Proposed pmfs are cut to the pack normal band, so the length model samples background alleles only
   (as the placeholder did). Do you prefer the full observed range below the pathogenic minimum? DMD needs this decision
   either way (30% of alleles fall below the band). Also: pooled global, or per-ancestry pmfs (the data is fetched)?
4. **ClinVar scope.** Keep all overlapping microsatellite records, only P/LP with at least 1 star, or only the canonical
   expansion record per locus?
5. **Schema.** Add a pack field for ClinVar IDs (for example `diseases[].clinvar`) and an overlay path for `assays.amplicon`?
   Both need a schema change and a `build_pack` change.
6. **Full texts I could not access or read** (please supply them, or allow fetching):
   - Fu 1991 PMID:1760838
   - Brook 1992 PMID:1310900
   - Campuzano 1996 PMID:8596916
   - Cortese 2019 PMID:30926972 (PMC6709527, not open access)
   - DeJesus-Hernandez 2011 PMID:21944778
   - Warner 1993 (HD1/HD3; PMID not resolved)
   - Corbett 2019 PMID:31664039
   - Yeetong 2019 PMID:31539032
   - Ishiura 2018 PMID:29507423
   - Sato 2009 PMID:19878914
   - Aneichyk 2018 PMID:29474918
   - CEL PMID:27802312
   - PLIN4 PMID:32451610
   - Rajan-Babu et al. Nat Commun 2026 PMID:42686677, for the methods and caveats on the gnomAD STR calls
7. **HTT amplicon.** Accept the real HD1/HD3 primers as a deliberately biased assay (that would need `find_amplicon` to
   tolerate a primer inside the body), or wait for a pair that flanks the CCG tract?
8. **FXN on T2T.** 517F has no exact match on CHM13. Use setI_long only, or allow a 1-mismatch primer?

## Reproduce

All network access is public and unauthenticated. Run from a scratch directory with
`R=/home/bernt-popp/development/tralala-sim`. Raw API responses are not committed; they are re-fetchable and about 3 MB.

```sh
# gnomAD: list, then one query per id; the API rate-limits, so sleep about 1 s and retry on "rate limit"
curl -s https://gnomad.broadinstitute.org/api -H 'Content-Type: application/json' \
  -d '{"query":"{ short_tandem_repeats(dataset: gnomad_r3) { id strchive_id reference_repeat_unit main_reference_region{reference_genome chrom start stop} } }"}' > gnomad/list.json
#   per id: short_tandem_repeat(id:"<ID>", dataset: gnomad_r3) { ... allele_size_distribution { ancestry_group sex repunit quality_description q_score distribution { repunit_count frequency } } }
python3 -I $R/.planning/research/07-decisions/tools/pmf.py $R gnomad > pmf.json
python3 -I $R/.planning/research/07-decisions/tools/clinvar.py $R clinvar         # writes clinvar/clinvar.json
python3 -I $R/.planning/research/07-decisions/tools/windows.py $R ucsc            # hg38 windows for primer search
python3 -I $R/.planning/research/07-decisions/tools/primers.py ucsc epmc/*.xml    # Europe PMC fullTextXML of the cited PMC ids
python3 -I $R/.planning/research/07-decisions/tools/pairs.py $R .                 # writes primer_pairs.json
python3 -I $R/.planning/research/07-decisions/tools/proposals.py $R $R/.planning/research/07-decisions/proposals
```
