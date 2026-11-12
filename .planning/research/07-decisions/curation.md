# Clinical-genetics curation: range conflicts (#8), paralog & tract boundaries (#6, #14), STRchive upstream audit (#7), ancestry priors (#17), and structural/insertion alleles (#13, #15, #16)

Research pass, 2026-11-12. Nothing in `packs/`, `04-loci/overlays/`, code, or upstream GitHub repositories was modified.
Only public reference assemblies (`hg19`, `hg38`, `hs1`/T2T-CHM13v2.0, GRCh37 fix patch `chr1_jh636052_fix`), public INSDC/GenBank accessions, and aggregated literature statistics are included; no individual-level patient genotypes or GPL-3.0 catalogue prose were copied (`AGENTS.md` rules 4, 5, 7).

## Summary

| Issue | Status | Scope | Recommended decision |
|---|---|---|---|
| **#6** `NIID_NOTCH2NLC` `hg19` | **COMPLETE** | `hg19` primary `chr1` vs `chr1_jh636052_fix` vs `hg38`/`t2t` | Primary `hg19` `chr1:145209323-145209354` is **inverted `NOTCH2NLA`** (`99.34%` identity to `hg38` `NOTCH2NLA`; `ATG→ATA` start loss), whereas true `NOTCH2NLC` sits exclusively on `chr1_jh636052_fix:6206215-6206255` (`1,040/1,040 = 100.00%` to `hg38`). Build `NIID_NOTCH2NLC` with **`--builds hg38,t2t` (omitting `hg19`)** and filter `class_stops()` in `tools/build_pack.py` to `builds` so `--builds hg19` still hard-errors. |
| **#14** `EPM_CSNK1E` & `OPDM_TBC1D7` | **COMPLETE** | Sub-tract architecture & expanding motif | **`EPM_CSNK1E`**: `93-bp` interval merges Tract 1 `(GCC)8` + `42-bp` spacer + Tract 2 `(GCC)9`; `tandem-genotypes` counts (`8` WT father, `48` control max, `745` proband, `980` unaffected sister) use Tract 1 baseline `8` (`PMID:40751262`), and `PMID:39107278` reports DEE down to `~367` triplets — keep stopped pending visual check of Fig 1B/Table S3 (`PMID:40751262`) & Fig 3C/Supp Data 2A (`PMID:39107278`), then model Tract 1 + uncounted spacer/Tract 2 with `reduced_penetrance ≥360`. **`OPDM_TBC1D7`**: `127-bp` interval is Adotto's `±25 bp` promoter-spanning window; narrow to exact 5' UTR `30-bp` `(CCGCTG)3(CCG)4` (`hg38` `chr6:13328503-13328533`) where **only `(CCG)` expands** and pathogenic alleles (`83–148` RU) lose `(CCGCTG)3` (`PMID:41959811`). |
| **#17** `FXS_FMR1`, `HD_HTT`, `CANVAS_RFC1` | **COMPLETE** | Ancestry-stratified interruption & allele-class priors | Interruption/motif priors depend **jointly on repeat-length band and ancestry** (e.g. `HTT` `CCG-LOI` is `44.1%` in South African HD vs `0%` in EUR HD; `FMR1` `0 AGG` rises from `1.1–4.2%` in normal to `27.9–47.1%` in premutation, while Asian founder `9A9A6A9` is `8.7%` of Han Chinese alleles; `RFC1` STRipy `AAAGG 400–1000` is a typo for `40–1000` in `PMID:30926972`, with benign `<500` vs pathogenic `≥600` in `PMID:37450567`). Keep `allele_classes[].weight = 0` in schema v1 where band × ancestry coupling holds, fix the 3 packs' class definitions (`9A9A6A9`, 4 `HTT` LOI/DOI classes + polymorphic `CCG`, split `RFC1` `AAAGG_exp`), and add `ancestry_weights` + `band_weights` in schema v2. |
| **#8** Batch A (`#1–#29` + 11 overrides) | **COMPLETE** | 40 loci (`ADTKD_MUC1`–`MODY8_CEL` + 11 overrides) | 22 **Confirm** (or minor note polish), 18 **Revise** — notably `CJD_PRNP` (`1–3 OPRI` `[5,7]` are `uncertain` `<2%` penetrance, `4-OPRI` `[8]` `reduced_penetrance`, `≥5-OPRI` `[9,null]` `pathogenic`, `[1,2]` `contraction_pathogenic`), `FTDALS1_C9orf72` (`25–60` `uncertain`, `≥61` `pathogenic` per `NBK268647` & `PMID:30979436`), `CCHS_PHOX2B` (`24–25` `reduced_penetrance`, `≥26` `pathogenic`), `FRDA_FXN` (`34–43` `premutation`, `44–65` `reduced_penetrance`, `≥66` `pathogenic`), `BPES_FOXL2`, `EIEE1_ARX`, `DM2_CNBP`, and `DM1_DMPK`. |
| **#8** Batch B (`#30–#57` + 4 overrides) | **INCOMPLETE** *(prose finished for all 32 loci; final subagent pass interrupted)* | 32 loci (`MRUPAV_PLIN4`–`XLID_SOX3` + 4 overrides) | All 32 loci were adjudicated in prose before timeout and are tabulated below: 15 **Confirm**, 17 **Revise** — notably `SCA6_CACNA1A` (`19` `intermediate`, `20` `reduced_penetrance`, `≥21` `pathogenic`), `SCA8_ATXN8OS` (`71–1300` `reduced_penetrance`, `≥1301` `uncertain`), `SCA10_ATXN10` (`33–279` `uncertain`, `280–799` `reduced_penetrance`), `SCA12_PPP2R2B` (`43–50` `reduced_penetrance`, removing `50–50` hole), `SCA27B_FGF14` (align `allele_classes` with `200–249` `uncertain`, `250–299` `reduced_penetrance`, `≥300` `pathogenic`), `SCA4_ZFHX3` (`11–31` normal, `≥44` pathogenic per `PMID:39095619`), `OPMD_PABPN1` (`11` `reduced_penetrance`), `OPDM1_LRP12` (`50–84` `reduced_penetrance` neurogenic), and `XLID_SOX3` (`9` Ala contraction per `PMID:21289259`, fixing `NBK535148`'s `8` Ala error). |
| **#7** `dashnowlab/STRchive` audit | **COMPLETE** | `v2.28.0` (`84a798a3`) + 515 upstream issues/PRs | De-duplicated against open upstream issues (`#340`, `#281`, `#512`, `#529`, `#341`, `#6`). Verified Cat 1–4 bugs including **urgent regression in open PR `#535`** (`reCAPTCHA` citation titles jumping from `20` to `36` + `139+` XML-italic-truncated PubMed titles + 6 wrong inline PMIDs). **1 comment draft (`#340`) + 4 new issue drafts** prepared below (not filed). |
| **#13, #15, #16** structural/insertion sequences | **INCOMPLETE** *(core GenBank/UCSC mappings recovered; supplement/DDBJ pass interrupted)* | `XDP_TAF1`, `SCA31_BEAN1`, `FAME1_SAMD12`, `MODY8_CEL`, `MRUPAV_PLIN4` | Public sequences verified in GenBank for **`XDP_TAF1`** (`AB191243.1:261508..264134`, exact 21-bp TSD mapped to `hg38` `chrX:71440493-71440514`, `12.5 kb` away from STRchive's locus!), **`SCA31_BEAN1`** (`NG_021403.2:g.68486_68487` = `hg38` `chr16:66490398_66490399`; `AB473733.1` pathogenic & `AB473734.1` benign insertions), and **`MODY8_CEL`** (`AF072711.1` + `hg38` `CELP` VNTR `chr9:133086972-133087233`, `520-bp` `CEL`–`CELP` NAHR block, and exact `NM_001807.6` CDS mapping `DEL1 = c.1686`, `DEL4 = c.1785`). Remaining gaps (`SAMD12` Config 2 accessions, gapless `BEAN1` LRS contig, `PLIN4` `29` vs `31` population frequencies, `CEL-HYB` primers/`HYB2` breakpoint) listed explicitly. |

---

## 1. Issue #6 — `NIID_NOTCH2NLC` `hg19` Paralog & Fix-Patch Verification (`COMPLETE`)

### 1.1 Sequence & Annotation Proof Across `hg38`, `t2t`, Primary `hg19`, and `chr1_jh636052_fix`

All five human `NOTCH2`-family paralogs share an identical 80-bp 5' anchor (`...ATGTGGATCTGCCCA`) and 3' anchor (`ACCGAGAAGAT...`) in gene (`5'→3'`) orientation, but carry paralog-diagnostic variants immediately downstream (Fiddes et al. 2018, `PMID:29856954`, `PMC5986104`). UCSC REST API sequence slices (`https://api.genome.ucsc.edu/getData/sequence`), UCSC `ncbiRefSeq`, Ensembl GRCh37, and UCSC `fixSeqLiftOverPsl` (`genome=hg19;track=fixSeqLiftOverPsl;chrom=chr1:143600000-150400000`) establish the exact mapping (0-based half-open):

| Build & Contig | Annotated Gene (`ncbiRefSeq`) | Strand | Repeat Interval (0-based) | Len | Repeat (`5'→3'` Gene Orientation) | Immediate 3' Flank (`+1..+31`, Gene `5'→3'`) | Global NW Identity vs `hg38` `NOTCH2NLC` (`±500 bp`) |
|---|---|---|---|---:|---|---|---|
| `hg38` `chr1` | **`NOTCH2NLC`** (`NM_001364013.2`) | `+` | `chr1:149390802-149390842` | 40 bp | `(GGC)9(GGA)2(GGC)2G` | `ACCGAGAAGATGCCCGCCCTGCGCCGCTCTG` (`ATG` + unique 2-bp `CC` del + `-413` 17-bp del) | Reference (`1,040/1,040 = 100.00%`) |
| `hg19` `chr1_jh636052_fix` | **`NOTCH2NLC`** (`NM_001364013.2`) | `+` | `chr1_jh636052_fix:6206215-6206255` | 40 bp | `(GGC)9(GGA)2(GGC)2G` | `ACCGAGAAGATGCCCGCCCTGCGCCGCTCTG` | **`1,040/1,040` (`100.00%`, 0 SNV, 0 gap)** |
| `t2t` (`hs1`) `chr1` | **`NOTCH2NLC`** | `+` | `chr1:148519695-148519738` | 43 bp | `(GGC)10(GGA)2(GGC)2G` | `ACCGAGAAGATGCCCGCCCTGCGCCGCTCTG` | `1,040/1,043` (`99.71%`; `500/500 = 100%` on both flanks, `+1 GGC`) |
| `hg38` `chr1` | `NOTCH2NLA` (`NM_001364006.2`) | `-` | `chr1:146228790-146228821` | 31 bp | `GGCGGCCGC(GGC)4(GGA)2GGCG` | `ACCGAGAAGATACCCGCCCTGCGCCCCGCTC` (`ATG→ATA` start loss, retains `CC`) | `1,004/1,059` (`94.81%`) |
| **`hg19` primary `chr1`** *(STRchive/STRipy/PanelApp)* | **`NOTCH2NLA`** (`NM_001364006.2`) | `+` | **`chr1:145209323-145209354`** | 31 bp | `(GGC)7(GGA)2GGCG` | **`ACCGAGAAGATACCCGCCCTGCGCCCCGCTC`** (**`ATA` = `NOTCH2NLA`**, retains `CC` & `-413` 17-bp block) | `986/1,079` (`91.38%` to `NLC`) vs **`150/151 = 99.34%` (`±60 bp`) to `hg38` `NOTCH2NLA`** |

- **Why primary `hg19` lacks `NOTCH2NLC`:** Primary GRCh37 `chr1` collapsed the 1q21.1 segmental duplication into a single inverted `NOTCH2NL` copy (`NOTCH2NLA`). On `HG1292_PATCH` (`chr1_jh636052_fix`, `7,283,150 bp`), `fixSeqLiftOverPsl` lifts `NOTCH2NLA` (`2,892,953-3,077,166` `-`) directly onto primary `hg19` `chr1:145,176,394-145,360,653` (`+`), whereas the `256.4-kb` `NOTCH2NLB` region (`5,350,461..5,606,823`) and `378.7-kb` `NOTCH2NLC` region (`6,000,014..6,378,762`) sit in **complete unaligned liftover gaps** on primary `chr1`. UCSC's automated BLAT `refGene` track stacked `NOTCH2NLC` mRNAs onto `chr1:145,209,112` only because true `NOTCH2NLC` was absent from primary `chr1`.
- **Primary literature confirmation:**
  - **Fiddes et al. 2018** (*Cell* 173:1356–1369, `PMID:29856954`, `PMC5986104`; companion Suzuki et al. 2018 `PMID:29856955`, `PMC6092419`): *"GRCh38-NOTCH2NLA has an ATG→ATA mutation in the NOTCH2 initiator methionine... Third, GRCh38-NOTCH2NLC contains a 2 bp deletion just downstream of the NOTCH2 start codon (`NOTCH2NL^Sh-2ntdel`)."*
  - **Tian et al. 2019** (*Am J Hum Genet* 105:166–176, `PMID:31178126`, `PMC6612530`; plus Ishiura et al. 2019 `PMID:31332380`, Sone et al. 2019 `PMID:31332381`, Deng et al. 2019 `PMID:31413119`): *"Repeat sequence `(GGC)9(GGA)2(GGC)2` (`chr1: 149390803–149390842` [hg38]) appears to be specific to NOTCH2NLC in the reference sequence (hg38)."*

### 1.2 Recommended Decision for `tralala`

**Build `NIID_NOTCH2NLC` with `--builds hg38,t2t` (omitting `hg19`).**
1. **Why `patches` on primary `hg19` `chr1:145209323-145209354` is invalid:** Per `docs/locus-pack.md` (lines 53–60) and `crates/tralala/src/run.rs` (lines 199–225), `patches` only substitute `[start0, end)` while `flank5`/`flank3` come from the user's `hg19` FASTA — silently simulating `NOTCH2NLA` flanks and truth coordinates (violating `AGENTS.md` Rule 7).
2. **Why `chr1_jh636052_fix:6206215-6206255` is unsuitable:** It triggers `BuildError("builds on different chromosomes ['chr1', 'chr1_jh636052_fix']")` in `tools/build_pack.py:462-464`, fails `resolve_chrom()` against GenBank `JH636052.1`/RefSeq `NW_003871055.1`, and is absent from standard no-alt GRCh37 clinical FASTAs (`hs37d5`, `human_g1k_v37`, `Homo_sapiens_assembly19`).
3. **Minimal builder support required (zero schema or Rust engine changes):** `schemas/locus-pack.schema.json` (`minProperties: 1` on `builds`) and `crates/tralala-core/src/pack/validate.rs` already allow `hg38,t2t`-only packs, and `tralala run --build hg19` cleanly hard-errors. Only `class_stops()` in `tools/build_pack.py:583-591` needs to iterate over the requested `builds` argument rather than all `d["reference_alleles"]` keys so `--builds hg38,t2t` succeeds while `--builds hg19,...` still raises `BuildError`.

---

## 2. Issue #14 — `EPM_CSNK1E` and `OPDM_TBC1D7` (`COMPLETE`)

### 2.1 `EPM_CSNK1E` — Composite RepeatMasker Window vs Expanding Sub-Tract

1. **Sequence & MANE Transcript Structure (`hg38` `chr22:38317282-38317375`, `93 bp`, `100%` identical in `hg19`/`hg38`/`t2t`):**
   - `CSNK1E` (`HGNC:2453`, `-` strand) MANE Select `NM_152221.3` (`ENST00000396832.6`) Exon 1 (5' UTR) spans `chr22:38317159-38317433` (in alternate isoform `NM_001894.5`, the locus lies in Intron 1).
   - UCSC `rmsk` assigns a single shared RepeatMasker `id: "2"` across three adjacent elements, explaining how `tandem-genotypes` produced the `93-bp` coordinate span:
     - **Tract 1 (`chr22:38317282-38317306`, `24 bp`, `+` strand `(GCC)8` / mRNA 3'-distal `(GGC)8`):** `GCCGCCGCCGCCGCCGCCGCCGCC`
     - **Non-repeat spacer (`chr22:38317306-38317348`, `42 bp`):** `GCGCTCCGCTCGGCCCCGGCCGGGCTCTGGCTCTGGGCTCTC`
     - **Tract 2 (`chr22:38317348-38317375`, `27 bp`, `+` strand `(GCC)9` / mRNA 5'-TSS-proximal `(GGC)9`):** `GCCGCCGCCGCCGCCGCCGCCGCCGCC`
2. **Open-Access Literature Evidence:**
   - **Akçimen et al. 2025** (*Mov Disord* 40:2469–2474, `PMID:40751262`, `PMC12661629`, OA XML): *"The tandem-genotype package determined the longest expanded allele as CGGn = 745 in the proband, CGGn = 131 in the unaffected mother, CGGn = 8 in the unaffected father, and CGGn = 980 in the unaffected sibling... The longest CSNK1E repeat expansions were identified in participants of South Asian (CGGn = 48) and European ancestries (CGGn = 47) [among 908 1KGP ONT controls; 98.7% < 20]."* Because `tandem-genotypes v1.9.1` reports copy-number change `Δn` relative to reference and the wild-type father is `CGGn = 8` (not `17`, `31`, or `9`), all counts add baseline **`8` = Tract 1 (`chr22:38317282-38317306`)**, matching Broad's `str-analysis` `FRA22A`/`CSNK1E` definition (`chr22:38317282-38317306`, sourced from Garg et al. 2020 `PMID:32937144`).
   - **LaFlamme et al. 2024** (*Nat Commun* 15:6864, `PMID:39107278`, `PMC11303402`, OA XML): Identified 3 DEE probands with `CSNK1E` hypermethylated `CGG` expansions of `~1,500–3,000 bp` (`~500–1,000` RU, Family 1), **`~1,100–3,200 bp` (`~367–1,067` RU, *de novo*, Family 2)**, and `~1,300–2,100 bp` (`~433–700` RU, Family 3; mildly affected mother `~270–3,500 bp`), refuting STRchive's single-proband `pathogenic_min = 745`.
3. **Recommendation:** **Keep `EPM_CSNK1E` in `pack_segments.STOPPED` pending visual/breakpoint check of non-XML supplements** (`PMID:40751262` Fig 1B & Table S3 Sniffles2 `POS`; `PMID:39107278` Fig 3C & Supp Data 2A; `PMID:32937144` Table 2/S4) to confirm 100% that Tract 1 (`38317282-38317306`) is the expanding sub-tract in all families. Then model `chr22:38317282-38317375` with variable `tract1` (`GCC`, counted) + uncounted `42-bp` `spacer` + uncounted `tract2` `(GCC)9`, and set `normal [4, 48], uncertain [49, 359], reduced_penetrance [360, null]`.

### 2.2 `OPDM_TBC1D7` — Adotto Window vs Pure `(CCG)n` Expansion in MANE Exon 1

1. **Sequence & MANE Exon 1 Boundary (`TBC1D7`, `HGNC:21066`, `-` strand, `NM_016495.6`):**
   - STRchive's `127-bp` `hg38` interval `chr6:13328476-13328603` is the **Adotto TRGT catalog window** (`±25 bp` slop around two TRF hits `23 bp` apart). MANE Exon 1 ends at TSS **`chr6:13328537`**, so `13328537-13328603` (`66 bp`, including the second TRF hit `CGCCGGGCGGG`) lies outside the transcript in the upstream promoter.
   - Inside MANE Exon 1 (`4 bp` downstream of TSS) sits the exact `30-bp` whole-unit repeat **`(CCGCTG)3(CCG)4`** (`100%` identical across builds; 0-based half-open):
     - **`hg38`:** `chr6:13328503-13328533` (`hg19`: `chr6:13328735-13328765`; `t2t`: `chr6:13201743-13201773`).
2. **Answers to Biological & Range Questions (Van de Vondel et al. 2026, *medRxiv* `2026.03.27.26349107`, `PMID:41959811`, `PMC13060415` + PanelApp Australia `TBC1D7_OPDM_CGG` curation):**
   - **Which motif expands?** **Only `(CCG)` expands, accompanied by loss of `(CCGCTG)` interruptions.** In `1,718` control alleles, `94.3%` retain `CCGCTG` (`(CCGCTG)3(CCG)n`), whereas all 5 sized OPDM patients carry **uninterrupted, unmethylated pure `(CCG)n`** (`5'-(CGG)n-3'` on `TBC1D7` mRNA).
   - **Why `83–148` (STRchive/PanelApp AU) vs `87–134` (abstract)?** The difference is not a `+4`/`+6` prefix-counting offset (`87-83 = +4` vs `148-134 = +14`): individual sized patient alleles across the 3 families (`n=5` tested) are **`83, 87, 113, 137, and 148` repeats** (`min=83, max=148`), plus **`184` hypermethylated repeats in an unaffected transmitting father** and `≤60` in general controls.
3. **Recommendation:** **Build `OPDM_TBC1D7` on the narrow `30-bp` 5' UTR interval** (`hg38` `chr6:13328503-13328533`, `unit_orientation: "reference"`, `strand: "-"`) using `motifs.segments` + `segment_classes`: default normal class has uncounted `prefix` `(CCGCTG)3` + counted `body` `(CCG)4..60`, while opt-in `pathogenic` (`weight: 0.0`) replaces `prefix` with `""` and `body` with pure `(CCG)83..148` (`normal [1, 60], uncertain [61, 82], pathogenic [83, null]`).

---

## 3. Issue #17 — Ancestry-Stratified Interruption & Allele-Class Priors (`COMPLETE`)

### 3.1 `FXS_FMR1` — `AGG` Counts, 5' Polarity Inversion, Maternal Instability, and `CTG` Interruptions

1. **Ancestry-Stratified `AGG` Counts & Canonical Substructures (Control Chromosomes):**

| Population / Ancestry | Cohort (`N` alleles) | `0 AGG` | `1 AGG` | `2 AGG` | `3 AGG` | `≥4 AGG` | Dominant Canonical Structures | Primary Citation |
|---|---|---:|---:|---:|---:|---:|---|---|
| **EUR / US Pan-Ethnic** | Pooled EUR (`N=565`) / US carrier screen (`N=5,623` normal) | **4.0–4.2%** | **29.0%** | **63.0%** | **3.0%** | **1.0%** | **`10A9A9` (`33.9%`)** > `9A9A9` (`17.4%`) > `10A9` (`6.2%`, hg38 ref) > `10A9A10` (`4.9%`); `10A...` = `52.5%` vs `9A...` = `32.6%` | Peprah 2010 (`PMID:20597902`, `PMC4149914`); Nolin 2019 (`PMID:31050164`, `PMC6619443`) |
| **Ashkenazi Jewish** | Israeli AJ (`N=326`) vs non-AJ (`N=298`) | `<2 AGG`: **9.0%** (AJ) | *(in 9.0%)* | `≥2 AGG`: **91.0%** | *(in 91.0%)* | — | Stabilized `≥2 AGG` enrichment (`P=0.0002` vs `80.5%` non-AJ) | Weiss 2014 (`PMID:24875300`); Manor 2019 (`PMID:31453660`, `PMC6785435`) |
| **AFR (West African — Ghana)** | Ghanaian males, Sanger (`N=110` / `123`) | **18.0%** | **16.0%** | **65.0%** | **0%** | **0%** | **`9A9A9` (`16.2%`)** > `10A9A9` (`12.2%`) > pure `(CGG)30` (`8.1%`) > `9A9A10` (`6.5%`) | Peprah 2010 (`PMID:20597902`, `PMC4149914`) |
| **AFR-Admixed (African American)** | Atlanta males (`N=213`) | **3.0%** | **25.0%** | **68.0%** | **4.0%** | **0%** | `9A9A9` / `10A9A9` | Crawford 2000c via `PMC4149914` |
| **EAS (Han Chinese — PacBio LRS)** | Normal `≤44` CGG (`N=459` / `470` total) | **1.09%** (`5/459`) | **13.29%** (`61/459`) | **74.51%** (`342/459`) | **10.68%** (`49/459`) | **0.44%** (`2/459`) | **Polarity inverted (`9A...` `68.0%` vs `10A...` `26.8%`):** **`9A9A9` (`43.6%`)** > `10A9A9` (`23.8%`) > **Asian founder `9A9A6A9` (`8.72%`, 36 RU)**; `10A9` only `0.43%` | Li 2026 (`PMID:42703076`, `PMC13547964` Table 2) |
| **SAS (Bangladeshi — Sanger)** | Healthy controls (`N=28`; `N=58` total) | **0%** | **14.3%** | **50.0%** | **32.1%** | **3.6%** | Enriched `3-AGG` (`23%` of SAS `>30` RU vs `56%` EAS, `7%` AFR/AMR, `5%` EUR in 1kGP/HPRC `PMC13538368`) | Uddin 2025 (`PMID:41523206`, `PMC12782994`); REDatlas 2026 (`PMID:42686677`, `PMC13538368`) |

2. **Length-Band Shift & Maternal Full-Mutation (`≥200 CGG`) Risk by `CGG Bin × AGG`:**
   - In US carrier screening (`PMC6619443`), `0 AGG` rises from **`4.2%` (Normal)** → **`7.4%` (Intermediate `45–54`)** → **`27.9%` (Premutation `55–200`; `47.1%` in Basque PM `PMC7381193`)**, while `9A...` jumps from `32.6%` → `75.6%` → `59.7%`.
   - Empirical maternal FM transmission rates (Nolin 2013 `PMID:23444167` `PMC4396070` `N=457`; Domniz 2018 + Nolin 2015 `PMID:30619448` `PMC6300753` Table 4 `N=1,471`; Yrigollen 2014 `PMID:25110527` `PMC4126815` `N=636`):
     - `45–54`: **`0%` FM** across all AGG counts (`0/196`; minor `≥1` RU instability `10–31%` at `0 AGG` vs `4%` at `≥2 AGG`).
     - `55–59`: `0 AGG` **`1.9%`** (`1/52`), `1 AGG` **`0%`** (`0/171`), `≥2 AGG` **`0%`** (`0/165`).
     - `60–64`: `0 AGG` **`5.4%`** (`4/74`), `1 AGG` **`0%`** (`0/121`), `≥2 AGG` **`0%`** (`0/105`).
     - `65–69`: `0 AGG` **`10.0%`** (`7/70`), `1 AGG` **`0%`** (`0/77`), `≥2 AGG` **`0%`** (`0/53`).
     - `70–74`: `0 AGG` **`51.9%`** (`28/54`), `1 AGG` **`7.6%`** (`6/79`), `≥2 AGG` **`0%`** (`0/33`).
     - `75–79`: `0 AGG` **`71.7%`** (`43/60`), `1 AGG` **`40.0%`** (`26/65`), `≥2 AGG` **`10.7%`** (`3/28`).
     - `80–84`: `0 AGG` **`88.2%`** (`45/51`), `1 AGG` **`65.2%`** (`43/66`), `≥2 AGG` **`20.7%`** (`6/29`).
     - `85–90`: `0 AGG` **`86.1%`** (`31/36`), `1 AGG` **`84.6%`** (`55/65`), `≥2 AGG` **`29.4%`** (`5/17`).
     - `90–99`: `~94–100%` (`0–1 AGG`) vs `~73–95%` (`≥2 AGG`); `≥100`: **`~100%` FM** regardless of AGGs.
3. **`CTG` Interruption Verification (`PMID:29868108`, `PMC5964127`):** Ardui et al. 2018 found **1/102 clinical alleles (`0.98%`)** — a 45-repeat intermediate `(CGG)7 CTG (CGG)1 AGG (CGG)9 AGG (CGG)25` — with a singleton `CTG` point-variant triplet (`<0.1%` population prior; do **not** assign positive default weight).

### 3.2 `HD_HTT` — Interruption Variants (`LOI`/`DOI`) & `CAG × CCG` Coupling Across Ancestries

Canonical exon 1 is `(CAG)_n - CAACAG - CCGCCA - (CCG)_7 - (CCT)_2` (`Q1-2-2-7-2`). Empirical distributions from Ciosi 2019 (`PMID:31607598`, `PMC6838430`), Dawson 2022 (`PMID:35935919`, `PMC9352962`), Ruiz de Sabando 2023 (`PMID:36130218`, `PMC9990985`), Findlay Black 2020/2026 (`PMID:32741964` `PMC7708297`; `PMC13400817`), Bao 2023 (`PMID:37231148`), and Morovvati 2008 (`PMID:18068007`):

| Cohort & Allele Group | Canonical `CCT2` (`CCG7` / `CCG10` / other) | Canonical `CCT3` | `CAG-DOI` `(CAACAG)2-CCGCCA` | `CCG-LOI` `CAACAG-(CCG)9` | `CAG-LOI` `(CAG)n-CCGCCA` | `CAG-CCG LOI` `(CAG)n-(CCG)9–12` |
|---|---|---|---|---|---|---|
| **EUR Non-HD `<36`** (`N=746`, `PMC6838430`) | **92.23%** (`64.6% CCG7`, `22.3% CCG10`, `3.5% CCG9`) | **0.40%** | **3.22%** (`CCG7-CCT3`) | **4.02%** (`CCG9-CCT2`) | **0.13%** | **0%** |
| **EUR HD `≥36`** (`N=746`, `PMC6838430` + `PMC7708297`) | **97.18%** (**`92.9% CCG7`**, `4.2% CCG10`) | **0.13%** | **1.74%** (`0–4 yr` later onset) | **0%** (`0.99%` Spain) | **0.54%** (`-5 to -7 yr` onset; `+2` pure CAG) | **0.40–1.02%** (**`32.2%` of RP `36–39` HD!** `-10 to -13 yr` onset) |
| **AFR Non-HD `<36`** (`N=384`, South Africa `PMC9352962`) | **61.20%** (`25.8% CCG7`, `18.5% CCG10`, `7.6% CCG9`) | **25.00%** (`24.0% CCG9-CCT3`) | **6.77%** (`5.7% CCT3`) | **7.03%** (`B2 CCG9`; `6.6–9.9%` across 1kGP AFR) | **0%** | **0%** |
| **AFR HD `≥36`** (`N=68`, South Africa `PMC9352962`) | **45.59%** (`14.7% CCG7`, **`29.4% CCG10` C5**) | **5.88%** (`CCG6-CCT3` C9) | **1.47%** | **`44.12%` (`30/68` B2 `CCG9`! `-7 to -10 yr` AoD)** | **0%** | **2.94%** (`2/68` B2 `CCG9`) |
| **EAS HD `≥36`** (`N=229` CN `PMID:37231148`; `n=15` JP `PMID:18068007`) | **~97.4%** (**`~73% CCG10` Haplogroup C** vs `~27% CCG7`) | — | — | *(elevated in EAS controls `PMC11564083`)* | **2.62% combined** (`6/229` CN patients; `1.83%` families) | *(in `2.62%`)* |

*(Note: `PMID:41512049` [Rajkumar 2026] was verified as a 32-sample Trinidadian ONT diagnostic validation paper, not a population prior study.)*

### 3.3 `CANVAS_RFC1` — Motif Priors & Exact Resolution of the `AAAGG` / `AAGGG` Conflicts

1. **Primary-Source Resolution of `AAAGG_exp` & `AAGGG_exp` Discrepancies:**
   - **STRipy `AAAGG 400–1,000` is a transcription typo:** Cortese et al. 2019 (`PMID:30926972`, `PMC6709527` p. 35) wrote verbatim: *"`(AAAGG)exp` accounted for 7.9% (48/608) of alleles, **ranging in size from 40 to 1,000 repeats** (mean 173 ± 232)."*
   - **STRchive `100–380` benign vs `≥600` pathogenic:** Dominik et al. 2023 (`PMID:37450567`, `PMC10689911`) showed compound-het CANVAS patients always had **`(AAAGG) ≥ 600` (`979 ± 257` RU, range `600–1,550`)** vs **`238 ± 142` RU (`≈100–380` = mean ± 1 SD!)** in unaffected compound-het controls (`P < 0.0001`), using `>500` as the laboratory flag cutoff.
   - **`AAGGG ≥ 250` confirmed:** Currò et al. 2024 (`PMID:38193360`, `PMC11068103`, `N=392` biallelic patients) sized `784` pathogenic `(AAGGG)exp` alleles at **median `1,042` RU (`IQR 844–1,306`, range `249–3,885`)**, matching Dominik 2023 (`≥250`) and GeneReviews `NBK564656`.
2. **Ancestry Motif Priors:**
   - **EUR Controls:** `(AAAAG)11` `50–85%`, `(AAAAG)exp` `6.8–32%`, benign `(AAAGG)exp` `1–7.9%`, `(AAGGG)exp` carrier `0.7–4.5%` (`~2.4%` in `N=8,107` GEL `PMC10689911`), `(AAGAG)exp` `1.5–2.2%`, `(AAAGGG)exp` `3.5–6%`, **`(ACAGG)exp` `0%`**.
   - **EAS / Asia-Pacific:** `(AAGGG)exp` AF `2.24%` (China); **`(ACAGG)exp` (`600–2,000` RU) is a major pathogenic motif** (`47%` [`7/15`] of Japanese RFC1 cases in Ando 2022 `PMC9404689`; `0%` EUR, `0.03%` AFR, `0.26%` SAS in gnomAD `PMID:33103729`).
   - **OCE (Māori / Polynesia):** Pathogenic founder **`(AAAGG)10–25(AAGGG)exp(AAAGG)4–6`** (`PMID:32851396`, `PMC10445415`).
   - **SAS (India, `PMID:37917284`, `PMC10689911`):** `0%` `ACAGG` and `0%` Māori in `N=1,029` IndiGen WGS; pathogenic `(AAGGC)900(AAGGG)940` and `(AAAGG)~700` documented.
   - **AFR (`PMC11564083`, `PMC13538368`):** Lowest `(AAGGG)exp` frequency across all 5 superpopulations.

### 3.4 Recommended `tralala` Decisions for Issue #17

1. **Schema v1 (immediate, zero engine changes):**
   - Keep `allele_classes[].weight = 0` on `FXS_FMR1` and `HD_HTT` (unconditional scalar weights violate band × ancestry non-independence).
   - **`FXS_FMR1`:** Widen `three_AGG` `body5` from `9..10` to **`6..10`** (or add `asian_three_AGG_9A9A6A9`) so the `8.7%` Han Chinese founder `9A9A6A9` is representable; keep `CTG` out of default sampling (`PMID:29868108`).
   - **`HD_HTT`:** Replace single `loss_of_interruption` with 4 explicit `weight: 0` classes — **`cag_loi`** (`CAGCAGCCGCCA`), **`cag_ccg_loi`** (`""`, `ccg = 9..12`), **`ccg_loi`** (`CAACAG`, `ccg = 9`), and **`cag_doi`** (`CAACAGCAACAGCCGCCA`) — and allow polymorphic `ccg` (`7`, `9`, `10`) instead of fixed `7`.
   - **`CANVAS_RFC1`:** Split `AAAGG_exp` into `AAAGG_exp_benign` (`30–500`, `benign`), `AAAGG_exp_borderline` (`501–599`, `uncertain`), and `AAAGG_exp_pathogenic` (`600–2000`, `pathogenic`), and add `weight: 0` `AGGGC_exp` (`1240–3200`, pure per `PMC10689911`).
2. **Schema v2 upgrade:** Add optional `ancestry_weights` (`EUR`, `AFR`, `EAS`, `SAS`, `AMR`) and `band_weights` on `allele_classes`.

---

## 4. Issue #8 — Range-Conflict Adjudication Across 57 Primary Loci (+ 15 Override Loci)

### 4.1 Priority Hierarchy & Verified NCBI Citation Corrections

Adjudication strictly follows: **(1) EMQN / ACMG / ATS / International Consortium guidelines & ClinGen** → **(2) Dedicated GeneReviews chapters** (excluding generic resource table `NBK535148`) → **(3) Population- & LRS-calibrated primary cohorts** → **(4) STRchive v2.28.0 / STRipy**.
`ranges.bands` in `tralala` classifies truth haplotypes (`normal`, `intermediate` [mutable normal, non-disease], `premutation`, `reduced_penetrance`, `uncertain`, `pathogenic`, `risk`, `contraction_pathogenic`).

> [!IMPORTANT]
> **Verified NCBI Identifier Corrections (vs informal notes/prompts):** EMQN DM1/DM2 Kamsteeg 2012 = `PMID:22643181` (`PMC3499739`); EMQN SCAs Sequeiros 2010 = `PMID:20179742` (`PMC2987475`) & `PMID:20179748`; EMQN *FMR1* Biancalana 2015 = `PMID:25227148` (`PMC4666582`); ACMG *FMR1* Spector 2021 = `PMID:33795824`; EMQN *HTT* Losekoot 2013 = `PMID:22990145` (`PMC3641377`); ACMG *HTT* Bean 2014/2021 = `PMID:25356969` / `PMID:32684629`; ACMG *DMPK* Seifert 2024 = `PMID:38836869` (`PMC11298302`); ATS *PHOX2B* Weese-Mayer 2010 = `PMID:20208042` & Trang 2020 = `PMID:32958024` (`PMC7503443`); *SCA12* GeneReviews = `NBK1202`; *SCA4* Wallenius/Figueroa/Paucar/Dalski 2024 = `PMID:38035881` / `38684900` / `38973251` / `39095619`; *SCA51* Tan 2023 = `PMID:37148549`; *OPDM5* Cortese 2024 = `PMID:39068203`; *PLIN4* Ruggieri 2020 = `PMID:32451610`.

### 4.2 Batch A (Loci 1–29 of 57 + 11 `length_model` Override Loci = 40 Loci) — `COMPLETE`

Key verbatim primary/guideline evidence driving high-impact Batch A revisions:
- **`CJD_PRNP`** — Minikel et al. 2016 (`PMID:26791950`, `PMC4774245`) & Brennecke et al. 2021 (`PMID:34578375`, `PMC8473248`): *"The penetrance of 2-OPRI was estimated at 0.13%... to 0.34%, with upper 95% confidence bounds well below 2%."* Current `pack.json` (`pathogenic [5, null]`) falsely classifies benign/low-risk `1–3 OPRI` (`5–7` octarepeats) as Mendelian `pathogenic` and omits pathogenic `2-OPRD` (`2` octarepeats, `PMID:11468331`). *(Also check `crates/tralala-core/src/emit.rs` `repcn` on `r4` (`kind: "fixed"`) in `counted_segments` so `repcn` is not off by 1.)*
- **`FTDALS1_C9orf72`** — GeneReviews `NBK268647` (`≤24` normal, `25–60` uncertain, `>60` pathogenic) & Kaivola et al. 2019 (`PMID:30979436`): `12/3,142 (0.38%)` aged Finnish controls carry `30–45` repeats without ALS/FTD (`>30` in Renton 2011 `PMID:21944779` was a technical RP-PCR capillary limit).
- **`CCHS_PHOX2B`** — European CCHS Guideline Trang et al. 2020 (`PMID:32958024`, `PMC7503443`) & ATS Policy (`PMID:20208042`): *"Incomplete penetrance or very mild manifestations have been demonstrated for the 20/24 or 20/25 genotypes, whereas genotypes 20/26 to 20/33 show complete penetrance."*
- **`DM1_DMPK`** — ACMG 2024 Revision Seifert et al. (`PMID:38836869`, `PMC11298302`) & MDF Consensus (`PMID:30588381`): `"Normal: 5 to 34... Variable [premutation]: 35 to 49... Fully-variable [pathogenic]: 50 or more"` (backed by CDC GeT-RM 50-CTG reference material; EMQN 2012's `5–35 / 36–50 / ≥51` is a 1-unit `>` vs `≥` convention shift).

#### Primary Range-Conflict Table — Batch A (Loci 1–29)

| Locus | Counting convention | Disagreeing sources | Current pack / overlay | Recommended bounds | Action & Rationale |
|---|---|---|---|---|---|
| `ADTKD_MUC1` | 60-bp coding VNTR (`T2T=45`) | STRchive: no length cutoff (`20–130`); Wenzel 2018: `21–82` PCR | `pack`: no `ranges.bands`; `variant_rules`: `net_len_mod3 == 1` | **No length bands** (`20–130+` normal); Pathogenic: **`net_len_mod3 == 1`** (`27dupC`) | **Confirm**. Frameshift neoprotein causes ADTKD (`NBK153723`; `PMID:23396133`; `PMID:30049680`). |
| `ALS_NIPA1` | Pure `(GCG)n` sub-tract (`hg38=8`) | STRchive/STRipy: `≥11` (broader span); Blauw 2012: `≥9` risk; Van Vugt 2025: null (`P=1.00`) | `pack`: `disputed`; `normal [6,10], uncertain [11,null]` | Normal: **`6–8`**; Uncertain: **`≥9`**; Pathogenic: **None** | **Revise** cutoff to `8/9` on pure `GCG` (or keep no `pathogenic`); `≥9 GCG` = `4.6%` ALS vs `4.6%` controls (`PMID:41426430`, `PMC12718940`). |
| `BPES_FOXL2` | Total Ala codons (`WT=14`) | STRchive: `≥15`; STRipy: `≥19`; Nallathambi 2007: `19` is AR; `NBK1441`: `24–29` AD | `pack`: `normal [14,14], pathogenic [15,null]` | Uncertain: **`7–13`**, Normal: **`14`**, Uncertain: **`15–18`**, Reduced pen.: **`19–23`**, Pathogenic: **`≥24`** | **Revise**. Het `19` Ala carriers are unaffected in AR BPES (`PMID:17089161`); monoallelic AD BPES is `24–29` (`NBK1441`; `PMID:12529855`). |
| `CANVAS_RFC1` | Motif-gated pentamer/hexamer (`hg38=11`) | `NBK564656` / Currò 2024 / Dominik 2023: `AAGGG ≥250`, `AAAGG ≥600`; STRchive/STRipy: `AAGGG ≥400` | `pack`: `allele_classes`: `AAGGG 250–2000` (`pathogenic`), `AAAGG 30–1000` (`uncertain`) | Benign: `AAAAG/AAGAG/AAAGGG` & **`AAAGG 15–500`**; Uncertain: **`AAAGG 501–599`**; Pathogenic (`biallelic`): **`AAGGG ≥250`**, **`AAAGG ≥600`**, `ACAGG`, Māori, `AGGGC` | **Confirm `AAGGG ≥250`; Revise `AAAGG_exp`** (`PMID:38193360`, `PMC11068103`; `PMID:37450567`, `PMC10689911`; `NBK564656`). |
| `CCHS_PHOX2B` | Total Ala codons (`WT=20`) | ATS 2010 / Trang 2020 / `NBK1427`: `24–25` incomplete pen., `26–33` full pen.; STRchive `≥26` vs STRipy `≥24` | `pack`: `normal [7,20], intermediate [21,23], pathogenic [24,null]` | Normal: **`7–20`**; Uncertain: **`21–23`**; Reduced pen.: **`24–25`**; Pathogenic: **`≥26`** (`26–33`) | **Revise**. Guidelines (`PMID:20208042`, `PMID:32958024`, `NBK1427`) separate incomplete-penetrance `24–25` from full-penetrance `≥26`; `21–23` are stable VUS. |
| `CJD_PRNP` | 24-bp octarepeats `R2..R4` excl. `R1` (`hg38=4`, `t2t=3`) | STRchive: `≥5`; STRipy: `≥10` elements (`=9` OR); Minikel 2016 / Brennecke 2021 / `NBK1229`: `1–3 OPRI` `<2%` pen., `4-OPRI` reduced pen., `≥5-OPRI` full pen. | `pack`: `normal [3,4], pathogenic [5,null]` | Contraction path.: **`1–2`** (`≥2-OPRD`); Normal: **`3–4`**; Uncertain: **`5–7`** (`1–3 OPRI`); Reduced pen.: **`8`** (`4-OPRI`); Pathogenic: **`≥9`** (`≥5-OPRI`) | **Revise (Critical)**. `1–3 OPRI` have `<0.4–2%` lifetime risk (`PMID:26791950`, `PMID:34578375`); `2-OPRD` is pathogenic (`PMID:11468331`); `4-OPRI` is reduced penetrance (`NBK1229`). |
| `DBQD2_XYLT1` | Polymorphic downstream `body` (`patched hg38 & t2t=16`) | LaCroix 2019 / STRipy: `9–20` normal, `≥110` meth. path.; STRchive: `≤71` / `≥72` (gnomAD EH) | `pack`: `normal [9,20], uncertain [21,109], pathogenic [110,null]` | Normal: **`9–20`**; Uncertain: **`21–109`**; Pathogenic (`biallelic`): **`≥110`** | **Confirm**. Matches LaCroix et al. 2019 (`PMID:30554721`) methylated patient range (`110–850+`). |
| `DM2_CNBP` | `CCTG` (`CAGG`) units incl. interruptions (`hg38=20`) | EMQN 2012 (`PMID:22643181`) & `NBK1466`: `≤26` normal, `27–74` uncertain, `≥75` pathogenic | `pack`: 5 bands (`premutation [30,54]` inside `27–74`) | Normal: **`1–26`** (or `11–26`); Uncertain: **`27–74`**; Pathogenic: **`≥75`** | **Revise**. Collapse `[27,74]` into single `uncertain` gray zone per EMQN 2012 (`PMC3499739`) & `NBK1466` (pack models interrupted `cctg`). |
| `DMD_DMD` | Intron 62 `TTC` (`hg38=16`, `t2t=22`) | Kekou 2016 / STRipy: `≥59`; Hiatt 2025 (`PMID:40140942`): `4.7%` of gnomAD males `≥59` (refuted) | `pack`: `refuted`; `normal [16,33], uncertain [34,58], uncertain [59,null]` | Normal: **`5–33`**; Uncertain: **`≥34`**; Pathogenic: **None** (`refuted`) | **Revise** (cleanup). Merge duplicate `uncertain` bands and lower `normal.min` to `5` (`PMID:40140942`, `PMC11960903`). |
| `DRPLA_ATN1` | Total polyQ incl. 5' `CAGCAACAGCA` (`hg38=19`) | EMQN 2010 (`PMID:20179742`) / `NBK1491` / STRchive: `6–35 / 36–47 / ≥48`; STRipy: pure tail (`-4`) | `pack`: `normal [6,35], reduced_penetrance [36,47], pathogenic [48,null]` | Normal: **`6–35`**; Reduced pen.: **`36–47`**; Pathogenic: **`≥48`** | **Confirm**. Exact match to EMQN 2010 (`PMID:20179742`) and `NBK1491`. |
| `EDM1-PSACH_COMP` | Pure `GTC` (`GAC` Asp, `WT=5`) | `NBK1487`/`NBK1123` & Delot 1999: `≤4` PSACH, `5` WT, `6` MED, `≥7` PSACH; STRchive `≥6` vs STRipy `≥7` | `pack`: `contraction_pathogenic [2,4], normal [5,5], pathogenic [6,6] & [7,null]` | Contraction path.: **`1–4`**; Normal: **`5`**; Pathogenic: **`6`** (MED) & **`≥7`** (PSACH) | **Confirm**. Bidirectional phenotype-specific bands reconcile all sources (`PMID:9887340`, `NBK1487`, `NBK1123`). |
| `EIEE1_ARX` | Exon 2 `pA1` Ala codons (`WT=16`) | STRchive: `≥17`; STRipy: `≥18`/`≥23`; Marques 2015 (`PMC4444162`): `17, 19, 20` = VUS, `23` = DEE1 | `pack`: `normal [10,16], pathogenic [17,null]` | Normal: **`10–16`**; Uncertain: **`17–22`** (`18` in XLMR); Pathogenic: **`≥23`** (DEE1) | **Revise**. Gecz/Shoubridge lab (`PMID:26029707`, `PMC4444162`) classifies `17, 19, 20` Ala as VUS; `23` Ala is classic DEE1 (`PMID:11889467`). |
| `EPM1_CSTB` | 12-bp dodecamer (`hg38=3`) | `NBK1142` / Lalioti 1997: `2–3` normal, `12–17` premutation, `≥30` pathogenic | `pack`: `normal [2,3], uncertain [4,29], pathogenic [30,null]` | Normal: **`2–3`**; Uncertain: **`4–11`**; Premutation: **`12–17`**; Uncertain: **`18–29`**; Pathogenic (`biallelic`): **`≥30`** | **Revise**. Distinguish established `12–17` `premutation` tier (`NBK1142`; `PMID:9126745`). |
| `EPM_CSNK1E` | 5' UTR Tract 1 `GCC`/`CGG` (`ref=8`) | Akçimen 2025: `745` proband, `980` unaff. sister; LaFlamme 2024: `~367–1067` DEE; UKB `~1/4000` | `pack`: stopped; `overlay`: `745–980` | Normal: **`4–48`**; Uncertain: **`49–359`**; Reduced pen.: **`≥360`** | **Revise / Define** (see Section 2.1; `PMID:40751262`, `PMID:39107278`, `PMID:39313615`). |
| `FAME1_SAMD12` | Motif-gated `TTTCA` (`TGAAA`) on `TTTTA` | STRchive: `≥105` total; Maroilley 2023 (`PMID:36740228`): **`≥10 TTTCA`** (`3+7`) | `pack`: motif-gated `allele_classes` (`TGAAA` `26–686`) | **Motif-gated**: Benign: ref & pure `(TTTTA)exp`; Pathogenic: **`TTTCA ≥10`** | **Confirm** motif-gating; **Revise** `TGAAA` min to `10` (`PMID:36740228`) + add benign `(TAAAA)exp` class. |
| `FAME3_MARCHF6` | Motif-gated `TTTCA` (`TTCAT`) on `TTTTA` | STRchive: `≥650` total; Kühnel 2025 (`PMID:40200849`): **`5–11 TTTCA`** (`393` total) | `pack`: motif-gated (`5–11 TTCAT` small-ins class) | **Motif-gated**: Benign: ref & pure `(TTTTA)exp`; Pathogenic: **`TTTCA ≥5`** | **Confirm** motif-gating & `5–11` class (`PMID:40200849`); add canonical large `TTTCA` (`PMID:31664039`) + benign `(TTTAT)exp`. |
| `FECD3_TCF4` | Intron 3 `GCA` (`CTG18.1`, `hg38=25`) | Wieben 2012 / Zarouchlioti 2018 / STRipy: **`≥50`** (`3–4%` controls); STRchive: `≥51` | `pack`: `normal [10,39], intermediate [40,50], pathogenic [51,null]` | Normal: **`10–39`**; Uncertain/Risk: **`40–49`**; Reduced pen. (or Risk): **`≥50`** | **Revise**. Primary cutoff is `≥50` (`PMID:23185296`, `PMID:29526280`), with incomplete penetrance (`3–4.2%` aged controls). |
| `FRA12A_DIP2B` | 5' UTR `CGG` (`hg38=7`) | Winnepenninckx 2007: `6–23` normal, `>270` meth.; Jadhav 2024: `~1/1000` UKB, mild traits | `pack`: `disputed`; 5-band zig-zag (`uncertain`/`intermediate`/`uncertain`) | Normal: **`6–44`** (or `6–23`); Uncertain: **`45–270`**; Reduced pen./Uncertain: **`≥271`** | **Revise**. Replace broken 5-band zig-zag (`PMID:17236128`, `PMID:39313615`). |
| `FRA2A_AFF3` | Promoter `CCG` (`hg38=8`, `t2t=17`) | Metsu 2014: `3–20` / `≥300`; Jadhav 2024 (`PMID:39313615`): `99% ≤38`, HiFi affected `157` & `822`, unaff. father `424` | `pack`: `normal [3,20], uncertain [21,299], pathogenic [300,null]` | Normal: **`3–38`**; Uncertain: **`39–156`**; Reduced pen.: **`≥157`** | **Revise**. Calibrate to `>250k` genomes + HiFi trios in Jadhav et al. 2024 (`PMID:39313615`). |
| `FRAXE_AFF2` | 5' UTR `CCG` pure core (`hg38=15`) | Knight 1993 / Mulley 1995 / STRchive: `4–39 / 40–200 / ≥201`; STRipy: `≤25 / ≥200` | `pack`: `normal [4,39], premutation [40,200], pathogenic [201,null]` | Normal: **`4–39`**; Premutation: **`40–200`**; Pathogenic: **`≥201`** | **Confirm** (`PMID:8334699`, `PMID:7783162`, `PMID:23914978`). |
| `FRDA_FXN` | Intron 1 `GAA` (`hg38=6`, `t2t=9`) | `NBK1281` / Corben 2022 / STRipy: `5–33` normal, `34–43` premut., `44–65` borderline, `≥66` full path.; STRchive: `≥56` | `pack`: `normal [5,33], intermediate [34,55], pathogenic [56,null]` | Normal: **`5–33`**; Premutation: **`34–43`**; Reduced pen.: **`44–65`**; Pathogenic (`biallelic`): **`≥66`** | **Revise**. Matches `NBK1281` & Corben 2022 (`PMID:36371255`, `PMC9652828`) 4-tier classification. |
| `FTDALS1_C9orf72` | Intron 1 `GGCCCC` (`hg38=3`, `t2t=8`) | `NBK268647`: `≤24 / 25–60 / ≥61`; Kaivola 2019: `0.38%` healthy Finns `30–45`; STRchive/STRipy: `≥31` | `pack`: `normal [2,23], intermediate [24,30], pathogenic [31,null]` | Normal: **`2–24`**; Uncertain: **`25–60`**; Pathogenic: **`≥61`** | **Revise (Critical)**. `30` was an RP-PCR technical limit (`PMID:21944779`); `NBK268647` & `PMID:30979436` establish `25–60` uncertain, `≥61` pathogenic. |
| `FXS_FMR1` | Total `CGG+AGG` (`hg38=20`, `t2t=30`) | EMQN 2015 / ACMG 2021 / `NBK1384`: `5–44 / 45–54 / 55–200 / ≥201`; STRipy: `≤40`/`45` | `pack`: `normal [5,44], intermediate [45,54], premutation [55,200], pathogenic [201,null]` | Normal: **`5–44`**; Intermediate: **`45–54`**; Premutation: **`55–200`**; Pathogenic: **`≥201`** | **Confirm**. 100% guideline consensus (`PMID:25227148`, `PMID:33795824`, `NBK1384`). |
| `GDPAG_GLS` | 5' UTR `GCA` (`hg38=16`, `t2t=14`) | van Kuilenburg 2019 (`PMC8819703`): `≤38` controls, blood `680–1500` (**fibroblasts `400–1100`**); STRipy: `≤26` | `pack`: `normal [5,38], uncertain [39,679], pathogenic [680,null]` | Normal: **`5–38`**; Uncertain: **`39–399`** (or `39–679`); Pathogenic (`biallelic`): **`≥400`** (or `≥680` blood) | **Confirm** `5–38` & blood `≥680` (optionally `≥400` for fibroblast mosaicism in `PMID:30970188`). |
| `HD_HTT` | Pure `CAG` excl. `CAACAG` (`hg38=19`, `t2t=28`) | EMQN 2013 / ACMG 2014,2021 / `NBK1305`: `≤26 / 27–35 / 36–39 / ≥40` | `pack`: `normal [0,26], intermediate [27,35], reduced_penetrance [36,39], pathogenic [40,null]` | Normal: **`6–26`** (or `0–26`); Intermediate: **`27–35`**; Reduced pen.: **`36–39`**; Pathogenic: **`≥40`** | **Confirm** (`PMID:22990145`, `PMID:25356969`, `PMID:32684629`, `NBK1305`). |
| `HFG_HOXA13-III` | Tract III Ala (`hg38=18`, `t2t=12` benign) | `NBK1423` / Goodman 2000 / STRipy: **`≥24`** (`24–30`); STRchive: `≥22` | `pack`: `normal [8,18], uncertain [19,21], pathogenic [22,null]` | Normal: **`8–18`**; Uncertain: **`19–23`**; Pathogenic: **`≥24`** | **Revise** floor `22→24`. Tract III cases start at `+6 Ala = 24` (`NBK1423`; `PMID:10839976`). |
| `HMNR7_VWA1` | 10-bp coding repeat (`WT=2`) | Pagnamenta/Deschauer 2021: `1` & `3` frameshift LoF; STRipy: `≥3` (misses `1`) | `pack`: `contraction_pathogenic [1,1], normal [2,2], pathogenic [3,3]` | Contraction path.: **`1`**; Normal: **`2`**; Pathogenic (`biallelic`): **`3`** (`n ≢ 2 mod 3`) | **Confirm** (`PMID:33559681`, `PMC8263055`; `PMID:33459760`). |
| `JBS_CBL` | 5' UTR `CGG` (`hg38=11`) | Jones 2000 / Mattina 2009: `80–100` premut., `>100` `FRA11B` maternal del11q risk (`~1/6000` healthy UKB) | `pack`: `normal [5,79], intermediate [80,100], pathogenic [101,null]` | Normal: **`5–50`**; Uncertain: **`51–79`**; Premutation: **`80–100`**; Risk: **`≥101`** | **Revise** labels. `(CGG)>100` carriers lack JBS unless secondary 11q deletion occurs (`PMID:10767345`, `PMC2670819`, `PMID:39313615`). |
| `MODY8_CEL` | 33-bp exon 11 VNTR (`hg38=17`, `t2t=16`) | Fjeld 2016 / El Jellas 2022: `3–23` copies benign; proximal 1-bp deletions cause MODY8 | `pack`: held back; `overlay`: frameshift-driven | **No length bands** (`3–23` normal); Pathogenic: **1-bp deletion in VNTR units 1–5** | **Confirm** frameshift-gated design (`PMID:27802312`, `PMID:34850019`). |

#### Additional `length_model` Override Loci — Batch A (11 Loci)

| Locus | Counting convention | Disagreeing sources | Current pack / overlay | Recommended bounds | Action & Rationale |
|---|---|---|---|---|---|
| `CCD_RUNX2` | Exon 3 `polyA` (`WT=17`) | Shibata 2016: `18` control, `20` 1 case, `≥27` classic; **Musilova 2025 (`PMID:40585427`)**: `20, 21, 23` **no CCD** | `pack`: `normal [4,17], uncertain [18,19], pathogenic [20,null]` | Normal: **`4–18`**; Uncertain: **`19`**; Reduced pen.: **`20–26`**; Pathogenic: **`≥27`** | **Revise**. `18` is in controls (`PMID:26220009`) and `20–23` occur in unaffected individuals (`PMID:40585427`; `NBK1513`). |
| `DM1_DMPK` | 3' UTR `CTG` (`CAG` ref; `hg38=20`, `t2t=5`) | ACMG 2024 (`PMC11298302`) / MDF 2018 / `NBK1165`: `5–34 / 35–49 / ≥50`; EMQN 2012: `5–35 / 36–50 / ≥51` | `pack`: `normal [5,34], intermediate [35,49], pathogenic [50,null]` | Normal: **`5–34`**; Premutation: **`35–49`**; Pathogenic: **`≥50`** | **Revise label** `[35,49]` `intermediate` → **`premutation`**; confirm `50` cutoff (`PMID:38836869`, `PMID:30588381`). |
| `FAME2_STARD7` | Motif-gated `AAATG` on `AAAAT` | Corbett 2019 (`PMID:31664034`): `AAATG` insertion pathogenic; pure `AAAAT` benign | `overlay`: motif-gated `AAATG` | **Motif-gated `allele_classes`** (no length bands) | **Confirm** (`PMID:31664034`, `PMC6820779`). |
| `FAME4_YEATS2` | Motif-gated `TTTCA` on `TTTTA` | Yeetong 2019 (`PMID:31539032`): `(TTTTA)exp(TTTCA)exp` pathogenic | `overlay`: motif-gated `TTTCA` | **Motif-gated `allele_classes`** (no length bands) | **Confirm** (`PMID:31539032`). |
| `FAME6_TNRC6A` | Motif-gated `TTTCA` on `TTTTA` (`hg38=18`, `t2t=12`) | Ishiura 2018 (`PMID:29507423`): `(TTTTA)exp(TTTCA)exp` pathogenic | `overlay`: motif-gated `TTTCA` | **Motif-gated `allele_classes`** (no length bands) | **Confirm** (`PMID:29507423`). |
| `FAME7_RAPGEF2` | Motif-gated `TTTCA` on `TTTTA` | Ishiura 2018 (`PMID:29507423`): `(TTTTA)exp(TTTCA)exp` pathogenic | `overlay`: motif-gated `TTTCA` | **Motif-gated `allele_classes`** (no length bands) | **Confirm** (`PMID:29507423`). |
| `FAME8_RAI1` | Motif-gated `TTTCA` on `TTTTA` (`hg38=21`) | Yeetong 2024 (`PMC10663083`): `278–773 TTTTA + 9–334 TTTCA` | `pack`: motif-gated (`9–334 TTTCA`) | **Motif-gated `allele_classes`** (`TTTCA ≥9` pathogenic; add benign `(TTTTA)exp`) | **Confirm** (`PMID:37994247`, `PMC10663083`). |
| `HDL2_JPH3` | Alt exon 2A `CTG` (`hg38=14`, `t2t=16`) | `NBK1529` / Holmes 2001: `6–28` normal, `29–39` uncertain, `≥40` pathogenic | `pack`: `normal [6,28], uncertain [29,39], pathogenic [40,null]` | Normal: **`6–28`**; Uncertain: **`29–39`**; Pathogenic: **`≥40`** | **Confirm** (`NBK1529`; `PMID:11694876`). |
| `HFG_HOXA13-I` | Tract I Ala (`WT=14`) | `NBK1423` / Goodman 2000: `22–26` pathogenic | `pack`: `normal [14,14], uncertain [15,21], pathogenic [22,null]` | Normal: **`14`**; Uncertain: **`15–21`**; Pathogenic: **`≥22`** | **Confirm** (`NBK1423`; `PMID:10839976`). |
| `HFG_HOXA13-II` | Tract II Ala (`WT=12`) | `NBK1423` / Utsch 2002: `18` (`+6 Ala`) pathogenic | `pack`: `normal [12,12], uncertain [13,17], pathogenic [18,null]` | Normal: **`12`**; Uncertain: **`13–17`**; Pathogenic: **`≥18`** | **Confirm** (`PMID:12073020`; `NBK1423`). |
| `HPE5_ZIC2` | Exon 3 Ala (`WT=15`) | `NBK51932` / Brown 2001: `25` (`+10 Ala`) classic; Ribeiro 2012: 1 case at `17` Ala | `pack`: `normal [15,15], uncertain [16,24], pathogenic [25,null]` | Uncertain: `10–14` (opt.), Normal: **`15`**, Uncertain: **`16–24`**, Pathogenic: **`≥25`** | **Confirm** (`NBK51932`; `PMID:11285244`; note `17`-Ala case `PMID:22847929`). |

---

### 4.3 Batch B (Loci 30–57 of 57 + 4 `length_model` Override Loci = 32 Loci) — `INCOMPLETE`

> [!WARNING]
> **Status — `INCOMPLETE` (Prose Adjudication of All 32 Loci Completed; Final Subagent Table/Paywall Pass Interrupted):**
> The Batch B subagent finished literature retrieval (NCBI E-utilities, Europe PMC OA XMLs, GeneReviews) and wrote detailed locus-by-locus prose adjudications for **all 28 primary range-conflict loci (`#30–#57`) and all 4 override loci (`PRTS_ARX`, `SCA17_TBP`, `SCA31_BEAN1`, `VACTERLX_ZIC3`)**, but timed out immediately before emitting its formatted markdown summary table and paywalled-papers appendix. Below are the verified primary quotes/findings recovered from that prose report, the complete 32-locus adjudication tables compiled directly from those findings, and an explicit list of what remains to verify.

#### Key Primary & Guideline Evidence Found So Far (Batch B)

- **`SCA27B_FGF14`** — Iruzubieta & Pellerin et al. 2025 (*J Neurol*, `PMID:40974444`, `PMC12450228`, 134 ataxia probands vs 822 controls): *"Significant enrichment of `(GAA•TTC)200-249` alleles (`8.2%` vs `2.6%`, OR `3.41`, `p = 0.0026`)... we did not observe a significant enrichment of `180–199` alleles."* Note also a schema/truth mismatch in `packs/SCA27B_FGF14/pack.json`: `allele_classes[0]` (`pathogenic_pure`, `label: "pathogenic"`) samples `250–937` while `ranges.bands` labels `250–300` `"reduced_penetrance"`. Furthermore, `250–299 / ≥300` (`PMID:36516086`, `PMID:39227614`, `PMID:40974444`) vs `250–300 / >300` (`NBK599589`, `PMID:36493768`) reflects capillary sizing precision (`±3–5` RU at ~1.1 kb).
- **`SCA4_ZFHX3`** — Dalski et al. 2024 (*J Neurol*, `PMID:39095619`, `PMC11377680`, fragment + Sanger + ONT): *"Expanded alleles ranged from **44 to 53 uninterrupted GGC repeats**... All expanded alleles showed loss of GGT/AGT interruptions"* (including symptomatic patients at `44` and `45` pure `GGC`, below STRchive/pack `≥46`), while Saffie-Awad et al. 2025 (`PMID:40166539`, `PMC11957069`, `4,584` LRS control alleles) & Figueroa et al. 2024 (`PMID:38684900`) establish interrupted normal controls across **`11–31` triplets** (wider than `pack.json` `14–26`).
- **`SCA6_CACNA1A`** — EMQN 2010 (`PMID:20179742`), GeneReviews `NBK1140`, Hatano et al. 2025 (`PMID:39996131`, `PMC11849522`, `N=2,768` ataxia cases), & Erdmann et al. 2026 (`PMID:40898875`, `PMC13017427`): `19` is mutable/borderline, **`20` causes monoallelic and homozygous (`20/20`) SCA6 with reduced penetrance**, and **`≥21`** is full penetrance.
- **`SCA8_ATXN8OS` & `SCA10_ATXN10` & `SCA12_PPP2R2B`:**
  - `SCA8` (`NBK1268`, EMQN `PMID:20179748`): *No* `ATXN8OS` expansion is fully penetrant (`71–1300` `reduced_penetrance`, `≥1301` `uncertain`/predominantly non-penetrant; internal `CCG/CGG/CAG` interruptions increase penetrance per `PMID:36797998`, `PMID:42391783`).
  - `SCA10` (`NBK1175`; Matsuura 2006 `PMID:16847316`; Morato Torres 2022 `PMID:36092952`, `PMC9460507`): Reduced penetrance starts at **`280`**, not `33` (`33–279` has zero SCA10 cases and must be `uncertain`).
  - `SCA12` (`NBK1202`; Srivastava et al. 2017 *Brain* `PMID:27864267`): `18` symptomatic patients carried **`43–50` CAG** (`reduced_penetrance`), eliminating `pack.json`'s orphan `uncertain [50, 50]` hole.
- **`OPMD_PABPN1`** — Brais et al. 1998 (`PMID:9462747`), `NBK1126`, & Richard et al. 2017 (`PMID:28011929`, `PMC5272966`, `n=354` OPMD families): `GCN[11]` (`(GCG)7(GCA)3GCG`, `~1–2%` French-Canadian AF) acts as an **autosomal recessive (`[11]/[11]`) / compound-het modifier / very-low-penetrance late allele**, whereas **`GCN[12–18]`** causes classic monoallelic AD OPMD.
- **`OPDM1_LRP12` & 5' UTR `CGG` Methylation Silencing Rule:** Hobara et al. 2025 (`PMID:39013564`, `PMC11877035`, `44` CMT/dHMN cases) and Naruse et al. 2026 (`PMID:42788121`, `PMC13609829`, AD SMA) proved **`50–84` (`50–99`) `CGG` repeats cause neurogenic CMT/HMN/SMA/ALS** (`reduced_penetrance`), whereas `≥85` (`≥100`) causes OPDM1, and ultralong hypermethylated alleles (`>250–650` across `NOTCH2NLC`, `LRP12`, `GIPC1`, `FAM193B`, `TBC1D7`) are transcriptionally silenced in **asymptomatic** carriers (`PMID:34774111`, `PMID:41888971`, `PMID:42326780`).
- **`XLID_SOX3` Contraction Bug:** `packs/XLID_SOX3/pack.json` has `contraction_pathogenic [8, 8]` from `NBK535148`/STRchive citing Alatzoglou et al. 2011 (`PMID:21289259`), but `PMID:21289259` actually reported an **18-bp = 6-Ala deletion (`p.A243_A248del6`, leaving `15 - 6 = 9` Ala, not `8` Ala)**!

#### Primary Range-Conflict Table — Batch B (Loci 30–57)

| Locus | Counting convention | Disagreeing sources | Current pack / overlay | Recommended bounds | Action & Rationale |
|---|---|---|---|---|---|
| `MRUPAV_PLIN4` | Full-domain 99-bp coding units (`hg38=29`, `t2t=31`; TRF v4.09 gives `-2` offset `27/29`) | Ruggieri 2020 (`PMID:32451610`): `29/31` normal, `40` path.; Llansó 2025 (`PMC12516251`): `+8`/`+10` units (`37`/`39`); Yang 2022: up to `50` | `overlay`: `29–31` normal, `32–36` unknown, `37–50` pathogenic | Normal: **`29–31`**; Uncertain: **`32–36`**; Pathogenic: **`≥37`** (`37–50`) | **Confirm** on `29/31` scale (`PMID:32451610`, `PMID:40693562`, `PMID:36151849`); document TRF `-2` unit offset (`hg38=27`). |
| `NIID_NOTCH2NLC` | 5' UTR `GGC+GGA` triplets (`hg38=13`, `t2t=14`) | Tian/Sone/Ishiura 2019 & Bertini 2026: `4–40` normal, `≥66` NIID; Sun 2020 (`PMID:31819945`): `≥60` ETM6; Deng 2022: `41–59` rare PD; Fukuda 2021: `>300` meth. unaff. | `overlay`: `7–37` normal, `38–65` interm., `66–517` path. | Normal: **`4–40`**; Uncertain: **`41–59`**; Reduced pen.: **`60–65`** (ETM6); Pathogenic: **`≥66`** (`66–517`; `>300` meth. silenced class) | **Revise** (`PMID:31178126`, `PMID:31332381`, `PMID:31819945`, `PMID:34774111`, `PMID:40645757`). |
| `OPDM1_LRP12` | 5' UTR `CCG`/`CGG` (`hg38=9`) | STRchive: `benign_min 13`, `path ≥85` (PR `#535` → `50`); Hobara 2025 (`PMC11877035`) & Naruse 2026 (`PMC13609829`): `2–45` controls, **`50–99` CMT/HMN/SMA**, `≥85–100` OPDM1 | `pack`: `normal [2,45], uncertain [46,49], intermediate [50,84], pathogenic [85,null]` | Normal: **`2–45`**; Uncertain: **`46–49`**; Reduced pen.: **`50–84`** (CMT/HMN/SMA); Pathogenic: **`≥85`** (OPDM1) | **Revise `50–84` label** `intermediate` → **`reduced_penetrance`** (`PMID:39013564`, `PMID:42788121`, `PMID:41888971`). |
| `OPDM2_GIPC1` | 5' UTR `CCG`/`CGG` (`hg38=11`) | Deng 2020 (`PMID:32413282`) & Xi 2021: `4–32` normal, `≥73` (`73–164`) OPDM2; Bertini 2026: 99th pct `16–34` | `pack`: `normal [0,32], uncertain [33,72], pathogenic [73,null]` | Normal: **`4–32`** (or `1–32`); Uncertain: **`33–72`**; Pathogenic: **`≥73`** | **Confirm** cutoffs (`PMID:32413282`, `PMID:33293558`, `PMID:41888971`). |
| `OPDM4_RILPL1` | 5' UTR `GGC` (`hg38=10`) | Yu 2022 (`PMID:35148830`) & Zeng 2022: **`4–20` controls**, `≥139` cases; Yang 2023 (`PMC10590002`): `6–16` AL-PCR controls (`30` ONT), **`120–177` cases** | `pack`: `normal [6,16], uncertain [17,119], pathogenic [120,null]` | Normal: **`4–20`**; Uncertain: **`21–119`**; Pathogenic: **`≥120`** | **Revise** `normal` from `6–16` to **`4–20`** (`PMID:35148830`, `PMID:35700120`); confirm `≥120` (`PMID:37864208`, `PMID:40084170`). |
| `OPDM5_ABCD3` | 5' UTR `CCG` (`hg38=7`) | Cortese 2024 (`PMID:39068203`, `PMC11283466`): LRS controls `3–44` (gnomAD `≤50`), OPDM5 `118–694` (maternal transmission; 2 unaff. 100KGP at `88, 120`) | `pack`: `normal [3,44], uncertain [45,117], pathogenic [118,null]` | Normal: **`3–44`**; Uncertain: **`45–117`**; Pathogenic: **`≥118`** | **Confirm** (`PMID:39068203`, `PMC11283466`; `PMID:40645757`). |
| `OPDM_FAM193B` | 5' UTR `CGC`/`CGG` (`hg38=14`) | Danzi 2025 (`PMC11760257`): controls `≤50`, unaff. mother `158`, 2 sibs `194–198`; Jensen 2026 (`PMC13278280`): unaff. `675` methylated | `pack`: 5-band (`intermediate [158,158]` single-point island) | Normal: **`1–50`**; Uncertain: **`51–193`**; Pathogenic: **`≥194`** (provisional) | **Revise**. Collapse single-point `158–158` artifact into `uncertain [51,193]` (`PMID:39868092`, `PMID:42326780`). |
| `OPDM_TBC1D7` | Pure 5' UTR `CCG` (`ref=4`, excl. `(CCGCTG)3`) | Van de Vondel 2026 (`PMID:41959811`): abstract `87–134` vs table/PanelApp AU `83–148`, controls `≤60`, unaff. meth. father `184` | `overlay`: stopped (`83–148`) | Normal: **`1–60`**; Uncertain: **`61–82`**; Pathogenic: **`≥83`** (`83–148`, pure `CCG`) | **Revise / Define** (see Section 2.2; `PMID:41959811`). |
| `OPMD_PABPN1` | Total `GCN` Ala codons (`hg38=10`; pure `GCG` is `-4`) | `NBK1126` / Brais 1998 / Richard 2017 (`PMC5272966`): `10` WT (`9` rare benign), **`11` AR (`11/11`) / low-pen.**, **`12–18` AD**; STRipy: pure `GCG` `6/7/8–13` | `pack`: `normal [10,10], pathogenic [11,null]` (`monoallelic`) | Normal: **`9–10`**; Reduced pen.: **`11`** (biallelic AR / modifier); Pathogenic: **`≥12`** (`12–18` AD) | **Revise**. Separate `GCN[11]` (~1–2% FC carrier) from classic monoallelic AD `GCN[12–18]` (`NBK1126`, `PMID:9462747`, `PMID:28011929`). |
| `OPML1_NUTM2B-AS1` | `CGG`/`CCG` (`hg38=7`) | Ishiura 2019: `3–16` / `300–700`; Gu 2024 (`PMID:37923380`): controls `<40`, cases **`>70`**; Shi 2024: `161–669` LRS; Pongpakdee 2024: `>100`; Bertini 2026: 99.9th pct `30` | `pack`: `normal [3,16], uncertain [17,160], pathogenic [161,null]` | Normal: **`3–35`**; Uncertain: **`36–70`**; Reduced pen./Uncertain: **`71–160`**; Pathogenic: **`≥161`** (or `≥100`) | **Revise**. Raise `normal.max` `16→35` (`PMID:40645757`, `PMID:37923380`) and account for `>70–100` OPDM cohorts (`PMID:39308795`). |
| `RCPS_EIF4A3` | 5' UTR 18/20-bp VNTR (`hg38=7`) | Favaro 2014 (`PMID:24360810`) & Hsia 2018 (`PMC5996909`): `2–12` normal, `13` uncertain, `≥14` (`14–16` AR pathogenic) | `pack`: `normal [2,12], intermediate [13,13], pathogenic [14,null]` (`biallelic`) | Normal: **`2–12`**; Uncertain: **`13`**; Pathogenic (`biallelic`): **`≥14`** | **Revise label** `13` `intermediate` → **`uncertain`** (`PMID:24360810`, `PMID:29922329`). |
| `SBMA_AR` | Pure exon 1 `CAG` (`hg38=22`, excl. spacer+`(CAG)6`) | `NBK1333` & Schellenberg 2025 CMAJ Guideline (`PMC12479135`): `9–34` normal, `35` uncertain, `36–37` reduced pen., `≥38` pathogenic | `pack`: `normal [9,34], uncertain [35,35], reduced_penetrance [36,37], pathogenic [38,null]` | Normal: **`9–34`**; Uncertain: **`35`**; Reduced pen.: **`36–37`**; Pathogenic: **`≥38`** | **Confirm** (`NBK1333`, `PMID:40983380`, `PMID:32276665`). |
| `SCA10_ATXN10` | Intron 9 `ATTCT` (`hg38=14`) | EMQN 2010 / `NBK1175` / Matsuura 2006 / Morato Torres 2022 (`PMC9460507`): `10–32` normal, `280–850` reduced pen., `≥800`/`850` full pen. | `pack`: `normal [10,32], reduced_penetrance [33,799], pathogenic [800,null]` | Normal: **`9–32`** (or `10–32`); Uncertain: **`33–279`**; Reduced pen.: **`280–799`**; Pathogenic: **`≥800`** | **Revise**. Split `33–279` (`uncertain`, zero cases) from `280–799` (`reduced_penetrance`; `NBK1175`, `PMID:16847316`, `PMID:36092952`). |
| `SCA12_PPP2R2B` | 5' UTR `CAG` (`hg38=10`) | EMQN 2010 / `NBK1202`: `4–32` normal, `≥51` classic; Srivastava 2017 (`PMID:27864267`): **`43–50` reduced pen.**; STRchive gap at `50` | `pack`: 5 bands (`intermediate [40,49], uncertain [50,50], pathogenic [51,null]`) | Normal: **`4–32`** (or `6–32`); Uncertain: **`33–42`**; Reduced pen.: **`43–50`**; Pathogenic: **`≥51`** | **Revise**. Eliminate `50–50` gap and align with `NBK1202` + Srivastava 2017 (`PMID:27864267`). |
| `SCA1_ATXN1` | Pure `CAG` vs `CAT`-interrupted (`hg38=29` total) | EMQN 2010 / `NBK1184` / Menon 2013 (`PMC3723530`): `6–35` pure (or `36–44` w/ `CAT`) normal, `36–38` pure intermediate, `≥39` pure pathogenic | `pack`: `normal [6,35], intermediate [36,38], pathogenic [39,null]` + pure `allele_classes` | Normal: **`6–35`** (plus `CAT`-interrupted `36–44` `benign` class); Intermediate: **`36–38`** (pure); Pathogenic: **`≥39`** (pure) | **Confirm** pure bounds (`PMID:20179742`, `NBK1184`, `PMID:23935513`); ensure any `CAT`-interrupted `36–44` class carries `label: "benign"`. |
| `SCA27B_FGF14` | Longest pure intron 1 `GAA` (`hg38=50`, `t2t=81`) | Pellerin 2023/2025 (`PMC12450228`) & Mohren 2024: `200–249` low-pen. (`OR 3.41`), `250–299` reduced pen., `≥300` path. (`NBK599589`: `250–300 / ≥301`); STRchive: `benign ≤179` | `pack`: `normal [6,249], reduced_penetrance [250,300], pathogenic [301,null]` (but `pathogenic_pure` samples `250–937`!) | Normal: **`6–199`**; Uncertain: **`200–249`**; Reduced pen.: **`250–299`** (or `250–300`); Pathogenic: **`≥300`** (or `≥301`) | **Revise**. Fix `allele_classes` vs `ranges.bands` mismatch on `250–300` and add `200–249` `uncertain` (`PMID:40974444`, `NBK599589`). |
| `SCA2_ATXN2` | Total `CAG+CAA` (`hg38=23`) | EMQN 2010 & `NBK1275`: `≤31` normal, `32` uncertain, `33–34` reduced pen., `≥35` path.; STRchive: `≤28` (conflates ALS risk `29–33`) | `pack`: `normal [14,31], uncertain [32,32], reduced_penetrance [33,34], pathogenic [35,null]` (`ALS13` risk separate) | Normal: **`14–31`**; Uncertain: **`32`**; Reduced pen.: **`33–34`**; Pathogenic: **`≥35`** | **Confirm** (`PMID:20179742`, `NBK1275`, `PMID:20739937`). |
| `SCA36_NOP56` | Intron 1 `GGCCTG` (`hg38=4`, `t2t=6`) | Kobayashi 2011 / Ikeda 2012: `3–14` normal, `≥650` (`650–2500`) path.; Obayashi 2015: rare `25–31` atypical | `pack`: `normal [3,14], intermediate [15,649], pathogenic [650,null]` | Normal: **`3–14`**; Uncertain: **`15–649`**; Pathogenic: **`≥650`** | **Revise label** `15–649` `intermediate` → **`uncertain`** (`PMID:21683323`, `PMID:22491268`). |
| `SCA37_DAB1` | Motif-gated `ATTTC` (`GAAAT`) in `(ATTTT)n` (`hg38=15`, `t2t=7`) | `NBK541729` & Seixas 2017 (`PMC5501871`): pure `ATTTT 7–400` benign, `ATTTC ≥31` path.; Faust 2026 / Erdmann 2026: up to `100 ATTTC`, flank `10` | `pack`: motif-gated (`body2` `31–75`) | **Motif-gated**: Benign: pure `(ATTTT)7–400`; Pathogenic: **`(ATTTC)31–103`** | **Confirm** motif-gating; **Revise** `body2` sampling upper bound `75→100+` & flank min `10` (`NBK541729`, `PMID:40898875`, `PMID:41870659`). |
| `SCA3_ATXN3` | Full coding polyQ incl. 6-codon prefix (`hg38=14`; STRipy `-4`) | EMQN 2010 & `NBK1196`: `11–44` normal, `45–59` reduced pen., `≥60` path.; STRipy: `≥56` (`-4` prefix offset) | `pack`: `normal [11,44], reduced_penetrance [45,59], pathogenic [60,null]` | Normal: **`11–44`**; Reduced pen.: **`45–59`**; Pathogenic: **`≥60`** | **Confirm** (`PMID:20179742`, `NBK1196`). |
| `SCA4_ZFHX3` | Exon 10 `GGC` (`GCC` ref; `hg38=21`) | Wallenius 2024: `14–26` SweGen, `42` srWGS; Figueroa/Saffie-Awad 2025 (`PMC11957069`): **`11–31` LRS normal**; **Dalski 2024 (`PMC11377680`): `44–53` pure `GGC` path.** | `pack`: `normal [14,26], intermediate [27,45], pathogenic [46,null]` | Normal: **`11–31`** (interrupted); Uncertain: **`32–41`**; Reduced pen.: **`42–43`**; Pathogenic: **`≥44`** (pure `GGC`) | **Revise**. Widen normal to `11–31` (`PMID:38684900`, `PMID:40166539`) and lower pure `GGC` pathogenic floor `46→44` (`PMID:39095619`). |
| `SCA51_THAP11` | Total `CAG+CAA` (`hg38=29`; 3' pure `CAG` drives pen.) | Tan 2023 (`PMID:37148549`): `20–38` controls, `45–100` (`32–87` pure `CAG`) cases; Clarkson 2025 (`PMC11926500`): `9–39` controls, 3' pure `CAG` critical | `pack`: `normal [20,38], uncertain [39,44], pathogenic [45,null]` | Normal: **`9–38`** (or `20–38`); Uncertain: **`39–44`**; Pathogenic: **`≥45`** (with 3' pure `CAG ≥32` class) | **Confirm** `39–44 / ≥45` (`PMID:37148549`, `PMID:39651830`); optionally widen normal floor to `9` & add pure-3'-tail class. |
| `SCA6_CACNA1A` | Exon 47 `CAG` (`hg38=13`) | EMQN 2010 & `NBK1140`: `4–18` normal, `19` mutable, `20–33` path.; Hatano 2025 (`PMC11849522`) & Erdmann 2026: `20` reduced pen., `≥21` full pen. | `pack`: `normal [4,18], intermediate [19,20], pathogenic [21,null]` | Normal: **`4–18`**; Intermediate: **`19`**; Reduced pen.: **`20`**; Pathogenic: **`≥21`** | **Revise**. Split `19` (`intermediate`) from `20` (`reduced_penetrance`; `PMID:20179742`, `NBK1140`, `PMID:39996131`, `PMID:40898875`). |
| `SCA7_ATXN7` | Exon 3 `CAG` (`hg38=10`) | `NBK1256`: `4–27` normal, `28–33` intermediate, `34–36` reduced pen., `≥37` path. (STRchive omits `36`) | `pack`: `normal [4,27], intermediate [28,33], reduced_penetrance [34,36], pathogenic [37,null]` | Normal: **`4–27`**; Intermediate: **`28–33`**; Reduced pen.: **`34–36`**; Pathogenic: **`≥37`** | **Confirm** (`NBK1256`, `PMID:20179742`). |
| `SCA8_ATXN8OS` | Combined `CTA+CTG` (`hg38=25`; STRipy counts `CTG` only) | EMQN 2010 (`PMID:20179748`) & `NBK1268`: `15–50` normal, `51–70` uncertain, `71–1300` **reduced pen.** (`>1300` mostly non-pen.) | `pack`: `normal [15,50], intermediate [51,70], pathogenic [71,null]` | Normal: **`15–50`**; Uncertain: **`51–70`**; Reduced pen.: **`71–1300`**; Uncertain: **`≥1301`** | **Revise labels**. No `ATXN8OS` allele is fully penetrant (`NBK1268`, `PMID:20179748`, `PMID:36797998`). |
| `SCA_EP400` | Broad exon 38 `CAG+CAA` (`hg38=29`) | Danzi 2025 (`PMC11760257`): total `19–39` controls vs `71–77` cases (`56–64` pure `CAG` run) | `pack`: `normal [19,39], uncertain [40,70], pathogenic [71,null]` | Normal: **`19–39`**; Uncertain: **`40–70`**; Pathogenic: **`≥71`** (with `≥56` pure `CAG` class) | **Confirm** bounds (`PMID:39868092`, `PMC11760257`). |
| `SPD1_HOXD13` | Exon 1 `GCN` Ala (`WT=15`) | Goodman 1997 (`PMID:9207113`): `22–29` SPD1; Chen 2024 (`PMC11523653`): **`17` Ala (`+2`) benign**, `<22` never SPD1 | `pack`: `normal [15,15], uncertain [16,21], pathogenic [22,null]` | Normal: **`15–17`**; Uncertain: **`18–21`**; Pathogenic: **`≥22`** (`22–29`) | **Revise** `normal` `15–15` → **`15–17`** (`PMID:9207113`, `PMID:39472920`). |
| `XLID_SOX3` | Exon 1 `GCN` Ala (`WT=15`) | Woods 2005 / Laumonnier 2002: `22` & `26` Ala path.; **Alatzoglou 2011 (`PMID:21289259`): `del6PA = 9` Ala** (`NBK535148` miswrote `8`) | `pack`: `contraction_pathogenic [8,8], uncertain [9,14], normal [15,15], uncertain [16,21], pathogenic [22,null]` | Contraction path.: **`8–9`** (or **`9`**); Uncertain: **`10–14`**; Normal: **`15`**; Uncertain: **`16–21`**; Pathogenic: **`≥22`** | **Revise contraction** `[8,8]` → **`[9,9]`** (or `[8,9]`) per verified `PMID:21289259` (`p.A243_A248del6 = 9` Ala). |

#### Additional `length_model` Override Loci — Batch B (4 Loci)

| Locus | Counting convention | Disagreeing sources | Current pack / overlay | Recommended bounds | Action & Rationale |
|---|---|---|---|---|---|
| `PRTS_ARX` | Exon 2 `pA2` Ala (`WT=12`) | Shoubridge 2010 (`PMID:20506206`): `20` Ala (`+8`) recurrent; Demos 2009 (`PMID:19507262`): `23` Ala (`+11`) | `pack`: `normal [12,12], uncertain [13,19], pathogenic [20,null]` | Normal: **`12`**; Uncertain: **`13–19`**; Pathogenic: **`≥20`** (`20–23`) | **Confirm** (`PMID:20506206`, `PMID:19507262`, ClinVar `VCV000096455`). |
| `SCA17_TBP` | Full 6-segment polyQ (`hg38=38`; STRchive `37`, STRipy `36`) | `NBK1438` & Zou 2023 (`PMC10083286`): `25–40` normal, `41–48` reduced pen. (incl. `STUB1` digenic `41–46`), `≥49` full pen.; EMQN 2010: `≤42` | `pack`: `normal [25,40], reduced_penetrance [41,48], pathogenic [49,null]` | Normal: **`25–40`**; Reduced pen.: **`41–48`**; Pathogenic: **`≥49`** | **Confirm** (`NBK1438`, `PMC10083286`). |
| `SCA31_BEAN1` | Motif-gated `(TGGAA)n` inside insertion (`ref=0`) | Sato 2009 (`PMID:19878914`) & Niimi 2013: `0 TGGAA` normal (incl. `1.5–2.0 kb` `(TAGAA)n` control ins.), `110–760 TGGAA` (`2.5–3.8 kb`) path. | `overlay`: motif-gated (`0 TGGAA` normal, `110–760 TGGAA` path.) | **Motif-gated**: Benign: `0 TGGAA`; Uncertain: `1–109 TGGAA`; Pathogenic: **`110–760 TGGAA`** | **Confirm** (`PMID:19878914`, `PMID:23607545`, `PMID:31755042`). |
| `VACTERLX_ZIC3` | Exon 1 `GCN` Ala (`WT=10`) | Wessels 2010 (`PMID:20452998`): `12` Ala VACTERL-X (3 unaff. in LRS); Trimouille 2020 (`PMID:32639022`): `11` Ala in 8 OAVS males | `pack`: `normal [10,10], intermediate [11,11], pathogenic [12,null]` | Normal: **`10`**; Uncertain/Reduced pen.: **`11`** (OAVS); Pathogenic/Reduced pen.: **`≥12`** | **Revise label** `11` `intermediate` → **`uncertain`** (or `reduced_penetrance`; stable coding indel, `PMID:20452998`, `PMID:32639022`). |

#### What Remains Incomplete in Batch B
1. **Three Batch B non-conflict/non-override loci in the 82-locus catalog were outside the 57+15=72 assignment** (`CHNG3_MIR7-2`, `CPEO_POLG`, `CPUM_TYMS`, `FRA7A_ZNF713`, `HSAN-VIII_PRDM12`, `NME_NAXE`, `TOF_TBX1`, `aFTLD-U_GOLGA8A` — 10 non-conflict loci total across the 82 seeds): confirm no hidden range conflicts exist in those 10 non-flagged packs.
2. **Paywalled primary PDF cross-checks for Batch B:** Verify exact control histogram table in `OPDM_TBC1D7` (`PMID:41959811` PDF), exact `SPD1_HOXD13` contraction bounds (`8–11` Ala) if bidirectional contractions are added, and archival PDF quotes for paywalled Batch B papers (listed in Section 7.2).

---

## 5. Issue #7 — `dashnowlab/STRchive` Upstream Audit & Drafted GitHub Issues (`COMPLETE`)

### 5.1 Upstream Status & De-Duplication Summary (`v2.28.0` `84a798a3` + 515 Issues/PRs Scanned)

- **`main` status:** `84a798a36d63c9916faa7f6a47c683342c60ec85` (`v2.28.0`) is still `HEAD` of `main`.
- **Active regression in open PR `#535` (*Update Literature (October)*):** Re-running `scripts/run-manubot.py` in PR `#535` increased `"Checking your browser - reCAPTCHA"` titles in `data/STRchive-citations.json` from **`20` to `36`** (`+16` newly corrupted GeneReviews chapters) and `""` titles from `44` to `46`.
- **Already open upstream (cross-referenced rather than duplicated):** `#340` (`SBMA_AR` 103-bp span — we add a comment draft with the `-1 bp` 5' shift + `ref_copies: 34.0`), `#281` (`XDP_TAF1` ~12.5 kb coordinate offset), `#512` (`FAME2_STARD7` `TGAAA` vs `AAATG` — we report the shared root cause in `scripts/check-loci.py:142-281`), `#529` (`SCA31_BEAN1` `AATAG`), `#341` (`SCA37_DAB1` count `7`), `#6` (`ALS_NIPA1` `hg19` strand `wontfix`), `#494` (`EPM_CSNK1E` `980`).
- **Filtered out (`tralala`-internal choices, NOT upstream bugs):** Extending intervals across `flank_repeat` tracts (`HD_HTT`, `CCD_RUNX2`, `DM2_CNBP` hg19/hg38, `SCA8_ATXN8OS`), pure-core narrowing (`FTDALS1_C9orf72`, `FRAXE_AFF2`), `ADTKD_MUC1` 60-mer framing, and clinical range interpretation differences.

> [!CAUTION]
> **DO NOT FILE AUTOMATICALLY.** The comment and 4 issue drafts below are prepared for human review and manual submission on `dashnowlab/STRchive`.

---

### 5.2 Comment Draft on Existing Upstream Issue `#340` (`SBMA_AR`)

````markdown
Confirming this from an independent sequence audit across all three assemblies (`84a798a3`), and adding two small details that may help when fixing the entry:

1. **1-bp 5' overhang on all three builds**: In addition to the 36-bp 3' extension across `CAAGAGACTAGCCCCAGG` + `(CAG)6`, `start_hg38` (`67545316`), `start_hg19` (`66765158`), and `start_t2t` (`65975147`) all start 1 bp early on the trailing `G` of the upstream `CTG` (Leu) codon (`...ctgctgct[G(CAG)22...]`). The exact codon-aligned 22-CAG intervals (66 bp, 0-based half-open) are:
   - **hg38**: `chrX:67545317-67545383`
   - **hg19**: `chrX:66765159-66765225`
   - **T2T-CHM13**: `chrX:65975148-65975214`
2. **`ref_copies` & range gap**: `ref_copies` is currently `34.0` (derived from `103 bp / 3 = 34.3`, right at `benign_max: 34`) rather than **`22`**, and allele size `35` currently falls in a 1-repeat gap between `benign_max: 34` and `intermediate_min: 36`.
````

---

### 5.3 Upstream Issue Draft 1 — Coordinate & Assembly-Mapping Bugs

**Title:** `Coordinate & assembly-mapping bugs across several loci (NOTCH2NLC hg19 paralog, ZNF713 T2T truncation, EIF4A3/TBP/JPH3/PRNP, and off-frame polyalanine tracts)`

````markdown
Hi STRchive team,

While building sequence-verified simulation packs from STRchive v2.28.0 (`84a798a3`) and checking every locus interval against `hg19`, `hg38`, and `hs1` (T2T-CHM13v2.0), we found a set of coordinate and assembly-mapping issues that affect genotyping/simulation accuracy (excluding `SBMA_AR` #340 and `XDP_TAF1` #281, which already have open issues). All coordinates below are 0-based half-open.

### 1. Assembly mapping & liftover boundary errors

- **`NIID_NOTCH2NLC` (hg19 maps to paralog `NOTCH2NLA`)**:
  - Current `hg19`: `chr1:145209323-145209354` (31 bp, `(GGC)7(GGA)2GGCG`, followed by `accgagaagataccc...` [`GATA` `ATG->ATA` paralog signature]), which is annotated in `ncbiRefSeq` and `fixSeqLiftOverPsl` as inverted **`NOTCH2NLA`**.
  - Primary GRCh37 `chr1` lacks `NOTCH2NLC`; the exact `NOTCH2NLC` sequence matching `hg38` `chr1:149390802-149390842` (40 bp, `(GGC)9(GGA)2(GGC)2G`, followed by `accgagaagatgcccgccctgcgccgctctg` [`GATG` + 2-bp `CC` deletion unique to `NOTCH2NLC`], 1,040/1,040 match across ±500 bp flanks) sits on the GRCh37 fix patch **`chr1_jh636052_fix:6206215-6206255`**. Since hg19 short-read BAMs without alt/fix contigs target `NOTCH2NLA` at `chr1:145209323-145209354`, flagging this in `detection`/`details` (or updating the hg19 note) would prevent false calls.
- **`FRA7A_ZNF713` (T2T start is 6 bp inside the repeat — misses 2 `CGG` units)**:
  - `hg38` (`chr7:55887600-55887639`, 39 bp) and `hg19` (`chr7:55955293-55955332`, 39 bp) capture the exact `(CGG)13` tract.
  - `T2T` (`chr7:56047900-56047939`, 39 bp) starts 6 bp late inside the CHM13 `(CGG)15` tract (`...gggtccaccgcggcg[(CGG)13]tcaggg...`), likely from endpoint liftover in `scripts/check-loci.py`. Expanding `start_t2t` to **`chr7:56047894-56047939`** (45 bp) captures all 15 `CGG` units.
- **Two smaller T2T liftover boundary glitches**:
  - **`DM2_CNBP` (T2T)**: `chr3:131917482-131917557` is 75 bp (`18.75` tetramers), stopping 1 bp before the end of the 19th unit (`chr3:131917482-131917558` = 76 bp, matching hg38's exact 80-bp / 20-unit boundary).
  - **`SCA36_NOP56` (T2T)**: `chr20:2683189-2683230` (41 bp) includes a 5-bp `GCCTG` prefix before `(GGCCTG)6` (`chr20:2683194-2683230` = 36 bp).

### 2. Multi-base repeat truncations / extensions & catalog mismatch

- **`RCPS_EIF4A3` (6-bp truncation of 5'-most repeat unit in all 3 builds)**:
  - Current intervals (`hg38` `chr17:80147009-80147139`, `hg19` `chr17:78120808-78120938`, `T2T` `chr17:81047404-81047534`; 130 bp) start 6 bp inside the genomic-5' (gene-3') 18-bp repeat unit (`...cgctgccgacctcgc[TGCCGCTGCCGA...]`). Shifting `start` by `-6 bp` (`hg38` `chr17:80147003-80147139`, `hg19` `78120802-78120938`, `T2T` `81047398-81047534`; 136 bp) captures all 7 complete units.
- **`SCA17_TBP` (stops 4 bp before end of counted `CAACAG` tract + 1 bp early start in all 3 builds)**:
  - Current `hg38` `chr6:170561906-170562017` (111 bp, `ref_copies: 37.0`) includes the last `G` of upstream `AGG` at `start` and stops 4 bp short of the terminal `CAA CAG` Gln codons (`...CAGCA]acaggcagtgg...`). Codon-aligned 38-Gln coordinates (114 bp, matching clinical/GeneReviews counting) are `hg38` `chr6:170561907-170562021`, `hg19` `chr6:170870995-170871109`, `T2T` `chr6:171935459-171935573`.
- **`HDL2_JPH3` (+5 bp `GCTGC` prefix in all 3 builds)**:
  - Current `hg38` `chr16:87604282-87604329` (47 bp) starts 5 bp before the pure `(CTG)14` tract (`[GCTGC(CTG)14]`). Pure tract is `hg38` `chr16:87604287-87604329` (42 bp), `hg19` `chr16:87637893-87637935` (42 bp), `T2T` `chr16:93675728-93675776` (48 bp).
- **`CJD_PRNP` (JSON vs TRGT/EH catalog coordinate convention & CHM13 1-OPRD)**:
  - `STRchive-loci.json` (`hg38` `chr20:4699397-4699493`, 96 bp) covers only the 4 octarepeats (R2–R4), whereas `TRGT`/`EH` catalogs expand via `locus_structure` `flank_repeat` to `chr20:4699370-4699493` (123 bp, including the 27-bp R1 nonapeptide). Also, `T2T` (`chr20:4738633-4738705`, 72 bp) has 3 octarepeats (benign 1-OPRD polymorphism in CHM13), which falls below `benign_min: 4`.

### 3. Off-frame / flanking-codon errors in coding polyalanine tracts

Ten of the 16 coding polyalanine tracts in STRchive are exact to the codon, but 6 have frame shifts or partial flanking non-Ala codons:

| Locus | Strand | Current `hg38` (len) | Issue Verified Against Sequence | Exact Codon-Aligned `hg38` / `hg19` / `T2T` (len) |
|---|---|---|---|---|
| `ALS_NIPA1` | `+` (`-` in hg19; cf. #6) | `chr15:22786677-22786703` (26 bp) | `hg38`/`T2T` include 2 bp (`GC`) of next `GCC`; `hg19` (`23086363-23086389`) includes all 3 bp of `GCC` and drops 1 bp of 8th `GCG` | `22786677-22786701` / `23086366-23086390` / `20458510-20458534` (24 bp = 8 Ala) |
| `CCHS_PHOX2B` | `-` | `chr4:41745972-41746032` (60 bp) | Shifted `+1 bp` out of codon frame on all 3 builds (misses 3' base of last Ala codon, includes 1 bp of upstream `AGG` Arg) | `41745971-41746031` / `41747988-41748048` / `41719744-41719804` (60 bp = 20 Ala) |
| `HSAN-VIII_PRDM12` | `+` | `chr9:130681605-130681641` (36 bp) | Shifted `-1 bp` out of codon frame on all 3 builds (starts on `C` of upstream `CTC` Leu, drops terminal `G` of last `GCG`) | `130681606-130681642` / `133556993-133557029` (36 bp = 12 Ala) / `142886569-142886596` (27 bp = 9 Ala) |
| `BPES_FOXL2` | `-` | `chr3:138946019-138946062` (43 bp) | Includes 1 extra genomic-5' `C` (from downstream `GGG` Gly codon) | `138946020-138946062` / `138664862-138664904` / `141687012-141687054` (42 bp = 14 Ala) |
| `HPE5_ZIC2` | `+` | `chr13:99985448-99985494` (46 bp) | Includes 1st base `G` of downstream `GTG` Val codon (making `ref_copies: 15.3 > benign_max: 15`) | `99985448-99985493` / `100637702-100637747` / `99196358-99196403` (45 bp = 15 Ala) |
| `OPMD_PABPN1` | `+` | `chr14:23321472-23321503` (31 bp) | Includes 1st base `G` of downstream `GGG` Gly codon | `23321472-23321502` / `23790681-23790711` / `17522488-17522518` (30 bp = 10 Ala) |

Happy to submit a PR or share our per-locus verification table if helpful!
````

---

### 5.4 Upstream Issue Draft 2 — `ref_copies` Discrepancies

**Title:** `Inconsistent or stale ref_copies values across ~25 loci (disagreeing with both hg38 sequence and start_hg38/stop_hg38)`

````markdown
Hi STRchive team,

`data/STRchive-loci.schema.json` defines `ref_copies` as *"Number of reference motif copies in the hg38 reference genome"*, but `scripts/check-loci.py` does not currently validate or recompute `ref_copies`. Comparing `ref_copies` against `(stop_hg38 - start_hg38) / motif_len` and the actual `hg38` sequence at `84a798a3` surfaced several groups of discrepancies:

### 1. Coding loci where `ref_copies` disagrees with BOTH the hg38 sequence and the hg38 interval (and often falls outside `benign_min`–`benign_max`)

| Locus | `STRchive` `ref_copies` | `benign_min`–`benign_max` | `hg38` span / `motif_len` | True `hg38` repeat count | Notes |
|---|---:|---|---:|---:|---|
| `OPMD_PABPN1` | `7.0` | `10`–`10` | `31 / 3 = 10.3` | **`10`** | `hg38` has `(GCG)6(GCA)3(GCG)1` = 10 `GCN` codons (`7.0 < benign_min`) |
| `VACTERLX_ZIC3` | `9.0` | `10`–`10` | `30 / 3 = 10.0` | **`10`** | `hg38` has `(GCC)8(GCT)(GCC)` = 10 `GCN` codons, as noted in `details` (`9.0 < benign_min`) |
| `SPD1_HOXD13` | `14.0` | `15`–`15` | `45 / 3 = 15.0` | **`15`** | Exact 45-bp interval holds 15 `GCN` codons (`14.0 < benign_min`) |
| `CCD_RUNX2` | `15.0` | `4`–`17` | `51 / 3 = 17.0` | **`17`** | Exact 51-bp interval holds 17 `GCN` codons |
| `EIEE1_ARX` | `14.7` | `10`–`16` | `48 / 3 = 16.0` | **`16`** | Exact 48-bp interval holds 16 `GCN` codons |
| `CCHS_PHOX2B` | `15.7` | `9`–`20` | `60 / 3 = 20.0` | **`20`** | 60-bp tract encodes 20 Ala codons |
| `ALS_NIPA1` | `10.7` | `6`–`10` | `26 / 3 = 8.7` | **`8`** | `hg38` has `(GCG)8` (`10.7 > benign_max: 10`) |
| `MRUPAV_PLIN4` | `31.0` | `29`–`31` | `2932 / 99 = 29.6` | **`29`** | `hg38` has 29 full 99-bp units (`31` is the T2T-CHM13 / literature allele) |

### 2. Stale `ref_copies` after coordinate updates or `flank_repeat` splits

In these loci, `ref_copies` no longer matches `(stop_hg38 - start_hg38) / motif_len` or the hg38 unit count:
- **`OPDM1_LRP12`**: `ref_copies: 11.7` (`35/3`), while `hg38` interval is 29 bp (`9.7`; 9 `CCG` units). *(Note: `benign_min: 13` also excludes the 9-unit reference allele.)*
- **`OPDM2_GIPC1`**: `ref_copies: 14.7` (`44/3`), while `hg38` interval is 34 bp (`11.3`; 11 `CCG` units).
- **`OPDM4_RILPL1`**: `ref_copies: 11.7` (`35/3`), while `hg38` interval is 30 bp (`10.0`; exact `(GGC)10`).
- **`HD_HTT`**: `ref_copies: 21.3` (counts across downstream `CAACAG`), while `hg38` interval (`chr4:3074876-3074933`, 57 bp) holds **`19`** pure `CAG` units.
- **`SCA36_NOP56`**: `ref_copies: 7.2` (`43/6`, from the TRGT span including `(CGCCTG)3` `flank_repeat`), while the STRchive `hg38` interval (`2652732-2652757`, 25 bp) holds **`4`** `GGCCTG` units (`4.2`).
- **`FRAXE_AFF2`**: `ref_copies: 50.3` (`> benign_max: 39`), while `hg38` span is 149 bp (`49.7`, T2T is 152 bp = `50.7`) and clinical thresholds count the pure `(CCG)15` core.
- Minor stale values: `DMD_DMD` (`16.7` vs 48 bp = `16.0`), `SCA31_BEAN1` (`14.4` vs 70 bp = `14.0`), `DM2_CNBP` (`20.8` vs 80 bp = `20.0`), `FTDALS1_C9orf72` (`10.8` vs 62 bp = `10.3`), `FAME7_RAPGEF2` (`17.4` vs 92 bp = `18.4`), `FAME8_RAI1` (`20.8` vs 102 bp = `20.4`), `FAME1_SAMD12` (`21.6` vs 106 bp = `21.2`), `SCA7_ATXN7` (`10.7` vs 31 bp = `10.3`), `SCA27B_FGF14` (`50.3` vs 152 bp = `50.7`).

### 3. Special-case & `null` anomalies

- **`aFTLD-U_GOLGA8A`**: `motif_len: 2` (from pathogenic `CT`) and `reference_motif_reference_orientation: ["TTTC"]` (4 bp), with a 26-bp `hg38` interval (`(TTTC)6` + `TT` = `6.5` `TTTC` units or `13.0` dimers), whereas `ref_copies` is `6.75` (`27/4`).
- **`SCA37_DAB1`**: `ref_copies: 0.0` counts pathogenic `ATTTC` copies (0 in ref) rather than reference `(AAAAT)15` (`15.6` in hg38), whereas all other pentanucleotide insertion loci (`FAME1/2/3/4/6/7/8`, `CANVAS_RFC1`, `SCA31_BEAN1`) report the benign reference motif count in `ref_copies`.
- **`XDP_TAF1`**: `ref_copies: 4.0` vs 77-bp interval (`12.8` x 6 bp; cf. #281).
- **Formatting & `null` entries**: `FXS_FMR1` (`20.6667`) and `HDL2_JPH3` (`15.6667`) use 4 decimal places instead of 1, and several loci with clean hg38 reference arrays have `ref_copies: null` (`HMNR7_VWA1` = 2, `EPM1_CSTB` = 3, `CJD_PRNP` = 4, `OPDM_FAM193B` = 14, `CHNG3_MIR7-2` = 4, `NME_NAXE` = 3, `RCPS_EIF4A3` = 7).

Adding a check in `scripts/check-loci.py` comparing `ref_copies` against `stop_hg38 - start_hg38` (or explicit per-locus curated counts) would catch stale values automatically when coordinates change.
````

---

### 5.5 Upstream Issue Draft 3 — Motif Phase-Rotation, Minus-Strand `GCN`, & Interruption Bugs

**Title:** `Motif/interruption phase-rotation bugs from check-loci.py, minus-strand GCN orientation, and locus_structure/interruption errors`

````markdown
Hi STRchive team,

Following up on #512 (`FAME2_STARD7` `TGAAA` vs `AAATG`) and #529 (`SCA31_BEAN1`), we traced a systematic motif/interruption phase-rotation issue to `scripts/check-loci.py` (`standardise_motif` / `get_other_motif`, lines 142–281) and found several additional motif, interruption, and `locus_structure` errors in `data/STRchive-loci.json` (`84a798a3`):

### 1. `scripts/check-loci.py:standardise_motif` rotates coding codons & interruptions out of phase

Because `canonical_motifs` in `data/STRchive-loci.schema.json` only lists `["CAG", "CCG", "CGG", "CTG", "GCN", "CAA", "TTTCA", "AAATG"]`, any other motif in `pathogenic_motif_*` or `interruption_*` is rotated to its lexicographically minimal shift (`min(rotations)`) and reverse-complemented without checking codon phase, `reference_motif_reference_orientation`, or `locus_structure`:

- **`EDM1-PSACH_COMP` (`COMP`, `-` strand, coding poly-Asp `(GAC)5`)**: `GAC` (Asp) was rotated to **`"ACG"` (Thr)** in `pathogenic_motif_gene_orientation` and **`"CGT"`** in `pathogenic_motif_reference_orientation`, contradicting `reference_motif_reference_orientation: ["GTC"]` and `details` (`"(GTC)6-7"`). Should be `["GAC"]` (gene) / `["GTC"]` (ref).
- **`SCA1_ATXN1` (`ATXN1`, `-` strand, coding `(CAG)n` with His `CAT` interruptions)**: `CAT` (explicitly described in `details`) was rotated to **`"ATC"`** in `interruption_gene_orientation` and **`"GAT"`** in `interruption_reference_orientation`. In the `CAG`/`CTG` codon frame, these should be `["CAT", "CAA"]` (gene) / `["ATG", "TTG"]` (ref).
- **`FAME8_RAI1` (`RAI1`, `+` strand)**: `details` gives `(TTTTA)exp(GGGGT)ins(GGGAT)ins(TTTCA)ins`, whereas `interruption_reference_orientation` and `interruption_gene_orientation` rotated `GGGAT` to **`"ATGGG"`** (`["GGGGT", "ATGGG"]` -> `["GGGGT", "GGGAT"]`). *(Also a small typo in `FAME8_RAI1.details`: `"TTTCA repeats were absent in 200 Malian controls, who had alleles in the range: (TTTCA)16-20"` -> second `TTTCA` should be `(TTTTA)16-20`.)*
- **Phase mismatches between `pathogenic_motif_reference_orientation` and `locus_structure`** (same root cause as #512 `FAME2_STARD7`): also affects `SCA37_DAB1` (`TGAAA` vs `GAAAT`), `CPEO_POLG` (`CTG` vs `GCT`), `DBQD2_XYLT1` (`CCG` vs `GCC`), `DMD_DMD` (`CTT` vs `TTC`), `FRDA_FXN` (`AAG` vs `GAA`), `SCA36_NOP56` (`CCTGGG` vs `GGCCTG`), `CJD_PRNP`, and `MODY8_CEL`.

### 2. Minus-strand polyalanine loci have `reference_motif_reference_orientation: ["GCN"]` instead of `["NGC"]`

Across all **8 minus-strand polyalanine entries** (`BPES_FOXL2`, `CCHS_PHOX2B`, `EIEE1_ARX`, `PRTS_ARX`, `HFG_HOXA13-I`, `HFG_HOXA13-II`, `HFG_HOXA13-III`, `XLID_SOX3`), `pathogenic_motif_reference_orientation` is `["NGC"]`, but `reference_motif_reference_orientation` is `["GCN"]` (gene orientation rather than `+` reference strand `NGC`).

### 3. Interruption errors in `SCA3_ATXN3`, `DRPLA_ATN1`, and `NIID_NOTCH2NLC.details`

- **`SCA3_ATXN3` (`ATXN3`, `-` strand)**: `interruption_gene_orientation` has `["CAA", "CCT"]` and `interruption_reference_orientation` has `["TTG", "AGG"]`. However, `SCA3_ATXN3.details` states `"AAG is present in hg38 reference sequence"`, and all three reference builds have `(CAG)2 CAA AAG (CAG)n` on the gene strand (`(CTG)n CTT TTG (CTG)2` on `+`). Neither `CCT` nor `AGG` occurs in `ATXN3` — should be `["CAA", "AAG"]` (gene) / `["TTG", "CTT"]` (ref).
- **`DRPLA_ATN1` (`ATN1`, `+` strand)**: Both `interruption_*` fields are `[]`, although `details` notes `"CAA interruptions have been observed [@pmid:35245110]"` and the reference allele itself (`chr12:6936716-6936773`) begins `CAG CAA CAG CAA (CAG)15`. Should include `["CAA"]`.
- **`NIID_NOTCH2NLC` (`details` text)**: `details` states `"ACCGAGAAGATGCCCGCCCTGC interruption proposed but not confirmed [@pmid:38467784]."`. On `hg38`, `chr1:149390842-149390864` (immediately 3' of `stop_hg38 = 149390842`) is `ACCGAGAAGATGCCCGCCCTGC` — this 22-mer is the invariant 3' UTR flanking sequence of `NOTCH2NLC` rather than an intra-repeat interruption.

### 4. `locus_structure` repeat counts & minor text/range inconsistencies

- **`FAME6_TNRC6A`**: `locus_structure` gives `{"motif": "TTTTA", "count": 10, "type": "internal_repeat"}`, whereas `hg38`/`hg19` (`chr16:24613438-24613532`) have **18** `TTTTA` repeats (`ref_copies: 18.8`) and `T2T` has **12**.
- **`SCA37_DAB1`**: `locus_structure` gives `{"motif": "AAAAT", "count": 7, "type": "internal_repeat"}`, which is the **T2T** count (`chr1:57245935-57245973`); `hg38`/`hg19` (`chr1:57367043-57367121`) have **15** `AAAAT` repeats (also noted in PR #341).
- **`FAME1_SAMD12`**: `pathogenic_max` is `3680`, while `details` text says `"105 to 3860 repeats"`.
- **Range boundary overlaps / 1-unit gaps**: `SCA8_ATXN8OS` (`benign_max: 50` overlaps `intermediate_min: 50`), `CANVAS_RFC1` (`benign_max: 11` overlaps `intermediate_min: 11`), `SCA7_ATXN7` (gap at `36` between `intermediate_max: 35` and `pathogenic_min: 37`), `SCA12_PPP2R2B` (gap at `50` between `49` and `51`).
````

---

### 5.6 Upstream Issue Draft 4 — Citation Typos & `scripts/run-manubot.py` Title Corruption (PR `#535` Regression)

**Title:** `Citation errors in STRchive-loci.json (wrong PMIDs, FAM193B year, NBK535148) and run-manubot.py title corruption (reCAPTCHA/OLS/XML-italics)`

````markdown
Hi STRchive team,

While auditing citation metadata in `data/STRchive-loci.json` and `data/STRchive-citations.json` (`84a798a3`), we found a few citation typos in `STRchive-loci.json` as well as a systematic issue in `scripts/run-manubot.py` that caches bot-challenge pages and truncated PubMed XML titles (including +16 newly corrupted GeneReviews entries in open PR #535).

### 1. Wrong inline PMIDs & discovery `year` in `data/STRchive-loci.json`

| Locus | Field | Current Citation | Actual PubMed Record (`esummary`) | Notes |
|---|---|---|---|---|
| `OPDM1_LRP12` | `age_onset`, `references` | `[@pmid:2124290]` (`Range: 7-66`) | Takahashi et al. 1990, *"Prognosis of benign epilepsy of children with centro-temporal EEG foci"* | Unrelated 1990 epilepsy paper; primary `LRP12` papers are Ishiura 2019 (`pmid:31332380`) / Kumutpongpanich 2021 (`pmid:34047774`) |
| `SPD1_HOXD13` | `detection`, `references` | `[@pmid:9223304]` | McHugh 1997, *"Molecular evidence that echiurans and pogonophorans are derived annelids"* | Unrelated marine-worm phylogenetics paper |
| `FECD3_TCF4` | `age_onset`, `references` | `[@pmid:1676829]` (`Typical: 40-59`) | 1991, *"Pharmacological profile of non-hydroxylated and ether derivatives of the potent D2-selective agonist N-0437"* | Unrelated dopamine-agonist pharmacology paper |
| `DM1_DMPK` | `details`, `references` | `[@pmid:42450630; @pmid:31680381; @pmid:28689059]` | `31680381`: *"The change of pain classes over time: a latent transition analysis"*; `28689059`: *"Epigenetic modulations in nanoparticle-mediated toxicity"* | Both `31680381` and `28689059` are unrelated to variant-repeat DM1 |
| `SCA6_CACNA1A` | `detection`, `references` | `[@pmid:35573049]` | *"Combined overexpression of ATXN1L and mutant ATXN1 knockdown by AAV rescue motor phenotypes and gene signatures in SCA1 mice"* | SCA1 mouse AAV therapy paper, not SCA6 PCR sizing |
| `OPDM_FAM193B` | `year` | `"2026 [@pmid:39868092]"` | `39868092` = Danzi et al. **2025** (*bioRxiv*); earliest `FAM193B` OPDM report in `references` is Fazal et al. **2024** (`pmid:38297326`, *Genome Biol*) | Should be `"2024 [@pmid:38297326]"` (or `"2025 [@pmid:39868092]"`) |

### 2. Generic `NBK535148` resource table in `genereviews` (including `DMD_DMD`)

28 loci currently set `"genereviews": ["NBK535148"]`, which points to the static GeneReviews resource table (*"Genetic Disorders Caused by Nucleotide Repeat Expansions and Contractions"*) rather than a disorder-specific GeneReviews chapter:
- **`DMD_DMD`** has a dedicated GeneReviews chapter **`NBK1119`** (*Dystrophinopathies*) that could replace `NBK535148`.
- The other 27 repeat loci (`AFF2`, `ARX` [2], `BEAN1`, `DIP2B`, `EIF4A3`, `GIPC1`, `GLS`, `HOXD13`, `LRP12`, `MARCHF6`, `NOP56`, `NOTCH2NLC`, `NUTM2B-AS1`, `PPP2R2B` [retired `NBK1202`], `PRDM12`, `RAPGEF2`, `SAMD12`, `SOX3`, `STARD7`, `TBX1`, `TCF4`, `TNRC6A`, `VWA1`, `XYLT1`, `YEATS2`, `ZIC3`) have no dedicated repeat-disorder GeneReviews chapter (whereas 18 newer STRchive loci use `"genereviews": []`).

### 3. `scripts/run-manubot.py` caches bot-challenge pages & XML-truncated titles in `data/STRchive-citations.json`

In `scripts/run-manubot.py`:
- `prefix_to_url` (lines 15–22) rewrites `genereviews:`, `orphanet:`, `gnomad:`, etc. to raw web URLs (`url:https://...`), and line 111 passes `mondo:` directly to `manubot cite` (which scrapes the client-side rendered EBI OLS4 SPA shell).
- Lines 174–178 mark `citation["manubot_success"] = True` whenever `manubot cite` returns JSON, and `--append` (lines 242–258) permanently retains all `manubot_success == True` items.
- In `data/STRchive-citations.json` at `84a798a3` (6,625 entries):
  - **20 `genereviews:NBK*` entries** have `"title": "Checking your browser - reCAPTCHA"` *(note: in open PR #535 this increased to **36 entries**, overwriting 16 previously valid GeneReviews titles)*.
  - **41 `mondo:*` entries** have `"title": "Ontology Lookup Service (OLS)"`.
  - **5 `orphanet:*` entries** have `"title": "Vérification de la connexion..."` (bot challenge) and **4 `gnomad:*` entries** have `"title": "gnomAD"`.
  - **43 `pmid:*` entries have `"title": ""` (`manubot_success: true`)** and **139+ `pmid:*` entries have truncated titles** (e.g. `pmid:41229449` -> `"Novel"`, `pmid:27695335` -> `"Expanded"`, `pmid:36516086` -> `"Deep Intronic"`, `pmid:42316301` -> `"Intrathecal (G"`). This is a Manubot v0.6.1 XML bug on PubMed `<ArticleTitle>` elements containing inline `<i>`/`<sub>` tags: titles starting with `<i>ATXN1</i>...` or `<i>C9orf72</i>...` yield `""`, and mid-title `<i>FGF14</i>` truncates at the tag boundary.
  - **5 inline PMIDs** in `STRchive-loci.json` lack resolved metadata (`pmid:42686677`, `pmid:42326780`, `pmid:25101480`, `pmid:29939637`, `pmid:39666847`).

**Suggested fix for `scripts/run-manubot.py`**:
1. Resolve `genereviews:NBK*` and `pmid:*` via NCBI E-utilities (`esummary.fcgi?db=books` / `efetch.fcgi?db=pubmed` using `"".join(elem.itertext())`), and `mondo:*` via the OLS4 REST JSON API (`https://www.ebi.ac.uk/ols4/api/ontologies/mondo/terms?obo_id=MONDO:...`) instead of HTML page scraping.
2. Reject placeholder/bot-challenge/empty titles (`""`, `"reCAPTCHA"`, `"Ontology Lookup Service"`, `"Vérification de la connexion"`) before setting `manubot_success = True`.
````

---

## 6. Issues #13, #15 (`MODY8_CEL`), & #16 (`MRUPAV_PLIN4`) — Insertion & Structural Allele Sequences (`INCOMPLETE`)

> [!WARNING]
> **Status — `INCOMPLETE`:**
> The sequence-curation subagent downloaded and aligned key INSDC/GenBank records, UCSC genome slices (`hg19`, `hg38`, `hs1`), and OA PMC supplements before timing out prior to writing its narrative report. Everything verified by exact sequence alignment so far is documented below, followed by the exact items that remain unfinished.

### 6.1 Public Sequence & Accession Availability Summary

| Issue & Locus | Public Sequence Available? | Verified Public Accessions & URLs | Key Sequence Finding Verified So Far |
|---|---|---|---|
| **#13a** `XDP_TAF1` SVA insertion | **YES (Full gapless XDP SVA BAC)** | GenBank **`AB191243.1`** (`REGION: 261508..264134`, `2,627 bp` SVA / `2,635 bp` net ins.; Makino et al. 2007 `PMID:17236130`; `https://www.ncbi.nlm.nih.gov/nuccore/AB191243.1`) | Exact **21-bp target-site duplication (`CTATTTCATTTTTTTTTTTTC`)** mapped across all 3 builds: **`hg38` `chrX:71440493-71440514`** (`hg19` `70660343-70660364`, `t2t` `69874592-69874613`) — proving STRchive's `chrX:71453054-71453131` is **`12,540 bp` away** from the true XDP SVA insertion site! |
| **#13b** `SCA31_BEAN1` `(TGGAA)n` insertion | **PARTIAL (Junction + gapped RP-PCR clones public; gapless 2.5–3.8 kb LRS contig unconfirmed)** | RefSeqGene **`NG_021403.2`** (`g.68486_68487`); GenBank **`AB473733.1`** (`597 bp` pathogenic insertion w/ 2 `N100` gaps, Sato et al. 2009 `PMID:19878914`), **`AB473734.1`** (`316 bp` benign `(TAGAA)n` control insertion), `AB473217.1`, `AB473220.1`, `AB473732.1` | Exact `NG_021403.2:g.68486_68487` insertion junction mapped (immediately after `...ACAAAACAAGACTCTGTTTCAA`): **`hg38` `chr16:66490398_66490399`** (`hg19` `66524301_66524302`, `t2t` `72284668_72284669`). `AB473733.1` confirms `+`-strand block order: `TCACTAAAATAGAATAGAA` + `(TGGAA)>100` + `[gap]` + `(TGGGAA/TGGAA)` + `(TAGAA)>50` + `[gap]` + `(TAGAATAAAA)>50`. |
| **#13c** `FAME1_SAMD12` 2nd configuration | **INCOMPLETE (Literature structure known; GenBank/DDBJ accession search unfinished)** | Ishiura et al. 2018 (`PMID:29507423`, paywalled); Maroilley et al. 2023 (`PMID:36740228`) | Config 1 = `(TTTTA)exp(TTTCA)exp` (3' of `(TTTTA)n`); Config 2 = `(TTTTA)exp(TTTCA)exp(TTTTA)exp` (internal `(TTTCA)exp` flanked by `(TTTTA)n` on both sides); plus `PMID:36740228` `(TTTTA)exp(TTTCA)3(TTTTA)7(TTTCA)7`. *(Note: `LC656345.1` in scratch is `TK2` mRNA, NOT `SAMD12`.)* |
| **#15** `MODY8_CEL` `CEL-HYB` & `CELP` VNTR *(closed)* | **YES (`CEL` + `CELP` genomic sequences & homology blocks public)** | GenBank **`AF072711.1`** (`30,847 bp` complete `CEL`+`CELP` genomic clone), `NM_001807.6` (`CEL` MANE), `NR_001275.3` (`CELP`), plus `hg19`/`hg38`/`t2t` primary assemblies; Fjeld et al. 2015 (`PMID:25774637`, `PMC5321495`) | **`CELP` VNTR retrieved across all 4 references:** `hg38` `chr9:133086972-133087233` (`261 bp`), `hg19` `chr9:135962359-135962620` (`261 bp`), `AF072711.1:29705-29996` (`291 bp`), `t2t` `chr9:145301095-145301387` (`292 bp`). Exact **`520-bp` 100%-identical NAHR block** mapped across `CEL` intron 9–exon 10 (`hg38` `133070020-133070539`) and `CELP` intron 3–exon 4 (`133085817-133086336`). Exact `NM_001807.6` CDS offsets verified (`v0` starts at `c.1676`; `DEL1` `c.1686` = `hg38:133071188` `C6` tract; `DEL4` `c.1785` = `hg38:133071287`). |
| **#16** `MRUPAV_PLIN4` 99-bp unit duplications & `29` vs `31` AF *(closed)* | **PARTIAL (`29`-unit GRCh38 & `31`-unit CHM13 public; patient ONT contigs & pop AFs unfinished)** | `hg38` `chr19:4510727-4513659` (`29` units), `t2t` `chr19:4494212-4497342` (`31` units), `NM_001367868.2` (MANE exon 5); Ruggieri 2020 (`PMID:32451610`, `PMC7360652`), Llansó 2025 (`PMID:40693562`, `PMC12516251`) | `CHM13` `31`-unit allele carries a `198-bp` (`2`-unit) internal insertion between `GRCh38` units `19` and `20` (closest to `U21–U22`). Llansó 2025 (`PMC12516251`) `TRF v4.09` drops the 2 divergent 3' units (`U28–U29`), creating a `-2` unit offset (`27` on `hg38`). |

### 6.2 Detailed Findings & Preliminary Recommendations Per Locus

1. **`XDP_TAF1` (#13a — Major Coordinate & Template Breakthrough):**
   - Aligning Makino et al. 2007's BAC **`AB191243.1`** (`260500..265200`, antisense to `chrX`) against *TAF1* intron 32 (`hg38` `chrX:71424238-71454170`) locates the exact **21-bp target-site duplication `CTATTTCATTTTTTTTTTTTC`** at 0-based half-open **`hg38` `chrX:71440493-71440514`** (`hg19` `chrX:70660343-70660364`, `t2t` `chrX:69874592-69874613`).
   - On the `+` genomic reference strand, the `2,627-bp` SVA body (`AB191243.1:261508..264134`, antisense to *TAF1*) decomposes cleanly into 5 contiguous segments between the duplicated 21-bp TSDs:
     1. `polyT` (`68 bp`, `TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTATTTTTTTTTTATTTTTTTTTTAATTTATTTTTTTATT`)
     2. `SINE_R` (`495 bp`, `GATAATTCTT...CTGTTGGGCA`)
     3. `VNTR` (`1,549 bp` GC-rich SVA central VNTR)
     4. `Alu_like` (`350 bp`, `TGCAATCTCG...GCAGGGAG`)
     5. `hexamer_junction` (`165 bp` in `AB191243.1`: `AGAGGGAGACCGTGGGGAGAGGGAGAGGGAGG` + polymorphic **`(AGAGGG)n`** [`35–52` units in patients; `1` `ACAGGG` variant near 3' end in `AB191243.1`] + `AGAG` + 3' TSD `CTATTTCATTTTTTTTTTTTC`).
   - **Preliminary Recommendation:** Re-anchor `XDP_TAF1` in `tralala` to the true 21-bp TSD (`hg38` `chrX:71440493-71440514`, `hg19` `70660343-70660364`, `t2t` `69874592-69874613`), where `normal` is the 21-bp `fixed` TSD (`0` hexamers) and `pathogenic` (`SVA`) emits `[TSD, polyT, SINE_R, SVA_VNTR, Alu_like, hex_leader, (AGAGGG)35..52, TSD]` directly from public `AB191243.1`! (Requires zero new engine primitives — `motifs.segments` + `segment_classes` already supports `fixed` + `repeat`!)

2. **`SCA31_BEAN1` (#13b):**
   - `NG_021403.2:g.68486_68487` maps to `hg38` `chr16:66490398` (2 bp inside STRchive's `chr16:66490396-66490466` at the `CA|ATAAAA...` boundary).
   - Public GenBank `AB473733.1` (`PMID:19878914`) proves the 5'→3' motif order on `+` (`BEAN1` sense): leader `TCACTAAAATAGAATAGAA` → `(TGGAA)110..760` (`AATGG` rotation) → `(TAGAA)n` → `(TAGAATAAAA)n` → reference `(TAAAA)n` tail, while `AB473734.1` confirms benign insertions carry `(TAGAA)n` without `(TGGAA)n`.
   - **What remains incomplete:** Check whether Japanese PacBio/ONT studies (e.g. Mitsuhashi/Ishikawa `PMID:36289212`, DDBJ `LC*`/`AP*` records) published gapless `(TAGAA)n` and `(TAGAATAAAA)n` block-length distributions to replace the two `N100` Sanger gaps in `AB473733.1`.

3. **`FAME1_SAMD12` (#13c):**
   - **What remains incomplete:** Query INSDC/DDBJ for Ishiura et al. 2018 (`PMID:29507423`) and Mizuguchi et al. 2019 (`PMID:30982608`) *SAMD12* BAC/SMRT sequences (`LC*` accessions) to verify exact junction nucleotides and length distributions for Configuration 2 `(TTTTA)exp(TTTCA)exp(TTTTA)exp`.

4. **`MODY8_CEL` (#15 — Closed Issue Reference):**
   - Resolved two open questions from `04-loci/CEL.md`: (a) `NM_001807.6` CDS mapping confirms `v0` = Segment 1 (`c.1676..1708`), with `c.1686` (`hg38:133071188`) in `v0`'s poly-C tract (`DEL1`; note legacy `NM_001807.2–.4` had a `+9 bp` upstream start codon offset!) and `c.1785` (`hg38:133071287`) in Segment 4 (`DEL4`); (b) `CELP`'s 261-bp (`hg19`/`hg38`) / 292-bp (`t2t`) truncated VNTR and the `520-bp` intron 9–exon 10 `CEL`–`CELP` NAHR crossover block are completely present in public reference assemblies and `AF072711.1`.
   - **What remains incomplete:** Finish parsing downloaded `PMC5321495` `NIHMS62314-supplement-2.doc` for exact `CEL-HYB1` PCR primers (`L11F`, `IAR`, `CELP-VNTR-R`), extract per-length `3–23` European allele frequencies from paywalled Fjeld et al. 2016 (`PMID:27802312`), and verify `CEL-HYB2` breakpoint coordinates from paywalled Zou et al. 2016 (`PMID:26946345`).

5. **`MRUPAV_PLIN4` (#16 — Closed Issue Reference):**
   - **What remains incomplete:** Inspect downloaded Ruggieri 2020 `401_2020_2164_MOESM2_ESM.xlsx` (`PMC7360652`) + Schloissnig et al. 2025 (`PMID:40702182`, `PMC12350158`, `1,019` LRS human genomes) / HPRC assemblies to extract exact population frequencies of the `29`-unit vs `31`-unit alleles and check whether any patient ONT consensus sequences (`PMID:32451610`, `PMID:40693562`, `PMID:42401548`) were deposited in ENA/SRA/GenBank showing which internal 99-bp units duplicate in `37–50`-unit myopathy expansions.

---

## 7. QUESTIONS FOR THE USER

### 7.1 Curation & Architecture Decisions Needing Sign-Off

1. **`NIID_NOTCH2NLC` `hg19` omission (`#6`):** Confirm building `packs/NIID_NOTCH2NLC/pack.json` with **`--builds hg38,t2t`** (omitting `hg19` so `tralala run --build hg19` fails loudly rather than simulating paralog `NOTCH2NLA`) and updating `class_stops()` in `tools/build_pack.py:583-591` to filter by `builds`.
2. **`OPDM_TBC1D7` coordinate convention (`#14`):** Do you prefer narrowing `OPDM_TBC1D7` to the exact **30-bp 5' UTR repeat** (`hg38` `chr6:13328503-13328533`, `(CCGCTG)3(CCG)4`, recommended) or preserving Adotto's **127-bp promoter-spanning window** (`chr6:13328476-13328603`) via two uncounted `fixed` flank segments (`27 bp` and `70 bp`)?
3. **`XDP_TAF1` coordinate re-anchoring (`#13`):** Now that `AB191243.1` places the true 21-bp SVA target-site duplication at **`hg38` `chrX:71440493-71440514`** (`12.54 kb` upstream of STRchive's `chrX:71453054-71453131`), should `XDP_TAF1` be built at the true TSD coordinates using the `AB191243.1` 5-domain SVA template?
4. **High-impact `#8` penetrance & threshold revisions:** Please confirm the proposed revisions on **`CJD_PRNP`** (`1–3 OPRI` `[5,7]` → `uncertain`, `4-OPRI` `[8]` → `reduced_penetrance`, `≥5-OPRI` `[9,null]` → `pathogenic`, `[1,2]` → `contraction_pathogenic`; plus checking `emit.rs` `repcn` on fixed segment `r4`), **`FTDALS1_C9orf72`** (`25–60` → `uncertain`, `≥61` → `pathogenic` per `NBK268647`), **`SCA8_ATXN8OS`** (`71–1300` → `reduced_penetrance`, `≥1301` → `uncertain`), **`OPMD_PABPN1`** (`11` → `reduced_penetrance`, `≥12` → `pathogenic`), and **`OPDM1_LRP12`** (`50–84` → `reduced_penetrance` neurogenic CMT/HMN/SMA).
5. **Schema v1 vs v2 for `#17` ancestry & band-conditional priors:** Confirm keeping `allele_classes[].weight = 0` in schema v1 on `FXS_FMR1` and `HD_HTT` (while adding the missing structural classes: `9A9A6A9`, `cag_loi`/`cag_ccg_loi`/`ccg_loi`/`cag_doi`, polymorphic `HTT` `ccg`, and split `RFC1` `AAAGG_exp_benign` vs `AAAGG_exp_pathogenic`), and deferring `ancestry_weights` + `band_weights` to schema v2.
6. **Filing upstream `dashnowlab/STRchive` issues (`#7`):** Would you like any adjustments to the `#340` comment or Issue Drafts 1–4 before you post them upstream (especially Issue Draft 4 given active PR `#535`'s reCAPTCHA regression)?
7. **Follow-up pass on `INCOMPLETE` items (`#13/#15/#16` & `#8 Batch B`):** Should we run a short targeted completion pass to finish extracting `PMC5321495` (`CEL-HYB1` primers), `PMC7360652` / HPRC (`PLIN4` `29` vs `31` allele frequencies), and DDBJ `SAMD12`/`BEAN1` LRS accessions?

---

### 7.2 Consolidated List of Paywalled / Publisher-Restricted Full Texts & Non-XML Supplements Needed

All core sequence proofs and guideline thresholds above were verified from open-access PMC XMLs, NCBI Bookshelf (`GeneReviews`), GenBank, and UCSC/Ensembl APIs. To resolve the remaining granular sub-tables or archive primary PDFs, the following restricted full texts / non-XML supplements are needed:

| PMID (PMCID / DOI) | Title & Journal (Year) | Issue / Locus | Specific Data Needed |
|---|---|---|---|
| **`PMID:39140258`** (`10.1016/j.gim.2024.101239`) | *The frequency and clinical impact of synonymous HTT loss-of-interruption and duplication-of-interruption variants in a diverse HD cohort* — Genet Med (2024) | `#17` `HD_HTT` | Exact per-ancestry (`EUR, AFR, AMR, EAS, SAS`) HD cohort counts for `CAG-LOI`, `CCG-LOI`, `CAG-CCG LOI`, and `DOI`. |
| **`PMID:25606365`** (`PMC4298645`, XML restricted) | *Distribution of AGG interruption patterns within nine world populations* — Intractable Rare Dis Res (2014) | `#17` `FXS_FMR1` | Uniform 9-population AGG pattern table (incl. Latin American/AMR, Algerian, SE Asian cohorts). |
| **`PMID:25210937`** (`10.1038/gim.2014.106`) | *Fragile X full mutation expansions are inhibited by one or more AGG interruptions in premutation carriers* — Genet Med (2015) | `#17` `FXS_FMR1` | Cross-check `45–54` & `>90` CGG cells (`55–90` `n=1,273` already recovered via `PMC6300753` Table 4). |
| **`PMID:24875300`** (`10.1038/gim.2014.55`) | *Ethnic effect on FMR1 carrier rate and AGG repeat interruptions among Ashkenazi women* — Genet Med (2014) | `#17` `FXS_FMR1` | Exact `0/1/2/3 AGG` and `10A9A9` vs `9A9A9` breakdown in `N=326` Ashkenazi alleles. |
| **`PMID:29460498`** / **`PMID:26201449`** (`PMC4817952`, XML restricted) | *Huntington disease reduced penetrance alleles...* / *Personalized gene silencing therapeutics for Huntington disease* — Kay et al. (2015/2018) | `#17` `HD_HTT` | Multi-population `CAG × CCG` haplotype table across 15 global populations (EAS, SAS, AMR, EUR, AFR). |
| **`PMID:31104771`** (`PMC6556907`, XML restricted) | *Length of uninterrupted CAG, independent of polyglutamine size, results in increased somatic instability, hastening onset of Huntington disease* — AJHG (2019) | `#17` `HD_HTT` | Exact Enroll-HD/UBC counts of LOI vs DOI carriers. |
| **`PMID:33103729`** (`PMC7780484`, XML restricted) | *A novel RFC1 repeat motif (ACAGG) in two Asia-Pacific CANVAS families* — Brain (2020) | `#17` `CANVAS_RFC1` | Exact `EAS` and `AMR` gnomAD carrier percentages for `ACAGG_exp`. |
| **`PMID:37917284`** (`10.1007/s10048-023-00736-6`) | *Investigation of RFC1 tandem nucleotide repeat locus in diverse neurodegenerative outcomes in an Indian cohort* — Neurogenetics (2024) | `#17` `CANVAS_RFC1` | Per-motif allele counts in `N=564` Indian PCR controls and `N=1,029` IndiGen WGS genomes. |
| **`PMID:32939785`** (`10.1002/ana.25902`) | *Biallelic Intronic AAGGG Expansion of RFC1 is Related to Multiple System Atrophy* — Ann Neurol (2020) | `#17` `CANVAS_RFC1` | Per-motif PNR distribution in `N=203` Chinese controls. |
| **`PMID:35355059`** (`10.1093/brain/awab363`) | *Repeat conformation heterogeneity in cerebellar ataxia, neuropathy, vestibular areflexia syndrome* — Brain (2022) | `#17` `CANVAS_RFC1` | Nucleotide-level PacBio/ONT interruption purity table of Japanese `ACAGG_exp` and `AAGGG_exp` alleles. |
| **`PMID:32937144`** (`PMC7536611`, XML restricted) + OA non-XML figs/XLSX of **`PMID:40751262`** & **`PMID:39107278`** | *A Survey of Rare Epigenetic Variation in 23,116 Human Genomes...* — AJHG (2020); plus Akçimen 2025 Fig 1B/Table S3 & LaFlamme 2024 Fig 3C/Supp Data 2A | `#14` `EPM_CSNK1E` | Confirm base-level Sniffles2/IGV insertion coordinate inside `chr22:38317282-38317306` (Tract 1) before unstopping `EPM_CSNK1E`. |
| **`PMID:41959811`** (`10.64898/2026.03.27.26349107`) | *A 5' UTR CCG expansion in TBC1D7 causes oculopharyngodistal myopathy* — medRxiv (2026) | `#14`, `#8` `OPDM_TBC1D7` | Preprint PDF Table 1 & control histogram (`87–134` abstract vs `83, 87, 113, 137, 148` patient table & `≤60` controls). |
| **`PMID:29507423`** (`10.1038/s41588-018-0067-2`) | *Expansions of intronic TTTCA and TTTTA repeats in benign adult familial myoclonic epilepsy* — Nat Genet (2018) | `#13`, `#8` `FAME1/6/7` | Exact `SAMD12` Configuration 2 (`(TTTTA)exp(TTTCA)exp(TTTTA)exp`) clone sequences / DDBJ accession list. |
| **`PMID:27802312`** (`10.1159/000450617`) & **`PMID:26946345`** (`10.1053/j.gastro.2016.02.071`) | *VNTR Allele Frequency Distribution in CEL* — Pancreatology/Digestion (2016); *No Association Between CEL-HYB Hybrid Allele and Chronic Pancreatitis in Asian Populations* — Gastroenterology (2016) | `#15` `MODY8_CEL` | Per-length `3–23` European VNTR PMF table (`PMID:27802312`) and exact `CEL-HYB2` Asian breakpoint sequence (`PMID:26946345`). |
| **`PMID:35499779`** (`10.1093/brain/awac162`) & **`PMID:37145156`** (`10.1093/brain/awad145`) | *PLIN4* myopathy Chinese (`40–50` units) and Italian cohort letters — Brain (2022, 2023) | `#16`, `#8` `MRUPAV_PLIN4` | Primary verification of upper pathogenic bound (`50` units) and any unit-resolved ONT consensus sequences. |
| **`PMID:20179742`** / **`PMID:33795824`** / **`PMID:32684629`** / **`PMID:20208042`** / **`PMID:30554721`** / **`PMID:17236128`** / **`PMID:17089161`** / **`PMID:10839976`** / **`PMID:26220009`** | Archival PDFs of non-OA guidelines & primary papers (`SCAs` EMQN 2010, `FMR1` ACMG 2021, `HTT` ACMG 2021, `PHOX2B` ATS 2010, `XYLT1` LaCroix 2019, `DIP2B` 2007, `FOXL2` 2007, `HOXA13` 2000, `RUNX2` 2016) | `#8` Batch A & B | Thresholds already cross-verified via GeneReviews/OA papers; useful only if verbatim archival PDFs are desired. |
