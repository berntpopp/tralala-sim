# 02 – Locus data sources: STRipy, STRchive, genotyper catalog formats, licences

**Summary**
- STRchive (82 loci, v2.28.0, repo commit 84a798a, 2026-10-29) is the better pack seed: flat JSON + JSON Schema, BED (0-based, half-open) coordinates for hg19/hg38/T2T on every locus, reference/pathogenic/benign/unknown motifs, an ordered `locus_structure`, benign/intermediate/pathogenic ranges, inheritance, ontology IDs and PMIDs. It ships ready-made catalogs for TRGT, EH, LongTR, STRaglr, STRanger, ATaRVa and STRkit for all three builds.
- STRipy (69 catalog loci) adds what STRchive lacks: 20 bp flanking sequences, per-superpopulation repeat-length histograms (1000 Genomes, 5,008 alleles) and a `RepeatType` class (Standard / ImperfectGCN / Nested / Replaced / VNTR). It has a public JSON API (`https://api.stripy.org/locus/{id}`) and a downloadable `catalog.json` in the GPL-3.0 stripy-pipeline repo.
- Neither source gives unit alphabets for heterogeneous VNTRs, Markov transition probabilities, length-model parameters, assay or protein-consequence data. For MUC1, STRchive has a single 61 bp "pathogenic motif" (the dupC unit), and both its ranges and its `ref_copies` are null. So the MUC1 pack must come from MucOneUp and the literature.
- The two sources' coordinates disagree by a few bp (FMR1 hg38: STRchive [147912049,147912111) vs STRipy/EH 147912050-147912110). Each pack must store coordinates per source with provenance and name one canonical value.
- Licences: STRchive data is **CC BY 4.0** and its code is MIT, so tralala **may redistribute** derived packs with attribution plus a note of changes. STRipy shows **no data licence or terms** anywhere I checked, and its code repos are GPL-3.0. So tralala should **not bundle** STRipy-derived compilations (flanks, histograms) and should fetch them at runtime or cite the primary literature. Format notes: the EH software is PolyForm Strict (non-commercial), so its catalog off-target lists must not be copied. TRGT's PacBio licence restricts the software to PacBio-generated data, which is a benchmarking caveat.

---

## 1. Per-locus data models

### 1.1 STRchive

Sources: `data/STRchive-loci.json` (array of 82 objects), `data/STRchive-loci.schema.json` (JSON Schema). Repo https://github.com/dashnowlab/STRchive, commit 84a798a36d63c9916faa7f6a47c683342c60ec85, CITATION.cff version 2.28.0 (2026-10-07). All 62 schema fields are required, but many are nullable.

| Group | Field(s) | Type / semantics (from schema) | RFC1 example (`CANVAS_RFC1`) | FMR1 example (`FXS_FMR1`) |
|---|---|---|---|---|
| Identity | `id`, `disease_id`, `gene` | `[disease_id]_[gene]` | CANVAS_RFC1, CANVAS, RFC1 | FXS_FMR1, FXS, FMR1 |
| Evidence | `evidence` | criTRia category (Definitive…Refuted) | ["Definitive"] | ["Definitive"] |
| Coords | `chrom`, `start_hg38`/`stop_hg38`, `start_hg19`/`stop_hg19`, `start_t2t`/`stop_t2t` | "BED style: 0-based, half-open"; a single `chrom` for all builds | chr4; hg38 39348424-39348483; hg19 39350044-39350103; T2T 39318077-39318136 | chrX; hg38 147912049-147912111; hg19 146993567-146993629; T2T 146176677-146176769 |
| Orientation | `gene_strand` (enum +/-), `location_in_gene` | | "-", "Intron 2" | "+", "5' UTR" |
| Motifs (ref strand) | `reference_motif_reference_orientation`, `pathogenic_motif_reference_orientation`, `benign_motif_reference_orientation`, `unknown_motif_reference_orientation`, `interruption_reference_orientation` | arrays of strings | ref [AAAAG]; path [AAGGG, ACAGG, AAAGG, CAGGG]; benign [AAAAG, AAAGGG]; 14 unknown | ref [CGG]; path [CGG]; interruptions [AGG, CTG] |
| Motifs (gene strand) | `*_motif_gene_orientation`, `interruption_gene_orientation` | reverse complement when the gene is on the − strand | path [CCCTT, CCTGT, CCTTT, CCCTG] | — |
| Structure | `locus_structure`: `[{motif, count, type}]`, with type ∈ {pathogenic_repeat, flank_repeat, internal_repeat, interruption}; at most one null count | ordered, 5'→3' on the + strand. "flank_repeat: must be outside the locus coordinates… order… determine the location"; "interruption: … must be within the locus coordinates" | [{AAAAG, 11, internal_repeat}, {AAGGG, null, pathogenic_repeat}] | [] (empty, so a simple repeat of the first ref motif is inferred) |
| HTT example | | | [{CAG,null,pathogenic_repeat},{CAACAG,1,interruption},{CCG,12,flank_repeat}] | |
| Ranges | `benign_min/max`, `intermediate_min/max`, `pathogenic_min/max` | integer repeat counts (of the first pathogenic motif) | 0-11 / 11-200 / 400-2750 | 5-44 / 45-200 / 201-2000 |
| Size | `motif_len`, `ref_copies` (hg38), `novel` (ref/novel) | | 5, 11.8, novel | 3, 20.6667, ref |
| Disease | `disease`, `disease_description`, `inheritance` (enum AD, AR, XLR, XLD, XD, XR, MT), `association_type` (Mendelian…), `mechanism`, `mechanism_detail`, `hpo_terms`, `age_onset*`, `prevalence*`, `details`, `detection`, `year` | free text with `[@pmid:…]` citations | AR, LoF, 38 HPO terms | XD, LoF/GoF |
| Cross-refs | `gard`, `genereviews`, `malacard`, `medgen`, `mondo`, `omim`, `omim_gene`, `orphanet`, `gnomad`, `stripy`, `tr_atlas`, `webstr_hg38`, `webstr_hg19` | arrays of IDs | mondo 0044720; omim 614575; stripy RFC1 | |
| Tags | `locus_tags`, `disease_tags` | controlled-ish vocab | motif_affects_penetrance, length_affects_onset… | |
| References | `references`, `additional_literature` | `pmid:…`, `doi:…`, `genereviews:…` | 19 refs | |

Other STRchive data:
- **Population frequencies:** none in the loci JSON. `data/plots/gnomad.json` (60 loci) holds, per locus and per XX/XY, gnomAD population labels with `values` (the percent in the pathogenic range, judging by its CI fields; inferred), `counts`, and `confidence_lower/upper_bounds`. These are not length histograms. `scripts/gnomad-json.py` flags some loci as unreliable (AFF2, ARX, NOTCH2NLC, TBP, …).
- **Reference alleles:** `data/ref-alleles/ref-alleles.{hg38,hg19,T2T-chm13}.txt` give, per locus, the STRchive and TRGT coordinate/motif rows and a 10 bp left flank, the segmented reference allele and a 10 bp right flank. FMR1 hg38: `GTGCGGCAGC | G CGG×10 AGG CGG×9 C | TGGGCCTCGA`. This is a good cross-check for pack flanks.
- **Off-target regions:** none.
- **MUC1 (`ADTKD_MUC1`):** hg38 155188505-155192239 (3,734 bp), hg19 155160981-155162030 (1,049 bp), T2T 154328121-154330802. Ref motif `GGCTNNGGGNGCGGTGGAGCCCGGGGCNGGNCTGNTNTCCGGGGCCGAGGTGACANCNTG` (degenerate consensus). The pathogenic motif is the 61-mer dupC unit. All ranges and `ref_copies` are null; `locus_structure` is []; strand −.

### 1.2 STRipy

Three access routes, all fetched 2026-11-10:

| Route | URL | Notes |
|---|---|---|
| Web locus page | https://stripy.org/database/RFC1 | The HTML comment says: "Feel free to scrap the data here by using element id-s, but there is also an api @ https://api.stripy.org". Shows hg38, hg19 and **hs1 (T2T)** coordinates. |
| REST API | `GET https://api.stripy.org/locus/{locus}`, `GET /compare/{locus}/{repeats}[/{repeats2}]` | Documented at https://stripy.org/docs. **No hs1 coordinates** and no flanks. `/compare` returns the literature range class and a population Z-score. There is no list endpoint (`/`, `/loci` return "Bad request"). |
| Catalog file | https://gitlab.com/andreassh/stripy-pipeline/-/raw/main/catalog.json (69 entries) | Richest: has flanks, `OfftargetRegions` and `PopulationData`. GPL-3.0 repo. |

`catalog.json` fields (union over 69 entries): `Locus`, `GeneOMIM`, `LocationRegion`, `LocationCytogenic`, `LocationCoordinates{hg38,hg19,hs1}`, `Motif`, `MotifPlusStrand`, `RepeatType`, `Diseases{<sym>:{DiseaseSymbol, DiseaseName, DiseaseOMIM, Inheritance, NormalRange{Min,Max}, IntermediateRange{Min,Max}|"NA", PathogenicCutoff}}`, `OfftargetRegions`, `FlankingSequences{Before,After}`, `GenomeExceptions`, `PopulationData{AFR,AMR,EAS,EUR,SAS,All:{Repeats:"csv", Counts:"csv"}}`.
- `RepeatType` counts: Standard 42, ImperfectGCN 12, Nested 9, VNTR 4, Replaced 2.
- RFC1 is split into `RFC1:AAGGG` and `RFC1:ACAGG`.
- `OfftargetRegions` is `{}` for all 69 entries. STRipy's off-target handling lives in its server and EH tooling, not in this file (for example, `reference/XYLT1/variant_catalog_extended.json` uses `"OfftargetRegions": ["GCC:0-600"]` against a decoy contig).

RFC1 example (catalog.json, abridged):
```json
{"Locus":"RFC1:AAGGG","GeneOMIM":"102579","LocationRegion":"Intron","LocationCytogenic":"4p14",
 "LocationCoordinates":{"hg38":"chr4:39348424-39348485","hg19":"chr4:39350044-39350105","hs1":"chr4:39318077-39318138"},
 "Motif":"AAGGG","MotifPlusStrand":"AAGGG","RepeatType":"Replaced",
 "Diseases":{"CANVAS":{"DiseaseSymbol":"CANVAS","Inheritance":"AR","NormalRange":{"Min":0,"Max":0},
   "IntermediateRange":"NA","PathogenicCutoff":"400"}},
 "OfftargetRegions":{},"FlankingSequences":{"Before":"AGAGCAAGACTCTGTTTCAA","After":"CATGTTCTAAAGAGAATAGC"},
 "GenomeExceptions":"","PopulationData":{"All":{"Repeats":"0","Counts":"5008"}, "...":"..."}}
```
FMR1 (catalog.json): hg38 `chrX:147912050-147912110`, hg19 `chrX:146993568-146993628`, hs1 `chrX:146176678-146176768`, `RepeatType` Standard. It has two diseases: FXTAS (Normal 6-40, Intermediate 41-54, `PathogenicCutoff` "55-200") and FXS (`PathogenicCutoff` "201"). `PopulationData.AFR.Repeats` = "10, 11, 12, 17, …, 51" with matching `Counts`.

API differences: API `Inheritance` is spelled out ("Autosomal recessive"; the catalog uses "AR"). `PathogenicCutoff` is an integer plus `PathogenicComparison` ("gte"; RFC1 page JS has `CHNG3:"eq"`). `IntermediateRange` is `null` instead of "NA". `Motif` is an array for RFC1. `GenomeExceptions` (NIPA1) is `{"hg19":{"Motif":"CGC","MotifPlusStrand":"CGC"}}`. Population data comes from STRipy's own genotyping of 1000 Genomes (docs page: "Population data is acquired by genotyping 1000 Genomes Project cohort"). Population outlier means Z ≥ 3.718.

Coordinate convention: not stated in the STRipy docs (unverified). STRipy hg38 FMR1 equals Illumina EH's hg38 catalog `ReferenceRegion` exactly (`chrX:147912050-147912110`), and EH documents that field as 0-based half-open. So STRipy is probably EH-style 0-based half-open (inferred). The 0-based start makes the UCSC links on STRipy pages start+1.

### 1.3 Source disagreements (examples)

| Locus / field | STRchive | STRipy | Note |
|---|---|---|---|
| FMR1 hg38 region | [147912049, 147912111) 62 bp | 147912050-147912110 (60 bp) | STRchive includes a partial unit on each side (ref-allele `G CGG… C`) |
| RFC1 hg38 region | [39348424, 39348483) | 39348424-39348485 | |
| FMR1 normal / pathogenic | benign 5-44, intermediate 45-200, pathogenic ≥201 (premutation folded into "intermediate") | normal 6-40, intermediate 41-54, FXTAS 55-200, FXS ≥201 | STRipy keeps per-disease ranges; STRchive keeps one range set per locus/disease record |
| RFC1 normal | benign 0-11, intermediate 11-200 | normal 0-0 (the pathogenic motif is absent) | The two count different motifs |

Recommendation: tralala picks canonical repeat boundaries itself from the reference sequence and records both sources' numbers in provenance. Per the brief, that choice is recorded per field.

---

## 2. Mapping: source field → tralala locus-pack field

Legend: **C** = STRchive, **S** = STRipy (catalog.json unless stated), **—** = neither source.

| Pack section | Pack field (proposed) | STRchive source | STRipy source | Gap / note |
|---|---|---|---|---|
| identity | `id` | `id` | `Locus` | Use STRchive ids; keep `stripy_id` as an xref |
| identity | `gene`, `hgnc_id` | `gene` | `Locus`, `GeneOMIM` | HGNC id from neither source (use GeneFoundry/HGNC); STRanger output has `HGNCId: null` |
| identity | `xrefs{omim,mondo,orphanet,medgen,gard,genereviews,webstr,tr_atlas,gnomad}` | same-named arrays | `DiseaseOMIM` | |
| identity | `diseases[{name, symbol, inheritance, mechanism, onset}]` | `disease`, `disease_id`, `inheritance`, `mechanism`, `age_onset*` | `Diseases.*.{DiseaseName, DiseaseSymbol, Inheritance}`, API `Onset` | STRchive has one disease per record; STRipy is multi-disease |
| identity | `repeat_class` (str/interrupted/replacement/vntr) | derive from `locus_structure`, `novel`, `motif_len` | `RepeatType` | Mapping (inferred): Standard→str, ImperfectGCN→str with interruptions (GCN codon alphabet), Nested→interrupted/multi-motif, Replaced→motif replacement, VNTR→vntr |
| coordinates | `builds.{hg19,hg38,chm13}.{chrom,start,end}` (0-based half-open) | `chrom`, `start_*`/`stop_*` | `LocationCoordinates.{hg19,hg38,hs1}` | Store both sources; STRipy API lacks hs1 |
| coordinates | `strand` | `gene_strand` | — (S gives `MotifPlusStrand` vs `Motif`) | |
| coordinates | `location_in_gene` | `location_in_gene` | `LocationRegion`, `LocationCytogenic` | |
| flanks | `flanks.{left,right}` per build | 10 bp in `data/ref-alleles/*.txt` (not in the JSON) | `FlankingSequences.{Before,After}` (20 bp, build not stated, hg38 inferred) | tralala should extract flanks of configurable length from the reference FASTA at pack build time; both sources are only cross-checks |
| unit alphabet | `units[{id, seq, role}]` | `reference_/pathogenic_/benign_/unknown_motif_reference_orientation`, `interruption_reference_orientation` | `Motif`/`MotifPlusStrand` (+ `GenomeExceptions` per build) | **Gap: heterogeneous VNTR unit alphabets** (e.g. MUC1 X/A/B/…/C units) are in neither source; STRchive MUC1 has only a degenerate consensus and the dupC 61-mer |
| Markov transitions | `transitions[from][to] = p` | — | — | **Gap: neither source.** At most, motif sets imply which states exist. Pure STR = one self-loop (p from the length model). Probabilities come from literature, long-read assemblies or MucOneUp config |
| structure grammar | `structure.prefix / body / suffix` | `locus_structure` order and type: `flank_repeat` before/after `pathogenic_repeat` → prefix/suffix with fixed `count`; `internal_repeat`/`interruption` → body states | — | Only 23 loci have a structure (types: 23 pathogenic_repeat, 12 flank_repeat, 10 internal_repeat, 2 interruption); empty means a simple repeat |
| length model | `length.{benign,intermediate,pathogenic}.{min,max}` | `benign_min/max`, `intermediate_min/max`, `pathogenic_min/max`, `ref_copies` | `NormalRange`, `IntermediateRange`, `PathogenicCutoff` (+ `PathogenicComparison`) | Ranges are thresholds, not a distribution |
| length model | `length.population_distribution` | `data/plots/gnomad.json` (pathogenic-range carrier % only) | `PopulationData.*.{Repeats,Counts}` histograms (1000G) | **Gap: no parametric model**. STRipy histograms are the only empirical normal-allele length data and carry an uncertain licence (§4) |
| variant catalog | `variants[{id, type, units, count_range, pathogenic}]` | pathogenic/benign/unknown motif lists + ranges; RFC1 tags | `RFC1:AAGGG` / `RFC1:ACAGG` split | Point variants inside units (e.g. MUC1 dupC) in neither source as structured data |
| assay module | `assay{type, primers, expected_products}` | `detection` (free text) | — | **Gap** |
| protein-consequence module | `protein{transcript, frame, motif_aa, consequence}` | `mechanism`, `mechanism_detail`, `location_in_gene` (free text) | `LocationRegion` "Coding" | **Gap** (use UniProt/VEP via GeneFoundry) |
| off-target regions | `offtarget_regions[]` per build (for EH emission) | — | `OfftargetRegions` (all empty) | **Gap**; Illumina's EH catalog has them but under PolyForm Strict (§4) |
| provenance | `provenance[{field, source, version/commit, url, licence, retrieved}]` | `references`, `additional_literature`, `evidence`; CITATION.cff version | page DOIs (e.g. Cortese 2019 doi:10.1038/s41588-019-0372-4) | Every pack field needs an entry (brief) |

---

## 3. Genotyper catalog formats and truth emission

STRchive generates all catalogs from the loci JSON with `scripts/make-catalog.py`. Files are named `data/catalogs/STRchive-disease-loci.{hg38,hg19,T2T-chm13}.{TRGT.bed, expansionhunter.json, longTR.bed, straglr.bed, stranger.json, atarva.bed(.gz), strkit.bed, general.bed, ucsc.bed/.bb}`. Per `data/catalogs/README.md`, hg38 is the master and the other builds are derived. Catalog record counts differ: EH 82, STRanger 80 (it drops loci with no size thresholds).

### 3.1 ExpansionHunter variant catalog (JSON)
Spec: https://github.com/Illumina/ExpansionHunter/blob/master/docs/04_VariantCatalogFiles.md

- The file is a JSON array of locus records.
- `LocusId`: unique.
- `LocusStructure`: a restricted regex. Allowed pieces are `(CAG)*`, `(CAG)+`, `(C|T)` (SNV), `(CAGT|CGTTG)` (swap) and `(CTGGC)?` (indel), separated by literal interrupting sequence. IUPAC codes appear in practice (Illumina RFC1 uses `(AARRG)*`).
- `ReferenceRegion`: "0-based half open reference coordinates … `chrom:start-end`". It is an array when the locus has more than one variant.
- `VariantType`: `Repeat` | `RareRepeat` | `SmallVariant`. It is an array when `ReferenceRegion` is.
- `VariantId`: optional. By default it is `<LocusId>_<region>`.
- `OfftargetRegions`: only used for `RareRepeat`.

STRchive hg38 entries (verbatim):
```json
{"LocusId":"CANVAS_RFC1","LocusStructure":"(AAAAG)*(AAGGG)*",
 "ReferenceRegion":["chr4:39348424-39348479","chr4:39348479-39348483"],"VariantType":["Repeat","Repeat"]}
{"LocusId":"FXS_FMR1","LocusStructure":"(CGG)*","ReferenceRegion":"chrX:147912049-147912111","VariantType":"Repeat"}
```
Illumina's own hg38 FMR1 entry is `ReferenceRegion` `chrX:147912050-147912110`, `RareRepeat`, with 214 `OfftargetRegions`; HTT is `(CAG)*CAACAG(CCG)*` with `VariantId` `["HTT","HTT_CCG"]`. STRchive emits no `OfftargetRegions` and no `RareRepeat`.

The STRanger flavour (`*.stranger.json`) adds `VariantId`, `PathologicRegion`, `HGNCId`, `InheritanceMode`, `DisplayRU`, `Disease`, `NormalMax`, `PathologicMin`, `Gene`. Missing thresholds are filled as PathologicMin = NormalMax + 1 or NormalMax = PathologicMin − 1 (catalog README).

### 3.2 TRGT repeat definition (BED)
Spec: https://github.com/PacificBiosciences/trgt/blob/main/docs/repeat_files.md

Each line has four columns: `chrom start end INFO`. The 4th column holds `ID=<unique>;MOTIFS=<m1,m2,…>;STRUC=<TR>`. Note that the BED key is **`ID`**; `TRID` is the corresponding INFO key in TRGT's VCF output. Every motif used in `STRUC` must appear in `MOTIFS`. `STRUC` is "required, although it is not currently used by TRGT" and is "typically set to `STRUC=<TR>`". The spec warns against redundant motif sets (C/ACC/ACCAC). Coordinates are 0-based BED (inferred from BED convention and the matching STRchive coordinates).

STRchive hg38 (verbatim):
```
chr4	39348424	39348483	ID=CANVAS_RFC1;MOTIFS=AAAAG,AAGGG,ACAGG,AAAGG,CAGGG,AAAGGG;STRUC=<TR>
chrX	147912049	147912111	ID=FXS_FMR1;MOTIFS=CGG;STRUC=<TR>
chr1	155188505	155192239	ID=ADTKD_MUC1;MOTIFS=<61-mer dupC>,<degenerate ref 60-mer>,<60-mer>;STRUC=<TR>
```
T2T: `chr4 39318077 39318136 ID=CANVAS_RFC1;…`, `chrX 146176677 146176769 ID=FXS_FMR1;…`.

`make-catalog.py` (around lines 200-265) behaves as follows. MOTIFS = the structure motifs, then pathogenic, reference and benign motifs (deduplicated); interruptions are dropped. The region is extended to cover `flank_repeat` coordinates. An optional `struc_type='motif'` emits `(CAGG)n(CAGA)10(CA)5`, and RFC1 gets the special `<RFC1>` (TRGT HMM).

### 3.3 Other STRchive catalog outputs (hg38 RFC1 / FMR1)
| Tool | Columns | RFC1 | FMR1 |
|---|---|---|---|
| LongTR | chrom, **start+1 (1-based)**, end, motifs, id | `chr4 39348425 39348483 AAGGG,ACAGG,AAAGG,CAGGG,AAAAG,AAAGGG CANVAS_RFC1` | `chrX 147912050 147912111 CGG FXS_FMR1` |
| STRaglr | chrom, start, end, motif, id, id | `chr4 39348479 39348483 AAGGG …` (pathogenic sub-region only) | `chrX 147912049 147912111 CGG …` |
| ATaRVa | chrom, start, end, motif, motif_len, id (+ a record per flanking repeat) | `chr4 39348479 39348483 AAGGG 5 CANVAS_RFC1` | `chrX 147912049 147912111 CGG 3 FXS_FMR1` |
| STRkit | chrom, start, end, `ID=…;MOTIF=<first pathogenic>` | `…ID=CANVAS_RFC1;MOTIF=AAGGG` | `…ID=FXS_FMR1;MOTIF=CGG` |
| general BED | header `#chrom start stop id gene reference_motif… pathogenic_motif… pathogenic_min inheritance disease` | | |

For benchmarking, tralala should emit truth catalogs with the **same IDs and coordinates as the STRchive catalog of the build used**. Then callers can run on STRchive's catalogs unchanged, and truth joins on `ID`/`LocusId`. Note that STRchive's own warning applies: "The specific coordinates and motifs chosen can affect genotyping accuracy."

### 3.4 Truth VCF requirements (inferred from tool output specs)
- **TRGT-comparable truth** (spec https://github.com/PacificBiosciences/trgt/blob/main/docs/vcf_files.md):
  - One record per locus. `POS` = the 1-based position of the padding base (equal to the BED start). `REF` = padding base + full reference region. `ALT` = padding base + full haplotype allele sequences.
  - INFO `TRID`, `END`, `MOTIFS`, `STRUC`.
  - FORMAT `GT` phased (`hap1|hap2`, which tralala knows exactly), `AL` (bp lengths), `MC` (motif counts in `MOTIFS` order, `_`-joined), `MS` (segmentation `idx(start-end)_…`), `AP` (purity).
  - Allele-level FORMAT fields follow allele-index order, not phased-GT order (spec text).
  - The full sequences also allow truvari / sequence-level comparison (inferred).
- **EH-comparable truth** (spec https://github.com/Illumina/ExpansionHunter/blob/master/docs/06_OutputVcfFiles.md):
  - Symbolic `<STRn>` ALTs. INFO `SVTYPE=STR;END;REF=<ref units>;RL;RU;REPID`. FORMAT `GT`, `CN` (e.g. `2/349`), plus a CI that should equal the CN for truth.
  - One record per `VariantId` for multi-variant loci (e.g. RFC1 AAAAG and AAGGG segments).
  - Copy number must be counted for the specific `RU`. For motif-replacement alleles this means per-segment counts, which tralala can compute from its Markov state path (inferred).
- Both formats need: the build and contig names matching the catalog (`chr` prefix), the sample name, and a header noting the tralala config fingerprint (inferred).

---

## 4. Licences and terms

| Item | Licence / terms (quoted) | Where | Consequence for tralala |
|---|---|---|---|
| STRchive code | "MIT License — Copyright (c) 2023 Harriet Dashnow" | `LICENSE`, https://github.com/dashnowlab/STRchive/blob/main/LICENSE | Compatible with tralala's MIT licence; keep the notice if any code is copied (none planned) |
| STRchive data / content | README: "STRchive by Harriet Dashnow is licensed under CC BY 4.0" (http://creativecommons.org/licenses/by/4.0/). Site footer: "Research use only. The content on and linked from this website does not constitute professional medical guidance. Licensed under CC BY 4.0" | `README.md` line 10; https://strchive.org/about | **Redistribution of derived packs is allowed** with attribution, a licence link and a note of changes. Data files stay CC BY 4.0 (do not relabel them MIT) |
| STRchive citation | CITATION.cff: "If you use this resource, please cite the paper below." Hiatt L, Weisburd B, Dolzhenko E, Rubinetti V, Avvaru AK, VanNoy GE, Kurtas NE, Rehm HL, Quinlan AR, Dashnow H. *STRchive: a dynamic resource detailing population-level and locus-specific insights at tandem repeat disease loci.* Genome Med 17, 2025. doi:10.1186/s13073-025-01454-4 | `CITATION.cff` | Cite it in docs and the pack provenance |
| STRipy website, API, data | **No licence or terms found.** Checked `/`, `/about`, `/docs`, `/database/RFC1`, `/expansionhunter-catalog-creator`; `/terms` returns 404. The only statement is the HTML comment "Feel free to scrap the data here … there is also an api @ https://api.stripy.org". Citation: Halman A, Dolzhenko E, Oshlack A. *STRipy: A graphical application for enhanced genotyping of pathogenic short tandem repeats in sequencing data.* Hum Mutat 2022, doi:10.1002/humu.24382 (title/authors from memory, unverified; DOI from the site) | stripy.org | **Ambiguous.** Permission to access is implied, but there is no grant to redistribute. Do not bundle STRipy-only content (flanks, histograms, RepeatType) in shipped packs. Fetch at runtime (`tralala pack fetch --source stripy`), or use only to cross-check, with citation |
| STRipy code + `catalog.json` | GNU GPL v3 ("GNU GENERAL PUBLIC LICENSE Version 3, 29 June 2007") in `LICENSE` of stripy-pipeline, stripy-client, stripy-server (the GitLab API shows `license: null`, but the file is present) | https://gitlab.com/andreassh/stripy-pipeline | `catalog.json` sits in a GPL repo. Bundling a derived copy could pull GPL obligations onto that file (inferred). Same answer: runtime fetch, not redistribution. Facts such as thresholds from cited papers can be re-sourced from the primary literature |
| 1000 Genomes underlying STRipy histograms | Public data (unverified here) | — | Re-deriving histograms ourselves from public assemblies would avoid the STRipy question (future work) |
| ExpansionHunter software / Illumina catalogs | "PolyForm Strict License 1.0.0" ("Any noncommercial purpose is a permitted purpose"; it bars distributing changes or new works based on the software) | https://github.com/Illumina/ExpansionHunter/blob/master/LICENSE.txt | Emitting the **format** is fine (inferred: formats are not copyrightable). Do **not** copy Illumina's `OfftargetRegions` lists into packs |
| TRGT software | PacBio Software License: "You may only use the Software to process or analyze data generated on a PacBio instrument or otherwise provided to you by PacBio." | https://github.com/PacificBiosciences/trgt/blob/main/LICENSE.md | Emitting the format is fine (inferred). **Running TRGT on tralala-simulated reads may fall outside this licence** (unverified legal reading); flag this for the benchmarking design |

**Attribution text to ship with STRchive-derived packs** (CC BY 4.0 §3(a) needs creator, licence notice, a link and an indication of changes):
> Locus data derived from STRchive (https://strchive.org, https://github.com/dashnowlab/STRchive, version 2.28.0, commit 84a798a) by Harriet Dashnow et al., licensed under CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). Modified by tralala: fields remapped to the tralala locus-pack schema and supplemented with other sources. Cite: Hiatt L. et al., Genome Medicine 2025, doi:10.1186/s13073-025-01454-4.

Ambiguity to note: the repo-root `LICENSE` (MIT) nominally covers the "Software", while the README declares STRchive CC BY 4.0. Treating the data as CC BY 4.0 satisfies both.

---

## Provenance of this document
- STRchive: shallow clone of https://github.com/dashnowlab/STRchive at 84a798a (2026-10-29). Files read: `data/STRchive-loci.json`, `data/STRchive-loci.schema.json`, `data/catalogs/*`, `data/catalogs/README.md`, `data/ref-alleles/ref-alleles.hg38.txt`, `data/plots/gnomad.json`, `scripts/make-catalog.py` (lines 200-265), `README.md`, `CITATION.cff`, `LICENSE`; plus https://strchive.org/about.
- STRipy: https://stripy.org/{database/RFC1, database/FMR1, docs, about, expansionhunter-catalog-creator}; https://api.stripy.org/locus/{RFC1, FMR1, NIPA1}; https://api.stripy.org/compare/FMR1/30; GitLab andreassh/stripy-{pipeline, client, server} (`LICENSE`, `catalog.json`, `README.md`, `examples/vntr.bed`, `reference/XYLT1/variant_catalog_extended.json`). All fetched 2026-11-10.
- Tool specs: the EH docs 04/06 and `variant_catalog/hg38/variant_catalog.json`; TRGT `docs/repeat_files.md`, `docs/vcf_files.md`, `LICENSE.md`.
