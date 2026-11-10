# XLID_SOX3 — SOX3 polyalanine (GCN) tract, X-linked hypopituitarism / ID

Summary:
- First SOX3 polyalanine tract: 15 Ala encoded by a mixed GCN string; identical in hg19, hg38 and T2T (all normal, 15).
- STRchive interval (45 bp) is exactly the 15 Ala codons in every build; no boundary error.
- Pathogenic: expansion to 22-26 (PHPX >=22, XLID >=26 per STRipy) and contraction to 8 (deletion, PMID 21289259). Length model must be bidirectional.
- X-linked recessive: hemizygous males affected; engine needs sex-dependent copy number.
- Evidence: STRchive/criTRia Limited (3 families); ClinGen gene-level Moderate (XL) for SOX3-related pituitary deficiency, MONDO:0800474.
- Seed motif `reference_motif_reference_orientation` = GCN is wrong for a minus-strand gene; reference orientation is NGC (seed's own pathogenic ref motif). Overridden.
- Model: interrupted STR over the 4-codon GCN alphabet with a fixed reference codon string; protein consequence = Ala count.

## Identity
| Field | Value | Source |
|---|---|---|
| Gene / HGNC | SOX3 / HGNC:11199 | GeneFoundry hgnc_get_gene_cross_references |
| MANE Select | ENST00000370536.5 / NM_005634.3 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt | P41225 | GeneFoundry HGNC xref |
| Band / strand | Xq27.1 / minus | GeneFoundry hgnc_resolve_symbol; seed identity.gene_strand |
| Region | coding exon 1 (first polyAla tract) | seed identity.location_in_gene |
| Peptide (hg38, gene orientation, ±10 codons) | `SLPSGLLPPG[A15]SSPVGVGQRL` | UCSC hg38 sequence, translated (inferred frame, checked against tract flanks) |

## Coordinates
| Build | STRchive (0-based half-open) | UCSC check | Recommended (0-based half-open) | Ref allele |
|---|---|---|---|---|
| hg19 | chrX:139586481-139586526 (45 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chrX;start=139586451;end=139586556) 15 GCN (gene orient: GCC GCG GCC GCC GCC GCC GCT GCC GCG GCC GCA GCC GCT GCC GCC) | = STRchive | 15 (normal) |
| hg38 | chrX:140504316-140504361 (45 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chrX;start=140504286;end=140504391) 15 GCN (gene orient: GCC GCG GCC GCC GCC GCC GCT GCC GCG GCC GCA GCC GCT GCC GCC) | = STRchive | 15 (normal) |
| t2t | chrX:138816203-138816248 (45 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chrX;start=138816173;end=138816278) 15 GCN (gene orient: GCC GCG GCC GCC GCC GCC GCT GCC GCG GCC GCA GCC GCT GCC GCC) | = STRchive | 15 (normal) |

All three builds carry the identical 15-codon string with identical ±30 bp flanks (Gly upstream, Ser downstream). Boundaries exact.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | XLID with isolated GH deficiency (OMIM 300123); X-linked panhypopituitarism PHPX (OMIM 312000) | seed disease.omim |
| MONDO | 0010252, 0800474 (seed); GenCC also 0010712 | seed; GeneFoundry gencc_get_genes_curations |
| Orphanet | 67045 | seed disease.orphanet |
| Inheritance / mechanism | XR / LoF (aggresome formation, impaired transactivation, PMID 17127446) | seed |
| STRchive association / evidence | Mendelian / **Limited** (criTRia; 3 families) | seed disease.evidence; criTRia |
| ClinGen | Moderate, XL, MONDO:0800474 (gene-level) | GeneFoundry clingen_get_gene_validity CGGV:assertion_796f4ae7... |
| GenCC | Definitive for MONDO:0010252; Strong for PHPX | GeneFoundry gencc (release 2026-11-08) |
| PanelApp | 22 panels, max green | GeneFoundry panelapp_resolve_gene |
| HPO | seed list (19 terms; e.g. HP:0000871 Panhypopituitarism, HP:0001249 ID) | seed disease.hpo_terms |

## Ranges
Counting convention: number of alanine codons (any GCN) in the first polyAla tract; 1 unit = 3 bp.

| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive seed | 15 | - | 22-26 (expansion); contraction to 8 in notes only |
| GeneReviews NBK535148 repeat table (GeneFoundry genereviews_get_fulltext, live 2026-11-10) | 15 | - | 8 or 22-26 |
| STRipy | 15 | - | PHPX >=22; XLMR >=26 |
| Primary (PMID 12428212, 15800844, 21289259) | 15 | - | +11 Ala (26) XLID; +7 (22) PHPX; del 7 Ala (8) hypopituitarism |

**Chosen:** normal 15; pathogenic expansion 22-26; pathogenic contraction 8 (added as `length_model.contraction_pathogenic_max`). 16-21 and 9-14 unobserved/undefined.

## Motifs and interruptions
| Field | Seed | Verified |
|---|---|---|
| Gene-orientation motif | GCN | GCN (confirm) |
| Reference-orientation motif | reference: GCN; pathogenic: NGC | NGC (minus strand); override reference_motif to NGC |
| Interruptions | none listed | codon-level only: synonymous GCA/GCT within GCC/GCG string (protein is pure Ala) |

## Assays and callers
| Assay / caller | Applicability | Source |
|---|---|---|
| PCR + capillary sizing; Sanger | Standard for short coding GCN tracts (alleles < 100 bp) | GeneReviews NBK535148 general text |
| Short-read WGS/WES | Whole allele spanned by 150-bp reads; GC-rich, low exome coverage likely | (inferred) from tract length; NBK1126 notes low NGS coverage of GC-rich exon 1 for PABPN1 |
| Callers | ExpansionHunter / TRGT / GangSTR style spanning-read genotyping should suffice | (inferred); catalogue membership unverified |

## Modelling class
| Item | Value |
|---|---|
| Class | interrupted_str |
| Engine features | sex_dependent_copy_number, protein_consequence, bidirectional_length_model (contraction), segment_grammar |
| Grammar | `{"segments": [{"name": "polyAla", "kind": "body", "reference_codons": "GCC GCG GCC GCC GCC GCC GCT GCC GCG GCC GCA GCC GCT GCC GCC", "orientation": "gene"}]}` |
| Notes | Codon-level states; protein view is a pure Ala run. Contraction alleles must be samplable. |

## Gaps
- No population allele distribution checked (gnomAD/TR atlas not queried).
- ClinVar repeat variants not retrieved (GeneFoundry clinvar_search_variants timed out).
- Second SOX3 polyAla tract not modelled.

## Unverified
- Exact codon composition of expanded alleles (block duplication assumed).
- Whether 16-21 Ala alleles are benign.
