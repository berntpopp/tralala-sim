# EIEE1_ARX (ARX polyalanine, pA1 (first polyalanine tract), coding exon 2)

Summary (<=10 lines):
- ARX pA1: 16 Ala (48 bp) in all builds; STRchive boundaries exact. STRchive ref_copies 14.7 is wrong (16). X-linked; pA2 sits 84 bp away, so pack both tracts in one haplotype grammar.
- Motif is codon-degenerate GCN (GCA/GCC/GCG/GCT, all Ala). Model it as a codon unit alphabet with the reference codon string as template.
- Pathogenic alleles are small in-frame expansions, often duplications of a fixed reference codon window, so sample them as catalog alleles.
- Model class: **interrupted_str**; engine features: codon_alphabet, in_frame_dup_of_ref_window, sex_dependent_copy_number, multi_tract_locus, protein_consequence.
- GeneFoundry used: hgnc, clingen, gencc, mondo, orphanet, genereviews, clinvar, hpo, panelapp, pubtator (tools and IDs below).
- Overlay: overlays/EIEE1_ARX.overlay.json (seed commit 84a798a3).

## Identity
| Field | Value | Source |
|---|---|---|
| HGNC | HGNC:18060 ARX (Xp21.3) | GeneFoundry hgnc_resolve_symbol HGNC:18060 |
| MANE Select | ENST00000379044.5 / NM_139058.3 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt | Q96QS3 | same |
| Strand | - | seed identity.gene_strand; confirmed by reading frame |
| Region | pA1 (first polyalanine tract), coding exon 2 | seed identity.location_in_gene; sequence |

## Coordinates (0-based half-open)
| Build | STRchive | Verified | Ala codons | Result | Source |
|---|---|---|---|---|---|
| hg19 | chrX:25031766-25031814 | chrX:25031766-25031814 | 16 | exact | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chrX;start=25031766;end=25031814) |
| hg38 | chrX:25013649-25013697 | chrX:25013649-25013697 | 16 | exact | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chrX;start=25013649;end=25013697) |
| t2t | chrX:24597886-24597934 | chrX:24597886-24597934 | 16 | exact | [UCSC](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chrX;start=24597886;end=24597934) |

Reference codons (hg38, gene orientation): `GCGGCAGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCAGCGGCCGCC`
No non-Ala interruptions in any build; the tract is bounded by non-Ala codons on both sides.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | Early-infantile epileptic encephalopathy | seed disease.disease |
| MONDO | MONDO:0010632 | GeneFoundry mondo_resolve_disease (OMIM xref) |
| OMIM | 308350, 300419 | seed disease.omim |
| Orphanet | ORPHA:1934 / ORPHA:182079 | GeneFoundry orphanet_resolve_disease |
| Inheritance | XR | seed; ClinGen/STRipy |
| Mechanism | LoF | seed disease.mechanism |
| ClinGen (gene level) | Definitive XL MONDO:0100062 (CGGV:assertion_3a535...); Definitive XL MONDO:0100148 (CGGV:assertion_ccf3a...) | GeneFoundry clingen_get_gene_validity |
| GenCC | MONDO:0010632 DEE1: Strong (1 submitter); MONDO:0010654 Partington syndrome: Supportive (1); MONDO:0100062 genetic DEE: Definitive (2); MONDO:0100148 XL complex NDD: Definitive (2); MONDO:0010317 XLID with/without seizures, ARX-related: Moderate (1) | GeneFoundry gencc_get_genes_curations (2026-11-08) |
| STRchive/criTRia evidence | Definitive | seed disease.evidence |
| ClinVar | c.441_464dup (pA2) is in ClinVar (see PRTS_ARX); search for the pA1 insertion timed out (GeneFoundry clinvar_search_variants). | GeneFoundry clinvar_search_variants |
| PanelApp | green on 22 panels | GeneFoundry panelapp_get_panels_for_genes |
| HPO | seed list confirmed present in HPO gene annotations | GeneFoundry hpo_get_phenotypes_for_gene |

## Ranges (unit = contiguous Ala codons)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 10-16 | - | 17-27 |
| STRipy ARX_1 | 16 | - | >=23 (DEE1); >=18 (MRXARX) |
| criTRia / literature | 16 | - | 23 (+7, c.333_334ins(GCG)7, legacy c.304ins(GCG)7, PMID 17331656); longer expansions in Ohtahara (PMID 17668384, size unverified) |

**Chosen:** STRchive: benign 10-16, pathogenic 17-27. STRipy's >=23 is the DEE1-specific cutoff; the STRchive locus covers the whole ARX spectrum.

## Motifs and variants
| Item | Value | Source |
|---|---|---|
| Unit alphabet | GCA, GCC, GCG, GCT (all Ala); reference orientation NGC on '-' strand | seed motifs; GeneReviews NBK1427:0044 |
| Reference composition (hg38) | {'GCG': 12, 'GCA': 2, 'GCC': 2} | UCSC sequence |
| pA1 +7 Ala (16->23) | NM_139058.3:c.333_334ins(GCG)7 (legacy c.304ins(GCG)7) | critria_curation |
| pA1 longer expansion (Ohtahara) | in_frame_insertion | references |

## Assays and callers
| Method | Note | Source |
|---|---|---|
| Targeted PCR + fragment analysis / Sanger | standard | seed notes.detection |
| Short reads | tract < read length, but GC-rich dropout | GeneReviews NBK1423:0036; seed notes |
| Long reads | spans tract | PMID 39900460 (inferred for this locus) |
| Callers | ExpansionHunter/GangSTR/HipSTR, TRGT/LongTR | (unverified per locus) |

## Modelling
| Class | Engine features | Note |
|---|---|---|
| interrupted_str | codon_alphabet, in_frame_dup_of_ref_window, sex_dependent_copy_number, multi_tract_locus, protein_consequence | X-linked (XR): one copy in 46,XY, two in 46,XX; heterozygous females usually mild/unaffected (seed disease.age_onset for PRTS). pA2 (PRTS_ARX) lies 84 bp away (hg38 25013529-25013565) on the same haplotype, so both tracts must be simulated in one segment grammar: [flank][pA2 body][84 bp fixed][pA1 body][flank] in reference orientation. |

## Gaps
- ARX pA3/pA4 polyalanine tracts are not STRchive loci; not modelled
- No population allele-length distribution recorded (gnomAD ARX_1 link in seed not fetched)

## Unverified
- Exact Ohtahara expansion size in PMID 17668384
- STRchive pathogenic_min 17 has no primary source I could check
- ClinVar record for pA1 +7 (search timed out)
- STRipy used as cross-check only (api.stripy.org)
- Per-locus caller catalog membership
