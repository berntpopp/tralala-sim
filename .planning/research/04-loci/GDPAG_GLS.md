# GDPAG_GLS: GLS 5' UTR GCA/CAG (glutaminase deficiency)

**Summary**
- GLS (HGNC:4331), plus strand, 5' UTR. MANE Select ENST00000320717.8 / NM_014905.5.
- The STRchive intervals are exact. hg19/hg38 are (GCA)16 and T2T is (GCA)14; both are normal.
- STRchive calls the motif CAG; STRipy and the literature call it GCA. These are rotations of the same cyclic motif, and the tract phase starts with G.
- Pathogenic alleles are 680-1500 units (2-4.5 kb, GC-rich), all from 3 probands. Disease is AR: homozygous, or the expansion plus an SNV.
- Benign maximum conflicts: STRchive 38, STRipy 26. I chose 38.
- MONDO: STRchive uses the umbrella MONDO:0600001. OMIM 618412 maps to the specific MONDO:0032733. ClinGen is Definitive (AR) on the umbrella term.

| Identity | Value | Source |
|---|---|---|
| HGNC | HGNC:4331, glutaminase, 2q32.2 | GeneFoundry hgnc_get_gene |
| MANE | ENST00000320717.8 / NM_014905.5 | hgnc_get_gene |
| Region / strand | 5' UTR, plus | seed; STRipy |

## Coordinates (0-based half-open)
| Build | STRchive | Sequence | Copies | Normal? |
|---|---|---|---|---|
| hg19 | chr2:191745598-191745646 | (GCA)16 = G (CAG)15 CA | 16 | yes |
| hg38 | chr2:190880872-190880920 | same | 16 | yes |
| T2T | chr2:191369982-191370024 | (GCA)14 | 14 | yes |

Verified via the UCSC API with ±40 bp. STRipy coordinates are the same. There are no boundary errors.

## Disease
| Field | Value | Source |
|---|---|---|
| MONDO | STRchive MONDO:0600001 (glutaminase deficiency). The OMIM 618412 xref is MONDO:0032733 (GDPAG) | mondo_resolve_disease OMIM:618412 |
| Orphanet | ORPHA:557056 spastic ataxia-dysarthria due to glutaminase deficiency | orphanet_resolve_disease |
| Inheritance | AR (homozygous or compound heterozygous) | seed; HPO OMIM:618412 |
| Mechanism | LoF: transcriptional silencing via histone changes | seed |
| ClinGen | Definitive (AR), MONDO:0600001, 2021-07-09 | clingen_get_gene_validity CGGV:assertion_1eedd351... |
| GenCC | 0600001 Definitive; 0032733 Strong | gencc_get_genes_curations |
| HPO | delayed speech and language 3/3 (OMIM:618412) | hpo_get_phenotypes_for_gene |
| PanelApp | 15 panels, max green | panelapp_get_panels_for_genes |
| Key papers | GCA repeats in Chinese ataxia cohorts, PMID 39699045; original report, PMID 30970188 | pubtator_search_literature; seed |

## Ranges (units = GCA copies)
| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive | 5-38 (inferred, per STRchive) | none | 680-1500 |
| STRipy | 5-26 | none | >=680 |
| **Chosen** | 5-38 | none | >=680 (agree) |

Reason for 38: STRchive says its benign range is inferred, so the wider bound avoids mislabelling normal alleles.

## Motifs and interruptions
GCA (gene = reference orientation; CAG rotation in STRchive). The tract is pure in all builds. STRchive says expanded alleles can be "complex"; their structure is unknown.

## Assays and callers
| Item | Value | Source |
|---|---|---|
| Assays | Exome is unreliable. Short-read genome flags the expansion; RP-PCR confirms; OGM or long-read sizes it | seed notes.detection |
| Callers | Short read: ExpansionHunter/GangSTR. Long read: TRGT/Straglr/LongTR | inferred |

## Modelling
| Class | Engine features |
|---|---|
| pure_str | biallelic or compound-het genotype preset; long GC-rich alleles (2-4.5 kb) |

## Gaps
- No population length distribution was found.
- The structure of "complex" expanded alleles is unknown.
- ClinVar search timed out.

## Unverified
- None.
