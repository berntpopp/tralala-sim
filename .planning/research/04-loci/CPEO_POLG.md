# CPEO_POLG — POLG exon 2 CAG (polyglutamine) tract, contested PD/CPEO risk

Summary:
- Gene orientation (CAG)10 CAA (CAG)2 = 13 Gln, then CCT (Pro); identical in hg19/hg38/T2T. Common allele is the '10' (pure CAG run).
- STRchive 41-bp interval overhangs 1 bp each side; overlay trims to the 39-bp polyQ codons. Seed ref_copies 13.7 -> 10 (pure CAG convention, matching benign 10).
- **Contested:** STRchive association_type = Mendelian + Risk + Modifier, evidence **Disputed**; inheritance not given. Studies are PD-risk and FRDA-onset modifier signals (non-10 alleles), not CPEO cohorts.
- ClinGen: no repeat curation; POLG gene-level only Leigh (Limited, AR) in this snapshot. GenCC adPEO1/arPEO1 Definitive/Strong are for coding variants, not this repeat.
- No pathogenic range exists; simulate as a polymorphic risk locus (non-10 alleles), never as a pathogenic expansion.
- Model: interrupted STR with a fixed CAA at position 11; STRipy has no POLG entry.

## Identity
| Field | Value | Source |
|---|---|---|
| Gene / HGNC | POLG / HGNC:9179 | GeneFoundry hgnc_get_gene_cross_references |
| MANE Select | ENST00000268124.11 / NM_002693.3 | GeneFoundry hgnc_get_gene_cross_references |
| UniProt | P54098 | GeneFoundry HGNC xref |
| Band / strand | 15q26.1 / minus | GeneFoundry hgnc_resolve_symbol; seed identity.gene_strand |
| Region | coding exon 2 (N-terminal polyQ) | seed identity.location_in_gene |
| Peptide (hg38, gene orientation, ±10 codons) | `SDPSDGQRRR[Q13]PQQPQVLSSE (Q13 = (CAG)10 CAA (CAG)2)` | UCSC hg38 sequence, translated (inferred frame, checked against tract flanks) |

## Coordinates
| Build | STRchive (0-based half-open) | UCSC check | Recommended (0-based half-open) | Ref allele |
|---|---|---|---|---|
| hg19 | chr15:89876819-89876860 (41 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr15;start=89876789;end=89876890) (CAG)10 CAA (CAG)2 gene orient (13 Q codons) | chr15:89876820-89876859 | 10 (normal) |
| hg38 | chr15:89333588-89333629 (41 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr15;start=89333558;end=89333659) (CAG)10 CAA (CAG)2 gene orient (13 Q codons) | chr15:89333589-89333628 | 10 (normal) |
| t2t | chr15:87088411-87088452 (41 bp) | [seq](https://api.genome.ucsc.edu/getData/sequence?genome=hs1;chrom=chr15;start=87088381;end=87088482) (CAG)10 CAA (CAG)2 gene orient (13 Q codons) | chr15:87088412-87088451 | 10 (normal) |

Identical across builds. Seed locus_structure (GCT2 GTT GCT10 in ref orientation) agrees with the sequence.

## Disease
| Field | Value | Source |
|---|---|---|
| Disease | PEO (OMIM 258450), Parkinson disease (OMIM 157640) | seed |
| MONDO | 0009783, 0024528 | seed; GenCC |
| STRchive association / evidence | **Mendelian, Risk, Modifier / Disputed**; inheritance '-' | seed; STRchive page |
| ClinGen | no repeat assertion (gene: Leigh Limited AR) | GeneFoundry clingen_get_gene_validity |
| GenCC | PEO Definitive/Strong (coding variants) | GeneFoundry gencc |
| GeneReviews | no passage on the CAG tract | GeneFoundry genereviews_search_passages (POLG CAG): no POLG hits |
| Literature | PMID 20399836, 22963882, 10196696 (PD, conflicting), 19043662 (FRDA onset) | seed |
| PanelApp | 60 panels, green (gene) | GeneFoundry panelapp_resolve_gene |

## Ranges
Counting convention: pure CAG units of the first run (the '10' allele); total Gln codons = run + 3.

| Source | Normal | Intermediate | Pathogenic |
|---|---|---|---|
| STRchive seed | 10 | - | none |
| STRipy | no entry | - | - |
| GeneReviews | not covered | - | - |
| PD literature (via seed) | 10/10 genotype | - | non-10 alleles as risk (contested) |

**Chosen:** normal = 10; any other length = 'risk (disputed)' label; no pathogenic class.

## Motifs and interruptions
| Field | Seed | Verified |
|---|---|---|
| Motif | CTG ref / CAG gene | confirm |
| Interruptions | locus_structure GCT2 GTT GCT(n) | CAA at codon 11 (gene orient); confirmed |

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
| Engine features | segment_grammar, protein_consequence, risk_allele_label |
| Grammar | `{"segments": [{"name": "CAG_body", "kind": "body", "unit": "CAG", "ref_count": 10}, {"name": "CAA", "kind": "fixed", "seq": "CAA"}, {"name": "CAG2", "kind": "fixed", "seq": "CAGCAG"}]}` |
| Notes | Use as a polymorphic polyQ benchmark; never emit 'pathogenic' truth labels. |

## Gaps
- ClinVar not retrieved (timeout).
- No STRipy entry; no population allele table extracted.
- Allele range of non-10 alleles (literature) not extracted.

## Unverified
- Exact allele sizes defined as 'risk' in PD papers (only via seed citations).
- ClinGen snapshot showing only Leigh for POLG looks incomplete.
