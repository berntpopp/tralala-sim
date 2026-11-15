# MUC1 decisions: unit sequences, transitions, length model, MucOneUp preprint numbers

Covers GitHub issues #1, #2, #3 and #18. Research only: no pack or code was edited.
Date: 2026-11-12. Pack state: `packs/ADTKD_MUC1/pack.json` v0.1.0. Its units match MucOneUp `config.json` at e85ccdf, which is the same as MucOneUp HEAD 940f8ee for L, R and S.

**Summary**
- **#1:** R and S in the pack are correct. VNtyper has the wrong sequence for both. **L in the pack is wrong.** The pack follows the Vrbacká dictionary, which has an extra `A49G`. Wenzel 2018, which defined L, gives the sequence VNtyper uses, and Vrbacká lists that same sequence under the name **T**. MucOneUp 0.50.1 (#201) "fixed" L in the wrong direction.
- **#2:** Vrbacká et al. publish 215 per-allele unit strings (202 unique) on GitHub, `pristanna/muc1repeats/VNTR_alleles.txt`. They are already in the `fit-transitions` input format (space-separated symbols). The repo has **no licence**, and the strings come from patients, so per AGENTS.md rule 5 they cannot be committed. A trial fit shows the work is feasible: 66 states and 156 observed transitions, against 36 units and 65 transitions in the pack.
- **#3:** No public, licence-clear, frequency-weighted MUC1 length table was found. GeneReviews gives only a range (20-125). The Wenzel 2018 structures (CC BY 4.0) support a small pmf (37 alleles after removing duplicates within families) and a two-component mixture fit, both given below. The better sources are Vrbacká Fig. 2B (557 alleles, plot only) and the mucin pangenome (572 haplotypes, CC BY, supplement not retrieved). Both need the user.
- **#18:** I got the full text and supplement of the preprint (bioRxiv JATS XML and media-1.pdf, CC BY). Only the capture penalty 0.39 appears in it. "1,043 exomes", the 1.4 VNTR:flank ratio, the NanoSim factor 0.325 and `madritsch2025_r10` do **not** appear. The "1.40:1" in the paper is a different quantity, a NanoSim allelic ratio.
- Side finding: the pack still carries MucOneUp's wrong Olinger PMID `32647000` (variants `dupA`, `insG`, `delinsAT`). The correct PMID is **32450155**, confirmed through Europe PMC.

---

## #1 Unit sequences L, R, S

### Sources checked
| Source | What | Licence | Access |
|---|---|---|---|
| Wenzel et al. 2018, Sci Rep 8:4170, PMID 29520014, PMC5843638 | **Defines** 5C, L, M, N, O, P, Q, R, S (Fig. 5 shows all 60-mers, Results text gives the SNPs) | CC BY 4.0 | Full text and Fig. 5 image read |
| Kirby et al. 2013, Nat Genet, PMID 23396133, PMC3901305 | Original letter code (A-K and so on, Supp. Fig. 2). Does not define L-S | NPG author manuscript | Main text read. Supplement docx not opened |
| Vrbacká et al. 2025 bioRxiv 10.1101/2025.09.06.673538 (PMC12458345), JASN 2026 PMID 41961547 | Extends the code to 78/80 units. Dictionary in `github.com/pristanna/muc1repeats` @74a8bab (`repeat_list.md`, `repeat_dictionary.py`) | Preprint CC BY-NC-ND. **GitHub repo has no licence** | Text and Fig. 3 (low resolution) read. Repo files read |
| MucOneUp `config.json` (HEAD 940f8ee and e85ccdf) | Same as the pack | MIT | Local |
| VNtyper `reference/MUC1_motifs_Rev_com.fa`, same as `berntpopp/vntyper-data/seeds/` | Reverse complement. Compared after reverse-complementing | MIT | Local and GitHub |

### Table (1-based positions in the gene-orientation unit, X = canonical)
| Unit | Wenzel 2018 Fig. 5 (defining source) | Pack / MucOneUp / Vrbacká dictionary | VNtyper (reverse-complemented) | Diff | Verdict |
|---|---|---|---|---|---|
| L | `GCCCACGGTGTCACCTCAGCCCCGGACACCAGGCCGGCCCCGGGCTCCACCGCCGCCCCA` (X + G18A + C55G) | `GCCCACGGTGTCACCTCAGCCCCGGACACCAGGCCGGCCCCGGGCTCCGCCGCCGCCCCA` (X + G18A + **A49G** + C55G) | `…GGGCTCCACCGCCGCCCCA` (X + G18A + C55G) | pos 49: pack G, VNtyper and Wenzel A | **VNtyper and Wenzel are correct. The pack is wrong.** The Vrbacká dictionary stores the Wenzel L sequence as **T** |
| R | `GCCCACGGTGTCACCTCGGCCACGGACACC…` (X + C22A) | identical to Wenzel | X + **C20G** + C22A | pos 20: pack C, VNtyper G | **Pack and Wenzel are correct. VNtyper is wrong** |
| S | `GCCCACGGTGTCACCTCGGCCCCGGAGAGCAGG…CCCCCGCA` (X + C27G + C29G + C58G) | identical to Wenzel | X + **G18A** + C27G + C29G + C58G | pos 18: pack G, VNtyper A | **Pack and Wenzel are correct. VNtyper is wrong** |
| all other 31 shared units | — | identical in pack, MucOneUp, Vrbacká and VNtyper | identical | none | consistent |

Quotes from Wenzel 2018 (Results, "Identification of novel repeat variants"):
> "Three of these repeat variants include the following non-synonymous SNPs on relative repeat position 7G > A (p.G3S), position 22C > A (p.P8T), position 40C > A (p.P14T) termed Q, R, and N. In addition three novel repeat variants with synonymous SNPs were found, which were termed L (rel. position 18G > A, p.P6=), O (rel. position 42G > A, p.P6=), and P (36G > A, p.P6=). The remaining repeat variants 5C, M and S consist of previously described SNPs in a novel combination. […] variant S three non-synonymous known SNP´s at relative positions 27C > G (p.D9E), 29C > G (p.T10S), and 58C > G (p.P20A)."

Fig. 5 legend: "Nucleotide sequence differences to the canonical repeat variant 'X' are highlighted in dark grey."

The figure resolves L. The text names only the novel G18A, and Fig. 5 shows L on the H background (C55G). Nothing is highlighted at 49 in the figure, and no unit in Wenzel 2018 carries a change at position 49.
- R: the text gives a single change, C22A, which the figure confirms. VNtyper's extra C20G would also be a missense change (A7G), and neither source mentions one.
- S: the text and figure list exactly 27/29/58. Position 18 is G.

Supporting evidence from the Vrbacká data itself (inferred): in the 215 published allele strings, `T` (Wenzel L) occurs 10 times and Vrbacká's `L` occurs **0 times**. The dictionary entry L with 49G may be a transcription slip, or a separate unit that was never observed. I cannot tell which from public material.

Provenance note: VNtyper's L, R and S have looked like this since the file first appeared (commit 47d72b6, 2024-10). In that version the other units marked their SNPs in lowercase, but L, R and S had no marks, which suggests they were added by hand. MucOneUp 0.50.1 (CHANGELOG, test `test_shipped_units_match_vrbacka_dictionary`) moved R and S to the right values and L to the wrong one.

### Recommendation
1. Pack: set `units.L` to the Wenzel 2018 Fig. 5 sequence (G at 49 becomes A), and cite Wenzel 2018 Fig. 5 (CC BY 4.0) for `/units` L-S and 5C. Keep R and S. Impact is negligible: L appears once in the Wenzel structures, and the transition matrix is unchanged.
2. If the pack adopts the Vrbacká alphabet (#2), import Vrbacká `L` under a new symbol, or leave it out because it has no observations. **Do not** let Vrbacká `L` overwrite Wenzel L. Vrbacká `T` becomes an alias of Wenzel `L`.
3. Upstream fixes, for the user to do since both are the user's repos: in VNtyper / vntyper-data, fix R (pos 20 back to C) and S (pos 18 back to G) and keep L. In MucOneUp, revert L to Wenzel (#201 follow-up) and update the test.
4. Add a pack-level check that pins L, R and S to the Wenzel Fig. 5 strings, with the figure as provenance.

---

## #2 Extending the alphabet and refitting transitions

### Public structure sets
| Source | Count | What is public | Licence | Real-person data? | Usable for `fit-transitions` |
|---|---|---|---|---|---|
| Wenzel 2018 (MucOneUp `data/examples/vntr_database.tsv`, from Fig. 4) | 44 alleles, 22 individuals, 16 families, 35 unique structures (37 after removing duplicates within families) | unit strings with pedigree IDs | CC BY 4.0 (paper). The tsv sits in an MIT repo | yes (patients, published) | **already used** (current matrix) |
| Vrbacká 2025/2026, `pristanna/muc1repeats/VNTR_alleles.txt` @74a8bab | 215 lines, 202 unique, length 34-106, 80 distinct tokens incl. mutated units (`X:59dupC` …) | unit strings, one allele per line, space-separated. No counts, no IDs | **none declared** (all rights reserved by default; EU database right may apply). Paper CC BY-NC-ND | yes (patients and 21 healthy volunteers) | yes, after renaming symbols |
| T2T-CHM13 | 1 haplotype, 45 units | reference sequence | public reference | reference genome | yes (already decoded in 04-loci/MUC1.md) |
| Plender et al. 2026 mucin pangenome, medRxiv 10.64898/2026.07.01.26356476, PMC13345508 | 572 haplotypes (HPRC/HGSVC), 140 distinct MUC1 alleles, ancestry-labelled | lengths and haplogroups in supplement `media-1.xlsx` (not retrieved: PMC and medRxiv returned HTML). Code repo `plendere/mucin_pangenome` has no licence and no data | paper CC BY | public consented assemblies | lengths certainly. Unit strings only if decoded from the assemblies ourselves |
| HPRC/HGSVC assemblies directly | about 470 to 570 haplotypes | sequence | HPRC open access | yes (consented public) | yes with a fuzzy unit decoder (not built; 04-loci Gap 5) |
| Gamaarachchi 2025 Cornetto, PMID 41285770 | 20 haplotypes (40-83 units) | assemblies | CC BY-NC-ND | yes | possible, small |
| Wenzel 2026 VNTRtools, Kidney Int, PMID 42498060 | 78 individuals | not checked | CC BY | yes | unknown whether strings are published |

### Feasibility (trial fit on the Vrbacká strings, scratch only, nothing committed)
- Format: one allele per line with space-separated symbols. This is exactly the planned `tralala fit-transitions` input.
- Renames needed: `4'`→`4p`, `6'`→`6p`. Vrbacká `6` and `6'` have the same sequences as pack `6` and `6p`, checked. Mutated tokens `U:edit` collapse to the base unit U. The `X:33_34ins18` in-frame 78-mer either collapses to X or becomes its own unit.
- After collapsing: 66 states. 35 of them are not in the pack: `4''`, `4'''`, `7'`, `T`, `aC`… `bL`. 156 distinct transitions, against 65 in the pack.
- Spot check against the pack matrix (Vrbacká unique alleles vs pack): X→X 0.753/0.749, X→A 0.106/0.105, A→B 0.431/0.443, B→X 0.757/0.753, C→X 0.885/0.798, **V→6 0.534/0.333**, V→6p 0.344/0.396, 3→4p 0.059/0.028. The body agrees well. The terminal block differs.
- **The grammar breaks** on the Vrbacká data. 7 alleles go X→6 with no V, one goes X→6p. `7'`, `aO` and `aS` replace 7. `bD` replaces 6. The pack's fixed suffix `V → 6|6p → 7 → 8 → 9` would reject these. The fitter must either make the suffix a sub-chain or report rejected alleles. A hard error, not a silent drop, per rule 7.
- Of the 8 units the pack cannot reach: W (7×) and O (1×) become reachable. aH and bJ appear only as mutated carriers (1× each), so collapsing makes them reachable. 5C, K, M and S still have 0 observations in the Vrbacká strings. They are also absent from the Wenzel tsv, so their only evidence is the unit definition (Wenzel Fig. 5, Vrbacká Fig. 3), and they will stay unreachable under any fit.
- Caveat on weighting: the list holds *unique* alleles, so common alleles count once. Unique-allele counts suit transitions (structural diversity) better than they suit lengths (see #3).

### Recommendation
- Fit v0.2 transitions on Vrbacká + Wenzel + T2T together, removing duplicate structures. Commit **only the fitted matrix** with provenance (source URL, commit 74a8bab, sha256 of the input file, the renaming map), never the allele strings themselves (rule 5). Keep the input outside the repo, for example fetched at fit time into a scratch directory.
- First get written permission or a licence from the Vrbacká authors (repo owner `pristanna`) to publish a derived transition table under CC BY 4.0. The user may already have this contact.
- Add the 35 or more new unit sequences from `repeat_list.md` only with the same permission, since sequences of 60-mers are facts but the curated list is the authors' work. Use Wenzel names where they exist (L = Vrbacká T).
- Longer term, decode the HPRC/HGSVC haplotypes for a population, non-patient matrix with ancestry labels.

---

## #3 Length model

### What is public
| Source | Data | Form | Licence |
|---|---|---|---|
| GeneReviews NBK153723:0041 | "The normal number of 60-mer VNTRs comprising a VNTR domain ranges from 20 to 125." | range only | GeneReviews terms (cite) |
| Kirby 2013 | "many (20-125) copies" | range only | — |
| Wenzel 2018 | 44 alleles (37 after removing duplicates within families), 42-85 units | per-allele (Fig. 4 → tsv) | CC BY 4.0 |
| Vrbacká 2025 Fig. 2B | 557 alleles | **density plot only**. Peaks at about 35 and about 72 on its axis (the axis may exclude the 9 fixed units; inferred from a +9 offset to the allele list, so confirm). Short peak is taller | CC BY-NC-ND |
| Vrbacká GitHub list | 202 unique alleles, 34-106 | unique structures (no allele frequencies) | none declared |
| Plender 2026 | 572 haplotypes, longest MUC1 allele 7,408 bp (about 123 units); haplogroups with different medians | supplement, not retrieved | CC BY |
| MucOneUp preprint SM2 | benchmark model Normal(mean 50, SD 17) clipped to [20,150], "chosen to span the empirical PacBio … distribution reported by Vrbacká et al. (2026)" | parameters | CC BY |

**Where the bimodality comes from.** The allele strings show it. Short alleles (about 42-52 units including units 1..9) and long alleles (about 69-85) share the same prefix (`1-2-3-4-5-C-X-D-E-C…`) and the same suffix. They differ by copies of large internal blocks (for example `X…X-A-A-B-X…X-G-A-B`). That fits length classes that arise from duplication or deletion of higher-order blocks rather than single-unit slippage. Plender 2026 adds that "short, intermediate, and long VNTR alleles have arisen and persisted over evolutionary timescales and can therefore be genetically tracked through haplogroup structure". This is an interpretation, not a cited mechanism. One consequence is that length and structure are coupled, so independent length × first-order chain is a known approximation (04-loci Gap: joint length-by-structure).

**Weighting matters.** In unique-allele lists the long mode dominates (Vrbacká unique: 125 long vs 77 short), while the frequency-weighted Fig. 2B shows the short mode dominating. So the Vrbacká unique list must **not** be used as a length pmf.

### Proposal (count convention = units 1..9 inclusive, as in the pack)
**Option A, recommended now:** an `empirical` pmf from the Wenzel 2018 structures, with duplicates within each family removed (n = 37). CC BY 4.0, so a derived aggregate is fine with attribution, and no individual-level data enters the repo.
```json
{"42":0.027,"43":0.1081,"44":0.1892,"46":0.027,"50":0.027,"51":0.0541,"52":0.027,
 "69":0.027,"70":0.0811,"75":0.027,"76":0.0541,"77":0.0811,"78":0.027,"79":0.0541,
 "80":0.027,"82":0.0811,"83":0.0541,"85":0.027}
```
Provenance: Wenzel 2018 Fig. 4 via MucOneUp `data/examples/vntr_database.tsv` @940f8ee, deduplicated by (family, structure). Limits: European ADTKD families only, and gaps (no mass at 53-68 or outside 42-85). Probabilities are rounded, so the pack loader must renormalise or the values must be adjusted to sum to exactly 1.

**Option B, smoother:** a two-component Gaussian mixture fitted by EM to the same 37 lengths, discretised on [20,125] (mass below 5e-4 dropped, renormalised). Parameters: w = 0.459 / 0.541, μ = 45.41 / 77.50, σ = 3.22 / 4.70.
```json
{"36":0.0008,"37":0.0019,"38":0.004,"39":0.0079,"40":0.0139,"41":0.0223,"42":0.0325,"43":0.0431,
 "44":0.0518,"45":0.0565,"46":0.0561,"47":0.0505,"48":0.0412,"49":0.0306,"50":0.0206,"51":0.0126,
 "52":0.007,"53":0.0035,"54":0.0016,"55":0.0007,"64":0.0007,"65":0.0013,"66":0.0023,"67":0.0038,
 "68":0.006,"69":0.009,"70":0.0129,"71":0.0177,"72":0.0232,"73":0.0291,"74":0.0349,"75":0.04,
 "76":0.0437,"77":0.0458,"78":0.0458,"79":0.0437,"80":0.04,"81":0.0349,"82":0.0291,"83":0.0232,
 "84":0.0177,"85":0.0129,"86":0.009,"87":0.006,"88":0.0038,"89":0.0023,"90":0.0013,"91":0.0007}
```
(sum 0.9999 after rounding). For comparison, the same EM on the Vrbacká unique lengths gives w = 0.381 / 0.619, μ = 44.23 / 77.85, σ = 3.68 / 7.00. The modes agree. The weights must not be reused (see weighting above).

**Named alternatives to keep:**
- `muconeup_parity`: the current `truncated_normal` (mean 60, sd 27.5, [20,130]).
- `muconeup_benchmark`: Normal(50, 17) clipped to [20,150] (preprint SM2).

Neither the schema nor the engine needs a mixture kind. The mixture ships as a precomputed `empirical` pmf.

**Upgrade path:** refit Option A/B on Plender 2026 MUC1 lengths (CC BY, population, ancestry-stratifiable), or on Vrbacká's frequency-weighted 557 lengths (Fig. 2B source data or Supp. Table 1), when either is available.

---

## #18 MucOneUp preprint numbers (doi 10.64898/2026.05.08.723876)

Full text: bioRxiv JATS `…/2026.05.08.723876.source.xml`. Supplement: `…/DC1/embed/media-1.pdf`. Both CC BY, v1 dated 2026-05-12. The supplement says the software version was **v0.44.4**.

| Number in 01-muconeup.md | Where it comes from | What the preprint says | Status |
|---|---|---|---|
| Capture penalty 0.39 | `stages/alignment.py`, `config.json:573`, docs | SM1: "a Twist Bioscience Exome v2 empirical capture profile plus a configurable VNTR capture-efficiency penalty (factor 0.39). This penalty is platform-specific…". Main text: "empirically derived penalty" | **confirmed** (value) |
| "from 1,043 CerKiD Twist v2 exomes" | `docs/guides/vntr-capture-efficiency.md:28,38,315` (re-derived in v0.44.0) | not mentioned anywhere in the main text or supplement | **unverified in paper**. Docs only. Derived from a real patient cohort (aggregate number, fine to cite as "MucOneUp docs") |
| VNTR:flank ratio 1.4 (`vntr_to_flanking_ratio`) | `config.json`, `docs/reference/configuration.md:497` | not in the paper. The only "1.40" is "reducing naive allelic bias from 3.27:1 to 1.40:1" for the NanoSim diploid split, a different quantity | **not in paper. Do not conflate** |
| Ratio about 3.5 (docs) | `vntr-capture-efficiency.md:82-100` | not in the paper | docs only |
| NanoSim factor 0.325 | `config.json:521` (added 2025-10, #34) | not in the paper. SM1: the NanoSim mode "was not used in the benchmark experiments" | **not in paper** |
| PCR preset `madritsch2025_r10` (α 9.27e-5, e_max 0.95, 25 cycles; slope −0.056/unit, R² 0.85, 9 R10.4.1 libraries PRJEB92208) | `pcr_bias.py:33-42`, added 2026-09-24 (f2e452e) | **postdates the preprint.** SM1 gives only the form E(L) = E_max·exp(−αL) with no values | **not in paper**. Calibration is MucOneUp's own fit to ENA PRJEB92208, not a number from Madritsch 2025 |
| 34 units | — | main text: "34 distinct repeat units" (v0.44.4). The pack has 36 (aH, bJ added in 0.50.0) | consistent for that version |
| X→X ≈ 0.7489 | `config.json` | main text "transition probability ∼0.7489" | **confirmed** (pack 0.74889) |
| Length model | `config.json:190-196` | SM1: "bounded normal distribution (default range 20-130…)". Benchmark used Normal(50,17) clipped to [20,150] | **confirmed**. Adds the benchmark alternative |
| hg38 region chr1:155188487-155192239 | `config.json:44` | SM2 "hg38: chr1:155188487-155192239" | **confirmed** (equals pack start0+1..end) |
| Transitions from Wenzel 2018 | — | "parameterized from the long-read-resolved MUC1 VNTR alleles reported by Wenzel et al. (2018)". Composition check on 28 categories (Fig. S9, Table S7) | **confirmed** |

Consequence for packs and assay profiles: cite 0.39 as "MucOneUp preprint SM1 (Twist v2)". Cite 0.325, 1.4 and `madritsch2025_r10` as **"MucOneUp code/docs @commit"**, not as the paper. If the 1,043-exome derivation and the PCR slope should count as peer-citable, they need a citable record, such as a supplement revision or a Zenodo note.

---

## QUESTIONS FOR THE USER
1. **L (#1):** do you agree to revert L to the Wenzel 2018 Fig. 5 sequence (A at 49) in the pack and in MucOneUp, and to fix R (pos 20 back to C) and S (pos 18 back to G) in VNtyper / vntyper-data? Do you know where Vrbacká's dictionary `L` (49G) came from? Is it an observed unit, or a slip?
2. **Vrbacká data licence (#2):** can you get written permission from the Prague group (Vrbacká, Živná, Kmoch) to publish a *derived* transition matrix and the 60-mer unit list under CC BY 4.0? Do you have Supplementary Table 1 (502 alleles with counts, or 205 unique) from Vrbacká 2025/2026?
3. **Length data (#3):** can you provide frequency-weighted MUC1 lengths, either Vrbacká Fig. 2B source data (557 alleles) or the Plender 2026 supplement `media-1.xlsx` (MUC1 lengths per haplotype and ancestry)? Does the Fig. 2B x-axis count the 9 fixed units or not?
4. **Default length model:** should the default be Option A (raw Wenzel pmf), Option B (Wenzel mixture), or the preprint benchmark Normal(50,17)? Should the MucOneUp model stay as a named parity alternative?
5. **Grammar:** Vrbacká alleles with no V (X→6) and replaced terminal units (`7'`, `aO`, `aS`, `bD`) break the fixed suffix. Should the suffix become a fitted sub-chain, or should these alleles be rejected with an error?
6. **#18:** is there a citable source for the 1,043-exome penalty derivation, the 1.4 ratio and the NanoSim 0.325 factor, for example an unpublished CerKiD analysis or a planned v2 supplement? Or should packs cite them as "MucOneUp docs @commit"?
7. **Rule 5:** confirm that committing fitted aggregates (pmf and matrix) derived from patient structures is acceptable, while the per-allele strings stay out of the repo.

---

## v0.2.0 design 4.3: dupC units and ins25bp start (2026-11-15)

Checked against Saei et al. 2023 (iScience, PMID:37456840, PMC10338300), Table S3 (`mmc4.xlsx`), whose
Kestrel rows give motif, POS, REF and ALT in reverse-complement motif coordinates. Motifs were matched to pack
units by sequence.

- **dupC units: widened to every unit with the 7-C tract at 53-59** (5, B, D, K, M, N, O, P, Q, R, W, X;
  MucOneUp allows X only). dupC is the extra C of that tract (Kirby 2013, PMID:23396133), and Table S3
  assigns dupC calls to many such motifs, W among them (16 rows) and 5. Kestrel's motif assignment is a best k-mer
  match, so the table does not limit the set; the sequence rule does. **W is included**: it has the same tract
  and Table S3 calls dupC in it. Port correction 4 (`tools/port_muconeup.py`).
- **ins25bp: start 31 stays; the caller fork's `ins25bp_saei` (start 30) is wrong.** Table S3 reports the
  25-bp insertion as motif J (5 rows), A and N at POS 30, `T` > `T` + `GTGTCCGGAGCCCGGGGCCGGCCTG`.
  Applying that record to the reverse-complemented unit and converting back gives exactly the pack edit
  `{start: 31, del_len: 0, ins: CAGGCCGGCCCCGGGCTCCGGACAC}` on J, A and N; start 30 gives a different
  sequence. The fork likely took the reverse-complement POS as the coding start.
- `allowed_units` of ins25bp (A, B, J, K, N, S, X) is left as is: the paper attests J, A and N, and does not
  rule out the others (builder's call, design 4.3: the sim copy is canonical).
