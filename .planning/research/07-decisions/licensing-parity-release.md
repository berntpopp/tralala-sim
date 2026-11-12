# 07 – Decisions: licensing (#4, #5), parity (#36), release (#42), citations (#43, #19)

Research date 2026-11-12. These are not legal opinions. Each section gives the findings with sources, a
recommendation, and questions only the user can answer.

---

## #4 TRGT licence

### Findings

- **Current licence.** The licence is the *Pacific Biosciences Software License Agreement*,
  `LICENSE.md` (https://github.com/PacificBiosciences/trgt/blob/main/LICENSE.md). GitHub reports it
  as `NOASSERTION`, and bioconda labels it "Pacific Biosciences Software License".
  - §3: "You may only use the Software to process or analyze data generated on a PacBio instrument
    or otherwise provided to you by PacBio."
  - §2 allows "install, copy, use, distribute in binary form only, and host".
  - §6: any Feedback, including bug reports, "shall be owned by PacBio".
  - §7 is a confidentiality clause, §11 an indemnification clause, and §14 sets California law.
  - It has **no** clause on benchmarking or publication, neither a ban nor a permission.
- **History: the licence changed.** `LICENSE.md` has one commit, 2b523103 "Code release"
  (2023-11-02). Before that the repo had `LICENSE.txt` (checked at eb42ed26). That file is
  BSD-3-Clause-Clear-style ("Redistribution and use in source and binary forms ... are permitted",
  no patent grant) and has no restriction on the kind of data.
  - Releases v0.1.0 to **v0.5.0** (2023-09-18) were published under the old file.
  - Releases v0.7.0 (2023-12-11) to v5.1.0 (2026-06-10) come under the PacBio SLA.
- **Strict reading.** Simulated reads are neither "generated on a PacBio instrument" nor "provided
  by PacBio". Running current TRGT on tralala reads is therefore **outside the licence grant**. This
  holds even for HiFi-like profiles. The README also says "research use only".
- **Emitting catalogues is fine.** tralala writes its own `catalogs/trgt.bed` from its own packs. A
  file format is not PacBio's Software, and no PacBio file is copied. Shipping TRGT-format
  catalogues needs no permission.
- **Catalogue licences:**

  | Catalogue | Licence | Source |
  |---|---|---|
  | STRchive data | CC BY 4.0 (code MIT) | README of github.com/dashnowlab/STRchive |
  | Adotto "Repeat catalogs for TRGT" | CC BY 4.0 | Zenodo 8329210, API `license: cc-by-4.0` |
  | Broad tandem-repeat-catalog | MIT | github.com/broadinstitute/tandem-repeat-catalog |
  | `repeats/*.bed` in the TRGT repo | presumably the PacBio SLA | file sits in the SLA-covered repo; do not copy |

- **Related licence: ExpansionHunter.** tralala's end-to-end check uses ExpansionHunter. Its
  licence is PolyForm Strict 1.0.0 (changed 2022-12-08), which allows non-commercial use only. That
  covers academic benchmarking, but nobody should redistribute ExpansionHunter or use it
  commercially through tralala.

### Recommendation

1. Keep the current state: emit TRGT-format catalogues and truth, and **do not run TRGT** in CI or
   in the repo benchmark.
2. Lead the paper benchmark with tools under permissive or OSI licences (LongTR, straglr, STRkit,
   ATaRVa; check each licence before use) plus ExpansionHunter (non-commercial).
3. Ask PacBio in writing for permission to run TRGT on simulated reads and to publish the results.
   - Ask at the maintainers' contact or support@pacb.com, **not** in a public GitHub issue. Under
     §6, anything posted there becomes PacBio-owned "Feedback".
   - Run TRGT only if PacBio says yes in writing, and record the permission in `docs/adr/` or
     `docs/benchmark.md`.
4. Fallback: TRGT ≤ v0.5.0 is under the permissive pre-2023 licence and can legally be run. Two
   drawbacks: it is outdated (≥ 2 years, pre-v1 output format), and reviewers may call it a straw
   man. Use it only as a footnote comparison, if at all.

### QUESTIONS FOR THE USER
- Q4.1 Do you, or your institute's PacBio account contact, want to send the permission request?
  Your Charité / BIH tech-transfer office may also have to review the SLA itself (§11
  indemnification, §14 California law) before anyone accepts it.
- Q4.2 If PacBio says no or does not answer, is a paper benchmark without TRGT acceptable?
- Q4.3 Do you want the TRGT v0.5.0 fallback at all?

---

## #5 STRipy data licence

### Findings

- **Site terms.** `https://stripy.org/terms` and `/terms-of-use` return HTTP 404. `/about` and
  `/database` load but state no licence. They only say to cite the paper and give a contact:
  "For questions or feedback, please contact the developer via https://andreash.org/contact".
- **Pipeline repo.** https://gitlab.com/andreassh/stripy-pipeline is GPL-3.0-only (GitLab API and
  `LICENSE`), last active 2026-10-30. Its `catalog.json` (flanks, `PopulationData`) is distributed
  inside that GPL repo, so it reaches us under GPL-3.0.
- **Paper.** Halman A, Dolzhenko E, Oshlack A. *Hum Mutat* 2022;43(7):859-868,
  doi:10.1002/humu.24382. Crossref gives the licence as **CC BY-NC 4.0**, so its figures and tables
  must not go into CC BY packs.
- **Population histograms.** These are STRipy's own genotyping of 1000 Genomes, so they are the
  authors' work product. Under EU database rights (sui generis) a bulk extraction is risky even
  where single facts are free.
- **Why the licences clash.** GPL-3.0 data cannot be relicensed as CC BY 4.0, so it cannot enter the
  current packs (`LICENSE-DATA`).

### Recommendation

1. Keep the policy: use STRipy for cross-checks only and never bundle it. Single literature facts
   (thresholds, coordinates) are fine if they are cited to the **primary paper**, not to STRipy.
2. Ask the authors (email below) for written permission to redistribute flanks and per-population
   histograms under CC BY 4.0 with attribution.
3. Fallback if they do not reply, at no permission cost: put STRipy-derived data in a separate,
   opt-in overlay with `licence: GPL-3.0-only` (the pack schema has a per-pack SPDX field) and keep
   it out of the CC BY packs. This needs a `LICENSE-DATA` note. Fetching from the API at run time
   is not an option: it would break the pure-core and determinism rules.

### Draft email (do not send; to Andreas Halman via https://andreash.org/contact or his institutional address, cc Alicia Oshlack)

> Subject: Permission to reuse STRipy locus flanks and population data in an open simulator
>
> Dear Dr Halman,
>
> I develop tralala (https://github.com/berntpopp/tralala-sim), an open-source (MIT) simulator of
> diploid tandem-repeat haplotypes and sequencing reads with full truth tracking. It is used to
> benchmark repeat genotypers. Its locus definitions ship as data packs under CC BY 4.0.
>
> STRipy (Halman, Dolzhenko & Oshlack, Hum Mutat 2022) would greatly improve these packs. We are
> most interested in the 20 bp flanking sequences and the per-superpopulation repeat-length
> distributions from your 1000 Genomes genotyping. I could not find a data licence on stripy.org.
> The stripy-pipeline catalog.json is GPL-3.0, and that licence is not compatible with our CC BY
> packs.
>
> Would you allow us to redistribute values derived from STRipy (flanks and population length
> histograms for the catalogue loci) under CC BY 4.0? Each pack would credit STRipy and cite your
> paper, both in the pack and in every run's provenance record. If you would prefer different terms,
> or would rather we did not redistribute the data, we will of course respect that and keep using
> STRipy for cross-checks only.
>
> Thank you for building and maintaining STRipy.
>
> Kind regards,
> Bernt Popp
> Berlin Institute of Health at Charité, Berlin

### QUESTIONS FOR THE USER
- Q5.1 Send the email as is or edited? Should it go to Oshlack as well?
- Q5.2 If no reply arrives within about 4 weeks, should we take the GPL-3.0 overlay route or drop
  the STRipy-derived data?

---

## #36 Parity: PCR tie rounding, >2 alleles, primers

### Findings

**Rounding.**
- MucOneUp (`muc_one_up/read_simulator/pcr_bias.py::_deterministic_split`, repo at 940f8ee)
  computes `n1 = round(total * frac1); n2 = total - n1`. It handles **two alleles only** and assumes
  equal input fractions.
- Python rounds half to even, so on an exact tie **n1 is the even neighbour**:
  - 101 reads (50.5) → 50/51;
  - 103 reads (51.5) → **52/51**.
- tralala (`crates/tralala-core/src/library.rs::pcr_counts`) uses largest remainder with ties to the
  lower index, so it always gives ceil/floor: 51/50 and 52/51.
- So the two **agree on half of the odd totals** and differ by exactly one read on the other half.
  Ties occur only when the weights are exactly equal (same length, or `alpha = 0`).
- `tests/parity.rs::g9_pcr_split` currently only asserts `|diff| == 1` on tie rows.

**Primer finding** (`library.rs::find_amplicon` vs `amplicon_extractor.py` +
`sequence_utils.find_primer_binding_sites`):
- **Same:** both need exactly one forward and one reverse-complement site, match case-insensitively,
  allow overlapping matches, and return a product that includes both primers.
- **Different:**
  - MucOneUp accepts IUPAC degenerate primers. tralala's validator rejects non-ACGT primers, so this
    is a hard error, not a silent difference.
  - MucOneUp counts reverse sites over the **whole** template and then rejects a reverse primer that
    lies upstream. tralala searches only **downstream** of the forward primer, so a template with a
    second, upstream reverse site passes in tralala but fails in MucOneUp.
  - MucOneUp has an optional `expected_product_range` check. `find_amplicon` has none.

### Recommendation

1. **Keep largest remainder with ties to the lower index. Do not emulate banker's rounding.**
   - Half-to-even has no meaning for n alleles.
   - Matching it would mean a two-allele special case keyed on the parity of `n1`.
   - The difference is one read, only on exact ties, and is biologically meaningless.
2. Make the tie rows in `g9_pcr_split` assert tralala's documented rule
   (`counts == [ceil, floor]`) instead of just the shape. Record the divergence in
   `docs/assays.md` or the parity notes.
3. **More than 2 alleles:** MucOneUp has no reference, so there is nothing to match. Add a small
   property test:
   - counts sum to `total`;
   - permuting the inputs permutes the outputs (when there are no ties);
   - `|count − exact| < 1`.
   The existing 3-allele unit test in `library.rs` already covers part of this.
4. **Primers:**
   - Add one G10 parity fixture: run MucOneUp's `AmpliconExtractor` on the toy MUC1 haplotypes with
     the config primers (Wenzel 2018: `GGAGAAAAGGAGACTTCGGCTACCCAG` / `GCCGTTGTGCACCAGAGTAGAAGCTGA`)
     and compare `(start, end)`.
   - Decide whether tralala should count reverse sites over the whole template, to match MucOneUp's
     stricter uniqueness. This is about one line and is safer: an upstream reverse site means
     off-target priming.
   - IUPAC support stays out (YAGNI) until a pack needs it.

### QUESTIONS FOR THE USER
- Q36.1 Do you accept the one-read divergence on exact ties (recommended)?
- Q36.2 Should reverse-primer uniqueness be whole-template like MucOneUp (recommended) or stay
  downstream-only?

---

## #42 Bioconda + Zenodo

### Findings

**Blocker: the repo is private.**
- `gh api repos/berntpopp/tralala-sim` reports `visibility: private`.
- `https://github.com/berntpopp/tralala-sim/archive/v0.2.0.tar.gz` returns **404** to an anonymous
  client.
- Bioconda's CI cannot fetch the source until the repo is public. As far as I know, the Zenodo
  GitHub integration also only lists public repos; its help page does not say, so verify after
  syncing.

**The recipe is stale.** `conda/recipe/meta.yaml` still says `version = "0.1.0"` with a zero
sha256. The tags v0.1.0 and v0.2.0 exist, and so do GitHub releases (both 2026-11-12).

**What bioconda requires** (https://bioconda.github.io/contributor/guidelines.html):
- a stable tag tarball with sha256;
- a licence that allows redistribution, as SPDX;
- `build: number: 0`;
- a test that exits 0;
- `{{ compiler('rust') }}`;
- every Rust dependency licence bundled, via `cargo-bundle-licenses`.

The recipe already does all of this, plus `stdlib('c')`, `run_exports` and `additional-platforms`.
The conda-forge `rust` is 1.99.1, which meets `rust-version = "1.99"`.

**How Zenodo works** (https://help.zenodo.org/docs/github/):
- It archives only **new** releases published after the repo is toggled on.
- It reads `CITATION.cff` when there is no `.zenodo.json` ("Zenodo will only use the .zenodo.json
  ... and ignore the CITATION.cff" if both exist). `.zenodo.json` was already removed, which is
  right.
- The supported fields shown are title, version, license, type, abstract, message, authors
  (affiliation, orcid) and keywords. Support for `preferred-citation` is not documented.

### Steps (in order)
1. Make `berntpopp/tralala-sim` public (user decision).
2. Zenodo: log in with GitHub → profile → GitHub → *Sync now* → toggle `tralala-sim` on.
3. Cut a **new** release, v0.2.1 (`make release-patch`), and publish a GitHub Release. The existing
   v0.1.0 and v0.2.0 releases will not be archived. Re-publishing v0.2.0 would also work, but a new
   patch is cleaner.
4. From the Zenodo record, take the **concept DOI**, which stays the same across versions.
5. Update `CITATION.cff`:
   - replace the `identifiers` entry. It currently holds the MucOneUp *preprint* DOI, which
     wrongly marks it as tralala's own identifier;
   - put the Zenodo concept DOI in `doi:` or `identifiers`;
   - add `preferred-citation` (see #43).
   Commit, ideally before the release in step 3 so the archive carries the metadata, then tag the
   next patch.
6. Bioconda:
   - set `version` to the released tag;
   - get sha256 with `curl -sL https://github.com/berntpopp/tralala-sim/archive/vX.Y.Z.tar.gz | sha256sum`
     (only after the repo is public; the current private download is a 404 page);
   - optionally add `doi:<zenodo concept>` to `extra.identifiers` next to the preprint;
   - fork bioconda/bioconda-recipes, copy the recipe to `recipes/tralala/`, open a PR, wait for
     `bioconda-utils lint` and the builds, then ask `@bioconda/core` for review. The autobump bot
     handles later versions.
7. Risk: `additional-platforms: osx-arm64` builds on macOS. If it fails, drop it and do not patch
   around it.

### QUESTIONS FOR THE USER
- Q42.1 Are you ready to make the repo public? Everything else is blocked on this.
- Q42.2 Is the package name `tralala` on bioconda fine? It is currently free there. The repo is
  named `tralala-sim`.
- Q42.3 Should the Zenodo record list Hassan Saei, or anyone else, as a software author, or you
  alone? This would require an `authors` change in `CITATION.cff`.

---

## #43 MucOneUp preprint and #19 Olinger PMID

### Findings

- **The preprint is verified.** Checked through Crossref (`api.crossref.org/works/10.64898/2026.05.08.723876`),
  the bioRxiv API and the bioRxiv page.
  - Title: "MucOneUp: A Simulation Framework for *MUC1*-VNTR Variant Benchmarking".
  - Authors, in order: **Bernt Popp** (ORCID 0000-0002-3679-1081), **Hassan Saei** (ORCID
    0000-0002-7345-7082).
  - Posted 2026-05-12 as v1 on bioRxiv (Bioinformatics, publisher openRxiv), licence CC BY 4.0.
  - Not yet published in a journal (bioRxiv `published: NA`).
  - The MucOneUp software Zenodo DOI is 10.5281/zenodo.19740406.
- **Olinger 2020 is verified.** PubTator3 (GeneFoundry) and NCBI esummary agree:
  - **PMID 32450155**: Olinger E, Hofmann P, Kidd K, et al. "Clinical and genetic spectra of
    autosomal dominant tubulointerstitial kidney disease due to mutations in UMOD and MUC1."
    *Kidney Int.* 2020 Sep;98(3):717-731, doi:10.1016/j.kint.2020.04.038.
  - PMID 32647000 is Toledo S et al., *Science* 2020;369:188-193, about bat navigation. It is wrong.
- **Where the wrong PMID sits.**
  - In MucOneUp it is now at `config.json` lines **241, 257, 272**. The issue says 239/255/270; the
    file has shifted.
  - In tralala it is in `packs/ADTKD_MUC1/pack.json` lines 574, 592, 752.
  - There is no upstream MucOneUp issue for it yet.

### Recommendation

- **#19:** fix MucOneUp upstream (open an issue or PR there), then re-port. If the re-port is not
  imminent, a direct pack edit is acceptable. Either way, re-check that the pack's provenance commit
  is still correct.
- **#43:** replace the `identifiers` block in `CITATION.cff` with the Zenodo concept DOI once it
  exists (#42), and add:

```yaml
preferred-citation:
  type: article
  title: "MucOneUp: A Simulation Framework for MUC1-VNTR Variant Benchmarking"
  authors:
    - family-names: Popp
      given-names: Bernt
      orcid: "https://orcid.org/0000-0002-3679-1081"
      affiliation: "Berlin Institute of Health at Charité – Universitätsmedizin Berlin"
    - family-names: Saei
      given-names: Hassan
      orcid: "https://orcid.org/0000-0002-7345-7082"
      affiliation: "Institut Imagine, Inserm UMR 1163, Université Paris Cité"
  journal: bioRxiv
  publisher:
    name: openRxiv
  doi: "10.64898/2026.05.08.723876"
  url: "https://doi.org/10.64898/2026.05.08.723876"
  year: 2026
  month: 5
  status: preprint
```

When the journal version appears, swap in the journal, volume and DOI, and drop `status`.
`cffconvert --validate` (or `make check-full`, if it covers CFF) should pass.

### QUESTIONS FOR THE USER
- Q43.1 Should tralala's *preferred* citation really be the MucOneUp preprint? The alternative is
  to cite tralala's Zenodo DOI as preferred and the preprint under `references:`. GitHub's "Cite
  this repository" shows only `preferred-citation`.
- Q43.2 Will you fix #19 in MucOneUp, or should tralala patch the pack directly?
