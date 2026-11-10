# Shared research brief (read before your task)

## Context
tralala is a fast, config-driven simulator that produces diploid, truth-tracked
reference haplotypes and sequencing reads for benchmarking variant detection in
tandem repeats: STRs, interrupted STRs, motif-replacement alleles and
heterogeneous VNTRs.

It is a complete Rust rewrite and generalisation of MucOneUp
(local: /home/bernt-popp/development/MucOneUp, https://github.com/berntpopp/MucOneUp,
preprint doi 10.64898/2026.05.08.723876), which simulates only the MUC1 VNTR.
A journal editor asked for the scope to be generalised beyond a single gene, so
generality is the central goal.

Design principles:
1. Everything locus-specific is data. A locus is a "locus pack" (coordinates per
   build including T2T-CHM13, flanks, unit alphabet, Markov transitions,
   structural grammar such as fixed prefix / variable body / fixed suffix, length
   model, variant catalog, optional assay and protein-consequence modules). The
   engine contains no locus-specific code. MUC1 becomes the first pack.
2. A pure STR is the degenerate case of the Markov model (one self-transitioning
   state); interruptions and motif replacements are alternative states. One
   formalism covers all repeat classes.
3. Read simulators are pluggable and agnostic. One adapter interface. First
   adapters wrap existing tools (ReSeq2 or similar for Illumina, NanoSim, PBSIM3)
   declared in config as command templates: executable, argument mapping, input
   and output conventions, seed handling, whether the tool is haploid. Adding a
   simulator needs a config entry, not Rust code. Native Rust simulators can
   implement the same trait later.
4. tralala owns everything simulators get wrong: diploid coverage splitting,
   per-haplotype seeds, length-dependent amplicon bias, per-read truth manifest.
   Simulators only turn one haploid sequence into reads.
5. Reproducibility: seeded RNG, config fingerprint, full provenance per run.

Dependency policy: single static binary core with no external tools; std first;
crates only when hand-rolling is worse, each justified in docs/adr/; no
incompatible licences, no unmaintained crates, no `unsafe` in our code.
Licence of tralala: MIT.

Ponytail: least code that fully solves each task; mark deliberate shortcuts with
`ponytail:` and an upgrade path. Ponytail limits code, not care: validation,
error handling, determinism and correctness stay.

## Evidence rules
- Cite file paths and line ranges for codebase claims, and PMIDs, DOIs or URLs
  for biological claims. Every field in a locus pack needs a provenance entry.
- Mark inferences "(inferred)" and anything unverifiable "(unverified)". If a
  source is inaccessible, say so instead of guessing.
- Where sources disagree (e.g. GeneFoundry vs STRipy vs STRchive ranges), record
  all values and the reason you chose one.
- Synthetic data only. Never download, commit or log real patient data or real
  individual genomes beyond public reference assemblies.
- Do not copy MucOneUp code; describe behaviour as a specification.

## Output format
- Write exactly the file(s) your brief names under
  /home/bernt-popp/development/tralala-sim/.planning/research/. Write nothing else in
  the repo (scratch work goes to /tmp/claude-1000/... scratchpad or nowhere).
- Each file opens with a summary of at most 10 lines, then detail.
- Tables for comparisons. No filler.
- Final message back to the lead: <= 25 lines: what you wrote, the 3-5 most
  important findings, and everything you could not verify.

## Tools
- GeneFoundry MCP (tools named mcp__claude_ai_genefoundry__*; it is a router:
  use `search_tools` then `call_tool` for anything not pinned, e.g. mondo, clinvar,
  genereviews, hgnc, uniprot). Load deferred tools via ToolSearch. It is the
  primary source for gene/disease facts. The standalone *-link servers are down;
  use the genefoundry router instead.
- WebFetch / WebSearch for STRipy, STRchive (also its GitHub repo
  dashnowlab/STRchive, which has the raw JSON), PubMed, tool repos.
</content>
</invoke>
