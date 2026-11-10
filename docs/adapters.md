# Read-simulator adapters

tralala builds the haplotypes and owns ploidy, coverage split, seeds and truth. A read simulator
only ever sees **one haploid FASTA** per call; tralala renames the reads and records where each one
came from.

- **`native_basic`:** built in. Uniform fragments, paired or single-end, substitution errors, fixed
  Phred qualities. Needs no external tool, so it drives the smoke test, CI and golden files.
- **Command adapters:** one TOML file per simulator under `adapters/` (ReSeq2, PBSIM3, ...).
  The file declares the argv template, the outputs to collect, how read origins are recovered and
  the tool's determinism class (`exact`, `sorted_exact`, `none`). Adding a simulator means adding a
  file, not Rust code. Outputs may be gzipped (`.fq.gz`, `.maf.gz`); tralala decompresses them.
- **Reads or coverage:** if a tool accepts only one of the two (PBSIM3 takes depth only), set
  `read_len_param` to the `params` key holding its mean read length. tralala then converts
  `reads = ceil(coverage × hap_len / bases)` or `coverage = reads × bases / hap_len`, with
  `bases` = read length (single-end) or twice it (paired, one read = one pair), and records
  requested and passed values in `provenance.json` (`reads[].conversions`). Without it, such a job
  stops with an error.
- **Safety:** argv is rendered without a shell, from run-config values and resolved paths only,
  never from pack strings.
- **Determinism:** a run's provenance records the weakest class among its adapters;
  `simulate --check-determinism` runs each adapter twice and compares hashes.

Full specification: [`.planning/design/config-schema.md`](../.planning/design/config-schema.md) §3 and
[`.planning/design/architecture.md`](../.planning/design/architecture.md) §5.
