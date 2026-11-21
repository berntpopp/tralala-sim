#!/usr/bin/env bash
# Single entry point for every tralala quality gate, locally and in CI.
#
#   scripts/check.sh            # = fast: fmt lint loc test (pre-push, seconds when warm)
#   scripts/check.sh full       # fast + doctest docs shear typos deny schemas (before PR / merge)
#   scripts/check.sh lint test  # any subset of steps, in order
set -euo pipefail
cd "$(dirname "$0")/.."

MAX_FILE_LINES=700 # Hard 700-LOC rule per file (opt out only with `// loc-allow: <reason>` in first 5 lines).

need() {
  if [[ $1 == cargo-* ]]; then cargo "${1#cargo-}" --version >/dev/null 2>&1 && return; fi
  command -v "$1" >/dev/null 2>&1 && return
  echo "missing tool '$1': cargo install --locked $2" >&2
  exit 127
}

step_fmt() { cargo fmt --all --check; }
step_lint() { cargo lint; }
step_docs() { RUSTDOCFLAGS="-D warnings" cargo docs; }
step_doctest() { cargo test --workspace --all-features --locked --doc; }
# Integration tests write run dirs under the temp dir and keep them; each test run gets its own temp dir,
# dropped on success and kept (path printed) on failure (thousands of leftovers filled a tmpfs's inodes).
# ponytail: the tests still don't clean up themselves; upgrade: a TempDir guard per test.
with_tmp() {
  local t rc=0; t=$(mktemp -d); TMPDIR=$t "$@" || rc=$?
  if ((rc)); then echo "    kept $t" >&2; else rm -rf "$t"; fi
  return "$rc"
}
step_test() { need cargo-nextest cargo-nextest; with_tmp cargo t; }
# Real PBSIM3, ReSeq2, bwa, minimap2, samtools (the #[ignore]d tests); a missing tool or model fails. See docs/adapters.md.
# Excluded: the MucOneUp refit needs a local MucOneUp checkout with real-individual structures
# (never in CI, AGENTS.md rule 5); run it by hand, see crates/tralala/tests/fit.rs.
step_external() {
  need cargo-nextest cargo-nextest
  with_tmp cargo t --run-ignored only -E 'not test(=refit_reproduces_muconeup_table)'
}
step_shear() { need cargo-shear cargo-shear; cargo shear; }
step_typos() { need typos typos-cli; typos; }
step_deny() { need cargo-deny cargo-deny; cargo deny check; }
step_cov() {
  need cargo-llvm-cov cargo-llvm-cov
  with_tmp cargo llvm-cov --workspace --all-features --locked --summary-only --fail-under-lines 90
  rm -rf target/llvm-cov-target
}

step_schemas() {
  local files
  shopt -s nullglob # missing globs (no packs or fixtures yet) expand to nothing
  files=(packs/*/pack.json packs-region/*/pack.json packs-stress/*/pack.json fixtures/toy/*.pack.json)
  shopt -u nullglob
  ((${#files[@]})) || { echo "    no packs to validate"; return 0; }
  python3 -I .planning/research/tools/validate_pack.py schemas/locus-pack.schema.json "${files[@]}"
  python3 -I -m unittest discover -s tools -q # pack builder parse/trim/orientation logic, no genomes
}

step_loc() {
  local bad=0 f n
  while IFS= read -r f; do
    [[ -f $f ]] || continue
    n=$(wc -l <"$f")
    if ((n > MAX_FILE_LINES)) && ! head -n 5 "$f" | grep -q 'loc-allow:'; then
      echo "$f: $n lines (max $MAX_FILE_LINES) — split module or add '// loc-allow: <reason>'" >&2
      bad=1
    fi
  done < <(git ls-files --cached --others --exclude-standard -- '*.rs')
  return "$bad"
}

steps=("$@")
case "${1:-fast}" in
  fast) (($# <= 1)) || { echo "use 'fast' alone" >&2; exit 2; }; steps=(fmt lint loc test) ;;
  full) (($# <= 1)) || { echo "use 'full' alone" >&2; exit 2; }; steps=(fmt lint loc test doctest docs shear typos deny schemas) ;;
esac

for s in "${steps[@]}"; do
  declare -F "step_$s" >/dev/null || { echo "unknown step '$s'" >&2; exit 2; }
  echo "==> $s"
  start=$SECONDS
  "step_$s"
  echo "    ok ($((SECONDS - start))s)"
done
