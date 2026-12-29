#!/usr/bin/env bash
# A tools/sweep_long.py WORK as one SLURM array, one task per WORK/cases.tsv line: simulate when the case has no
# reads yet, then bench.py call for each caller whose calls file is missing.
#   scripts/bench-long-slurm.sh WORK ADAPTERS CALLER [CALLER...]
# A caller is NAME or NAME:TAG (writes calls.NAME.TAG.tsv; tools/score.py reads the same spec). Needs at submit time
# (sbatch exports the environment): tralala-sim (simulator) and every caller on PATH, REF=hg38 FASTA. Env: KINDS (only
# cases of these kinds, e.g. "wgs cas9"; default all), BENCH_ARGS (extra bench.py call flags, e.g. "--trgt BIN
# --tralala-caller BIN --packs DIR"), CALLER_TIMEOUT (seconds per caller call, 0 = none; a timeout is a missing
# calls file, scored as no-calls), BENCH_SBATCH (extra sbatch flags), BENCH_PARALLEL (tasks at once, default 50),
# BENCH_HARNESS/SIM/PACKS (commits, copied into every row). Then: python3 -I tools/score.py long WORK --callers ...
set -euo pipefail
[ $# -ge 3 ] || { echo "usage: $0 WORK ADAPTERS CALLER [CALLER...]" >&2; exit 2; }
work=$(realpath "$1") adapters=$(realpath "$2"); shift 2
root=$(cd "$(dirname "$0")/.." && pwd)
: "${REF:?REF=hg38 FASTA}"
n=$(($(wc -l < "$work/cases.tsv") - 1))
mkdir -p "$work/logs"
# shellcheck disable=SC2086 # BENCH_SBATCH is a list of flags
sbatch --parsable --array="1-$n%${BENCH_PARALLEL:-50}" -c 4 --mem 24G -t 4:00:00 -J long-bench \
  -o "$work/logs/long-%A_%a.log" ${BENCH_SBATCH:-} \
  --export=ALL,ROOT="$root",WORK="$work",ADAPTERS="$adapters",CALLERS="$*",KINDS="${KINDS:-}" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
export TMPDIR=$(mktemp -d /tmp/lrb.XXXXXX)  # node-local: strkit mp.Manager sockets need a path < 108 chars
trap 'rm -rf "$TMPDIR"' EXIT
IFS=$'\t' read -r case kind _ < <(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$WORK/cases.tsv")
if [ -n "$KINDS" ] && ! grep -qw "$kind" <<<"$KINDS"; then exit 0; fi
d="$WORK/$case"
if ! ls "$d"/out/reads/*.bam >/dev/null 2>&1; then  # truth.vcf is written before the libraries
  /usr/bin/time -v tralala-sim simulate "$d/run.toml" --adapters "$ADAPTERS" --force
fi
rm -rf "$d/out/work"
sex=female; grep -q 'sex = "XY"' "$d/run.toml" && sex=male
for spec in $CALLERS; do
  c=${spec%%:*} tag=${spec#*:}; [ "$tag" = "$spec" ] && tag=
  out="$d/calls.$c${tag:+.$tag}.tsv"
  [ -f "$out" ] && continue
  # shellcheck disable=SC2086 # BENCH_ARGS is a list of flags
  /usr/bin/time -v timeout "${CALLER_TIMEOUT:-0}" python3 -I "$ROOT/tools/bench.py" call "$d/out" --caller "$c" \
    --sex "$sex" --assay "$kind" --reference "$REF" --threads 4 ${tag:+--tag "$tag"} $BENCH_ARGS --tsv "$out.part" \
    && mv "$out.part" "$out" || { rm -f "$out.part"; echo "CALLER_FAIL $case $spec" >&2; }
done
EOF
