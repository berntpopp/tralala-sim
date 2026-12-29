#!/usr/bin/env bash
# The `diverse` benchmark (tools/diverse.py) as SLURM arrays, one task per sweep in WORK/jobs.txt.
#   scripts/bench-diverse-slurm.sh sim  WORK                       # tralala-sim simulate every sweep
#   scripts/bench-diverse-slurm.sh call WORK CALLER [CALLER...]    # bench.py call -> runs/<arm>/<name>/calls.<caller>.tsv
# Needs at submit time (sbatch exports the environment): sim: tralala-sim, bwa, samtools, reseq2 on PATH;
# call: samtools and each caller (bench.py's --<caller> defaults) on PATH, and REF_<build>=FASTA for every build
# in WORK (e.g. REF_hg38=/ref/hg38.fa). Env: BENCH_SBATCH (extra sbatch flags; on BIH:
# "-p short --exclude=hpc-cpu-43,hpc-cpu-[165-228]", ReSeq2 dies with SIGILL on ivybridge),
# BENCH_PARALLEL (tasks at once, default 50), REAL (call: genotype this real BAM/CRAM instead, tools/twin.py),
# TAG (call: write calls.<caller>.<TAG>.tsv, one arm of a caller; tools/score.py NAME:TAG), BENCH_ARGS (call: extra
# bench.py call flags, e.g. "--packs DIR --tralala-caller BIN"). BENCH_HARNESS/SIM/PACKS pass through to the rows.
# Then: python3 -I tools/callers_short.py table WORK
set -euo pipefail
[ $# -ge 2 ] || { echo "usage: $0 sim|call WORK [CALLER...]" >&2; exit 2; }
mode=$1 work=$(realpath "$2"); shift 2
root=$(cd "$(dirname "$0")/.." && pwd)
n=$(wc -l < "$work/jobs.txt")
mkdir -p "$work/logs"
case $mode in
  sim) mem=16G; for t in tralala-sim bwa samtools; do command -v "$t" >/dev/null || { echo "$t not on PATH" >&2; exit 1; }; done ;;
  call) mem=8G; [ $# -ge 1 ] || { echo "call needs a CALLER" >&2; exit 2; } ;;
  *) echo "mode is sim or call" >&2; exit 2 ;;
esac
# shellcheck disable=SC2086 # BENCH_SBATCH is a list of flags
sbatch --parsable --array="1-$n%${BENCH_PARALLEL:-50}" -c 4 --mem "$mem" -t 4:00:00 -J "diverse-$mode" \
  -o "$work/logs/$mode-%A_%a.log" ${BENCH_SBATCH:-} \
  --export=ALL,ROOT="$root",WORK="$work",MODE="$mode",CALLERS="$*",REAL="${REAL:-}",TAG="${TAG:-}",BENCH_ARGS="${BENCH_ARGS:-}" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
IFS=$'\t' read -r cfg adapters < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$WORK/jobs.txt")
name=$(basename "$cfg" .toml) arm=$(basename "$(dirname "$cfg")")
d="$WORK/runs/$arm/$name"
if [ "$MODE" = sim ]; then
  tralala-sim simulate "$cfg" --adapters "$adapters" --force
  exit
fi
build=${name%%-*} ref_var="REF_${name%%-*}"
sex=female; case $name in *-XY-*) sex=male ;; esac
for c in $CALLERS; do
  # shellcheck disable=SC2086 # BENCH_ARGS is a list of flags
  /usr/bin/time -v python3 -I "$ROOT/tools/bench.py" call "$d" --caller "$c" --reference "${!ref_var}" --sex "$sex" \
    --threads 4 ${REAL:+--real "$REAL"} ${TAG:+--tag "$TAG"} $BENCH_ARGS --tsv "$d/calls.$c${TAG:+.$TAG}${REAL:+.real}.tsv" \
    || echo "diverse: $c failed on $d ($build)" >&2
done
EOF
