#!/bin/sh
# Fake read simulator for tests and CI (POSIX sh + awk). Not a model of any platform.
#   fake-sim.sh --input hap.fa --seed N --out DIR [--reads N | --coverage X] [--len L] [--fail]
# Writes DIR/fake_reads.fq: single-end reads, name `fake{k}:{start}-{end}:{strand}`
# (0-based half-open on the input record), `-` reads reverse-complemented. Same args = same bytes.
set -eu
input='' seed='' out='' reads='' coverage='' len=50
while [ $# -gt 0 ]; do
  case "$1" in
    --version) echo "fake-sim 1.0"; exit 0 ;;
    --fail) echo "fake-sim: failing on request" >&2; exit 3 ;;
    --input) input=$2; shift ;;
    --seed) seed=$2; shift ;;
    --out) out=$2; shift ;;
    --reads) reads=$2; shift ;;
    --coverage) coverage=$2; shift ;;
    --len) len=$2; shift ;;
    *) echo "fake-sim: unknown argument $1" >&2; exit 2 ;;
  esac
  shift
done
[ -n "$input" ] && [ -n "$seed" ] && [ -n "$out" ] || { echo "fake-sim: need --input --seed --out" >&2; exit 2; }
awk -v seed="$seed" -v reads="$reads" -v cov="$coverage" -v L="$len" '
  /^>/ { next }
  { s = s $0 }
  END {
    n = length(s); if (n == 0) { print "fake-sim: empty input" > "/dev/stderr"; exit 4 }
    if (L > n) L = n
    if (reads == "") { reads = int(cov * n / L); if (reads * L < cov * n) reads++ }
    x = seed % 65521
    for (k = 1; k <= reads; k++) {
      x = (x * 75 + 74) % 65537
      start = x % (n - L + 1); strand = (x % 2) ? "-" : "+"
      r = substr(s, start + 1, L)
      if (strand == "-") {
        t = ""
        for (i = L; i >= 1; i--) {
          c = substr(r, i, 1)
          t = t (c == "A" ? "T" : c == "C" ? "G" : c == "G" ? "C" : "A")
        }
        r = t
      }
      q = ""; for (i = 1; i <= L; i++) q = q "I"
      printf "@fake%d:%d-%d:%s\n%s\n+\n%s\n", k, start, start + L, strand, r, q
    }
  }' "$input" > "$out/fake_reads.fq"
