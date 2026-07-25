#!/bin/sh
set -eu

ROOT=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
ENGINE=${1:-all}

run_magic() {
  tmp=$(mktemp -d /tmp/magic-speed.XXXXXX)
  (cd "$tmp" && PYTHONPATH="$ROOT/../magic" /usr/bin/time -p \
    "$ROOT/../magic/.venv/bin/python" -m magic run \
    "$ROOT/../magic/examples/mbp/control.txt" --output-dir run)
  hashes=$(shasum -a 256 "$tmp/run/Output/assignments.tsv" "$tmp/run/Output/summary.json")
  printf '%s\n' "$hashes"
  test "$(printf '%s\n' "$hashes" | awk 'NR == 1 { print $1 }')" = \
    907b0d4979230484e42497c5a185690db676247b0b40f58e026f0c9664542f1b
}

run_maus() {
  (cd "$ROOT" && /usr/bin/time -p ../maus/.venv/bin/python ../maus/maus.py \
    ../maus/examples/mbp/1ANF.pdb ../maus/examples/mbp/hmqc.tsv \
    ../maus/examples/mbp/noesy.tsv --truth ../maus/examples/mbp/hmqc_true.tsv \
    --tol-h 0.01 --tol-c 0.05)
}

run_magicmaus() {
  out=$(mktemp /tmp/magicmaus-speed.XXXXXX)
  (cd "$ROOT" && /usr/bin/time -p .venv/bin/python -m mm assign \
    examples/mbp/1ANF.pdb examples/mbp/hmqc.tsv examples/mbp/noesy_intensity.tsv \
    --hmbc examples/mbp/hmbc.tsv --truth examples/mbp/hmqc_true.tsv \
    --tol-h 0.01 --tol-c 0.05 --out "$out")
  shasum -a 256 "$out"
}

case "$ENGINE" in
  magic) run_magic ;;
  maus) run_maus ;;
  magicmaus) run_magicmaus ;;
  all) run_magic; run_maus; run_magicmaus ;;
  *) echo "usage: $0 [magic|maus|magicmaus|all]" >&2; exit 2 ;;
esac
