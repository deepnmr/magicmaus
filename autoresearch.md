# Speed experiment: MAGIC / MAUS / magicmaus

Goal: reduce end-to-end MBP calculation time without changing assignment output,
MAUS option sets, truth envelope, or magicmaus objective.

## Baseline (MBP, median of 3 fresh-process runs)

| engine | command path | median |
|---|---|---:|
| MAGIC | `../magic/.venv/bin/python -m magic run examples/mbp/control.txt` | 29.843 s |
| MAUS | `../maus/.venv/bin/python ../maus/maus.py` | 0.317 s |
| magicmaus | `.venv/bin/python -m mm assign` | 0.423 s |

## Invariants

- MAGIC `assignments.tsv` stays byte-identical; `best_score` may differ only by
  floating-point summation noise.
- MAUS stdout/options hash stays identical and MBP remains 51 unique, 192/192 envelope.
- magicmaus calls/options hash and objective stay identical; all existing tests pass.

## Hypotheses

1. MAGIC: replace hot NumPy scalar indexing in cluster backtracking with plain
   Python lists; cache repeated orphan-score deltas; pre-index shared NOE shifts.
2. MAUS/magicmaus: precompute structure-neighbor sets during arc consistency and
   carbon-sort HMQC peaks for frequency matching.
3. magicmaus: hoist the invariant current-peak energy out of candidate loops.

## Final result (same commands, median of 3 fresh processes)

| engine | before | after | reduction | output invariant |
|---|---:|---:|---:|---|
| MAGIC | 29.843 s | 14.140 s | 52.6% | assignments + summary byte-identical |
| MAUS | 0.317 s | 0.188 s | 40.7% | stdout/options byte-identical |
| magicmaus | 0.423 s | 0.277 s | 34.6% | stdout + calls byte-identical |

MAGIC raw hashes stayed
`assignments=907b0d4979230484e42497c5a185690db676247b0b40f58e026f0c9664542f1b`
and `summary=e4c0ef0e7fd3481e0e21cec4c4661e9ad0bbd51a39d1161744acebe3471f8f6a`.

The requested MBP path (`tol_h=0.02`, `tol_c=0.1`, `noe_cut=8`, HMBC on)
ran in 1.323 s median, was deterministic across all three runs, and retained
truth in 192/192 MAUS option sets. The three-way comparison completed in 4.08 s.

## Decisions

- Kept: tuple-indexed partner scores in MAGIC orphan merging and sorted donor
  shift matching with exact boundary checks.
- Kept: indexed carbon matching and neighbor-set intersections in both MAUS
  implementations; invariant energy/intensity lookup hoists in magicmaus while
  preserving the integer `noe_nbr` contract used by downstream resolvers.
- Kept: SAT propagation only for domains at least 100 wide; explicit restart
  counts now mean exactly that count, while an omitted count retains auto mode.
- Rejected: plain-list score arithmetic changed pruning behavior and an orphan
  delta cache caused pathological memory/runtime growth on the 6 A control;
  both were reverted. An interval-only matcher changed a boundary result, and
  a bounded heap saved only about 2%, so those were reverted too.
- Rejected: Glucose4, unconditional propagation, degree ordering, seed-CNF
  changes, and cross-seed solver reuse were inconsistent, slower on a target,
  or changed assignment quality.
