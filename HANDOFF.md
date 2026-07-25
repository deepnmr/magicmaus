# HANDOFF: make MAUS and MAGIC work synergistically in magicmaus (`mm/`)

**Written:** 2026-07-25 · **Working dir:** `/Users/donghanlee/work/projects/magicmaus` · **Branch:** `main` (clean, `git status` empty)

## Goal

Improve `mm/` by making the MAUS layer (hard SAT bounds) and the MAGIC layer
(1/r⁶ NOE scoring) reinforce each other instead of one merely feeding the other.
Acceptance test used: mean **residue-wise** accuracy from `python compare_all.py`
across seeds, with **no dataset regressing** against the previous behaviour
(`python compare_all.py --regime hard` reproduces the old behaviour exactly).

## Status

**Shipped and merged.** PR #18 squash-merged to `main` as `296ea09`
(https://github.com/deepnmr/magicmaus/pull/18). Branch `fromscratch` deleted
both locally and on origin. Working tree clean; nothing left half-applied.

Measured outcome, 7 targets × 6 noise draws (seeds 0–5):

| | always hard (old) | auto (new) |
|---|---|---|
| mean residue-wise | 72.53 | **75.32** |
| seeds where the mean got worse | – | 0/6 |
| worst change on a single dataset | – | −1.5 (rec2, seed 5) |

Per-seed magicmaus means (`hard` → `auto`): 71.4→76.2, 69.0→70.7, 77.2→80.3,
67.1→68.5, 76.4→76.4, 74.0→79.8. Seeds 4 and 5 were **not** used to tune the
margin, so they are the honest out-of-sample check. (These shifted slightly from
the numbers in PR #18: deduplicating the firm-edge list reordered the seed CNF's
clauses, which changes which basin the multistart lands in — inside the known
ascent variance, and the hard/auto gap grew from +2.17 to +2.80.)

## What worked

- **Decomposing magicmaus into pruning × enforcement (2×2).** `maus_hard` (=old
  magicmaus), `maus_soft`, `full_hard`, `full_soft` (= MAGIC). Showed that on
  ubq/hnh/il2 hard and soft are *identical* inside MAUS bounds, and on real
  TNF-α hard costs 35 points (22.4 vs 57.6). This is what located the bug.
  **[still applied — reproduce with `python heldout_experiment.py matrix`]**
- **Held-out ambiguous NOE rows as a truth-free selector.** The rows MAUS must
  discard (neither endpoint resolves uniquely; 229 on TNF-α vs 44 firm) are split
  even/odd: even may enter MAGIC's score as diluted soft evidence, odd is held
  out and scores the finished maps. Four regimes (`hard`, `soft`, `hard_amb`,
  `soft_amb`) are ascended and ranked on the held-out half.
  **[still applied — `MagicMaus.commit()` in `mm/engine.py`]**
- **A switching margin, not plain argmax.** `SWITCH_MARGIN = 0.05` (5 points).
  Hard is the default; a rival must beat it by more than the margin. Sweep over
  7 targets × 4 seeds: δ=0 gives +2.28 mean but **−20.7** on one dataset; δ=4–6
  is regression-free; 4.5–5.5 is a flat plateau, so 5 was taken.
  **[still applied]**
- **Keeping the old behaviour reachable.** `--regime hard` on `compare_all.py`
  and `python -m mm assign` reproduces the pre-change engine exactly; this is how
  every before/after number above was produced. **[still applied]**

## What didn't work

- **Held-out selection among individual restarts** (instead of taking the best
  NOE objective within a regime): 74.79 vs 75.35 mean and up to **−11.8** on a
  dataset. ~33 multistart restarts land near-tied and the held-out score cannot
  separate them. Don't retry unless the held-out set gets much larger or the
  restarts get more diverse. **[reverted — never entered `mm/`; reproduce the
  negative with `python heldout_experiment.py pool`]**
- **Intensity-weighting the held-out explanation rate.** Flips MBP to the wrong
  regime (weighted: 89.3 hard vs 92.1 soft, but soft costs 4.7 points there).
  Plain row counting is what tracks accuracy. **[reverted]**
- **Folding the ambiguous rows into the score unconditionally.** Helps every
  simulated target (hnh +8.8, il2 +6.8) but costs real TNF-α 9.5 points. It has
  to be *selected*, not assumed. **[reverted — it is one of the four candidates
  now, not a default]**
- **Margins below ~4 points.** Chases noise (see −20.7 above). **[reverted]**

## Key files & commands

- `mm/engine.py` — `SWITCH_MARGIN` (module level), `MagicMaus.explained()`,
  `MagicMaus.commit()`, and `assign(..., regime='auto')`. `assign()` now always
  parses ambiguous rows (`keep_amb=True`); the old `soft_ambiguous` kwarg is gone.
- `mm/compare.py` — `three_way(..., regime='auto')`; the magicmaus column goes
  through `commit()` and the chosen regime comes back on `Compare.regime`.
- `mm/__main__.py` — `--soft-ambiguous` replaced by
  `--regime {auto,hard,soft,hard_amb,soft_amb}`; the chosen regime is printed.
- `compare_all.py` — regime column in the table + `--regime` for the ablation.
- `heldout_experiment.md` / `heldout_experiment.py` — the written-up evidence and
  the script that regenerates it (`matrix` / `sweep` / `pool` modes).
- `test_mm.py` — `_check_holdout_selection()` covers the row-counting rule and
  the margin gate (stubs `eng.explained` to drive the gate directly).
- `python test_mm.py` — full self-check, prints one OK line ending in
  `held-out regime selection`.
- `python compare_all.py [--seed N] [--regime hard]` — the table. ~3–5 min per
  seed with `msg` skipped (it is skipped by default).
- `python heldout_experiment.py sweep --targets ubq hnh --seeds 0 1` — fast smoke
  test of the margin sweep (~1 min); drop `--targets/--seeds` for the full grid
  (slow, ~28 runs).

## Next steps

1. ~~**Violation-tolerant MAUS.**~~ **Done** (2026-07-25; uncommitted at the time
   this line was written — check `git log` / `git status`). `max_violations=K` on
   `MagicMaus` / `assign()` / `three_way()`, `--max-violations` on both CLIs.
   Per-edge violation indicators relax the support clauses, a `CardEnc.atmost`
   rations them, arc consistency drops a methyl only when it is unsupported on
   more than K of its incident firm edges, and the ascent tracks the total
   against the same budget. On real TNF-α, K=1 takes the envelope 98.8 % → 100 %
   (build 0.98 → 1.80 s) but the single call 57.6 % → 15.3 %: the budget repairs
   MAUS's product, not MAGIC's. Picking K automatically (`--auto-violations`) is
   implemented but **off by default** — it gains +43.5 and +47.1 on real TNF-α
   and loses −12.7 (REC2) and −5.8 (TNF-α at a different ascent seed), and the
   two TNF-α outcomes are the same data with a different multistart seed, so no
   gate separates them. Making it trustworthy needs the held-out rate calibrated
   across budgets (a complexity penalty in option-set size) — that is the open
   piece.
2. **Close the selector's remaining gap.** Oracle over the four regimes is 77.7
   vs the shipped 75.3 on the 28-cell sweep set. A better statistic, or a
   two-fold average instead of one even/odd split, may close some of it.
3. **Re-examine the manuscript.** `manuscript.md` and `magicmaus_AppNote.docx`
   were committed as-is from the pre-existing working tree and do **not** mention
   the regime selection or the corrected TNF-α numbers. `mm/README.md` *is*
   current. Per the user's global CLAUDE.md, manuscript edits go in as tracked
   changes authored "Donghan Lee" (applies to the `.docx`; `manuscript.md` is
   plain markdown).

## Open questions / risks

- **`iterate_maus_magic.py` and `union_iterate.py` are committed but NOT wired
  into `mm/`.** They implement a different synergy: iterate MAUS↔MAGIC to a
  fixpoint, pinning residue-decisive peaks (MAUS) and score-confident peaks
  (MAGIC) each round. Measured **once**, at `--cut 8.0 --order maus`, seed 0
  only: il2 74.6 (vs 71.2 baseline), rec2 74.6 (vs 66.7), rec3 72.9 (=), hnh 87.7
  (=), ubq 95.3 (vs 100.0) — but the post-pinning envelope drops to 82–93 % from
  100 %, i.e. wrong pins destroy the never-exclude property. **Not multi-seed,
  not validated against the new `auto` baseline.** If revisited, note that
  reporting the *original* (unpinned) MAUS option sets as the envelope while
  committing from the pinned bounds would preserve the guarantee — that variant
  was reasoned about but never measured.
- **A formatting hook rewrites files after every edit** (black-style: double
  quotes, re-wrapping). Expect large, noisy diffs on any file you touch in `mm/`;
  this is the user's setup, not damage.
- **`SWITCH_MARGIN = 0.05` was tuned on 7 targets × 4 seeds and reported on
  6 seeds** — seeds 4–5 are genuinely held out, seeds 0–3 are not. The plateau is
  wide (4.5–5.5), but the value is not derived from first principles.
- **The `msg` target (257 peaks) is excluded from `compare_all.py` by default**
  (~15 min, exact option enumeration intractable). The new selection path has
  **not** been run on it — unverified there.
- **`--regime auto` costs 4 ascents instead of 1.** Not benchmarked after the
  change; `autoresearch.md` records the pre-change timings only.
- Diagram of the current algorithm (published artifact, private to the user):
  https://claude.ai/code/artifact/a4d86cf8-ebd0-4a3a-a167-cce5858b09a2
- The one-off exploration scripts that produced the numbers above live in this
  session's scratchpad (`matrix.py`, `cv.py`, `cv2.py`, `pool.py`, `holdout.py`,
  `soft_exp.py`) and are **not** in the repo — they were consolidated into
  `heldout_experiment.py`, which is committed and reproduces the same numbers.
