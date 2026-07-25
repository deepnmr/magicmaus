# Letting the discarded NOE rows decide how hard to enforce the firm ones

Question: magicmaus fuses MAUS and MAGIC in one direction only — MAUS bounds,
MAGIC scores inside the bounds. Is there a signal that makes the fusion
bidirectional, so the two layers check each other instead of one simply feeding
the other?

## Where the one-directional fusion breaks

Decomposing magicmaus into its two ingredients (`python heldout_experiment.py matrix`) separates
the pruning from the enforcement. `maus` = search inside MAUS's option sets,
`full` = the un-pruned type-matched domains; `hard` = the ascent refuses a move
that puts a firm NOE pair on a non-contact, `soft` = only the 1/r⁶ reward speaks.
Residue-wise %, seed 0:

| | maus_hard (= magicmaus) | maus_soft | full_hard | full_soft (= MAGIC) |
|---|---|---|---|---|
| ubq  | 100.0 | 100.0 | 100.0 | 88.4 |
| hnh  |  87.7 |  87.7 |  87.7 | 59.6 |
| il2  |  71.2 |  71.2 |  74.6 | 37.3 |
| mbp  |  70.8 |  66.1 |  54.7 | 46.4 |
| rec2 |  66.7 |  73.0 |  69.8 |  0.0 |
| rec3 |  72.9 |  64.7 |  58.8 |  0.0 |
| **TNFa (real)** | **22.4** | **57.6** | 24.7 | **67.1** |

Two things fall out.

1. On the simulated targets hard enforcement inside the MAUS bounds is *nearly
   redundant*: ubq/hnh/il2 are identical hard or soft. MAUS already used those
   edges jointly when it pruned; re-imposing them during the ascent adds little.
2. On the **real** TNF-α data it is not redundant, it is harmful: 22.4 → 57.6
   simply by not re-enforcing. The cause is direct — the true assignment
   **violates 4 of the 44 firm edges**. A wrong edge held hard locks its
   neighbourhood into a pattern the truth cannot reach.

So "how much to trust the firm edges" is a real, dataset-dependent decision, and
nothing in the peak lists announces it.

## The signal: the rows MAUS has to throw away

A 3D NOESY row becomes a firm edge only when both endpoints resolve to a unique
HMQC peak. On TNF-α that is 47 rows out of 300 — the other **229 are ambiguous**
and MAUS must discard them, because as constraints they are unusable.

They are still evidence. Call a row *explained* by a committed map when some
detected candidate and some partner candidate of that row land on two methyls
that really are in contact. Split the ambiguous rows in half: one half may enter
MAGIC's score as diluted soft evidence, the other half is **held out** and only
scores the finished map. No truth anywhere.

The held-out rate tracks the truth (seed 0): the true assignment explains 100% of
them on every simulated target and 90% on real TNF-α, while wrong maps sit well
below. On TNF-α it ranks the regimes correctly — hard 66.7, soft 71.1 — which is
exactly the case where accuracy differed by 35 points.

## Selecting on it, and the margin

Four candidates (firm edges hard/soft × soft evidence on/off) ascended, ranked by
held-out explanation. Taking the plain argmax gains +2.3 mean over always
enforcing but loses 20 points on one dataset: a narrow lead is as often noise as
signal. So hard enforcement is kept as the **default** and a rival has to lead by
`SWITCH_MARGIN`. Sweep over 7 targets × 4 noise draws (`python heldout_experiment.py sweep`):

| margin (points) | mean | gain vs always-hard | worst dataset | win/loss |
|---|---|---|---|---|
| 0 | 74.47 | +2.28 | **−20.7** | 9/5 |
| 3 | 74.53 | +2.34 | **−20.7** | 7/3 |
| 4 | 75.58 | +3.38 | 0.0 | 7/0 |
| **5** | **75.35** | **+3.16** | **0.0** | 6/0 |
| 6 | 74.94 | +2.75 | 0.0 | 5/0 |
| 8 | 72.44 | +0.24 | 0.0 | 1/0 |

5 points sits mid-plateau (4.5–5.5 identical), so `SWITCH_MARGIN = 0.05`.

## Validation on six noise draws

`compare_all.py` end to end, `--regime hard` (the always-enforce ablation) vs the
shipped `auto`. Seeds 4 and 5 were **not** in the margin sweep.

| seed | 0 | 1 | 2 | 3 | 4 | 5 | mean |
|---|---|---|---|---|---|---|---|
| always hard | 71.4 | 69.0 | 77.2 | 67.1 | 76.4 | 74.0 | 72.53 |
| **auto** | **76.2** | **70.7** | **80.3** | **68.5** | 76.4 | **79.8** | **75.32** |

+2.80 mean, no seed worse, worst single dataset −1.5 (rec2, seed 5). The gains
are concentrated where the hard layer is wrong: real TNF-α +27.0 and +37.7 on two
of six draws, MBP +11.4 and +9.4, IL2 +6.8 and +22.0.

The regime actually chosen is `hard` on 34 of the 42 (target, seed) cells — the
selector is quiet by construction and speaks only when the evidence is loud.

## What did not work

- **Held-out selection among restarts.** The same criterion applied one level
  deeper — pick the multistart restart that explains the most held-out rows
  instead of the one with the best objective — is worse: 74.79 vs 75.35 mean and
  up to −11.8 on a dataset (`python heldout_experiment.py pool`). ~33 restarts land near-tied and the
  held-out score cannot separate them; it is only informative at the coarse
  regime level.
- **Intensity-weighting the held-out rate.** Weighting each row by its intensity
  flips MBP to the wrong regime (89.3 vs 92.1 in favour of soft, which costs 4.7
  points). Plain row counting is what tracks accuracy.
- **Soft evidence unconditionally.** Folding the ambiguous rows into the score
  always helps the simulated targets (hnh +8.8, il2 +6.8) but costs real TNF-α
  9.5 points. It has to be selected, not assumed.

## Violation-tolerant bounds (the follow-up)

The regime selection repairs the *trap* the wrong firm edges set for the ascent.
It cannot repair the *pruning* they already did — that damage is in the option
sets. So the bounding layer got a budget: each firm edge carries a violation
indicator that relaxes its support clauses, a cardinality bound rations them, and
arc consistency drops a methyl only when it is unsupported on more than the
budget's worth of its own incident firm edges (counting is sound where plain arc
consistency is not). The scored ascent tracks the total number of broken edges
against the same budget. `python heldout_experiment.py budget` reproduces:

| target | K | build | mean options/peak | envelope | best regime → acc |
|---|---|---|---|---|---|
| TNF-α (real) | 0 | 0.98 s | 19.0 | **98.8 %** | soft_amb → 57.6 % |
| TNF-α (real) | 1 | 1.80 s | 24.2 | **100.0 %** | hard_amb → 15.3 % |
| TNF-α (real) | 2 | 2.01 s | 25.6 | **100.0 %** | soft_amb → 62.4 % |
| ubq (sim) | 0 | 0.01 s | 2.4 | 100.0 % | hard → 100.0 % |
| ubq (sim) | 2 | 0.02 s | 3.4 | 100.0 % | hard → 95.3 % |

The budget does what it was built for and only that: on the one dataset whose
firm edges are provably wrong, K=1 restores never-exclude. Every simulated target
already sits at 100 % envelope with K=0, so there the wider bounds are pure cost
— and the cost is steep where domains are wide (MBP 2.9 → 12.5 → 35.7 s build,
mean options 12.3 → 27.4; REC2 32.4 → 83.6 options).

**Raising it automatically was measured and left off.** `--auto-violations` opens
the ladder when the best K=0 commit explains less than 80 % of the held-out rows,
and keeps a wider K only on the usual margin. Across 7 targets × 6 draws it fires
4 times: **+43.5** and **+47.1** on real TNF-α, **−12.7** on REC2 and **−5.8** on
TNF-α at a different ascent seed. Mean +1.7, worst −12.7. The two TNF-α outcomes
are the same data and differ only in the multistart seed, so no gate can separate
the good fires from the bad; and the held-out rate is not comparable across
budgets without a complexity penalty, because a wider option set explains more
rows partly by being freer. It fails the no-regression bar the regime selector was
held to, so it ships opt-in and documented, not on.

## Still open

The oracle over the four regimes is 77.7 vs the shipped 75.3 on the sweep set,
and the oracle over every restart of every regime is 81.4, so the selection rule
leaves real headroom. On real TNF-α, MAGIC's un-pruned search (67.1) still beats
magicmaus (57.6) at the default budget. Calibrating the held-out rate so scores
from different budgets are comparable — a complexity penalty in option-set size —
is what the automatic ladder would need to become trustworthy.
