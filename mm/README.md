# magicmaus (`mm/`) — fresh MAUS + MAGIC fusion

A clean-room build that fuses two methyl-NMR assignment ideas. It does **not**
import the repo's older `maus.py` / `magicmaus.py`; it is self-contained.

- **MAUS idea** — cast assignment as subgraph isomorphism, solve as SAT, and
  return for every HMQC peak the *set* of methyls consistent with all hard
  constraints. Provably never excludes the truth; abstains under degeneracy.
- **MAGIC idea** — score a global peak→methyl map with a distance-weighted NOE
  objective (intensity ∝ 1/r⁶) and commit to the best scorer.

magicmaus uses MAUS to bound the space with certainty, then MAGIC-style scoring
to commit one coherent call **within** the residual degeneracy — so the answer
keeps MAUS's never-exclude envelope while delivering MAGIC's single call.

The two layers also **check each other**. A firm NOE edge is only firm in the
peak lists; on real spectra some are wrong (on TNF-α the true assignment itself
violates 4 of the 44), and hard-enforcing a wrong edge during the scored ascent
locks its neighbourhood into an impossible pattern. How far to trust them is
decided by evidence neither layer can use as a constraint: the **ambiguous NOE
rows**, whose endpoints do not resolve uniquely, so MAUS must discard them. They
are split in half — one half may enter the score as diluted soft evidence, the
other is held out — and the ascent regime that explains the most held-out rows
wins. See *Choosing how hard to enforce* below.

## Inputs

| Experiment | File | Columns |
|---|---|---|
| HMQC (2D) | `hmqc.tsv` | `label  H_ppm  C_ppm  res_type` |
| 3D HMBC-HMQC | `hmbc.tsv` | `label  C2  C1  H1` |
| 3D NOESY | `noesy.tsv` | `label  C2  C1  H1  [intensity]` |
| Structure | `.cif` / `.pdb` | mmCIF preferred; homo-oligomer → multimer |

In the 3D lists the **detected** methyl resonates at `(C1, H1)` (its own carbon
and proton); the **partner** methyl contributes carbon `C2` only — the
irreducible ambiguity source. Structure is mmCIF (or PDB); a homo-oligomer's
subunits become chain images and inter-subunit NOE contacts are the min distance
over images (**multimer-aware**). HMBC rows become hard L/V geminal links only
when mutually unique reciprocal rows confirm both endpoints; predominantly
one-direction exports fall back to unique row matches.

## Usage

```bash
# assign from peak lists (+ optional truth key for scoring)
python -m mm assign STRUCTURE.cif hmqc.tsv noesy.tsv --hmbc hmbc.tsv --truth hmqc_true.tsv

# simulate noisy peak lists from a structure + BMRB shifts
#   measurement error: H ~ N(0, 0.02 ppm), C ~ N(0, 0.1 ppm), one draw per methyl
python -m mm simulate STRUCTURE.cif --bmrb bmrXXXX.str --out-dir out/ --seed 1
python -m mm simulate STRUCTURE.cif --shifts-tsv hmqc_true.tsv --out-dir out/   # or a shift table
```

Both commands default to H/C tolerances or noise of 0.02/0.1 ppm. Simulation
uses an 8 Å NOE cutoff; pass `--noe-cut 8` to `assign` for the same strict
structure cutoff (the relaxed inference default is 10 Å).

Library entry points: `mm.assign(...)` and `mm.simulate.simulate(...)`.

## Worked examples (this repo)

```bash
# BMRB monomer (ubiquitin): simulate → assign
python -m mm simulate examples/ubq/1UBQ.pdb --bmrb examples/ubq/bmr6457.str --out-dir /tmp/ubq --seed 1
python -m mm assign  examples/ubq/1UBQ.pdb /tmp/ubq/hmqc.tsv /tmp/ubq/noesy.tsv --hmbc /tmp/ubq/hmbc.tsv --truth /tmp/ubq/hmqc_true.tsv --noe-cut 8
# -> truth in MAUS option set = 43/43; one call + confidence per peak

# multimer (TNF-α homotrimer, AlphaFold cif): inter-subunit NOEs over 3 chains
python -m mm simulate examples/TNFa/fold_tnfa_trimer_model_0.cif --shifts-tsv examples/TNFa/hmqc_true.tsv --out-dir /tmp/tnfa --seed 2
python -m mm assign  examples/TNFa/fold_tnfa_trimer_model_0.cif /tmp/tnfa/hmqc.tsv /tmp/tnfa/noesy.tsv --hmbc /tmp/tnfa/hmbc.tsv --truth /tmp/tnfa/hmqc_true.tsv
# -> truth in MAUS option set = 85/85 (100%); single call under 3-fold symmetry ~68%
```

The never-exclude guarantee holds **when every firm edge is correct**. Under the
N(0,σ) measurement error two distinct methyls' shifts can collide within the
match tolerance and produce a *wrong* "firm" edge that prunes the truth; the CLI
flags this (`WARNING: N truth pruned by a wrong firm edge under noise`) instead
of silently claiming the envelope is intact. A multimer whose chains use
non-shared residue numbering also warns (inter-subunit contacts would be lost).

`python test_mm.py` runs the self-check (multimer images, reproducible noise,
never-exclude, (C2,C1,H1) matching, held-out regime selection).

## MAUS vs MAGIC vs magicmaus

`python compare_all.py` runs all examples end to end (simulate → assign) and
scores the three ideas **residue-wise** — correct residue, ignoring the geminal
CD1/CD2 (Leu) / CG1/CG2 (Val) swap, which is a near-symmetric coin flip.

- **MAUS** — hard SAT bounds only, no scoring. It cannot rank within an
  ambiguous option set, so a forced single call must tiebreak arbitrarily. Its
  real strength is the *envelope* (option sets retain the truth) and the subset
  it pins uniquely, not a single call.
- **MAGIC** — the 1/r⁶ NOE score optimised over the **un-pruned** full
  type-matched space, with no hard combinatorial constraint. Over that huge,
  near-flat landscape the multistart lands in a wrong basin.
- **magicmaus** — the same score optimised **inside MAUS's pruned option sets**,
  by a diverse-seed multistart (many independent feasible seeds, each greedy
  ascended), with the enforcement regime picked by the held-out ambiguous rows.
  The pruning is what lets the search reach the objective's optimum.

Residue-wise accuracy, one seed, structures driven through the mmCIF path. The
BMRB rows use **simulated** peaks (true shifts + N(0,σ), σ_H=0.02, σ_C=0.1); the
TNF-α row uses the **real experimental** peak lists picked from its `.ucsf`
spectra, against the predicted AlphaFold homotrimer:

| example | n | multimer | data | MAUS | MAGIC | **magicmaus** | envelope | regime |
|---|---|---|---|---|---|---|---|---|
| ubq  |  43 | –   | sim  | 79.1 | 88.4 | **100.0** | 100.0 | hard |
| hnh  |  57 | yes | sim  | 84.2 | 59.6 | **87.7**  | 100.0 | hard |
| il2  |  59 | –   | sim  | 44.1 | 37.3 | **78.0**  | 100.0 | hard_amb |
| mbp  | 192 | –   | sim  | 41.7 | 46.4 | **70.8**  | 100.0 | hard |
| rec2 |  63 | –   | sim  | 57.1 |  0.0 | **66.7**  | 100.0 | hard |
| rec3 |  85 | –   | sim  | 51.8 |  0.0 | **72.9**  | 100.0 | hard |
| **TNFa** | 85 | yes | **real** | 11.8 | **67.1** | 57.6 | 98.8 | soft_amb |
| **mean** | | | | 52.8 | 42.7 | **76.3** | 99.8 | |

magicmaus is best on every simulated example and leads the mean by a wide
margin. On the **real** TNF-α data it does not: MAGIC's un-pruned soft search
reaches 67.1% where magicmaus reaches 57.6%. That is the honest state of the
method, and the reason is diagnosable — see below.

On the real TNF-α data every method is far lower than on simulation: real
peak-picking scatter and artifacts, a *predicted* structure whose distances only
approximate the true contacts, and firm NOE edges that are sometimes wrong (the
true assignment violates 4 of the 44, and the envelope drops to 98.8% — one truth
pruned; no peak is uniquely pinned, so MAUS alone is near-random at 11.8%). The
hard layer both prunes the truth and traps the ascent there, which is exactly
what the regime selection detects and partly undoes (22.4% → 57.6%); what it
cannot undo is the pruning itself, which is why MAGIC's un-pruned search still
wins that row. Reproduce the whole table with
`python compare_all.py`; the single real case with
`python -m mm compare examples/TNFa/fold_tnfa_trimer_model_0.cif examples/TNFa/hmqc.tsv examples/TNFa/noesy_intensity.tsv examples/TNFa/hmqc_true.tsv --hmbc examples/TNFa/hmbc.tsv`.

**MSG (257 peaks) is the scale limit, reported honestly.** Its Leu/Val domains
are 138 methyls wide and the simulated data yields only ~85 firm NOE edges, so
(a) MAUS's exact option-set enumeration is intractable (>20 min even with a
unit-propagation pre-filter), and (b) the tractable fall-back — scoring over the
arc-consistency-pruned domains (`enumerate_options=False`) — leaves domains too
wide and the NOE network too sparse for magicmaus's advantage to show (magicmaus
14.8% vs MAGIC 30% vs MAUS 2.3%, envelope still 100%). magicmaus's edge needs
either tractable tight bounds or sufficient NOE density; MSG at this scale has
neither. This is a real property of the method, not a bug.

Single dataset: `python -m mm compare STRUCTURE hmqc.tsv noesy.tsv truth.tsv --hmbc hmbc.tsv`.

## Choosing how hard to enforce

The scored ascent can hold the firm NOE edges two ways: **hard** (a move that
puts a firm pair on a non-contact is refused) or **soft** (only the 1/r⁶ reward
speaks). MAUS's own pruning already used those edges jointly, so re-enforcing
them in the search adds nothing when they are right — and cripples it when they
are not. Independently, the ambiguous rows can be folded into the score as
diluted soft evidence (`_amb`). That gives four regimes, and no dataset announces
which it needs.

The ambiguous rows decide. Half of them may be used as soft evidence; the other
half is **held out**, and each finished map is scored by how many held-out rows
it explains (some candidate pair of the row landing on a real contact). No truth
is involved. Hard enforcement stays the default: a rival needs a lead of
`SWITCH_MARGIN` = 5 points to displace it, because the held-out score is itself
noisy — swept over 7 targets × 4 noise draws, below ~4 points the selector
chases noise (one dataset lost 20 points) and above ~6 it stops firing.

Across 6 noise draws × 7 targets, against always enforcing:

| | hard (ablation) | auto |
|---|---|---|
| mean residue-wise | 72.5 | **75.3** |
| worst change on any dataset | – | −1.5 |
| seeds where the mean got worse | – | 0/6 |

The gains are concentrated exactly where the hard layer is wrong: real TNF-α
(+27.0 and +37.7 on two of six draws), MBP (+11.4, +9.4) and IL2 (+6.8, +22.0).
Ablate with `--regime hard|soft|hard_amb|soft_amb` on `compare_all.py` or
`python -m mm assign`.

## Violation-tolerant bounds

The never-exclude guarantee has fine print: it holds **while every firm NOE edge
is correct**. On real data some are not — TNF-α's true assignment breaks 4 of its
44 — and a wrong edge prunes the truth out of the option sets, where no amount of
scoring can recover it.

`--max-violations K` lets the bounding layer treat up to K firm edges as wrong.
Each edge gets a violation indicator that relaxes its support clauses, and a
cardinality bound rations them; arc consistency correspondingly drops a methyl
only when it is unsupported on *more* than K of its own incident firm edges
(counting is sound where plain arc consistency is not). The scored ascent is held
to the same budget, tracking the total number of broken edges rather than
refusing every one.

What it buys and costs, real TNF-α, seed 0:

| K | build | mean options/peak | envelope | single call |
|---|---|---|---|---|
| 0 (default) | 0.98 s | 19.0 | 98.8 % (1 truth pruned) | **57.6 %** |
| 1 | 1.80 s | 24.2 | **100.0 %** | 15.3 % |
| 2 | 2.01 s | 25.6 | **100.0 %** | 62.4 % |

So the budget repairs **MAUS's product** (the option-set envelope), not MAGIC's.
Raise it when the option sets are the deliverable and the data are real; leave it
at 0 when the single call is. On the simulated targets the envelope is already
100 % at K=0, so there is nothing to repair and the wider bounds only cost —
build time grows fast where domains are wide (MBP 2.9 → 12.5 → 35.7 s, mean
options 12.3 → 27.4). Reproduce with `python heldout_experiment.py budget`.

**Why the budget is not raised automatically.** `--auto-violations` exists and
uses the same held-out comparison, but it is **off by default**: across 7 targets
× 6 noise draws it fires 4 times for +43.5 and +47.1 points on real TNF-α and
−12.7 on REC2, −5.8 on TNF-α at another ascent seed. The two TNF-α outcomes come
from identical data and differ only in the multistart seed, so no gate separates
the good fires from the bad; and a held-out rate is not comparable across budgets
without a complexity penalty, since wider bounds explain more rows by being freer.

**Recorded negative result:** applying the same held-out criterion one level
deeper — picking among the multistart's individual restarts instead of the best
objective — does *not* work (74.8 vs 75.4 mean, and up to −11.8 on a dataset).
Roughly 33 restarts land near-tied, and the held-out score cannot separate them;
it is only informative at the coarse regime level.

## Layout

```
mm/structure.py  mmCIF/PDB parse, multimer chain images, distance-classified graph
mm/peaks.py      HMQC + 3D (C2,C1,H1) parsing and frequency matching
mm/engine.py     MAUS SAT option-sets (optionally violation-tolerant)
                 + MAGIC 1/r⁶ scored commitment
                 + held-out ambiguous-row selection of the enforcement regime
mm/simulate.py   BMRB / shift-table → noisy peak lists (N(0,σ)) + truth key
mm/__main__.py   `assign` / `simulate` CLI
```
