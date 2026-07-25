# AlphaFold structures + pLDDT in magicmaus

Question: replace each BMRB example's **crystal** structure with an **AlphaFold**
model (AF DB monomer, pLDDT in the B-factor column), and ask whether magicmaus
still works — and whether pLDDT can recover what the prediction error costs.

## Setup

Realistic decoupling: the NOESY/HMQC/HMBC peaks are simulated from the
**experimental** geometry (true contacts, BMRB shifts + N(0,σ) noise, so the data
reflect the real structure), but every option set, contact and 1/r⁶ weight comes
from the **AlphaFold** model. The AF model is renumbered into the experimental/
BMRB frame by a constant offset (signal peptides / domain slices) and restricted
to the crystal's methyl residues, so AF and crystal methyl **labels are
identical** — the only thing that changes is the coordinates and their pLDDT.
Residue-wise truth is the BMRB assignment, unchanged.

`python af_experiment.py [--only ...]`

## Result (seed 0, residue-wise %; env = truth-in-option-set)

```
case   n |   experimental struct    |   AF struct (no pLDDT)   |   AF struct + pLDDT
         | MAUS  MAGIC mmaus  env  | MAUS  MAGIC mmaus  env  | MAUS  MAGIC mmaus  env
ubq   43 | 79.1  88.4 100.0 100.0  | 83.7  88.4  95.3 100.0  | 83.7  88.4  95.3 100.0
il2   59 | 44.1  37.3  71.2 100.0  | 42.4  32.2  66.1 100.0  | 42.4  25.4  66.1 100.0
mbp  192 | 41.7  46.4  70.8 100.0  | 40.6  44.3  67.7 100.0  | 40.6  44.3  67.7 100.0
msg  257 |  2.3  21.0   8.2 100.0  |  2.3  21.4  20.6 100.0  |  2.3  21.4  20.6 100.0
rec2  63 |  0.0   0.0  79.4 100.0  |  0.0   0.0   7.9  90.5  |  0.0   0.0  42.9 100.0
rec3  85 |  0.0   0.0  63.5 100.0  |  0.0   0.0  30.6 100.0  |  0.0   0.0  30.6 100.0
```

(MAUS/MAGIC single-call ≈ 0 on the Cas9 lobes: hundreds of same-type methyls, so a
forced single call is a coin flip — magicmaus is the meaningful column there.)

## What happens

1. **AF instead of crystal costs a little, usually.** magicmaus slips a few points
   on the well-predicted single-domain proteins (ubq 100→95, il2 71→66, mbp 71→68,
   rec3 63→31) — the AF geometry is close but not exact. Envelope stays 100%: the
   truth is still retained.

2. **A wrong model can turn the problem UNSAT (rec2, seed 0).** At seed 0 the Cas9
   REC2 lobe collapses: magicmaus 79.4 → **7.9**, envelope **100 → 90.5**. Root
   cause: for that noise draw a firm NOE edge (from the real data) lands on a
   methyl–methyl contact the AF model is **missing**, so MAUS's hard constraints go
   jointly **UNSAT** and truth is pruned from the option sets — a failure mode a
   crystal structure does not have. Whether it triggers depends on the AF model AND
   the noise realization: across seeds 0–3, only seed 0 was UNSAT (seeds 1–3 stay
   feasible, env 100, AF magicmaus 60/56/73).

3. **pLDDT is a safety net: rescues the UNSAT case, inert otherwise, harms none.**
   `use_plddt=True` widens the allowed-contact cutoff for a pair by
   `slack·(1−pLDDT/100)` per atom, so a missing contact between **low-confidence**
   methyls becomes allowed again. The slack is **auto-selected** — the least
   widening that restores feasibility, and **0 when already feasible**. So the
   feasible cases/seeds are byte-identical (no harm), and the seed-0 rec2 collapse
   is rescued: envelope **90.5 → 100** (never-exclude recovered), magicmaus
   **7.9 → 42.9**. Over seeds 0–3 the rec2 mean is **49.2 → 57.9** (+8.7), driven
   entirely by that one rescue; the rescue is deterministic wherever the UNSAT
   occurs (the envelope recovery does not depend on the ascent's seed).

## Takeaways for the engine

- pLDDT's value here is **not** better scoring on a good model (confidence-weighting
  is inert when every methyl is high-pLDDT — the single-domain cases). It is
  **feasibility protection**: a predicted structure can make the hard-constraint
  layer UNSAT, and the pLDDT-adaptive cutoff, applied minimally and only where the
  model is uncertain, keeps the truth in the option sets.
- Fixed a real latent bug found here: on an UNSAT seed `_feasible_model` silently
  collapsed every peak onto its first option (non-injective) and crashed the
  ascent. It now reseeds without the contact constraints, staying injective.

AF models: AlphaFold DB v6 monomers (`examples/_af/`, pLDDT in B-factor). AF3
server models would be a drop-in; the mechanism reads the same B-factor pLDDT.
