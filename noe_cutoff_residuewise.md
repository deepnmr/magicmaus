# NOE cutoff residue-wise assignment sweep

## Setup

- BMRB-backed targets: UBQ, HNH, IL2, MBP, REC2, REC3 (499 HMQC peaks total).
- Simulated HMQC noise: sigma_H = 0.02 ppm, sigma_C = 0.10 ppm, seed 0.
- HMBC-HMQC is included. The simulated NOESY contains pairs with distance
  strictly less than the listed cutoff; the assignment structure graph remains
  at its 6/10 A short/long cutoffs.
- Residue-wise correctness compares `(residue type, residue number)` for every
  HMQC peak and ignores Leu/Val geminal atom swaps. Percentages below are the
  unweighted macro mean across the six targets.
- `MAUS forced` is not a ranked MAUS assignment: unique residue calls are
  meaningful, but ambiguous option sets are forced to their arbitrary first
  option only to provide a single-call baseline. MAUS's honest outputs are its
  residue-decisive coverage and envelope in the aggregate TSV.
- MBP at 5 A uses the documented arc-consistency option-domain fallback because
  exact sparse-domain enumeration is intractable; all other rows use exact
  option enumeration.

## Six-target macro mean

| NOE cutoff | Mean firm NOEs | MAUS forced | MAGIC | magicmaus | Envelope | Winner |
|---:|---:|---:|---:|---:|---:|---|
| 5 A | 40.7 | 11.4% | **35.2%** | 34.2% | 100.0% | MAGIC (with MBP fallback) |
| 6 A | 68.0 | 24.5% | 36.7% | **44.6%** | 100.0% | magicmaus |
| 7 A | 99.3 | 41.6% | 37.8% | **69.4%** | 100.0% | magicmaus |
| 8 A | 134.7 | 59.7% | 38.6% | **78.2%** | 100.0% | magicmaus |
| 9 A | 174.3 | 75.7% | 38.5% | **86.5%** | 100.0% | magicmaus |
| 10 A | 221.2 | 83.5% | 39.1% | **89.0%** | 100.0% | magicmaus |

The peak-pooled result (all 499 peaks, so MBP carries more weight) has the same
cutoff-level winner under the same MBP fallback:

| NOE cutoff | MAUS forced | MAGIC | magicmaus |
|---:|---:|---:|---:|
| 5 A | 8.2% | **32.1%** | 27.7% |
| 6 A | 17.2% | 34.1% | **34.9%** |
| 7 A | 34.3% | 35.7% | **64.9%** |
| 8 A | 53.7% | 36.7% | **75.2%** |
| 9 A | 69.5% | 36.9% | **82.6%** |
| 10 A | 79.6% | 37.3% | **85.8%** |

## magicmaus residue-wise accuracy by target

| Target | Peaks | 5 A | 6 A | 7 A | 8 A | 9 A | 10 A | Best |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| UBQ | 43 | 81.4% | 93.0% | 88.4% | **100.0%** | 95.3% | 95.3% | 8 A |
| HNH | 57 | 61.4% | 82.5% | **96.5%** | 87.7% | **96.5%** | 94.7% | 7/9 A |
| IL2 | 59 | 37.3% | 55.9% | 83.1% | 71.2% | **86.4%** | 81.4% | 9 A |
| MBP | 192 | 22.9%* | 21.9% | 66.1% | 70.8% | 72.9% | **76.0%** | 10 A |
| REC2 | 63 | 0.0% | 0.0% | 68.3% | 66.7% | 79.4% | **88.9%** | 10 A |
| REC3 | 85 | 2.4% | 14.1% | 14.1% | 72.9% | 88.2% | **97.6%** | 10 A |

`*` MBP 5 A uses the loose arc-consistency fallback described above.

## Interpretation

- Mean firm-NOE density rises 5.4-fold from 5 to 10 A. As more MAUS domains
  become residue-decisive, even its forced baseline rises sharply, while
  full-space MAGIC stays nearly flat at 35.2-39.1%.
- With the MBP fallback, MAGIC leads the 5 A macro mean by 1.0 percentage point.
  This is conditional, not an exact 5 A winner: exact MBP enumeration is
  intractable, and an exact MBP result of 28.8% would reverse that macro ranking.
  magicmaus leads from 6 A onward and gains 54.8 points between 5 and 10 A.
- Accuracy is not strictly monotonic for every target because a changed NOE
  network changes the discrete SAT domains and the scored-search basin. The
  envelope remains 100% in all 36 rows, so the true residue is never pruned.

Full method-level results are in `noe_cutoff_residuewise.tsv`; all 2,994
cutoff/peak assignments are in `noe_cutoff_assignments.tsv`.
