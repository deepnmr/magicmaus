# MAUS web (maus.research.chop.edu) vs local magicmaus (`mm/`) — TNFα

Date: 2026-07-11. Email for web results: dlee04@kbsi.re.kr.

## Web run status: BLOCKED (server outage)

maus.research.chop.edu shows **"UNDER CONSTRUCTION!! ... email ... for job
submissions while we fix an error with the frontend server."**

`POST /submit` (all required fields + files + valid CSRF cookie/token +
Referer) returns HTTP 200 whose body is **byte-identical** to the homepage form
(13043 vs 13045 B; stripped-text diff empty). No validation errors, no redirect,
no queue/job page → the submit view is currently disabled server-side. This is
their outage, not an input problem (CSRF passed = not 403; form accepted every
field). The prepared bundle is correct and ready to email per their banner.

## Inputs prepared to match the /io spec

| MAUS web field | value / file |
|---|---|
| PDB | `tnfa_AB.pdb` (chains A,B) |
| PDB chain | A |
| Symmetric oligomer | Yes; Intermolecular contact chain = B |
| Sequence | 157-aa soluble TNFα (V1…L157) |
| Labeling scheme | A, T, I, L, V |
| Stereospecific | none (both methyls, non-stereospecific) |
| 2D HMQC | `tnfa_2d.list` (SPARKY, `VX1` = type V, X-tag unforced, geminals share id) |
| NOE type | 3D CCH |
| NOESY long / short | `tnfa_noesy.list` (single mixing-time list used for both slots) |
| Distances / tols | defaults (long 10 Å, short 8 Å, cluster C 0.15 / H 0.02) |

Bundle: `MAUS_web_TNFa_inputs.zip`. Note: TNFα NOESY is single mixing time; the
web 3D path wants two lists, so the one list is supplied as both long and short
(union unchanged, diagonals overlap perfectly).

## Local `mm/` results (what the web would be compared against)

`mm assign <struct> hmqc.tsv noesy_intensity.tsv --hmbc hmbc.tsv --truth ... --tol-h 0.02 --tol-c 0.1`

| structure | truth-in-envelope | narrow(≤3 opt) | mm single-call | confident(scored) |
|---|---|---|---|---|
| full trimer (A,B,C, min-dist) | 84/85 = 98.8% | 6/85 | 17/85 = 20.0% | 12/29 = 41.4% |
| **A+B (= web's chain A + cross B)** | **84/85 = 98.8%** | 6/85 | 17/85 = 20.0% | 12/29 = 41.4% |
| single protomer (monomer) | 64/85 = 75.3% | 11/85 | 11/85 = 12.9% | 7/29 = 24.1% |

Option-set size on A+B: min 2, median 21, max 36 (85 peaks).

### Key finding
**A+B two-chain ≡ full trimer** for this data (identical envelope and calls).
So the web MAUS single-cross-chain limit costs nothing here — the load-bearing
inter-subunit interface is A↔B. Monomer collapses to 75% envelope, confirming
inter-subunit NOEs are essential. → the prepared web input is scientifically sound.

### What the comparison would show
- **Web MAUS output** = the per-peak *option set* (never-exclude envelope). On
  this input: ~84/85 truth-in-envelope, mostly wide (>3 options), 6 peaks
  narrowed to 2–3, 0 uniquely resolved.
- **Local `mm/`** = same MAUS envelope **plus** a MAGIC single commitment per
  peak: 17/85 exact overall, 41% on its confident subset.

MAUS stops at option sets; magicmaus commits one coherent call inside them.
Per-peak detail: `local_mm_calls_ABstructure.tsv` (its `options` column is the
web-MAUS-equivalent envelope; `call`/`confidence` are the mm addition).
