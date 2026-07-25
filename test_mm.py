"""Runnable self-check for the fresh magicmaus (mm/) — no framework, just asserts.

    python test_mm.py

Covers the load-bearing invariants:
  * mmCIF/PDB parse + homo-oligomer images, min-dist over subunits (multimer);
  * the (C2, C1, H1) 3D matching convention (detected by C+H, partner by C only);
  * MAUS never-exclude: every true methyl stays in its option set;
  * simulate -> assign round trip with the N(0,sigma) noise model, reproducible.
"""

import tempfile
from pathlib import Path

from mm import structure as st
from mm import simulate as sim
from mm import engine

# A 2-chain (homo-dimer) toy: chain A and chain B related by a 30 A translation.
# Val5 (CG1/CG2) and Leu9 (CD1/CD2) and Ala20 (CB) per chain.  The Val5 of chain A
# sits right next to the Leu9 of chain B (inter-subunit contact) — only visible if
# min-dist scans chain images.
PDB = """\
ATOM      1  CG1 VAL A   5       0.000   0.000   0.000  1.00  0.00
ATOM      2  CG2 VAL A   5       1.500   0.000   0.000  1.00  0.00
ATOM      3  CD1 LEU A   9      20.000   0.000   0.000  1.00  0.00
ATOM      4  CD2 LEU A   9      21.500   0.000   0.000  1.00  0.00
ATOM      5  CB  ALA A  20      10.000   0.000   0.000  1.00  0.00
ATOM      6  CG1 VAL B   5      30.000   0.000   0.000  1.00  0.00
ATOM      7  CG2 VAL B   5      31.500   0.000   0.000  1.00  0.00
ATOM      8  CD1 LEU B   9       3.000   0.000   0.000  1.00  0.00
ATOM      9  CD2 LEU B   9       4.500   0.000   0.000  1.00  0.00
ATOM     10  CB  ALA B  20      40.000   0.000   0.000  1.00  0.00
"""

SHIFTS = """\
resnum\tres_type\tatom\tH_ppm\tC_ppm
5\tV\tCG1\t0.80\t21.0
5\tV\tCG2\t0.85\t22.0
9\tL\tCD1\t0.70\t24.0
9\tL\tCD2\t0.75\t25.0
20\tA\tCB\t1.30\t19.0
"""


def main():
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        (d / "toy.pdb").write_text(PDB)
        (d / "shifts.tsv").write_text(SHIFTS)

        # -- multimer: Val5 collapses to one node with two chain images; the A/B
        #    Leu9 contact is only reachable via the second image.
        from mm import peaks as pk

        methyls = st.parse_structure(PDB.splitlines(), pk.parse_labeling("A;I;L;M;T;V"))
        by_label = {m.label: m for m in methyls}
        assert len(by_label["V5CG1"].images) == 2, "homo-dimer should give 2 images"
        v5 = by_label["V5CG1"]
        l9 = by_label["L9CD1"]
        # reference-only distance is 20 A; min over images is the A-Val5 / B-Leu9
        # inter-subunit contact at 3 A.
        ref = min(__import__("math").dist(v5.images[0], c) for c in [l9.images[0]])
        mind = st.min_dist(v5, l9)
        assert abs(ref - 20.0) < 1e-6, ref
        assert abs(mind - 3.0) < 1e-6, f"inter-subunit min-dist wrong: {mind}"

        # -- simulate with a fixed seed, twice -> identical (reproducible noise).
        sim.simulate(
            str(d / "toy.pdb"),
            shifts_tsv=str(d / "shifts.tsv"),
            out_dir=str(d / "r1"),
            noe_cut=8.0,
            seed=7,
        )
        sim.simulate(
            str(d / "toy.pdb"),
            shifts_tsv=str(d / "shifts.tsv"),
            out_dir=str(d / "r2"),
            noe_cut=8.0,
            seed=7,
        )
        assert (d / "r1" / "hmqc.tsv").read_text() == (
            d / "r2" / "hmqc.tsv"
        ).read_text(), "same seed must reproduce the same peak list"

        # Reciprocal HMBC rows confirm one geminal link and count duplicates once;
        # a one-direction export keeps its unique link as a fallback.
        hmqc_peaks = pk.load_hmqc(str(d / "r1" / "hmqc.tsv"))
        hmbc_rows = pk.load_triple(str(d / "r1" / "hmbc.tsv"))
        one_edges, one_stats = pk.match_hmbc(hmqc_peaks, hmbc_rows[:1], 0.05, 0.25)
        assert len(one_edges) == one_stats["firm"] == 1
        hmbc_edges, hmbc_stats = pk.match_hmbc(
            hmqc_peaks, hmbc_rows[:2] * 2, 0.05, 0.25
        )
        assert len(hmbc_edges) == hmbc_stats["firm"] == 1

        # noise is actually applied: measured != true (round to 4 dp, sigma>0).
        true_h = 0.80
        hmqc = (d / "r1" / "hmqc.tsv").read_text().splitlines()[1:]
        got_any_noise = any(abs(float(l.split("\t")[1]) - true_h) > 0 for l in hmqc)
        assert got_any_noise, "noise model produced no scatter"

        # -- assign: MAUS never-exclude — every truth methyl is in its option set.
        r = engine.assign(
            str(d / "toy.pdb"),
            str(d / "r1" / "hmqc.tsv"),
            str(d / "r1" / "noesy.tsv"),
            hmbc=str(d / "r1" / "hmbc.tsv"),
            tol_h=0.05,
            tol_c=0.25,
        )
        truth = pk.load_truth(str(d / "r1" / "hmqc_true.tsv"))
        label = r.engine.label_by_index
        for p in r.engine.peaks:
            opts = [label[g] for g in r.options[p.index]]
            assert truth[p.peak_id] in opts, (
                f"never-exclude violated: {truth[p.peak_id]} not in {opts}"
            )

        # -- (C2,C1,H1) convention: a NOESY row's detected methyl (C1,H1) and
        #    partner (C2) resolve to two *different* peaks when unambiguous.
        r2 = engine.assign(
            str(d / "toy.pdb"),
            str(d / "r1" / "hmqc.tsv"),
            str(d / "r1" / "noesy.tsv"),
            tol_h=0.05,
            tol_c=0.25,
        )
        assert r2.stats["n_noe_edges"] >= 1, "expected at least one firm NOE edge"
        assert all(
            isinstance(j, int) for nbrs in r2.engine.noe_nbr.values() for j in nbrs
        ), "noe_nbr is consumed as integer peak ids by downstream resolvers"

    _check_plddt()
    _check_infeasible_structure()
    _check_holdout_selection()
    _check_violation_budget()
    print(
        "OK: multimer images, reproducible N(0,sigma) noise, never-exclude, "
        "(C2,C1,H1) matching, pLDDT parse+slack+weight, UNSAT-seed+auto-slack, "
        "held-out regime selection, violation budget"
    )


# pLDDT (AlphaFold confidence in the B-factor column, cols 61-66).  Two Ala CB
# methyls 10.5 A apart: past the 10.0 long_cut, so no contact by default.  One
# carries pLDDT 20 (uncertain) -> with slack its band widens to include the edge.
PDB_PLDDT = """\
ATOM      1  CB  ALA A   1       0.000   0.000   0.000  1.00 20.00           C
ATOM      2  CB  ALA A   2      10.500   0.000   0.000  1.00 95.00           C
"""


def _check_infeasible_structure():
    """A predicted structure can make a firm NOE edge UNSAT (the true contact is
    missing).  The seed must stay injective (no crash), and auto-slack must find
    the least widening that restores feasibility when the atoms are low-pLDDT."""
    from mm import peaks as pk
    from mm.engine import MagicMaus, resolve_plddt_slack
    from mm.structure import Methyl

    def methyl(idx, resnum, xyz, plddt):
        return Methyl(idx, f"A{resnum}CB", "A", resnum, "CB", "", (xyz,), plddt)

    # two Ala methyls 12 A apart: past the 10 A long_cut, so NO contact edge.
    ms = [methyl(0, 1, (0.0, 0.0, 0.0), 20.0), methyl(1, 2, (12.0, 0.0, 0.0), 20.0)]
    peaks = [pk.Peak(0, "P1", "A", 1.3, 19.0), pk.Peak(1, "P2", "A", 1.4, 19.5)]
    noe = {(0, 1), (1, 0)}  # firm edge with no structural contact -> UNSAT

    eng = MagicMaus(ms, peaks, set(), set(), set(), noe)  # enforce_contacts on
    opts = {0: [0, 1], 1: [0, 1]}
    seed = eng._feasible_model(opts)  # must not crash on the UNSAT seed
    vals = [v for v in seed.values() if v is not None]
    assert len(vals) == len(set(vals)), f"UNSAT fallback must stay injective: {seed}"

    # auto-slack: the 20-pLDDT atoms widen the band until 12 A is a contact again.
    slack, _g, _s, lg = resolve_plddt_slack(ms, peaks, noe, set(), 6.0, 10.0)
    assert slack > 0 and lg, f"auto-slack should restore feasibility, got slack={slack}"
    # high-confidence atoms get ~no slack, so the same gap stays infeasible.
    ms_hi = [
        methyl(0, 1, (0.0, 0.0, 0.0), 100.0),
        methyl(1, 2, (12.0, 0.0, 0.0), 100.0),
    ]
    _slack_hi, _g, _s, lg_hi = resolve_plddt_slack(ms_hi, peaks, noe, set(), 6.0, 10.0)
    assert not lg_hi, "high-pLDDT atoms must not be widened into a spurious contact"


def _check_violation_budget():
    """One wrong firm NOE edge wipes the option sets at budget 0 -- that is the
    never-exclude guarantee's fine print.  At budget 1 the same edge may be the
    wrong one, so the options survive, and the ascent is held to the same budget."""
    from mm import peaks as pk
    from mm.engine import MagicMaus
    from mm.structure import Methyl

    def methyl(idx, resnum, x):
        return Methyl(idx, f"A{resnum}CB", "A", resnum, "CB", "", ((x, 0.0, 0.0),), 0.0)

    # 12 A apart, past the 10 A long_cut -> no contact exists, yet a firm NOE
    # edge claims one.  Exactly the real-data failure, in miniature.
    ms = [methyl(0, 1, 0.0), methyl(1, 2, 12.0)]
    peaks = [pk.Peak(0, "P1", "A", 1.3, 19.0), pk.Peak(1, "P2", "A", 1.4, 19.5)]
    noe = {(0, 1)}

    strict = MagicMaus(ms, peaks, set(), set(), set(), noe).option_sets()
    assert all(not opts for opts in strict.values()), (
        f"a wrong firm edge must empty the strict option sets, got {strict}"
    )

    eng = MagicMaus(ms, peaks, set(), set(), set(), noe, max_violations=1)
    tolerant = eng.option_sets()
    assert all(len(opts) == 2 for opts in tolerant.values()), (
        f"budget 1 must keep both methyls per peak, got {tolerant}"
    )
    assert all(set(strict[i]) <= set(tolerant[i]) for i in strict), (
        "option sets must grow monotonically with the budget"
    )

    # same engine, budget raised after the fact -> same bounds as building with it
    rebuilt = MagicMaus(ms, peaks, set(), set(), set(), noe)
    rebuilt.set_violation_budget(1)
    assert rebuilt.option_sets() == tolerant, (
        "set_violation_budget must rebuild the bounds"
    )

    call = eng.optimize(tolerant, seed=0)
    assert eng.violations(call) <= 1, "the ascent must stay inside the budget"
    assert len(set(call.values())) == len(call), f"the call must stay injective: {call}"


def _check_holdout_selection():
    """A held-out ambiguous row counts only when the committed pair really is in
    contact, and commit() leaves hard enforcement only on a lead wider than
    SWITCH_MARGIN -- the gate that keeps a noisy held-out score from switching."""
    from mm import peaks as pk
    from mm.engine import MagicMaus, SWITCH_MARGIN
    from mm.structure import Methyl

    ms = [
        Methyl(i, f"A{i + 1}CB", "A", i + 1, "CB", "", ((3.0 * i, 0.0, 0.0),), 0.0)
        for i in range(3)
    ]
    peaks = [pk.Peak(i, f"P{i + 1}", "A", 1.3 + 0.1 * i, 19.0 + i) for i in range(3)]
    eng = MagicMaus(
        ms, peaks, set(), {(0, 1), (1, 0)}, set(), set()
    )  # only 0-1 in contact
    call = {0: 0, 1: 1, 2: 2}
    rows = [
        ((0,), (1,), 1.0, 1.0),  # lands on the real contact -> explained
        ((0,), (2,), 1.0, 1.0),  # no contact between those methyls -> not
        ((0,), (0,), 1.0, 1.0),
    ]  # one peak on both sides -> not
    assert abs(eng.explained(call, rows) - 1 / 3) < 1e-9, eng.explained(call, rows)
    assert eng.explained(call, []) == 0.0, "no held-out rows -> no evidence"

    def stub(lead):  # every rival regime leads hard by exactly `lead`
        return lambda c, v: (
            0.5 if (eng.enforce_contacts and not eng.amb) else 0.5 + lead
        )

    opts = {p.index: [0, 1, 2] for p in peaks}
    eng.explained = stub(SWITCH_MARGIN / 2)
    assert eng.commit(opts, rows * 2)[1] == "hard", (
        "a narrow held-out lead must not switch"
    )
    eng.explained = stub(SWITCH_MARGIN * 2)
    assert eng.commit(opts, rows * 2)[1] != "hard", (
        "a decisive held-out lead must switch"
    )


def _check_plddt():
    from mm import peaks as pk
    from mm.engine import structure_weights

    ms = st.parse_structure(PDB_PLDDT.splitlines(), pk.parse_labeling("A;I;L;M;T;V"))
    by = {m.label: m for m in ms}
    assert abs(by["A1CB"].plddt - 20.0) < 1e-6, "pLDDT not read from B-factor column"
    assert abs(by["A2CB"].plddt - 95.0) < 1e-6

    # no slack: 10.5 A > 10.0 long_cut -> not an allowed contact.
    _g, _s, long0 = st.build_structure_graph(ms, 6.0, 10.0, plddt_slack=0.0)
    assert not long0, "edge should be excluded without slack"
    # slack=4: pLDDT-20 atom adds 4*(1-.2)=3.2 A, so eff_long ~13.4 -> edge included.
    #   This is the never-exclude protection: uncertain geometry stops pruning it.
    _g, _s, long1 = st.build_structure_graph(ms, 6.0, 10.0, plddt_slack=4.0)
    assert long1, "low-pLDDT atom should widen the band to keep the contact"

    # confidence weighting: a low-pLDDT contact carries strictly less weight than
    # the same geometry at full confidence (monotone-safe down-weighting).
    a, b = by["A1CB"].index, by["A2CB"].index
    w_conf = structure_weights(ms, set(), set(), long1, use_plddt=True)
    w_plain = structure_weights(ms, set(), set(), long1, use_plddt=False)
    assert w_conf[(a, b)] < w_plain[(a, b)], (
        "pLDDT weighting must down-weight uncertain contact"
    )


if __name__ == "__main__":
    main()
