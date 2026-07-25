"""Evidence for heldout_experiment.md — the held-out ambiguous NOE rows as the
signal that decides how hard the scored ascent should hold the firm edges.

    python heldout_experiment.py matrix              # pruning x enforcement 2x2
    python heldout_experiment.py sweep               # regime scores + margin sweep
    python heldout_experiment.py pool  --seeds 0 1   # selection among restarts
    python heldout_experiment.py budget              # violation-tolerant bounds

`budget` is the violation-tolerant MAUS ladder: what letting the bounds treat k
firm edges as wrong costs (build time, option-set width) and buys (envelope).

`sweep` is the one that sets SWITCH_MARGIN: it prints, for every margin, the mean
residue-wise accuracy of the selector and the worst single-dataset change against
always enforcing.  `pool` is the recorded negative result.
"""

from __future__ import annotations

import argparse
import tempfile
import time
from pathlib import Path

from mm import peaks as pk
from mm import simulate as sim
from mm import structure as st
from mm.engine import SWITCH_MARGIN, MagicMaus
from compare_all import EX, EXAMPLES, pdb_to_cif

TARGETS = ["ubq", "hnh", "il2", "mbp", "rec2", "rec3", "TNFa"]
REGIMES = ("hard", "soft", "hard_amb", "soft_amb")


def load(name, seed, noe_cut=8.0):
    """(engine, peaks, ambiguous rows, truth residue per peak, residue per methyl)."""
    _, struct, src = {e[0]: e for e in EXAMPLES}[name]
    tmp = Path(tempfile.mkdtemp())
    sp = EX / name / struct
    cif = sp if sp.suffix == ".cif" else tmp / "s.cif"
    if sp.suffix != ".cif":
        pdb_to_cif(sp, cif)
    if src.get("real"):  # real peak lists: the seed only moves the ascent
        f = lambda k: str(EX / name / src[k])
        hmqc, noesy, hmbc, truth = f("hmqc"), f("noesy"), f("hmbc"), f("truth")
    else:
        out = tmp / name
        sim.simulate(
            str(cif),
            out_dir=str(out),
            noe_cut=noe_cut,
            seed=seed,
            **{k: str(EX / name / v) for k, v in src.items()},
        )
        hmqc, noesy = str(out / "hmqc.tsv"), str(out / "noesy.tsv")
        hmbc, truth = str(out / "hmbc.tsv"), str(out / "hmqc_true.tsv")

    lab = pk.parse_labeling("A;I;L;M;T;V")
    methyls = st.parse_structure(Path(cif).read_text().splitlines(), lab)
    peaks = pk.load_hmqc(hmqc)
    gem, sh, lo = st.build_structure_graph(methyls, 6.0, 10.0)
    noe, inten, amb, _ = pk.match_noesy(
        peaks, pk.load_triple(noesy), 0.02, 0.10, keep_amb=True
    )
    gl, _ = pk.match_hmbc(peaks, pk.load_triple(hmbc), 0.02, 0.10)
    eng = MagicMaus(methyls, peaks, gem, sh, lo, noe, gl, edge_intensity=inten)
    res_of = {m.index: (m.res_type, m.res_num) for m in methyls}
    by_label = {m.label: m.index for m in methyls}
    tmap = pk.load_truth(truth)
    tres = {p.index: res_of.get(by_label.get(tmap.get(p.peak_id, ""))) for p in peaks}
    return eng, peaks, amb, tres, res_of


def accuracy(call, peaks, tres, res_of):
    """Residue-wise: the called methyl's residue equals the true one."""
    ok = sum(
        1
        for p in peaks
        if call.get(p.index) is not None
        and tres[p.index]
        and res_of[call[p.index]] == tres[p.index]
    )
    return 100.0 * ok / len(peaks)


def _matrix(targets, seeds):
    print(
        f"{'target':6s} {'sd':>2s} | "
        + " ".join(
            f"{s:>10s}" for s in ("maus_hard", "maus_soft", "full_hard", "full_soft")
        )
    )
    for name in targets:
        for seed in seeds:
            eng, peaks, amb, tres, res_of = load(name, seed)
            spaces = {
                "maus": eng.option_sets(),
                "full": {
                    p.index: list(eng.core.sites_by_type.get(p.res_type, []))
                    for p in peaks
                },
            }
            eng.set_soft_evidence([])
            cells = []
            for sp in ("maus", "full"):
                for hard in (True, False):
                    eng.enforce_contacts = hard
                    cells.append(
                        accuracy(
                            eng.optimize(spaces[sp], seed=seed), peaks, tres, res_of
                        )
                    )
            print(f"{name:6s} {seed:2d} | " + " ".join(f"{c:9.1f}%" for c in cells))


def _regime_scores(targets, seeds):
    """Per (target, seed): each regime's held-out score and true accuracy."""
    rows = []
    for name in targets:
        for seed in seeds:
            eng, peaks, amb, tres, res_of = load(name, seed)
            options = eng.option_sets()
            train, valid = amb[0::2], amb[1::2]
            got = {}
            for r in REGIMES:
                eng.enforce_contacts = not r.startswith("soft")
                eng.set_soft_evidence(train if r.endswith("_amb") else [])
                call = eng.optimize(options, seed=seed)
                got[r] = (
                    100 * eng.explained(call, valid),
                    accuracy(call, peaks, tres, res_of),
                )
            rows.append((name, seed, got))
            print(
                f"  {name:6s} seed {seed} | "
                + "  ".join(
                    f"{r}: {got[r][1]:5.1f}% @ held-out {got[r][0]:6.2f}"
                    for r in REGIMES
                )
            )
    return rows


def _sweep(targets, seeds):
    rows = _regime_scores(targets, seeds)
    print(
        f"\n{'margin':>7s} {'auto':>7s} {'always-hard':>12s} {'gain':>7s} "
        f"{'worst':>7s} {'oracle':>7s}  win/loss"
    )
    for margin in (0, 1, 2, 3, 4, 4.5, 5, 5.5, 6, 7, 8, 10):
        auto = hard = oracle = 0.0
        worst, win, loss = 0.0, 0, 0
        for _n, _s, got in rows:
            floor, best = got["hard"][0] + margin, "hard"
            for r in REGIMES[1:]:
                if got[r][0] > floor:
                    floor, best = got[r][0], r
            diff = got[best][1] - got["hard"][1]
            auto += got[best][1]
            hard += got["hard"][1]
            oracle += max(got[r][1] for r in REGIMES)
            worst = min(worst, diff)
            win += diff > 0.05
            loss += diff < -0.05
        k = len(rows)
        star = " <- shipped" if abs(margin - 100 * SWITCH_MARGIN) < 1e-9 else ""
        print(
            f"{margin:7.1f} {auto / k:6.2f}% {hard / k:11.2f}% {(auto - hard) / k:+6.2f} "
            f"{worst:+6.1f} {oracle / k:6.2f}%  {win}/{loss}{star}"
        )


def _pool(targets, seeds):
    """Negative result: the same criterion applied to individual restarts."""
    cur = pooled = oracle = 0.0
    worst, k = 0.0, 0
    for name in targets:
        for seed in seeds:
            eng, peaks, amb, tres, res_of = load(name, seed)
            options = eng.option_sets()
            train, valid = amb[0::2], amb[1::2]
            free = [p.index for p in peaks if len(options[p.index]) > 1]
            movable = [i for i in free if eng.noe_nbr.get(i) or eng.gem_nbr.get(i)]
            cands = []
            for r in REGIMES:
                eng.enforce_contacts = not r.startswith("soft")
                eng.set_soft_evidence(train if r.endswith("_amb") else [])
                maps = [eng._improve(eng._feasible_model(options), options, movable)]
                if movable:
                    for c in eng._diverse_seeds(
                        options, min(32, 2 * len(movable)), seed
                    ):
                        maps.append(eng._improve(c, options, movable))
                for m in maps:
                    cands.append(
                        (
                            r,
                            eng._total_obj(m),
                            100 * eng.explained(m, valid),
                            accuracy(m, peaks, tres, res_of),
                        )
                    )
            today = max((c for c in cands if c[0] == "hard"), key=lambda c: c[1])
            best = max(cands, key=lambda c: (c[2], c[1]))
            take = best if best[2] > today[2] + 100 * SWITCH_MARGIN else today
            cur += today[3]
            pooled += take[3]
            oracle += max(c[3] for c in cands)
            worst = min(worst, take[3] - today[3])
            k += 1
            print(
                f"  {name:6s} seed {seed} | best-objective {today[3]:5.1f}%  "
                f"held-out-picked {take[3]:5.1f}%  (best possible {max(c[3] for c in cands):5.1f}%)"
            )
    print(
        f"\nrestart-level selection: {pooled / k:.2f}% vs {cur / k:.2f}% today, "
        f"worst {worst:+.1f}, oracle over all candidates {oracle / k:.2f}%"
    )


def _budget(targets, seeds, ks=(0, 1, 2)):
    """What a violation budget costs and buys, per target/seed."""
    print(f"{'target':6s} {'sd':>2s} {'k':>2s} {'build_s':>8s} {'mean_opts':>10s} "
          f"{'envelope':>9s} {'best regime':>12s} {'-> acc':>7s} {'held-out':>9s}")
    for name in targets:
        for seed in seeds:
            eng, peaks, amb, tres, res_of = load(name, seed)
            valid = amb[1::2]
            for k in ks:
                t0 = time.time()
                eng.set_violation_budget(k)
                options = eng.option_sets()
                build = time.time() - t0
                env = sum(1 for p in peaks if tres[p.index]
                          and tres[p.index] in {res_of[g] for g in options[p.index]})
                scored = []
                for r in REGIMES:
                    eng.enter_regime(r, amb)
                    call = eng.optimize(options, seed=seed)
                    scored.append((100 * eng.explained(call, valid),
                                   accuracy(call, peaks, tres, res_of), r))
                val, acc, best = max(scored, key=lambda t: (t[0], -REGIMES.index(t[2])))
                print(f"{name:6s} {seed:2d} {k:2d} {build:8.2f} "
                      f"{sum(len(v) for v in options.values()) / len(peaks):10.1f} "
                      f"{100.0 * env / len(peaks):8.1f}% {best:>12s} {acc:6.1f}% {val:8.2f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["matrix", "sweep", "pool", "budget"])
    ap.add_argument("--targets", nargs="*", default=TARGETS)
    ap.add_argument("--seeds", nargs="*", type=int, default=[0, 1, 2, 3])
    a = ap.parse_args()
    if a.mode == "matrix":
        _matrix(a.targets, a.seeds[:1])
    elif a.mode == "sweep":
        _sweep(a.targets, a.seeds)
    elif a.mode == "budget":
        _budget(a.targets, a.seeds)
    else:
        _pool(a.targets, a.seeds)


if __name__ == "__main__":
    main()
