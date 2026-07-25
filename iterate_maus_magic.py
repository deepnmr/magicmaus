"""Iterate MAUS -> MAGIC -> MAUS -> ... to a fixpoint: keep assigning until a full
round pins no new peak.

Each round:
  MAUS pass  : recompute option sets (SAT propagation through the current pins);
               pin every still-free peak whose option set is RESIDUE-DECISIVE
               (all options one residue) — hard-forced, so safe.
  MAGIC pass : score-commit within the current bounds; pin the still-free peaks
               whose call is feasibly and clearly score-preferred (relative margin
               >= TAU), greedily and only while the hard-NOE problem stays SAT.

A pin shrinks that peak's domain to a single methyl (MAGIC) or its one residue
(MAUS); feeding it back into core.domain lets the next MAUS pass propagate it
(injectivity + NOE support), which frees the next residue-decisive collapse — the
cascade that makes iteration do more than either one-shot order.  Pins only grow,
bounded by the peak count, so it terminates.  Remaining free peaks get the final
magicmaus scored commit.

    python iterate_maus_magic.py <target> --cut 8.0 [--tau 0.3]
"""
import argparse
import json
from pathlib import Path

from mm import structure as st, peaks as pk
from mm.engine import MagicMaus
from manuscript_stats import build

EPS = 1e-9


def analyze(name, noe_cut, tau=0.3, order='maus'):
    cif, hmqc, noesy, hmbc, truth, real = build(name, noe_cut)
    lab = pk.parse_labeling('A;I;L;M;T;V')
    methyls = st.parse_structure(Path(cif).read_text().splitlines(), lab)
    peaks = pk.load_hmqc(hmqc)
    gem, sh, lo = st.build_structure_graph(methyls, 6.0, 10.0)
    noe, inten, amb, _ = pk.match_noesy(peaks, pk.load_triple(noesy), 0.02, 0.10)
    gl, _ = pk.match_hmbc(peaks, pk.load_triple(hmbc), 0.02, 0.10)
    eng = MagicMaus(methyls, peaks, gem, sh, lo, noe, gl, edge_intensity=inten)

    res_of = {m.index: (m.res_type, m.res_num) for m in methyls}
    by_label = {m.label: m.index for m in methyls}
    truth_map = pk.load_truth(truth)
    tres = {p.index: res_of.get(by_label.get(truth_map.get(p.peak_id, ''))) for p in peaks}
    n = len(peaks)
    # exact option enumeration is intractable when sparse and wide; MSG always,
    # and at a tight cutoff the iteration re-enumerates every round, so prune the
    # larger sparse targets too (residue-decisive collapse is rare there anyway).
    enum = (name != 'msg') and not (noe_cut < 6.0 and len(peaks) > 60)

    def opt_sets():
        # propagated option sets when enumerable; else the (pin-shrunk) pruned domain
        return eng.option_sets() if enum else {p.index: list(eng.core.domain[p.index])
                                               for p in peaks}

    def resdec(opts):
        return opts and len({res_of[g] for g in opts}) == 1

    pinned = {}           # peak_index -> 'maus' | 'magic'
    trace = []
    eng.enforce_contacts = True

    def maus_pass():
        # pin every still-free residue-decisive peak (hard-forced -> safe)
        options = opt_sets()
        added = 0
        for p in peaks:
            if p.index not in pinned and resdec(options[p.index]):
                eng.core.domain[p.index] = list(options[p.index])
                pinned[p.index] = 'maus'
                added += 1
        return added

    def magic_pass():
        # score-commit within current bounds; greedily pin feasible, clearly
        # score-preferred calls while the hard-NOE problem stays SAT
        options = opt_sets()
        cur = {p.index: (list(options[p.index]) if p.index not in pinned
                         else list(eng.core.domain[p.index])) for p in peaks}
        magic = eng.optimize(cur, seed=0)
        cands = {}
        for p in peaks:
            if p.index in pinned:
                continue
            g = magic.get(p.index)
            if g is None or g not in options[p.index]:
                continue
            tier, marg = eng.confidence(p.index, magic, options)
            picked = eng._peak_energy(p.index, magic)
            rel = marg / (abs(picked) + EPS)
            if tier == 'unique' or (tier == 'scored' and rel >= tau):
                cands[p.index] = (rel, g)
        # `magic` is a full feasible injective commit (enforce_contacts=True), so any
        # subset of its calls pinned to their own values keeps it as a SAT witness —
        # no per-candidate feasibility solve needed.
        added = 0
        for pi in cands:
            eng.core.domain[pi] = [cands[pi][1]]
            pinned[pi] = 'magic'
            added += 1
        return added

    # 'magicmaus' = iterate the JOINT commit itself: one magicmaus commit per round,
    # freeze its confident calls, propagate, re-commit (no separate MAUS pass).
    steps = {'maus': (maus_pass, magic_pass),
             'magic': (magic_pass, maus_pass),
             'magicmaus': (magic_pass,)}[order]
    for rnd in range(1, 100):
        added = [s() for s in steps]
        trace.append({'round': rnd, 'added': added, 'total_pinned': len(pinned)})
        if sum(added) == 0:
            break

    # final commit over the converged bounds
    options = opt_sets()
    final = eng.optimize({p.index: list(options[p.index]) for p in peaks}, seed=0)

    res_ok = lambda call: sum(1 for p in peaks if call.get(p.index) is not None
                              and tres[p.index] is not None and res_of[call[p.index]] == tres[p.index])
    pin_correct = sum(1 for pi in pinned if tres[pi] is not None
                      and res_of[eng.core.domain[pi][0]] == tres[pi])
    env = sum(1 for p in peaks if tres[p.index] is not None
              and tres[p.index] in {res_of[g] for g in options[p.index]})
    pct = lambda a, b=n: round(100.0 * a / b, 1) if b else 0.0
    return {
        'name': name, 'n': n, 'cut': noe_cut, 'tau': tau, 'order': order, 'firm_noe': len(noe),
        'rounds': len(trace), 'trace': trace,
        'n_pinned': len(pinned),
        'n_pin_maus': sum(1 for v in pinned.values() if v == 'maus'),
        'n_pin_magic': sum(1 for v in pinned.values() if v == 'magic'),
        'pin_acc': pct(pin_correct, len(pinned)),
        'iter_final': pct(res_ok(final)),
        'envelope': pct(env),
    }


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('target')
    ap.add_argument('--cut', type=float, default=8.0)
    ap.add_argument('--tau', type=float, default=0.3)
    ap.add_argument('--order', choices=['maus', 'magic', 'magicmaus'], default='maus',
                    help="maus/magic = which engine pins first; magicmaus = iterate the joint commit")
    a = ap.parse_args()
    print(json.dumps(analyze(a.target, a.cut, a.tau, a.order)))
