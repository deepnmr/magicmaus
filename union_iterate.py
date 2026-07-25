"""Iterate MAUS<->MAGIC to a fixpoint on the UNION of the two 3D NOESY firm-edge
sets (firm-by-carbon OR firm-by-proton).  Same fixpoint machinery as
iterate_maus_magic.py, but the hard-NOE layer is the safe union edge set built
the fourd.py way instead of a single 3D experiment.

  --order maus  : MAUS pins residue-decisive first each round, then MAGIC pins.
  --order magic : MAGIC pins score-confident first each round, then MAUS pins.

Both iterate until a full round pins nothing new.  Real TNF-alpha skipped.

    python union_iterate.py <target> --cut 8.0 --order maus
"""
import argparse
import json
from itertools import combinations

from mm import structure as st, peaks as pk
from mm.engine import MagicMaus
from fourd import obs_and_meas, matcher

EPS = 1e-9


def analyze(name, cut, tau=0.3, order='maus'):
    got = obs_and_meas(name)
    if got is None:
        return {'name': name, 'skip': 'real (no simulated partner)'}
    methyls, obs, meas = got
    peaks = [pk.Peak(index=i, peak_id=f'P{i+1}', res_type=m.res_type,
                     h_ppm=meas[m.index][0], c_ppm=meas[m.index][1])
             for i, (m, _h, _c) in enumerate(obs)]
    gem, sh, lo = st.build_structure_graph(methyls, 6.0, 10.0)
    match = matcher(peaks)

    noe_rows, hmbc_rows = [], []
    for (a, _ha, _ca), (b, _hb, _cb) in combinations(obs, 2):
        d = st.min_dist(a, b)
        if d >= cut:
            continue
        it = 1.0 / (d ** 6) if d > 0 else 1.0
        ha, ca = meas[a.index]
        hb, cb = meas[b.index]
        noe_rows.append((cb, hb, ca, ha, it))
        noe_rows.append((ca, ha, cb, hb, it))
    by_res = {}
    for i, (m, _h, _c) in enumerate(obs):
        by_res.setdefault((m.res_type, m.res_num), []).append(m)
    for pair in by_res.values():
        if len(pair) == 2 and pair[0].res_type in ('L', 'V'):
            a, b = pair
            ha, ca = meas[a.index]
            hb, cb = meas[b.index]
            hmbc_rows.append((cb, hb, ca, ha, 1.0))
            hmbc_rows.append((ca, ha, cb, hb, 1.0))
    gl, _, _, _ = match(hmbc_rows, 'c')

    e_c, i_c, _, _ = match(noe_rows, 'c')
    e_h, i_h, _, _ = match(noe_rows, 'h')
    noe = list(e_c | e_h)
    inten = {k: max(i_c.get(k, 0.0), i_h.get(k, 0.0)) for k in noe}

    res_of = {m.index: (m.res_type, m.res_num) for m in methyls}
    tres = {i: res_of[obs[i][0].index] for i in range(len(obs))}
    n = len(peaks)
    enum = (name != 'msg') and not (cut < 6.0 and n > 60)

    eng = MagicMaus(methyls, peaks, gem, sh, lo, noe, gl, edge_intensity=inten)
    eng.enforce_contacts = True

    def opt_sets():
        return eng.option_sets() if enum else {p.index: list(eng.core.domain[p.index]) for p in peaks}

    def resdec(opts):
        return opts and len({res_of[g] for g in opts}) == 1

    pinned = {}
    trace = []

    def maus_pass():
        options = opt_sets()
        added = 0
        for p in peaks:
            if p.index not in pinned and resdec(options[p.index]):
                eng.core.domain[p.index] = list(options[p.index])
                pinned[p.index] = 'maus'
                added += 1
        return added

    def magic_pass():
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
        added = 0
        for pi in cands:
            eng.core.domain[pi] = [cands[pi][1]]
            pinned[pi] = 'magic'
            added += 1
        return added

    steps = {'maus': (maus_pass, magic_pass), 'magic': (magic_pass, maus_pass)}[order]
    for rnd in range(1, 100):
        added = [s() for s in steps]
        trace.append({'round': rnd, 'added': added, 'total_pinned': len(pinned)})
        if sum(added) == 0:
            break

    options = opt_sets()
    final = eng.optimize({p.index: list(options[p.index]) for p in peaks}, seed=0)

    res_ok = lambda call: sum(1 for p in peaks if call.get(p.index) is not None
                              and res_of[call[p.index]] == tres[p.index])
    pin_correct = sum(1 for pi in pinned if res_of[eng.core.domain[pi][0]] == tres[pi])
    env = sum(1 for p in peaks if tres[p.index] in {res_of[g] for g in options[p.index]})
    pct = lambda a, b=n: round(100.0 * a / b, 1) if b else 0.0
    return {
        'name': name, 'n': n, 'cut': cut, 'tau': tau, 'order': order, 'firm_noe': len(noe),
        'rounds': len(trace), 'n_pinned': len(pinned),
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
    ap.add_argument('--order', choices=['maus', 'magic'], default='maus')
    a = ap.parse_args()
    print(json.dumps(analyze(a.target, a.cut, a.tau, a.order)))
