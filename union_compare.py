"""Both 3D NOESYs, combined as the SAFE UNION of firm edges (firm-by-carbon OR
firm-by-proton), then the four strategies compared residue-wise:

  MAUS        : forced pick from each peak's option set (option[0]).
  MAGIC       : soft 1/r^6 score over the full type-matched space.
  MAUS->MAGIC : fix residue-decisive peaks as anchors, MAGIC (soft, full) on rest.
  MAGIC->MAUS : MAGIC leads; greedily keep its confident calls as anchors only
                while the hard-NOE problem stays SAT, MAUS repairs the rest.

Edge construction (union of two 3D experiments) is fourd.py's; the four-method
block mirrors anchor_compare.py.  Real TNF-alpha skipped (no simulated partner).

    python union_compare.py <target> --cut 8.0
"""
import argparse
import json
from itertools import combinations

from mm import structure as st, peaks as pk
from mm.engine import MagicMaus
from fourd import obs_and_meas, matcher


def analyze(name, cut):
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

    # UNION of the two 3D firm-edge sets
    e_c, i_c, _, _ = match(noe_rows, 'c')
    e_h, i_h, _, _ = match(noe_rows, 'h')
    noe = e_c | e_h
    inten = {k: max(i_c.get(k, 0.0), i_h.get(k, 0.0)) for k in noe}

    res_of = {m.index: (m.res_type, m.res_num) for m in methyls}
    tres = {i: res_of[obs[i][0].index] for i in range(len(obs))}
    n = len(peaks)
    enum = (name != 'msg') and not (cut < 6.0 and n > 60)

    eng = MagicMaus(methyls, peaks, gem, sh, lo, list(noe), gl, edge_intensity=inten)
    options = eng.option_sets() if enum else {p.index: list(eng.core.domain[p.index]) for p in peaks}
    full = {p.index: list(eng.core.sites_by_type.get(p.res_type, [])) for p in peaks}
    resdec = lambda pi: options[pi] and len({res_of[g] for g in options[pi]}) == 1

    def res_ok(call):
        return sum(1 for p in peaks if call.get(p.index) is not None
                   and res_of[call[p.index]] == tres[p.index])

    # MAUS forced
    maus = {p.index: (options[p.index][0] if options[p.index] else None) for p in peaks}
    maus_ok = sum(1 for p in peaks if maus[p.index] is not None
                  and res_of[maus[p.index]] == tres[p.index])

    # MAGIC soft full
    eng.enforce_contacts = False
    magic = eng.optimize(full, seed=0)

    # MAUS -> MAGIC
    anchored = {p.index: (options[p.index] if resdec(p.index) else full[p.index]) for p in peaks}
    eng.enforce_contacts = False
    maus_then_magic = eng.optimize(anchored, seed=0)

    # MAGIC -> MAUS (greedy SAT-safe pin)
    eng.enforce_contacts = True

    def feasible(dom):
        m = eng._feasible_model(dom)
        vals = [m[k] for k in m if m[k] is not None]
        return len(set(vals)) == len(vals) and all(m[p.index] is not None for p in peaks)

    cands = {}
    for p in peaks:
        if magic.get(p.index) in options[p.index]:
            tier, marg = eng.confidence(p.index, magic, options)
            if tier in ('unique', 'scored'):
                cands[p.index] = marg
    mtm_dom = {p.index: list(options[p.index]) for p in peaks}
    for pi in sorted(cands, key=lambda k: -cands[k]):
        trial = dict(mtm_dom); trial[pi] = [magic[pi]]
        if feasible(trial):
            mtm_dom = trial
    magic_then_maus = eng.optimize(mtm_dom, seed=0)

    env = sum(1 for p in peaks if tres[p.index] in {res_of[g] for g in options[p.index]})
    pct = lambda a: round(100.0 * a / n, 1) if n else 0.0
    return {
        'name': name, 'n': n, 'cut': cut, 'firm_noe': len(noe),
        'n_anchor': sum(1 for p in peaks if resdec(p.index)),
        'maus': pct(maus_ok),
        'magic': pct(res_ok(magic)),
        'maus_then_magic': pct(res_ok(maus_then_magic)),
        'magic_then_maus': pct(res_ok(magic_then_maus)),
        'magicmaus': pct(res_ok(eng.optimize(options, seed=0))),
        'envelope': pct(env),
    }


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('target')
    ap.add_argument('--cut', type=float, default=8.0)
    a = ap.parse_args()
    print(json.dumps(analyze(a.target, a.cut)))
