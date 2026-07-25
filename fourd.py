"""What a 4D NOESY buys, empirically.

3D (H)CCH NOESY rows are (C2, C1, H1): the detected methyl is fixed by its own
(C1,H1) but the PARTNER contributes only its carbon C2 — so a cross peak is firm
only when that one carbon resolves to a single methyl.  Carbon shifts overlap, so
many partner ends stay ambiguous and their edges never enter the hard layer.

A 4D NOESY resolves the partner by BOTH its carbon and proton (C2, H2), exactly
like the detected end.  This script simulates the same peaks/noise/contacts and
matches the partner two ways -- carbon-only (3D) vs carbon+proton (4D) -- then
runs the engines on each edge set, so the difference is purely the extra
dimension.  Real-data TNF-alpha is skipped (no simulated 4D).

    python fourd.py <target> --cut 8.0
"""
import argparse
import json
import tempfile
from itertools import combinations
from pathlib import Path

from mm import structure as st, peaks as pk, simulate as sim
from mm.engine import MagicMaus
from compare_all import EX, EXAMPLES, pdb_to_cif


def obs_and_meas(name):
    cfg = {e[0]: e for e in EXAMPLES}[name]
    _, struct, src = cfg
    if src.get('real'):
        return None
    sp = EX / name / struct
    if sp.suffix == '.cif':
        cif_text = sp.read_text()
    else:
        tmp = Path(tempfile.mkdtemp()) / 's.cif'
        pdb_to_cif(sp, tmp)
        cif_text = tmp.read_text()
    methyls = st.parse_structure(cif_text.splitlines(), pk.parse_labeling('A;I;L;M;T;V'))
    if src.get('bmrb'):
        get_hc = sim.bmrb_hc(sim.parse_bmrb_shifts(str(EX / name / src['bmrb'])))
    else:
        get_hc = sim.tsv_hc(sim.parse_shift_tsv(str(EX / name / src['shifts_tsv'])))
    obs = sim.observed_methyls(methyls, get_hc)
    meas = sim.add_noise(obs, sim.SIGMA_H, sim.SIGMA_C, 0)
    return methyls, obs, meas


TOL_H, TOL_C = 0.02, 0.10


def matcher(peaks):
    def cand_hc(h, c):
        return [p.index for p in peaks if abs(p.h_ppm - h) <= TOL_H and abs(p.c_ppm - c) <= TOL_C]

    def cand_c(c):
        return [p.index for p in peaks if abs(p.c_ppm - c) <= TOL_C]

    def cand_h(h):
        return [p.index for p in peaks if abs(p.h_ppm - h) <= TOL_H]

    def match(rows, partner):
        # rows: (c2,h2,c1,h1,inten).  partner: 'c' = (C2,C1,H1) 3D carbon-only;
        # 'h' = (H2,C1,H1) 3D proton-only; 'hc' = 4D joint (C2,H2).  Firm only when
        # both ends resolve uniquely -- one cross peak per partner.
        cand = {'c': lambda c2, h2: cand_c(c2),
                'h': lambda c2, h2: cand_h(h2),
                'hc': lambda c2, h2: cand_hc(h2, c2)}[partner]
        edges, inten, firm, amb = set(), {}, 0, 0
        for (c2, h2, c1, h1, it) in rows:
            det = cand_hc(h1, c1)
            par = cand(c2, h2)
            if not det or not par:
                continue
            if len(det) == 1 and len(par) == 1 and det[0] != par[0]:
                i, j = det[0], par[0]
                key = (min(i, j), max(i, j))
                edges.add(key)
                inten[key] = max(inten.get(key, 0.0), it)
                firm += 1
            else:
                amb += 1
        return edges, inten, firm, amb

    def match_two3d(rows):
        # TWO separate 3D experiments, (C2,C1,H1) AND (H2,C1,H1): per detected peak
        # we learn the SET of partner carbons and the SET of partner protons, but NOT
        # which C2 pairs with which H2.  A partner is admitted when it matches SOME
        # observed C2 *and* SOME observed H2 of that detected peak -- so a methyl that
        # borrows one partner's carbon and another partner's proton is falsely
        # admitted (cross-pairing), the price of not having the joint 4D peak.
        car, pro, itn = {}, {}, {}
        for (c2, h2, c1, h1, it) in rows:
            det = cand_hc(h1, c1)
            if len(det) != 1:
                continue
            d = det[0]
            car.setdefault(d, []).append((c2, it))
            pro.setdefault(d, []).append(h2)
        edges, inten = set(), {}
        for d, cs in car.items():
            hs = pro[d]
            for p in peaks:
                if p.index == d:
                    continue
                hits = [it for (c, it) in cs if abs(p.c_ppm - c) <= TOL_C]
                if hits and any(abs(p.h_ppm - h) <= TOL_H for h in hs):
                    key = (min(d, p.index), max(d, p.index))
                    edges.add(key)
                    inten[key] = max(inten.get(key, 0.0), max(hits))
        return edges, inten, len(edges), 0

    match.two3d = match_two3d
    return match


def analyze(name, cut):
    got = obs_and_meas(name)
    if got is None:
        return {'name': name, 'skip': 'real (no simulated 4D)'}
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
        noe_rows.append((cb, hb, ca, ha, it))   # detect a, partner b
        noe_rows.append((ca, ha, cb, hb, it))   # detect b, partner a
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
    gl, _, _, _ = match(hmbc_rows, 'c')          # HMBC geminal links (carbon partner, both dims)

    res_of = {m.index: (m.res_type, m.res_num) for m in methyls}
    tres = {i: res_of[obs[i][0].index] for i in range(len(obs))}
    n = len(peaks)
    enum = (name != 'msg') and not (cut < 6.0 and n > 60)

    def run(noe, inten):
        eng = MagicMaus(methyls, peaks, gem, sh, lo, noe, gl, edge_intensity=inten)
        options = eng.option_sets() if enum else {p.index: list(eng.core.domain[p.index]) for p in peaks}
        full = {p.index: list(eng.core.sites_by_type.get(p.res_type, [])) for p in peaks}
        eng.enforce_contacts = False
        magic = eng.optimize(full, seed=0)
        eng.enforce_contacts = True
        mm = eng.optimize(options, seed=0)
        truth_map = {i: obs[i][0].index for i in range(len(obs))}
        false_edges = sum(1 for (i, j) in noe
                          if (truth_map[i], truth_map[j]) not in eng.allowed)
        res_ok = lambda call: sum(1 for p in peaks if call.get(p.index) is not None
                                  and res_of[call[p.index]] == tres[p.index])
        env = sum(1 for p in peaks if tres[p.index] in {res_of[g] for g in options[p.index]})
        maus = {p.index: (options[p.index][0] if options[p.index] else None) for p in peaks}
        maus_ok = sum(1 for p in peaks if maus[p.index] is not None
                      and res_of[maus[p.index]] == tres[p.index])
        resdec = sum(1 for p in peaks if options[p.index]
                     and len({res_of[g] for g in options[p.index]}) == 1)
        avg_opt = round(sum(len(options[p.index]) for p in peaks) / n, 1) if n else 0.0
        pct = lambda a: round(100.0 * a / n, 1) if n else 0.0
        return {'edges': len(noe), 'false_edges': false_edges, 'avg_opt': avg_opt,
                'resdec': pct(resdec), 'magic': pct(res_ok(magic)),
                'maus_forced': pct(maus_ok), 'magicmaus': pct(res_ok(mm)), 'envelope': pct(env)}

    e_c, i_c, _, _ = match(noe_rows, 'c')
    e_h, i_h, _, _ = match(noe_rows, 'h')
    e_ch, i_ch, _, _ = match.two3d(noe_rows)
    e_4d, i_4d, _, _ = match(noe_rows, 'hc')
    e_un = e_c | e_h                       # SAFE combine: firm-by-carbon OR firm-by-proton
    i_un = {k: max(i_c.get(k, 0.0), i_h.get(k, 0.0)) for k in e_un}
    return {'name': name, 'n': n, 'cut': cut,
            'C2': run(e_c, i_c),           # (C2,C1,H1) 3D, partner by carbon (current)
            'H2': run(e_h, i_h),           # (H2,C1,H1) 3D, partner by proton
            'C2unionH2': run(e_un, i_un),  # both 3D, UNION of firm edges (safe, false-free)
            'C2crossH2': run(e_ch, i_ch),  # both 3D, naive intersect-admit (cross-pairing)
            'fourD': run(e_4d, i_4d)}      # 4D joint (C2,H2), upper bound


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('target')
    ap.add_argument('--cut', type=float, default=8.0)
    a = ap.parse_args()
    print(json.dumps(analyze(a.target, a.cut)))
