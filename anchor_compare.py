"""Compare assignment strategies, residue-wise, at a given NOE cutoff:

  MAGIC          : soft 1/r^6 score over the FULL type-matched space (no MAUS).
  MAUS->MAGIC    : run MAUS, FIX the peaks whose option set is RESIDUE-DECISIVE
                   (every option is the same residue, geminal pair allowed) as
                   anchors, then run MAGIC (soft, full space) on the rest.
                   The anchors constrain injectivity and guide the NOE score, but
                   the free peaks are NOT restricted to their MAUS option sets.
  magicmaus      : MAGIC score restricted to EVERY peak's MAUS option set.

Usage:  python anchor_compare.py <target> --cut 8.0
"""
import argparse
import json
from pathlib import Path

from mm import structure as st, peaks as pk
from mm.engine import MagicMaus
from manuscript_stats import build


def analyze(name, noe_cut):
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

    def res_ok(call):
        return sum(1 for p in peaks if call.get(p.index) is not None
                   and tres[p.index] is not None and res_of[call[p.index]] == tres[p.index])

    enum = (name != 'msg') and not (noe_cut < 6.0 and len(peaks) > 120)
    options = eng.option_sets() if enum else {p.index: list(eng.core.domain[p.index]) for p in peaks}
    full = {p.index: list(eng.core.sites_by_type.get(p.res_type, [])) for p in peaks}
    resdec = lambda pi: options[pi] and len({res_of[g] for g in options[pi]}) == 1
    n_anchor = sum(1 for p in peaks if resdec(p.index))

    # --- MAGIC: soft, full space ---
    eng.enforce_contacts = False
    magic = eng.optimize(full, seed=0)

    # --- MAUS -> MAGIC: fix residue-decisive peaks (option set = one residue),
    #     MAGIC over full space for the rest ---
    anchored = {p.index: (options[p.index] if resdec(p.index) else full[p.index])
                for p in peaks}
    eng.enforce_contacts = False           # MAGIC-style soft score, anchors are the only hard pins
    anchor_magic = eng.optimize(anchored, seed=0)

    # --- MAGIC -> MAUS: MAGIC leads; MAUS keeps the calls MAGIC makes feasibly and
    #     decisively (in the option set AND strictly score-preferred there) as
    #     anchors and repairs the rest.  Mirror of MAUS->MAGIC, engines swapped.
    #     Pinning MAGIC's *wrong* calls can make the hard-NOE SAT UNSAT, so add the
    #     pins greedily by MAGIC confidence and keep one only while the problem
    #     stays jointly feasible — MAUS discards the anchors that break structure. ---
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
    n_mtm = 0
    for pi in sorted(cands, key=lambda k: -cands[k]):    # highest MAGIC confidence first
        trial = dict(mtm_dom); trial[pi] = [magic[pi]]
        if feasible(trial):
            mtm_dom = trial
            n_mtm += 1
    magic_then_maus = eng.optimize(mtm_dom, seed=0)

    # --- magicmaus: MAGIC within every peak's MAUS option set ---
    eng.enforce_contacts = True
    mm = eng.optimize(options, seed=0)

    env = sum(1 for p in peaks if tres[p.index] is not None
              and tres[p.index] in {res_of[g] for g in options[p.index]})
    pct = lambda a: round(100.0 * a / n, 1) if n else 0.0
    return {
        'name': name, 'n': n, 'cut': noe_cut, 'firm_noe': len(noe),
        'n_anchor': n_anchor, 'n_mtm': n_mtm,
        'magic': pct(res_ok(magic)),
        'maus_then_magic': pct(res_ok(anchor_magic)),
        'magic_then_maus': pct(res_ok(magic_then_maus)),
        'magicmaus': pct(res_ok(mm)),
        'envelope': pct(env),
    }


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('target')
    ap.add_argument('--cut', type=float, default=8.0)
    a = ap.parse_args()
    print(json.dumps(analyze(a.target, a.cut)))
