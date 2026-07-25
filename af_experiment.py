"""AlphaFold-structure experiment: does magicmaus (and the pLDDT hook) survive
using a PREDICTED structure instead of the crystal one?

Realistic scenario: the NOESY data reflects the TRUE geometry (peaks simulated
from the experimental structure, BMRB shifts + N(0,sigma) noise), but you only
have an AlphaFold model to interpret it with.  So the option sets, contacts and
1/r^6 weights all come from the AF model, whose error is exactly what pLDDT
flags.  Truth (residue-wise) is unchanged — the BMRB assignment.

AF models are AlphaFold DB monomers (pLDDT in the B-factor column) renumbered to
the experimental/BMRB frame by a constant offset and restricted to the crystal's
methyl residues, so labels line up and the ONLY change vs the baseline is the
coordinates + their pLDDT.

    python af_experiment.py [--only ubq il2 ...]
"""
from __future__ import annotations

import argparse
import tempfile
from pathlib import Path

from mm import structure as st, peaks as pk, simulate as sim
from mm.compare import three_way

EX = Path('examples')
AF = EX / '_af'

# name, experimental pdb, AF model, offset (AF_resnum + offset = experimental/BMRB
# resnum; negative where the AF precursor carries a signal peptide the crystal
# construct dropped), shift source, enumerate option sets (off for MSG / the huge
# Cas9 REC lobes).
CASES = [
    ('ubq',  'ubq/1UBQ.pdb', 'ubq.pdb',  0,   dict(bmrb='ubq/bmr6457.str'),  True),
    ('il2',  'il2/1M47.pdb',  'il2.pdb',  -20, dict(bmrb='il2/bmr28104.str'), True),
    ('mbp',  'mbp/1ANF.pdb',  'mbp.pdb',  -26, dict(bmrb='mbp/bmr7114.str'),  True),
    ('msg',  'msg/1D8C.pdb',  'msg.pdb',  0,   dict(shifts_tsv='msg/msg_methyl_shifts.tsv'), False),
    ('rec2', 'rec2/4CMP.pdb', 'cas9.pdb', 0,   dict(bmrb='rec2/bmr28105.str'), False),
    ('rec3', 'rec3/4ZT0.pdb', 'cas9.pdb', 0,   dict(bmrb='rec3/bmr28110.str'), False),
]

LAB = pk.parse_labeling('A;I;L;M;T;V')


def exp_methyl_resnums(exp_pdb: Path):
    ms = st.parse_structure(exp_pdb.read_text().splitlines(), LAB)
    return {m.res_num for m in ms}


def write_af_aligned(af_pdb: Path, offset: int, keep_resnums, out: Path):
    """Renumber the AF model into the experimental frame (res+offset) and keep
    only the crystal's methyl residues, so AF and experimental methyl labels are
    identical and only the coordinates (+pLDDT) differ."""
    rows = []
    for line in af_pdb.read_text().splitlines():
        if not line.startswith('ATOM'):
            continue
        try:
            resi = int(line[22:26]) + offset
        except ValueError:
            continue
        if resi not in keep_resnums:
            continue
        rows.append(f'{line[:22]}{resi:>4d}{line[26:]}')
    out.write_text('\n'.join(rows) + '\n')


def run(only=None, seed=0, long_cut=10.0):
    print(f'{"case":5s} {"n":>4s} | '
          f'{"--- experimental struct ---":^28s} | {"--- AF struct (no pLDDT) ---":^28s} | '
          f'{"--- AF struct + pLDDT ---":^28s}')
    print(f'{"":5s} {"":>4s} | {"MAUS":>6s} {"MAGIC":>6s} {"mmaus":>6s} {"env":>5s} | '
          f'{"MAUS":>6s} {"MAGIC":>6s} {"mmaus":>6s} {"env":>5s} | '
          f'{"MAUS":>6s} {"MAGIC":>6s} {"mmaus":>6s} {"env":>5s}')
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        for name, exp_rel, af_rel, offset, src, enum in CASES:
            if only and name not in only:
                continue
            exp_pdb = EX / exp_rel
            keep = exp_methyl_resnums(exp_pdb)
            af_out = tmp / f'{name}_af.pdb'
            write_af_aligned(AF / af_rel, offset, keep, af_out)

            # peaks + truth simulated from the EXPERIMENTAL geometry
            out = tmp / name
            src_kw = {k: str(EX / v) for k, v in src.items()}
            sim.simulate(str(exp_pdb), out_dir=str(out), noe_cut=8.0, seed=seed, **src_kw)
            files = dict(hmqc=str(out / 'hmqc.tsv'), noesy=str(out / 'noesy.tsv'),
                         hmbc=str(out / 'hmbc.tsv'), truth=str(out / 'hmqc_true.tsv'))

            exp_c = three_way(str(exp_pdb), files['hmqc'], files['noesy'], files['hmbc'],
                              files['truth'], seed=seed, name=name, enumerate_options=enum,
                              long_cut=long_cut)
            af_c = three_way(str(af_out), files['hmqc'], files['noesy'], files['hmbc'],
                             files['truth'], seed=seed, name=name, enumerate_options=enum,
                             long_cut=long_cut)
            afp_c = three_way(str(af_out), files['hmqc'], files['noesy'], files['hmbc'],
                              files['truth'], seed=seed, name=name, enumerate_options=enum,
                              long_cut=long_cut,
                              use_plddt=True)   # auto slack: least widening to restore feasibility
            row = lambda c: (f'{c.maus_single:6.1f} {c.magic_single:6.1f} '
                             f'{c.magicmaus_single:6.1f} {c.envelope:5.1f}')
            print(f'{name:5s} {exp_c.n_peaks:4d} | {row(exp_c)} | {row(af_c)} | {row(afp_c)}')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--only', nargs='*')
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--long-cut', dest='long_cut', type=float, default=10.0)
    a = ap.parse_args()
    run(only=a.only, seed=a.seed, long_cut=a.long_cut)
