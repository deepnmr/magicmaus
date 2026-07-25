"""Prepare MAUS web-server (maus.research.chop.edu) inputs from the TNFa data,
matching the SAME structure + peaks my mm/ pipeline uses, so the two are
comparable.

Outputs into maus_web/:
  tnfa_trimer.pdb   - AF3 trimer (chains A,B,C) in PDB format (all atoms)
  tnfa_2d.list      - 2D HMQC in MAUS label format: [restype]X[resnum], geminals
                      share resnum id, X-tag = unforced (blind, like mm/)
  tnfa_noesy.list   - copy of the native 3D CCH NOESY (already MAUS format)
"""
from pathlib import Path
import re

HERE = Path(__file__).parent
OUT = HERE / 'maus_web'
OUT.mkdir(exist_ok=True)

# ---- 1. cif -> PDB trimer (all atoms, chains A/B/C) ----
CIF = HERE / 'fold_tnfa_trimer_model_0.cif'
cols = {}
atom_lines = []
in_loop = False
for line in CIF.read_text().splitlines():
    s = line.strip()
    if s == 'loop_':
        cols, in_loop = {}, True
        continue
    if in_loop and s.startswith('_atom_site.'):
        cols[s.split('.', 1)[1]] = len(cols)
        continue
    if in_loop and cols and s.startswith('ATOM'):
        f = s.split()
        def g(name):
            i = cols.get(name)
            return f[i] if i is not None else ''
        serial = int(g('id'))
        atom = g('label_atom_id')
        resn = g('label_comp_id')
        chain = g('auth_asym_id')
        resi = int(g('auth_seq_id'))
        x, y, z = float(g('Cartn_x')), float(g('Cartn_y')), float(g('Cartn_z'))
        occ = float(g('occupancy') or 1.0)
        b = float(g('B_iso_or_equiv') or 0.0)
        elem = g('type_symbol')
        # PDB fixed columns
        name4 = (' ' + atom) if len(atom) < 4 else atom
        atom_lines.append(
            f'ATOM  {serial:>5d} {name4:<4s} {resn:>3s} {chain}{resi:>4d}    '
            f'{x:>8.3f}{y:>8.3f}{z:>8.3f}{occ:>6.2f}{b:>6.2f}          {elem:>2s}')
    elif in_loop and cols and s and not s.startswith('_') and not s.startswith('ATOM'):
        in_loop = False

# split by chain, TER between, END at the finish
pdb = []
prev_chain = None
for ln in atom_lines:
    ch = ln[21]
    if prev_chain is not None and ch != prev_chain:
        pdb.append('TER')
    pdb.append(ln)
    prev_chain = ch
pdb.append('TER')
pdb.append('END')
(OUT / 'tnfa_trimer.pdb').write_text('\n'.join(pdb) + '\n')
print(f'PDB: {len(atom_lines)} atoms, chains {sorted(set(l[21] for l in atom_lines))}')

# ---- 2. HMQC .list -> MAUS label format ----
# native label e.g. 'V1CG1-HG1' -> restype V, resnum 1 ; '?-?' -> keep unassigned.
src = (HERE / 'TNFa_ILVAT_13C_HMQC.list').read_text().splitlines()
out = ['      Assignment         w1         w2   Data Height ', '']
n_named = 0
for ln in src[1:]:
    p = ln.split()
    if len(p) < 3:
        continue
    label, w1, w2 = p[0], p[1], p[2]
    height = p[3] if len(p) > 3 else '1'
    m = re.match(r'^([A-Za-z])(\d+)C', label)
    if m:
        restype = m.group(1).upper()
        resnum = m.group(2)
        maus = f'{restype}X{resnum}'        # X-tag = do not force (blind)
        n_named += 1
    else:
        maus = '?-?'                          # unassigned peak
    out.append(f'{maus:>16s} {float(w1):>10.3f} {float(w2):>10.3f} {height:>13s} ')
(OUT / 'tnfa_2d.list').write_text('\n'.join(out) + '\n')
print(f'HMQC: {n_named} typed peaks (unforced), {len(out)-2} rows')

# ---- 3. NOESY: native list is already MAUS 3D CCH (w1=C_noe, w2=C_direct, w3=H) ----
noesy = (HERE / 'TNFa_ILVAT_NOESY_HMQC.list').read_text()
(OUT / 'tnfa_noesy.list').write_text(noesy)
print(f'NOESY: copied native 3D CCH list ({len(noesy.splitlines())-1} rows)')
