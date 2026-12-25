"""r17: recompute adversarial minima at 50 digits from the saved matrices, and compare with the certificate's
lower bound at the same point (cert17 'box' mode with a zero-width box): soundness requires
    certificate bound at the point  <=  true E/Sc of every state with these coordinates (any spectrum, any basis).
Usage: xchk17.py file.json [file.json ...]"""
import sys, json, subprocess
import numpy as np
import mpmath as mp
from model17 import mp_from, mp_orth, mp_margin, mp_coords

mp.mp.dps = 50
MUT = 'none'; files = sys.argv[1:]
if files and files[0].startswith('mut='):
    MUT = files[0][4:]; files = files[1:]
rows = []
for fn in files:
    for r in json.load(open(fn)):
        rows.append(r)
viol = 0
for r in rows:
    c = mp.mpf(r['c']); des = r['des']
    S = mp_from(np.array(r['S'])); O = mp_orth(np.array(r['O']))
    if MUT == 'g43':
        E, U, Un, d, dn = mp_margin(S, c, des, O, g=mp.mpf(4) / 3)
    elif MUT == 'none':
        E, U, Un, d, dn = mp_margin(S, c, des, O)
    else:
        raise SystemExit('only g43 supported here')
    x = d['x']; y = mp.sqrt(d['y2']); m = d['m']; L = d['L']; th = mp.sqrt(d['nR2']) / y if y > 0 else mp.mpf(0)
    Q = d['Q']
    reg = 2 if y >= 4 * x else (1 if abs(m) <= x else 3)
    Sc = c * c * x * d['y2'] if reg == 1 else d['y2']
    nE = E / (L + abs(Q) + c * c * x * d['y2'])
    if reg == 1:
        v = [c, L, x, m / x, y / x, th]
    elif reg == 2:
        v = [c, L, y, x / y, m, th]
    else:
        v = [c, L, x, m, y / x, th]
    args = []
    for t in v:
        args += [mp.nstr(t, 17), mp.nstr(t, 17)]
    cn = 42 if des == 1 else 44
    mutargs = [] if MUT == 'none' else ['mut', MUT]
    out = subprocess.run(['./cert17', str(reg), str(des), '420', '1000', '440', '1000'] + mutargs + ['box'] + args,
                         capture_output=True, text=True, timeout=60).stdout
    line = [l for l in out.splitlines() if l.startswith('box result')]
    cb = float(line[0].split()[4]) if line else float('nan')
    res = int(line[0].split()[2]) if line else -9
    true_s = float(E / Sc) if Sc > 0 else float('inf')
    flag = ''
    # the certificate prints its bound with 6 significant digits under upward rounding: allow 1e-5 relative
    if res == 1 and cb > true_s + 1e-5 * abs(true_s) + 1e-12:
        flag = '  <-- CERT BOUND ABOVE TRUE VALUE'
        viol += 1
    print(f"c={float(c):.4f} d{des} reg {reg} U={mp.nstr(U, 6)} E={mp.nstr(E, 12)} E/(L+|Q|+c2xy2)={mp.nstr(nE, 8)} "
          f"E/Sc={true_s:.6g} | cert point result {res} bound {cb:.6g}{flag}")
print(f"points: {len(rows)}, certificate bound above the 50-digit true value: {viol}")
