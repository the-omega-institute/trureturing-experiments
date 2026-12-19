# sidecheck18.py -- exact rational check of the side conditions of the s15 PROOF.md Section 5 for the 15 rectangles
# in params.txt (constants copied from the s15 output headers), plus coverage of [7/10, 619/800].
# Usage: python3 -I sidecheck18.py params.txt
import sys
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.dps = 50

def varsig(U): return Fr(1, 4) * (1 - U) ** 2 + U ** 2
def omega(c, U):
    s = varsig(U)
    return 2 * c * s + (1 - c) * s ** 2 - (1 + c) * U
def is_dyadic(q):
    d = q.denominator
    return d & (d - 1) == 0
def Uc(c):  # numerical root of omega_c in (0, 1/5), for reporting only
    f = lambda U: 2 * c * (0.25 * (1 - U) ** 2 + U ** 2) + (1 - c) * (0.25 * (1 - U) ** 2 + U ** 2) ** 2 - (1 + c) * U
    return mp.findroot(f, (mp.mpf('0.0001'), mp.mpf('0.2')), solver='bisect')

TH, G = Fr(33, 64), Fr(1025, 1024)
rows = []
for line in open(sys.argv[1]):
    if line.startswith('#') or not line.strip(): continue
    t = line.split()
    v = list(map(int, t[1:]))
    rows.append(dict(id=t[0], ca=Fr(v[0], v[1]), cb=Fr(v[2], v[3]), k=Fr(v[4], v[5]), xlo=Fr(v[6], v[7]), W=Fr(v[8], v[9]), LW=Fr(v[10], v[11])))
ok_all = True
mins = {}
def rec(name, val, rid):
    if name not in mins or val < mins[name][0]: mins[name] = (val, rid)
for r in rows:
    ca, cb, k, xlo, W, LW = r['ca'], r['cb'], r['k'], r['xlo'], r['W'], r['LW']
    conds = {}
    conds['dyadic constants'] = all(is_dyadic(q) for q in (k, xlo, W, LW, TH, G))
    conds['0 < ca < cb < 1'] = 0 < ca < cb < 1
    conds['LW > 5'] = LW > 5; rec('LW - 5', LW - 5, r['id'])
    om = omega(ca, 1 / LW)
    conds['omega_ca(1/LW) >= 0'] = om >= 0; rec('omega_ca(1/LW)', om, r['id'])
    wm = W - 4 * (LW - 1 - 3 * xlo)
    conds['W >= 4(LW-1-3xlo)'] = wm >= 0; rec('W - 4(LW-1-3xlo)', wm, r['id'])
    conds['k > 1, g > 1, TH > 0'] = k > 1 and G > 1 and TH > 0
    st = 1 - cb ** 2 - k * (1 - ca) ** 2
    conds['1-cb^2-k(1-ca)^2 > 0'] = st > 0; rec('1-cb^2-k(1-ca)^2', st, r['id'])
    dd = 2 * ca - (k - 1) * (1 - ca)
    conds['2ca-(k-1)(1-ca) > 0'] = dd > 0; rec('2ca-(k-1)(1-ca)', dd, r['id'])
    conds['0 < xlo < ca'] = 0 < xlo < ca; rec('ca - xlo', ca - xlo, r['id'])
    bx = xlo * (ca * (2 + 3 * xlo) - 1 - 4 * xlo ** 2) / (1 + 4 * xlo ** 2)
    conds['b_x >= 0'] = bx >= 0; rec('b_x', bx, r['id'])
    conds['xlo >= 3cb/8 (used by cert15 only)'] = xlo >= Fr(3, 8) * cb; rec('xlo - 3cb/8', xlo - Fr(3, 8) * cb, r['id'])
    # reporting: how close LW is to 1/U_c(ca), and 1/U_c(cb)
    ica = 1 / Uc(mp.mpf(ca.numerator) / ca.denominator)
    icb = 1 / Uc(mp.mpf(cb.numerator) / cb.denominator)
    bad = [n for n, v in conds.items() if not v]
    ok_all &= not bad
    print(f"{r['id']} [{ca}, {cb}] k={k} xlo={xlo} W={W} LW={LW}  LW-1/Uc(ca)={mp.nstr(mp.mpf(LW.numerator)/LW.denominator-ica,4)}"
          f"  1/Uc(cb)={mp.nstr(icb,8)}  {'OK' if not bad else 'FAIL ' + ', '.join(bad)}")
for n, (v, rid) in mins.items():
    print(f"  min {n:24s} = {float(v):.6g}  ({rid})  exact {v}")
# coverage
rs = sorted(rows, key=lambda r: r['ca'])
cov = rs[0]['ca'] == Fr(7, 10) and rs[-1]['cb'] == Fr(619, 800) and all(rs[i]['cb'] == rs[i + 1]['ca'] for i in range(len(rs) - 1))
print('coverage of [7/10, 619/800] by consecutive rectangles, no gap, no overlap:', cov)
print('SIDECHECK', 'PASS' if ok_all and cov else 'FAIL')
