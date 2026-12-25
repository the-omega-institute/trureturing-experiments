# sidecheck17.py -- exact rational check of the side conditions (s15 PROOF.md Section 5, plus the changes of
# s17 PROOF.md) for the rectangles of a params file, and coverage of [A, B] by consecutive rectangles.
# Usage: python3 -I sidecheck17.py PARAMFILE A B
# rows: id ca_n ca_d cb_n cb_d k_n k_d xlo_n xlo_d W_n W_d LW_n LW_d [TH_n TH_d g_n g_d]   (default TH=33/64, g=1025/1024)
import sys
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.dps = 50
def varsig(U): return Fr(1, 4) * (1 - U) ** 2 + U ** 2
def omega(c, U):
    s = varsig(U); return 2 * c * s + (1 - c) * s ** 2 - (1 + c) * U
def is_dyadic(q):
    d = q.denominator; return d & (d - 1) == 0
def Uc(c):
    f = lambda U: 2 * c * (0.25 * (1 - U) ** 2 + U ** 2) + (1 - c) * (0.25 * (1 - U) ** 2 + U ** 2) ** 2 - (1 + c) * U
    return mp.findroot(f, (mp.mpf('0.0001'), mp.mpf('0.2')), solver='bisect')
A, B = Fr(sys.argv[2]), Fr(sys.argv[3])
rows = []
for line in open(sys.argv[1]):
    if line.startswith('#') or not line.strip(): continue
    t = line.split(); v = list(map(int, t[1:]))
    if len(v) < 16: v += [33, 64, 1025, 1024]
    rows.append(dict(id=t[0], ca=Fr(v[0], v[1]), cb=Fr(v[2], v[3]), k=Fr(v[4], v[5]), xlo=Fr(v[6], v[7]), W=Fr(v[8], v[9]),
                     LW=Fr(v[10], v[11]), TH=Fr(v[12], v[13]), g=Fr(v[14], v[15])))
ok_all = True; mins = {}
def rec(name, val, rid):
    if name not in mins or val < mins[name][0]: mins[name] = (val, rid)
for r in rows:
    ca, cb, k, xlo, W, LW, TH, G = r['ca'], r['cb'], r['k'], r['xlo'], r['W'], r['LW'], r['TH'], r['g']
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
    conds['xlo >= 3cb/8'] = xlo >= Fr(3, 8) * cb; rec('xlo - 3cb/8', xlo - Fr(3, 8) * cb, r['id'])
    ica = 1 / Uc(mp.mpf(ca.numerator) / ca.denominator)
    bad = [n for n, v in conds.items() if not v]
    ok_all &= not bad
    print(f"{r['id']} [{ca}, {cb}] k={k} TH={TH} g={G} xlo={xlo} W={W} LW={LW}  LW-1/Uc(ca)={mp.nstr(mp.mpf(LW.numerator)/LW.denominator-ica,4)}"
          f"  {'OK' if not bad else 'FAIL ' + ', '.join(bad)}")
for n, (v, rid) in mins.items():
    print(f"  min {n:24s} = {float(v):.6g}  ({rid})  exact {v}")
rs = sorted(rows, key=lambda r: r['ca'])
cov = rs[0]['ca'] == A and rs[-1]['cb'] == B and all(rs[i]['cb'] == rs[i + 1]['ca'] for i in range(len(rs) - 1))
print(f'coverage of [{A}, {B}] by consecutive rectangles, no gap, no overlap:', cov)
print('SIDECHECK', 'PASS' if ok_all and cov else 'FAIL')
