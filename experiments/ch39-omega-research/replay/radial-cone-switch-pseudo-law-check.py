#!/usr/bin/env python3
"""A pseudo-law that satisfies the known linear constraints but violates the conjectured inequality.

Companion to radial-cone-switch-family.md, section 6.  The pseudo-law w* has class masses
E 1/20, each F 3/100, each G 4/25, O 3/50, each H 0, K 8/25.  With exact rational arithmetic this
program checks that w* satisfies

  * the 18 two-terminal inequalities (the grouped form of the two-terminal closure),
  * the 7 label-uniformity inequalities (probabilities of events of the T expansion),
  * the 36 three-terminal inequalities of radial-cone-three-terminal-bounds.md under all six
    namings of the terminals (216 inequalities, rebuilt from the function tables of
    radial-cone-three-terminal-bounds-certificate.py in the same directory),

and that the left side minus the right side of
    24 p1 + 32 p2 + 2 p3 + 6 p5 >= 84 q + 9 p6
equals -72/25 on it.  It also checks that the top point of the linear programme of the earlier note
satisfies the same 241 inequalities with the difference -27/50.  Standard library only, about
ten seconds.  Prints one line per check and ends with RESULT: as stated (exit 0) or
RESULT: FAILED (exit 1).

    python3 radial-cone-switch-pseudo-law-check.py
"""
import contextlib, importlib.util, io, itertools, os, sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    'three_terminal', os.path.join(HERE, 'radial-cone-three-terminal-bounds-certificate.py'))
m = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(m); m.part_patterns()

RAYS = [(c, a) for c in range(3) for a in range(4)]
def rel(r, s):
    if r == s: return 0
    return 1 if r[0] != s[0] else 2
def orbit_key(tr):
    return (rel(tr[0], tr[1]), rel(tr[0], tr[2]), rel(tr[1], tr[2]))
SIZE = {}
for _tr in itertools.product(RAYS, repeat=3):
    SIZE[orbit_key(_tr)] = SIZE.get(orbit_key(_tr), 0) + 1
ORBITS = sorted(SIZE)
NAME = {(0, 0, 0): 'E', (0, 2, 2): 'F_AB', (2, 0, 2): 'F_AC', (2, 2, 0): 'F_BC', (2, 2, 2): 'O',
        (0, 1, 1): 'G_AB', (1, 0, 1): 'G_AC', (1, 1, 0): 'G_BC', (2, 1, 1): 'H_AB', (1, 2, 1): 'H_AC',
        (1, 1, 2): 'H_BC', (1, 1, 1): 'K'}
OI = {k: i for i, k in enumerate(ORBITS)}
def orbit_of(rels):
    return OI[(rels[(0, 1)], rels[(0, 2)], rels[(1, 2)])]
def cls(kind, u=None, v=None):
    """index of the class of the given kind for the named pair (u, v) of terminals 0, 1, 2"""
    if kind == 'E': r = {(0, 1): 0, (0, 2): 0, (1, 2): 0}
    elif kind == 'O': r = {(0, 1): 2, (0, 2): 2, (1, 2): 2}
    elif kind == 'K': r = {(0, 1): 1, (0, 2): 1, (1, 2): 1}
    else:
        pr = tuple(sorted((u, v))); others = [p for p in [(0, 1), (0, 2), (1, 2)] if p != pr]
        if kind == 'F': r = {pr: 0, others[0]: 2, others[1]: 2}
        if kind == 'G': r = {pr: 0, others[0]: 1, others[1]: 1}
        if kind == 'H': r = {pr: 2, others[0]: 1, others[1]: 1}
    return orbit_of(r)
class ineqs:                      # namespace used below
    cls = staticmethod(cls)

idx = {l: k for k, l in enumerate(m.LABELS3)}
# exact rays of the 36 inequalities (as in ineqs.lemma36_family but with Fractions)
def lemma36_exact():
    out = []
    for S in m.EVEN_S:
        pv = [tuple(P[idx[m.CLASS_REP[c]]] for c in m.CLS) for P in m.PATTERNS[S]]
        rays = set()
        for sub in itertools.combinations(pv, 4):
            M = [list(map(Fr, r)) for r in sub]; piv = []; r = 0
            for c in range(5):
                kk = next((i for i in range(r, 4) if M[i][c] != 0), None)
                if kk is None: continue
                M[r], M[kk] = M[kk], M[r]; M[r] = [x / M[r][c] for x in M[r]]
                for i in range(4):
                    if i != r and M[i][c] != 0: M[i] = [x - M[i][c] * y for x, y in zip(M[i], M[r])]
                piv.append(c); r += 1
            if r != 4: continue
            f = [c for c in range(5) if c not in piv][0]; vv = [Fr(0)] * 5; vv[f] = Fr(1)
            for i, c in enumerate(piv): vv[c] = -M[i][f]
            for sg in (1, -1):
                L = [sg * x for x in vv]
                if all(sum(l * p for l, p in zip(L, Pt)) >= 0 for Pt in pv):
                    mx = max(abs(x) for x in L); rays.add(tuple(x / mx for x in L))
        for L in rays:
            phys = m.physical(L, S)
            for perm in itertools.permutations(range(3)):
                d = {}
                for nm, cf in phys.items():
                    kind = nm[0]
                    if kind in 'EOK': k = ineqs.cls(kind)
                    else:
                        roles = nm.split('_')[1]
                        k = ineqs.cls(kind, perm['UVW'.index(roles[0])], perm['UVW'.index(roles[1])])
                    d[k] = d.get(k, 0) + Fr(cf)
                out.append(d)
    return out
def TT_exact():
    out = []
    for (u, v) in [(0, 1), (0, 2), (1, 2)]:
        w = 3 - u - v; c = ineqs.cls
        X1 = {c('G', u, v): 4}; Y1 = {c('K'): 4}; Z1 = {c('H', u, v): 4}
        X = {c('E'): 1, c('F', u, v): 3, c('G', u, v): 8}
        Y = {c('G', u, w): 1, c('H', u, w): 3, c('G', v, w): 1, c('H', v, w): 3, c('K'): 4}
        Z = {c('F', u, w): 1, c('F', v, w): 1, c('O'): 2, c('H', u, v): 8}
        def sub(A, B, s=1):
            d = dict(A)
            for k, x in B.items(): d[k] = d.get(k, 0) - s * x
            return d
        X2, Y2, Z2 = sub(X, X1), sub(Y, Y1), sub(Z, Z1)
        for (A, B, C) in [(X1, Y1, Z1), (X2, Y2, Z2)]:
            out.append(sub(A, B)); out.append(sub(B, C))
            d = dict(A)
            for k, x in C.items(): d[k] = d.get(k, 0) + x
            for k, x in B.items(): d[k] = d.get(k, 0) - 2 * x
            out.append(d)
    return out
def LU_exact():
    c = ineqs.cls; out = []
    for (u, v) in [(0, 1), (0, 2), (1, 2)]:
        out.append({c('F', u, v): 1, c('O'): -1}); out.append({c('G', u, v): 1, c('H', u, v): -1})
    d = {c('E'): 1, c('O'): 2}
    for (u, v) in [(0, 1), (0, 2), (1, 2)]: d[c('F', u, v)] = -1
    out.append(d); return out
def val(d, w): return sum(x * w[k] for k, x in d.items())
def law_from_masses(mass):   # mass per class name -> per-triple weight
    return [Fr(mass[NAME[k]]) / SIZE[k] for k in ORBITS]
wstar = law_from_masses({'E': Fr(1, 20), 'O': Fr(3, 50), 'K': Fr(8, 25),
                         'F_AB': Fr(3, 100), 'F_AC': Fr(3, 100), 'F_BC': Fr(3, 100),
                         'G_AB': Fr(4, 25), 'G_AC': Fr(4, 25), 'G_BC': Fr(4, 25),
                         'H_AB': 0, 'H_AC': 0, 'H_BC': 0})
assert sum(SIZE[k] * wstar[i] for i, k in enumerate(ORBITS)) == 1
L36 = lemma36_exact(); TT = TT_exact(); LU = LU_exact()
coefC1 = {'E': 24, 'F': 32, 'G': 2, 'O': -84, 'H': 6, 'K': -9}
C1 = {i: coefC1[NAME[k][0]] * SIZE[k] for i, k in enumerate(ORBITS)}
FAILED = []
def check(ok, text):
    print(('[ok]   ' if ok else '[FAIL] ') + text)
    if not ok: FAILED.append(text)
check(sorted(SIZE.values()) == sorted([12, 36, 36, 36, 72, 96, 96, 96, 288, 288, 288, 384]) and sum(SIZE.values()) == 1728,
      'twelve relation classes of terminal triples with the stated sizes')
check(len(L36) == 216 and len(TT) == 18 and len(LU) == 7, 'families: 216 three-terminal, 18 two-terminal, 7 label-uniformity inequalities')
check(all(val(d, wstar) >= 0 for d in L36), 'pseudo-law: all 216 three-terminal inequalities hold')
check(all(val(d, wstar) >= 0 for d in TT), 'pseudo-law: all 18 two-terminal inequalities hold')
check(all(val(d, wstar) >= 0 for d in LU), 'pseudo-law: all 7 label-uniformity inequalities hold')
check(val(C1, wstar) == Fr(-72, 25), 'pseudo-law: left minus right of the conjectured inequality is %s' % val(C1, wstar))
# top point of the linear programme of the earlier note, with symmetric class weights
p = [Fr(187, 12000), Fr(273, 4000), Fr(23, 100), Fr(91, 2000), Fr(201, 500), Fr(179, 750)]
mass = {'E': p[0], 'O': p[3], 'K': p[5]}
for xy in ['AB', 'AC', 'BC']:
    mass['F_' + xy] = p[1] / 3; mass['G_' + xy] = p[2] / 3; mass['H_' + xy] = p[4] / 3
wtop = law_from_masses(mass)
check(sum(p) == 1 and all(val(d, wtop) >= 0 for d in L36 + TT + LU),
      'top point of the earlier linear programme: all 241 inequalities hold')
check(val(C1, wtop) == Fr(-27, 50), 'top point: left minus right is %s, that is q = 91/2000 > 41/1000' % val(C1, wtop))
# a true law must pass: the uniform law
wuni = [Fr(1, 1728)] * len(ORBITS)
check(all(val(d, wuni) >= 0 for d in L36 + TT + LU) and val(C1, wuni) == 0,
      'uniform law: all 241 inequalities hold and the conjectured inequality holds with equality')
print('RESULT:', 'FAILED' if FAILED else 'as stated')
sys.exit(1 if FAILED else 0)
