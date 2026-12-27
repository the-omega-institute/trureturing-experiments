"""Exact polytope certificate for the seven-station problem.

Claim (mode main): on the polytope
    P = [-t1,t1]^20                     t1 = 493693/1562500 > t
        ∩ { phi~ . eps <= c~ }          cap.json (written by local_lemma.py)
        ∩ { q^T K(eps) q >= 0 }         the 10 integer vectors q in cuts.json
the additive third compound L_3(K(eps)) is positive definite.
Consequence: no eps in P has K(eps) psd of rank <= 3 (sum of the three smallest eigenvalues > 0).

Method, all exact:
  stage 1  all 2^20 box vertices: L_3 PD <=> charpoly coefficients strictly alternate
           (integer matrices, flint); reflection i -> 6-i halves the work (same spectrum);
  stage 2  polytrack.Tracker: add the 11 halfspaces one by one, keep only the bad vertices,
           examine every edge at every bad vertex; exact rational crossing points.
Mode nocap (control): same without the cap.  It must fail, because eps* lies in that polytope
and K(eps*) has rank 3.
Usage: python3 cert_exact.py [main|nocap].  Reads cap.json, cuts.json; caches the stage-1
result in box_bad_t1.json (keyed by a digest of the code that produced it; delete to recompute).
No network, no subprocess; reads and writes only files in this directory."""
import sys, json, time, os, hashlib, inspect
from math import lcm
from flint import fmpq, fmpz_mat
from qt import TB, QT
from seven_data import PAIRS, K2D, book_D
from l3 import L3_flat, alternating_strict
import l3, seven_data, polytrack
from polytrack import Tracker

MODE = sys.argv[1] if len(sys.argv) > 1 else 'main'
assert MODE in ('main', 'nocap')
P_, Q_ = 493693, 1562500
HERE = os.path.dirname(os.path.abspath(__file__))
TAU = fmpq(P_, Q_)
T0 = time.time()
ok = True
def log(*a):
    print(*a); sys.stdout.flush()
def check(name, cond):
    global ok
    log(('  ok  ' if cond else ' FAIL ') + name); ok = ok and bool(cond)

TB.refine(80)
check('t < t1 = 493693/1562500 (exact bracket of t: P(lo) > 0 > P(hi), hi < t1)', TB.hi < TAU)
# --- self-checks of the data and of the tests (exact; each is a finite identity) ---
# (i) K(eps) = I + sum_m eps_m K_m: |x_j - x_i|^2 = sum_{a,b in [i,j)} K_ab (0-based increments), so
#     the error vector of I + K_m must be the unit vector e_m (and 0 on the fixed pair (0,6)).
def err2(K2, i, j): return sum(K2[a][b] for a in range(i, j) for b in range(i, j))
check('error vector of I + K_m is e_m on all 21 pairs, for every m (K2D = 2K_m)',
      all(err2(K2D[m], i, j) == (2 if (i, j) == PAIRS[m] else 0) for m in range(20) for i in range(7) for j in range(i + 1, 7)))
# (ii) L3_flat(X) equals the derivative at s = 0 of the third multiplicative compound C3(I + sX)
#      (matrix of 3x3 minors, rows/columns = sorted triples).  Both sides are linear in X, so a
#      basis of Sym6 suffices.  C3(I+hX) = P0 + h P1 + h^2 P2 + h^3 P3, P1 = (8a - b)/12 with
#      a = C3(I+X) - C3(I-X), b = C3(I+2X) - C3(I-2X).
from l3 import TRIPLES
def C3(A):
    out = []
    for r in TRIPLES:
        for c in TRIPLES:
            M = [[A[i][j] for j in c] for i in r]
            out.append(M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                       + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))
    return out
def L3_compound(X):
    P = lambda h: C3([[(1 if a == b else 0) + h * X[a][b] for b in range(6)] for a in range(6)])
    a = [u - v for u, v in zip(P(1), P(-1))]; b = [u - v for u, v in zip(P(2), P(-2))]
    w = [8 * u - v for u, v in zip(a, b)]; assert all(x % 12 == 0 for x in w)
    return [x // 12 for x in w]
basis = []
for a_ in range(6):
    for b_ in range(a_, 6):
        X_ = [[0] * 6 for _ in range(6)]; X_[a_][b_] = 1; X_[b_][a_] = 1; basis.append(X_)
check('L3_flat == d/ds C3(I+sX)|_0 on the 21 basis matrices of Sym6 (hence for all X)',
      all(L3_flat(X_) == L3_compound(X_) for X_ in basis))
# (iii) the PD test on known matrices
I20 = [1 if r == c else 0 for r in range(20) for c in range(20)]
check('PD test: I is PD; -I and diag(0,1,..,1) are not',
      alternating_strict(fmpz_mat(20, 20, I20).charpoly()) and not alternating_strict(fmpz_mat(20, 20, [-v for v in I20]).charpoly())
      and not alternating_strict(fmpz_mat(20, 20, [0 if k == 0 else v for k, v in enumerate(I20)]).charpoly()))
# reflection i -> 6-i: pair (i,j) -> (6-j,6-i); exact coefficient identity 2K_{refl m} = J (2K_m) J
REFL = [PAIRS.index((6 - j, 6 - i)) for (i, j) in PAIRS]
check('2K_{refl(m)}[a][b] == 2K_m[5-a][5-b] for all m,a,b (so spectra agree)',
      all(K2D[REFL[m]][a][b] == K2D[m][5 - a][5 - b] for m in range(20) for a in range(6) for b in range(6)))
def refl_index(v):
    r = 0
    for m in range(20):
        if (v >> m) & 1: r |= 1 << REFL[m]
    return r

def good_point(x):
    """x: 20 fmpq.  True iff L_3(K(x)) is positive definite (exact)."""
    den = 1
    for v in x: den = lcm(den, int(v.q))
    X = [[(2 * den if a == b else 0) for b in range(6)] for a in range(6)]
    for m in range(20):
        c = x[m] * den; assert c.q == 1
        c = int(c.p)
        if c == 0: continue
        Km = K2D[m]
        for a in range(6):
            for b in range(6):
                if Km[a][b]: X[a][b] += c * Km[a][b]
    return alternating_strict(fmpz_mat(20, 20, L3_flat(X)).charpoly())

def classify_box():
    """All bad box vertices v (bit m set <=> eps_m = +t1), exact."""
    bad = []; nchk = 0
    for v in range(1 << 20):
        rv = refl_index(v)
        if rv < v: continue
        X = [[(2 * Q_ if a == b else 0) for b in range(6)] for a in range(6)]
        for m in range(20):
            s = P_ if (v >> m) & 1 else -P_
            Km = K2D[m]
            for a in range(6):
                for b in range(6):
                    if Km[a][b]: X[a][b] += s * Km[a][b]
        nchk += 1
        if not alternating_strict(fmpz_mat(20, 20, L3_flat(X)).charpoly()):
            bad.append(v)
            if rv != v: bad.append(rv)
        if v % 131072 == 0: log('   box scan v=%d, bad so far %d, %.0fs' % (v, len(bad), time.time() - T0))
    return sorted(bad), nchk

CACHE = os.path.join(HERE, 'box_bad_t1.json')
digest = hashlib.sha256((inspect.getsource(l3) + inspect.getsource(seven_data) + inspect.getsource(classify_box)
                         + inspect.getsource(refl_index) + 'tau=%d/%d' % (P_, Q_)).encode()).hexdigest()
if os.path.exists(CACHE) and json.load(open(CACHE)).get('digest') == digest:
    bad_box = json.load(open(CACHE))['bad']; log('stage 1: loaded %d bad box vertices from %s' % (len(bad_box), os.path.basename(CACHE)))
else:
    log('stage 1: classifying all 2^20 box vertices at tau = t1 (exact) ...')
    bad_box, nchk = classify_box()
    json.dump({'digest': digest, 'bad': bad_box, 'tau': [P_, Q_], 'checked_orbits': nchk}, open(CACHE, 'w'))
    log('stage 1: %d reflection orbits checked, %d bad box vertices (L_3 not PD), %.0fs' % (nchk, len(bad_box), time.time() - T0))

cap = json.load(open(os.path.join(HERE, 'cap.json')))
cuts = json.load(open(os.path.join(HERE, 'cuts.json')))
ops = []
if MODE == 'main':
    ops.append(('cap', cap['phi_int'], fmpq(cap['c_num'], cap['c_den'])))
for k, q in enumerate(cuts):
    # q^T K(eps) q >= 0  <=>  -sum_m eps_m q^T(2K_m)q <= 2 q^T q
    a = [-sum(q[i] * K2D[m][i][j] * q[j] for i in range(6) for j in range(6)) for m in range(20)]
    ops.append(('cut%d' % k, a, fmpq(2 * sum(v * v for v in q))))
tr = Tracker(20, TAU)
bad = [tr.box_vertex(v) for v in bad_box]
log('stage 2: %d halfspaces, start with %d bad vertices' % (len(ops), len(bad)))
total = 0
for name, a, b in ops:
    bad, st = tr.cut(bad, a, b, good_point); total += st['checked']
    log('  %-5s removed %4d  kept bad %4d  crossing points checked %5d  new bad %4d  bad now %4d  %.0fs'
        % (name, st['removed'], st['kept'], st['checked'], st['new_bad'], len(bad), time.time() - T0))
    if not bad: break
log('stage 2: %d crossing points checked in total; %d bad vertices remain' % (total, len(bad)))
if MODE == 'main':
    check('no bad vertex remains: L_3(K) PD at every vertex of P, hence on P', len(bad) == 0)
else:
    import numpy as np
    D, G, _ = book_D()
    es = np.array([float(D[i][j] - (j - i)) for (i, j) in PAIRS])
    Kd = np.array([np.array(K2D[m]) / 2.0 for m in range(20)])
    for x, T in bad:
        xf = np.array([float(v) for v in x]); f = np.linalg.eigvalsh(np.eye(6) + np.einsum('k,kab->ab', xf, Kd))[:3].sum()
        log('  remaining bad vertex: |eps - eps*|_1 = %.3e, max|eps| = %.10f, f = %.3e  [float]' % (np.abs(xf - es).sum(), np.abs(xf).max(), f))
    check('control without the cap fails (bad vertices remain), as it must', len(bad) > 0)
import resource
log('peak memory (ru_maxrss) %.0f MB, wall time %.0f s' % (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, time.time() - T0))
print('RESULT: as stated' if ok else 'RESULT: FAILED')
