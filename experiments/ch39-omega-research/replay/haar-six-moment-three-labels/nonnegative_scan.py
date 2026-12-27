"""Three labels g_x h^{e_x} (g_x a rational rotation about the i-axis): no law with nonnegative weights, set by set.
Label sets: every three classes modulo pi of rational rotations a + b i with denominator <= D (default 100), with
all six assignments of e = 0, 1, 2 to the three rotations.  The labels then have denominators up to 2 D.
  * a dual certificate is searched with a floating-point linear program (HiGHS), rounded to rationals and CHECKED
    EXACTLY with fractions: a sextic form that is positive on every address line and has negative Haar mean.
    Only the exact check counts.
  * (not met for classes that are different modulo pi) two angles equal modulo pi: the exact rank test of
    triples.py shows that there is no law at all, signed or not.
The search needs numpy and scipy; the checks use fractions and python-flint.
usage: python3 nonnegative_scan.py [D [first last]]      (first, last: indices into the list of label sets)
Control: --break=mean keeps the forms but tests them against a Haar mean of the wrong sign; every set must then fail.
Last line: RESULT: as stated / RESULT: FAILED"""
import sys, itertools, math, time
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import linprog
from triples import mul, conj, ray, OLD, law, addresses, col, B
BREAK = next((a.split('=', 1)[1] for a in sys.argv[1:] if a.startswith('--break=')), None)
h = (1, 1, 1, 1); h2 = (1, -1, -1, -1); P = {0: (1, 0, 0, 0), 1: h, 2: h2}
def lab(g, e): return ray(mul(g, P[e]))
def nsq(r): return sum(x*x for x in r)
def same_mod_pi(g1, g2): return g1[0]*g2[1] - g1[1]*g2[0] == 0 or g1[0]*g2[0] + g1[1]*g2[1] == 0
def certificate(labels):
    A = sorted(addresses(OLD + labels)); n = len(A)
    cols = [col(q) for q in A]; nn = [nsq(q)**3 for q in A]
    E = np.array([[x / float(d) for x in c] for c, d in zip(cols, nn)], dtype=float)
    Hm = np.array(B, dtype=float) / 192.0
    cost = np.zeros(85); cost[-1] = -1.0
    last = None
    # several solver settings: the simplex sometimes stops with an unrecognised status; any form that passes the
    # exact check below is a certificate, whichever setting produced it
    for method, bound in (('highs', 1e3), ('highs-ipm', 1e4), ('highs', 1e5), ('highs-ds', 1e2)):
        r = linprog(cost, A_ub=np.hstack([-E, np.ones((n, 1))]), b_ub=np.zeros(n), A_eq=np.hstack([Hm.reshape(1, 84), np.zeros((1, 1))]),
                    b_eq=[-1.0], bounds=[(-bound, bound)] * 84 + [(None, None)], method=method)
        if r.status != 0 or r.x is None: continue
        last = float(r.x[-1])
        for den in (10**6, 10**9, 10**12):
            c = [Fr(int(round(v * den)), den) for v in r.x[:84]]
            mean = sum(ci * Fr(bi, 192) for ci, bi in zip(c, B))
            if BREAK == 'mean': mean = -mean
            mn = min(sum(ci * Fr(x, d) for ci, x in zip(c, cl)) for cl, d in zip(cols, nn))
            if mean < 0 and mn > 0: return True, float(mn), n
    return False, last, n
def angle_classes(D):
    """One rotation a + b i for every class modulo pi of rational rotations about the i-axis with denominator <= D:
    a > b > 0 coprime, a^2 + b^2 = c^2 with c <= D, and its inverse a - b i.  (b + a i and a + b i differ by the
    factor i times an inverse, so b + a i is in the class of a - b i.)"""
    out = []
    for c in range(2, D + 1):
        for b in range(1, c):
            a = math.isqrt(c * c - b * b)
            if a > b and a * a + b * b == c * c and math.gcd(a, b) == 1: out += [(a, b, 0, 0), (a, -b, 0, 0)]
    return out
def sets(D):
    G = angle_classes(D)
    return [(tri, es) for tri in itertools.combinations(G, 3) for es in itertools.permutations((0, 1, 2))]
if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    D = int(args[0]) if args else 100
    SETS = sets(D)
    lo, hi = (int(args[1]), int(args[2])) if len(args) == 3 else (0, len(SETS))
    print('denominator bound for the rotations: %d | angle classes modulo pi: %d | label sets: %d' % (D, len(angle_classes(D)), len(SETS)))
    t0 = time.time(); ncert = nrank = 0; bad = []; smallest = None
    for idx in range(lo, hi):
        gs, es = SETS[idx]
        labels = [lab(g, e) for g, e in zip(gs, es)]
        distinct = not (same_mod_pi(gs[0], gs[1]) or same_mod_pi(gs[0], gs[2]) or same_mod_pi(gs[1], gs[2]))
        if distinct:
            good, mn, n = certificate(labels)
            if good: ncert += 1; smallest = mn if smallest is None else min(smallest, mn)
            else: bad.append((idx, gs, es, mn))
        else:
            f, n, r = law(addresses(OLD + labels))
            if not f and BREAK is None: nrank += 1
            else: bad.append((idx, gs, es, 'rank'))
        if (idx - lo + 1) % 400 == 0: print('  ...', idx - lo + 1, 'sets |', round(time.time() - t0), 's', flush=True)
    print('label sets %d..%d: %d | excluded by an exactly checked certificate: %d | no law at all (exact rank): %d | not excluded: %d'
          % (lo, hi, hi - lo, ncert, nrank, len(bad)))
    if smallest is not None: print('smallest value of a certificate on an address line (Haar mean about -1, coefficients bounded by the solver setting): %.3e' % smallest)
    for b in bad[:10]: print('   not excluded:', b)
    ok = not bad
    print('RESULT:', 'as stated' if ok else 'FAILED'); sys.exit(0 if ok else 1)
