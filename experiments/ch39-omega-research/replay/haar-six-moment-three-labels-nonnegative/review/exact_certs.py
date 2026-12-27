"""Exact dual certificates (integer sextic forms F, even in w, with
F >= 0 at every address and negative Haar mean) for
 a) the 160 triples of census_laws.txt - so 'no nonnegative law' for them does
    not depend on theorem 1;
 b) every one of the 1140 unordered triples of the 18 circles, once with random
    rational tan(phi/2) and once in a degenerate position (equal, opposite,
    shifted by 180 deg), representatives random.
The form comes from a floating point NNLS residual and is rounded; the test
itself uses integers only."""
import ast, os, sys, time
from collections import Counter
from cone_distance import *
from tk import ray, conj, qmul, nrm, ev, HAAR50, Fr, hpow, K4, U8, ONE, H192, MON50, OT
from math import factorial as fac
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')

S6 = []
for m in MON50:                         # coefficients of |q|^6
    if any(t % 2 for t in m):
        S6.append(0)
    else:
        r = 6
        for t in m:
            r //= fac(t // 2)
        S6.append(r)
assert sum(a * b for a, b in zip(S6, HAAR50)) == 1


def certificate(labels):
    Y = [np.array(y, float) / np.linalg.norm(y) for y in labels]
    A = columns(Y)
    x, r = nnls(A, BW)
    if r < 1e-7:
        return None, r
    res = BW - A @ x
    F = -res * W                        # F . mon(q) >= 0 on the addresses
    N = 10 ** 7
    d = int(N * r * r / 2)
    Fi = [int(round(N * f)) + d * s for f, s in zip(F, S6)]
    # exact test
    lab = U8 + [tuple(int(t) for t in y) for y in labels]
    vals = [sum(a * b for a, b in zip(Fi, ev(ray(qmul(p, conj(q))))))
            for p in lab for q in lab]
    mean = sum(a * b for a, b in zip(Fi, H192))
    return (min(vals) >= 0 and mean < 0), r


def glab(n, m, k, t):
    v = [t.denominator, 0, 0, 0]
    v[n + 1] = t.numerator
    return ray(qmul(qmul(tuple(v), hpow((n - m) % 3)), K4[k]))


if __name__ == "__main__":
    t0 = time.time()
    ok = True
    laws = [[tuple(r) for r in ast.literal_eval(l[l.index('[['):l.index(']]') + 2])]
            for l in open(os.path.join(DATA, 'census_laws.txt'))]
    c = Counter()
    ds = []
    for tr in laws:
        good, r = certificate(tr)
        c[good] += 1
        ds.append(r)
    print("a) census triples:", dict(c), "min d", round(min(ds), 5), flush=True)
    ok &= c == {True: 160}
    circ = [(n, m, k) for n in range(3) for m in range(3)
            for k in (0, 1 + (m + 1) % 3)]
    rnd = np.random.default_rng(456)

    def rt():
        while True:
            a, b = int(rnd.integers(1, 13)), int(rnd.integers(1, 13))
            if a != b and np.gcd(a, b) == 1:
                return Fr(a, b) * int(rnd.choice([1, -1]))
    c1, c2 = Counter(), Counter()
    fails = []
    for tr in combinations_with_replacement(circ, 3):
        ph = [rt() for _ in range(3)]
        L = [glab(*u, t) for u, t in zip(tr, ph)]
        good, r = certificate(L)
        c1[good] += 1
        if not good:
            fails.append((tr, ph, r))
        t = rt()
        sp = [t, -t, -1 / t, 1 / t]     # phi, -phi, phi+180, 180-phi
        ph = [t, sp[rnd.integers(4)], sp[rnd.integers(4)]]
        L = [glab(*u, s) for u, s in zip(tr, ph)]
        good, r = certificate(L)
        c2[good] += 1
        if not good:
            fails.append((tr, ph, r))
    print("b) all triples of circles, random rational angles:", dict(c1))
    print("   related angles:", dict(c2), f" {time.time()-t0:.0f}s")
    for f in fails[:8]:
        print("   not certified:", f)
    ok &= c1 == {True: 1140} and c2 == {True: 1140}
    # controls: laws exist, so no certificate can exist
    g = (4, 3, 0, 0)
    H2 = (1, 1, 1, 1)
    con = [certificate([(1, 1, 0, 0), qmul(g, H2), qmul(conj(g), H2)]),
           certificate([g, qmul(g, H2), conj(g), qmul(conj(g), H2)])]
    print("controls (laws exist):", con)
    ok &= all(a is None for a, _ in con)
    print("RESULT:", "as stated" if ok else "FAILED")
