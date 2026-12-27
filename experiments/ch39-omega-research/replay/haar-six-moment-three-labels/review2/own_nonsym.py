"""Third reader: an explicit exact law that is not symmetric and has non-zero weight on single class-D rays.
So 'the weights on class-D rays are zero' (heading of 4.2 of the review) is a statement about symmetric laws;
for a general law only mu(c)+mu(c^-1)=0 holds.  Theorem 3 (b) is not affected: its six sets are closed under inversion."""
import sys
from own_base import *


def coset_law(gs):
    """the symmetric coset-uniform law for e = (0,1,2) from the closed form 1/(6 sin 2phi_x (tan phi_x - tan phi_w)) and (T)"""
    C = [cs(g) for g in gs]
    q = [v[1] ** 2 for v in C]
    b = {}
    for x in range(3):
        for m in range(3):
            if m != x:
                w = 3 - x - m
                b[x, m] = 1 / (12 * C[x][0] * C[x][1] * (C[x][1] / C[x][0] - C[w][1] / C[w][0]))
    B = [sum(b[x, m] for m in range(3) if m != x) for x in range(3)]
    re = [sum(b[x, m] * (1 if m == 0 else Fr(-1, 2)) for m in range(3) if m != x) for x in range(3)]
    s = -2 * sum((1 - 2 * q[x]) * B[x] for x in range(3))
    M = -2 * sum((1 - q[x]) * re[x] for x in range(3))
    mj = [(s + 2 * M) / 3, (s - M) / 3, (s - M) / 3]
    mu = {}
    for j in range(3):
        for k in K4:
            a = ray(mul(HP[j], k))
            mu[a] = mu.get(a, 0) + mj[j] / 4
    for (x, m), w in b.items():
        for k in K4:
            a = ray(mul(label(gs[x], m), k))
            for t in (a, ray(conj(a))):
                mu[t] = mu.get(t, 0) + w / 4
    return mu


def is_law(mu):
    return all(sum(w * monos(a)[e] / norm(a) ** 3 for a, w in mu.items()) == Fr(HAAR[e], 192) for e in range(84))


ok = True
for gs in (((12, 5), (4, 3), (4, -3)), ((4, 3), (4, -3), (12, 5))):
    ys = [label(g, e) for e, g in enumerate(gs)]
    rays = sorted(addresses(ys))
    n = len(rays)
    M = flint.fmpz_mat([[monos(a)[i] for a in rays] for i in range(84)])
    X, nul = M.nullspace()
    D = []
    for x, y in ((1, 0), (2, 1), (0, 2)):
        c = ray(mul(ys[x], conj(ys[y])))
        D.append((c, ray(conj(c))))
    hom = [{rays[i]: Fr(int(X[i, j])) * norm(rays[i]) ** 3 for i in range(n)} for j in range(nul)]
    ok &= all(h[c] + h[ci] == 0 for h in hom for c, ci in D)
    carry = [any(h[c] != 0 for h in hom) for c, _ in D]
    print("labels", ys, "rays", n, "rank", M.rank(), "homogeneous solutions", nul,
          "| mu(c)+mu(c^-1)=0 for all of them; single c can be non-zero:", carry)
    mu = coset_law(gs)
    mu = {a: mu.get(a, Fr(0)) for a in rays}
    ok &= is_law(mu)
    print("   the coset-uniform law satisfies the 84 equations:", is_law(mu))
    if any(carry):
        h = next(h for h in hom if any(h[c] for c, _ in D))
        ha = {a: h[a] - h[ray(conj(a))] for a in rays}                       # antisymmetric part
        s = max(abs(v) for v in ha.values())
        mu2 = {a: mu[a] + ha[a] / s / 100 for a in rays}
        good = is_law(mu2)
        ok &= good and any(mu2[c] != 0 for c, _ in D)
        print("   plus an antisymmetric solution: 84 equations", good, "| weights on (c, c^-1):",
              [(str(mu2[c]), str(mu2[ci])) for c, ci in D])
        L = [ray(mul(label(gs[0], 1), k)) for k in K4]
        tot = sum(mu2[a] for a in set(L) | {ray(conj(a)) for a in L})
        print("   total on g1 h K and its inverse:", tot, "unchanged:", tot == sum(mu[a] for a in set(L) | {ray(conj(a)) for a in L}))
        found = True
ok &= found
print("RESULT: as stated" if ok else "RESULT: FAILED")
sys.exit(0 if ok else 1)
