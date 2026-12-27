"""Floating-point check, added when the note was archived, of the 102-slot example against the strengthening pi_1/pi_2 >= p_1/p_2.

Record chain: unnormalised weights v_k; one read picks slot j with probability v_j (q V + (1-q) v_j) / D,
V = sum v, D = sum of the numerators; after the read every other weight is multiplied by q = c^2.
So the state is the vector of read counts.  Level-by-level enumeration with merging of equal states;
the 100 equal slots are grouped.  A state is closed when one slot is read next with probability > 1 - ABSORB.
Written without looking at the reviewer's programs.  Usage: python3 -I merged_states.py   (about ten seconds)"""
import sys
from collections import defaultdict

ABSORB = 1e-12
PRUNE = 1e-17


def run(u_big, u_small, n_small, q):
    """u_big: list of distinct big slots; n_small equal slots of weight u_small. Returns landing mass per big slot, small total, lost mass."""
    nb = len(u_big)
    land = [0.0] * nb
    land_small = 0.0
    lost = 0.0
    level = {((0,) * nb, ()): 1.0}
    first = None
    depth = 0
    while level:
        depth += 1
        nxt = defaultdict(float)
        for (cb, cs), mass in level.items():
            if mass < PRUNE:
                lost += mass
                continue
            top = max(max(cb), cs[0] if cs else 0)
            # classes: (kind, index-or-count, multiplicity, weight)
            cls = [(0, i, 1, u_big[i] * q ** (top - cb[i])) for i in range(nb)]
            j = 0
            while j < len(cs):
                k = j
                while k < len(cs) and cs[k] == cs[j]:
                    k += 1
                cls.append((1, cs[j], k - j, u_small * q ** (top - cs[j])))
                j = k
            rest = n_small - len(cs)
            if rest:
                cls.append((1, 0, rest, u_small * q ** top))
            V = sum(m * v for _, _, m, v in cls)
            num = [m * v * (q * V + (1 - q) * v) for _, _, m, v in cls]
            D = sum(num)
            pr = [x / D for x in num]
            if first is None:
                first = pr[:]
            best = max(range(len(cls)), key=lambda a: pr[a])
            if cls[best][2] == 1 and 1 - pr[best] < ABSORB:
                if cls[best][0] == 0:
                    land[cls[best][1]] += mass
                else:
                    land_small += mass
                continue
            for a, (kind, idx, m, v) in enumerate(cls):
                w = mass * pr[a]
                if w == 0.0:
                    continue
                if kind == 0:
                    nb2 = list(cb)
                    nb2[idx] += 1
                    key = (tuple(nb2), cs)
                else:
                    l = list(cs)
                    if idx == 0:
                        l.append(1)
                    else:
                        l[l.index(idx)] = idx + 1
                    l.sort(reverse=True)
                    key = (cb, tuple(l))
                nxt[key] += w
        level = nxt
        if depth > 400:
            lost += sum(level.values())
            break
    return land, land_small, lost, first, depth


def two_slot_direct(u1, u2, q, span=60):
    """Two slots: the state is d = n1 - n2.  Solve f(d) = P1 f(d+1) + P2 f(d-1) on a window, f = 1 right, 0 left."""
    ds = list(range(-span, span + 1))
    P = []
    for d in ds:
        if d >= 0:
            v1, v2 = u1, u2 * q ** d
        else:
            v1, v2 = u1 * q ** (-d), u2
        V = v1 + v2
        a, b = v1 * (q * V + (1 - q) * v1), v2 * (q * V + (1 - q) * v2)
        P.append((a / (a + b), b / (a + b)))
    # f(d) = alpha_d + beta_d f(d+1), sweep from the left end (f(-span-1) = 0)
    al, be = [], []
    pa, pb = 0.0, 0.0  # f(d-1) = pa + pb f(d)
    for (p1, p2) in P:
        den = 1 - p2 * pb
        al.append(p2 * pa / den)
        be.append(p1 / den)
        pa, pb = al[-1], be[-1]
    f = 1.0
    out = {}
    for d, a, b in zip(reversed(ds), reversed(al), reversed(be)):
        f = a + b * f
        out[d] = f
    return out[0]


ok = True
# control 1: two slots, enumeration against the linear system
for (u1, u2, q) in [(1.1, 1.0, 0.01), (3.0, 1.0, 0.25), (1.5, 1.0, 0.0025)]:
    land, ls, lost, first, depth = run([u1, u2], 1.0, 0, q)
    d = two_slot_direct(u1, u2, q)
    print("two slots u=(%g,%g) q=%g: enumeration %.12f, linear system %.12f, lost %.1e, depth %d" % (u1, u2, q, land[0], d, lost, depth))
    ok &= abs(land[0] - d) < 1e-9 and abs(land[0] + land[1] - 1) < 1e-9
# control 2: three slots, c = 0.3: the strengthening should hold there
land, ls, lost, first, depth = run([2.0, 1.0], 0.5, 1, 0.09)
ex = land[0] / land[1] - first[0] / first[1]
print("three slots u=(2,1,0.5) q=0.09: pi1/pi2 - p1/p2 = %.6e, total %.12f, lost %.1e" % (ex, sum(land) + ls, lost))
ok &= ex > 0 and abs(sum(land) + ls - 1) < 1e-9
# the example
land, ls, lost, first, depth = run([1.1, 1.0], 0.15, 100, 0.01)
ratio = land[0] / land[1]
pr = first[0] / first[1]
print("102 slots, c=0.1, u=(1.1,1,0.15 x100): pi1=%.12f pi2=%.12f small total=%.12f total=%.12f lost=%.1e depth=%d" % (land[0], land[1], ls, sum(land) + ls, lost, depth))
print("pi1/pi2 = %.10f, p1/p2 = %.10f, (pi1/pi2)/(p1/p2) - 1 = %.9e, w1/w2 = 1.1" % (ratio, pr, ratio / pr - 1))
ok &= abs(sum(land) + ls - 1) < 1e-9 and abs((ratio / pr - 1) + 3.49695234e-5) < 2e-9 and ratio > 1.1
# the small-q expansion pi_i = p_i (1 + q^2 sum_k phi(u_k/u_i) + O(q^3)), phi(x) = (1+x)(1-x^3)/(1+x^2), on three slots
phi = lambda x: (1 + x) * (1 - x ** 3) / (1 + x * x)
dphi = lambda x, h=1e-6: (phi(x + h) - phi(x - h)) / (2 * h)
best = max((x * dphi(x), x) for x in [i / 10000 for i in range(1, 10000)])
print("phi'(1) = %.6f ; max x phi'(x) = %.6f at x = %.4f ; 6/max = %.2f" % (dphi(1.0), best[0], best[1], 6 / best[0]))
ok &= abs(dphi(1.0) + 3) < 1e-6 and abs(best[0] - 0.085507) < 1e-5
for q in (1e-2, 1e-3, 1e-4):
    u, us = [1.2, 1.0], 0.5
    land, ls, lost, first, depth = run(u, us, 1, q)
    c1, c2 = (land[0] / first[0] - 1) / q ** 2, (land[1] / first[1] - 1) / q ** 2
    e1, e2 = phi(u[1] / u[0]) + phi(us / u[0]), phi(u[0] / u[1]) + phi(us / u[1])
    print("q=%g: slot 1 coefficient %.5f (expansion %.5f); slot 2 coefficient %.5f (expansion %.5f)" % (q, c1, e1, c2, e2))
ok &= abs(c1 - e1) < 2e-3 and abs(c2 - e2) < 2e-3
print("RESULT: as stated" if ok else "RESULT: FAILED")
sys.exit(0 if ok else 1)
