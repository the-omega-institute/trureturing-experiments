"""Third reader: which address rays coincide when the condition of Theorem 3 / 3' holds.

By hand (third reader's review, section 2): with e_x and the angles mod pi pairwise different and sin 2phi_x != 0
the only coincidences among the rays g_x h^m k and their inverses are
  (a) g_x j and g_x k are their own inverses (labels with e_x != 0), and
  (b) if e_x, e_x' != 0 and phi_x' = -phi_x (mod pi): g_x K and the inverse of g_x' K share the two
      rotations about the i axis.
Hence 12 + 44 + 6 rays, minus 4 in case (b), minus one for every class-D ray equal to its inverse.
Case (b) never meets the six groups of rays whose totals Theorem 3 fixes.
No file access, no network, no child processes.
"""
import random
import sys
from itertools import combinations, permutations

from own_base import *

BREAK = [a.split("=")[1] for a in sys.argv[1:] if a.startswith("--break=")]
random.seed(201)

A = [(2, 1), (-1, 2), (1, 3), (2, -1), (3, 1), (3, 2), (4, 7), (12, 5), (4, 3), (4, -3), (7, 24), (63, 16),
     (3, -2), (7, 4), (5, -12), (8, 1)]
n = nb = 0
sizes = {}
bad = 0
for gs in combinations(A, 3):
    if any(same_mod_pi(gs[i], gs[j]) for i in range(3) for j in range(i)):
        continue
    for es in permutations(range(3)):
        ys = [label(g, e, random.choice(K4)) for g, e in zip(gs, es)]
        ad = addresses(ys)
        sp = [split_label(y) for y in ys]
        assert predicted(ys)
        # formal list of class-B rays: (x, m, k, inverse?)
        where = {}
        for x in range(3):
            for m in range(3):
                if m == es[x]:
                    continue
                for ik, k in enumerate(K4):
                    a = ray(mul(label(sp[x][1], m), k))
                    where.setdefault(a, []).append((x, m, ik, 0))
                    where.setdefault(ray(conj(a)), []).append((x, m, ik, 1))
        shared_b = set()
        ok = True
        for a, L in where.items():
            if len(L) == 1:
                continue
            (x, m, k, i1), (x2, m2, k2, i2) = L[0], L[-1]
            if len(L) == 2 and x == x2 and m == m2 == 0 and k == k2 >= 2 and {i1, i2} == {0, 1}:
                continue                                             # type (a)
            conj_angles = same_mod_pi(sp[x][1], (sp[x2][1][0], -sp[x2][1][1]))
            if len(L) == 2 and x != x2 and m == m2 == 0 and k < 2 and k2 < 2 and {i1, i2} == {0, 1} and conj_angles:
                shared_b.add(a)                                      # type (b)
                continue
            ok = False
        pair = [x for x in range(3) if es[x] != 0]
        g, g2 = sp[pair[0]][1], sp[pair[1]][1]
        case_b = same_mod_pi(g, (g2[0], -g2[1]))
        ok &= len(shared_b) == (4 if case_b else 0)
        ok &= all(a[2] == a[3] == 0 for a in shared_b)               # rotations about the i axis
        # class D
        D = set()
        selfinv = 0
        for x in range(3):
            for x2 in range(3):
                if (es[x] - es[x2]) % 3 == 1:
                    c = ray(mul(ys[x], conj(ys[x2])))
                    selfinv += c == ray(conj(c))
                    D |= {c, ray(conj(c))}
        ok &= len(D) == 6 - selfinv
        ok &= not (D & set(where)) and not (D & set(TET)) and not (set(TET) & set(where))
        want = 12 + 44 + 6 - selfinv - (0 if "count" in BREAK else 4 * case_b)
        ok &= len(ad) == want and set(ad) == set(TET) | set(where) | D
        # the six groups of Theorem 3 (b)
        G = []
        for x in range(3):
            for m in range(3):
                if m != es[x]:
                    L = [ray(mul(label(sp[x][1], m), k)) for k in K4]
                    G.append(set(L[2:]) if m == 0 else set(L) | {ray(conj(a)) for a in L})
        ok &= sorted(len(S) for S in G) == [2, 2, 8, 8, 8, 8]
        ok &= all(not (G[i] & G[j]) for i in range(6) for j in range(i))
        ok &= all(not (S & (shared_b | D | set(TET))) for S in G)
        n += 1
        nb += case_b
        bad += not ok
        sizes[len(ad)] = sizes.get(len(ad), 0) + 1
print(n, "label sets with a law;", nb, "of them with phi' = -phi (mod pi) and both e != 0;", bad, "against the list")
print("number of address rays:", dict(sorted(sizes.items())))
print("RESULT: as stated" if bad == 0 and nb > 0 else "RESULT: FAILED")
sys.exit(0 if bad == 0 and nb > 0 else 1)
