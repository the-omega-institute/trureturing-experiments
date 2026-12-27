"""Third reader: direct checks from the definition of a law (84 equations on the address rays), no step of the proof used.

  own_direct.py A            Theorem 3 (a): y = (a+bi) h^e, integer a,b (norm not a square in general), exact rank over Z
  own_direct.py B LO HI      Theorem 3': rational unit labels in all four K-representatives, triples LO..HI, rank mod 2^61-1
  own_direct.py C LO HI      the same statement for integer a,b (irrational unit labels), all representatives, rank mod 2^61-1
                             (B and C with --exact: rank over Z)
  own_direct.py T            Theorem 3 (b): the six totals (value and "every law") and class-D weights, exact over Z
  own_direct.py S            shapes singled out in the proof and in the task description, exact over Z
  --break=pred | --break=value   controls that must fail
"""
import sys
import time
from itertools import combinations, combinations_with_replacement, permutations, product

from own_base import *

ARG = [a for a in sys.argv[1:] if not a.startswith("--")]
BREAK = [a.split("=")[1] for a in sys.argv[1:] if a.startswith("--break=")]
t0 = time.time()


def gm(u, v):
    return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0])


def prim(u):
    r = ray((u[0], u[1], 0, 0))
    return (r[0], r[1])


def times90(u, n):
    for _ in range(n % 4):
        u = (u[0] - u[1], u[0] + u[1])
    return prim(u)


def show(y):
    e, g, k = split_label(y)
    return "(%d%+di)%s h^%d" % (g[0], g[1], "" if k == ONE else " j", e)


def pred(ys):
    p = predicted(ys)
    if "pred" in BREAK:                     # wrong rule: forget the condition on the angles
        p = len(set(split_label(y)[0] for y in ys)) == 3
    return p


def closed_form(sp):
    """b_{x,m} = 1/(6 sin 2phi_x (tan phi_x - tan phi_w)); w = label with e not in {e_x, m}"""
    C = [cs(g) for _, g, _ in sp]
    es = [e for e, _, _ in sp]
    out = {}
    for i in range(3):
        for m in range(3):
            if m != es[i]:
                w = next(j for j in range(3) if es[j] not in (es[i], m))
                out[i, m] = 1 / (12 * C[i][0] * C[i][1] * (C[i][1] / C[i][0] - C[w][1] / C[w][0]))
    return out


def groups(ys):
    """the six groups of rays of Theorem 3 (b) with the claimed totals"""
    sp = [split_label(y) for y in ys]
    b = closed_form(sp)
    out = []
    for (i, m), v in sorted(b.items()):
        g = sp[i][1]
        L = [ray(mul(label(g, m), k)) for k in K4]
        if m == 0:
            out.append((frozenset(L[2:]), v))
        else:
            out.append((frozenset(L) | frozenset(ray(conj(a)) for a in L), 2 * v))
    return out


def class_D(ys):
    """pairs {c, c^-1} of addresses y_x conj(y_x') with e_x - e_x' = 1"""
    out = set()
    for x in range(3):
        for y in range(3):
            if (split_label(ys[x])[0] - split_label(ys[y])[0]) % 3 == 1:
                a = ray(mul(ys[x], conj(ys[y])))
                out.add(frozenset((a, ray(conj(a)))))
    return out


def forced(rays, constraints):
    """is every constraint (set of rays, total) satisfied by every law?  exact, over Z.
    unknown nu' = 192 mu/|a|^6 ; equations M nu' = HAAR"""
    cols = [monos(a) for a in rays] + [HAAR]
    M = flint.fmpz_mat([list(c) for c in cols])            # transposed
    r = M.rank()
    ext = [list(c) for c in cols]
    pos = {a: i for i, a in enumerate(rays)}
    for S, v in constraints:
        v = Fr(v) * 192
        row = [0] * (len(rays) + 1)
        for a in S:
            row[pos[a]] = norm(a) ** 3 * v.denominator
        row[-1] = v.numerator
        for i in range(len(rays) + 1):
            ext[i].append(row[i])
    return flint.fmpz_mat(ext).rank() == r


def report(n, nlaw, mism, extra=""):
    print("%d label sets, %d with a law, %d disagreements with the criterion, %d s %s" % (n, nlaw, len(mism), time.time() - t0, extra))
    for m in mism[:5]:
        print("   ", [show(y) for y in m])


def run(sets, exact, progress=20000):
    n = nlaw = 0
    mism = []
    kinds = {}
    for ys in sets:
        rays = sorted(addresses(ys))
        ok, r = law_exists(rays, exact=exact)
        n += 1
        nlaw += ok
        key = (len(set(split_label(y)[0] for y in ys)), ok)
        kinds[key] = kinds.get(key, 0) + 1
        if ok != pred(ys):
            mism.append(ys)
        if n % progress == 0:
            print("  ...", n, "sets", round(time.time() - t0), "s", flush=True)
    return n, nlaw, mism, kinds


mode = ARG[0]
good = True
if mode == "A":
    A = [times90((2, 1), k) for k in range(4)] + [times90((2, -1), k) for k in range(4)]
    A += [prim(gm((2, 1), (2, 1))), prim((4, 3)), prim(gm(gm((2, 1), (2, 1)), (2, 1))), (3, 2), prim(gm((3, 2), (2, 1))), prim(gm((3, 2), (2, -1)))]
    A = sorted(set(A))
    assert all(4 * a * b * (a * a - b * b) for a, b in A)
    lab = [label(g, e) for g in A for e in range(3)]
    print("angles a+bi:", A)
    n, nlaw, mism, kinds = run(combinations_with_replacement(lab, 3), True)
    report(n, nlaw, mism, str(kinds))
    good = not mism and nlaw > 0
elif mode in "BC":
    if mode == "B":
        A = [(4, 3), (4, -3), (12, 5), (12, -5), (7, 24), (33, 56), (63, 16)]
        assert all(round((a * a + b * b) ** .5) ** 2 == a * a + b * b for a, b in A)
        lab = sorted(set(label(g, e, k) for g in A for e in range(3) for k in K4))
    else:
        A = [times90((2, 1), k) for k in range(4)] + [times90((2, -1), k) for k in range(4)]
        A += [(3, 4), (4, 3), (2, 11), (3, 2), (4, 7), (8, 1)]
        lab = sorted(set(label(g, e, k) for g in A for e in range(3) for k in (ONE, QJ)))
    lo, hi = int(ARG[1]), int(ARG[2])
    allsets = list(combinations(lab, 3))
    print("angles:", A, "| labels:", len(lab), "| triples in all:", len(allsets), "| this run:", lo, "to", min(hi, len(allsets)))
    EX = "--exact" in sys.argv
    print("rank over", "Z (exact)" if EX else "the field with 2^61-1 elements")
    n, nlaw, mism, kinds = run(allsets[lo:hi], EX)
    report(n, nlaw, mism, str(kinds))
    good = not mism
elif mode == "T":
    tested = 0
    bad = badD = 0
    bigD = 0
    neg = {}
    sets = []
    A = [(2, 1), (-1, 2), (1, 3), (2, -1), (3, 1), (3, 2), (4, 7), (12, 5), (4, 3), (4, -3), (7, 24), (63, 16)]
    for gs in combinations(A, 3):
        if any(same_mod_pi(gs[i], gs[j]) for i in range(3) for j in range(i)):
            continue
        k = (3 * gs[0][0] + 5 * gs[1][1] + 7 * gs[2][0] + 11 * gs[2][1])
        for es in permutations(range(3)):
            kk = [K4[(k + 7 * es[i] * (i + 1) + (k // 4) * i) % 4] for i in range(3)]
            sets.append([label(g, e, q) for g, e, q in zip(gs, es, kk)])
    for ys in sets:
        rays = sorted(addresses(ys))
        ok, r = law_exists(rays, exact=True)
        assert ok and predicted(ys)
        G = groups(ys)
        assert len(G) == 6 and all(S <= set(rays) for S, _ in G)
        assert all(not (G[i][0] & G[j][0]) for i in range(6) for j in range(i))
        if "value" in BREAK:
            G = [(S, v + Fr(1, 10 ** 6)) for S, v in G]
        bad += not forced(rays, G)
        D = class_D(ys)
        badD += not forced(rays, [(S, 0) for S in D])
        # also each single class-D ray (laws that are not symmetric)
        bigD += not forced(rays, [(frozenset([a]), 0) for S in D for a in S])
        nn = sum(v < 0 for _, v in G)
        neg[nn] = neg.get(nn, 0) + 1
        assert nn >= 1
        tested += 1
    print("%d label sets (all representatives in K, all orders of e): %d fail the six totals, %d fail 'class-D pairs have weight 0'"
          % (tested, bad, badD))
    print("in %d of them a single class-D ray can carry weight in a non-symmetric law" % bigD)
    print("number of negative totals among the six:", neg, "|", round(time.time() - t0), "s")
    good = bad == 0 and badD == 0
elif mode == "S":
    cases = []
    # (i) exceptional shape of 4.2: phi2-phi1=-90, phi3-phi1=+90
    for g in ((2, 1), (4, 3), (3, 2), (12, 5)):
        gs = [g, times90(g, 3), times90(g, 1)]
        for es in product(range(3), repeat=3):
            cases.append(("exceptional shape", [label(a, e) for a, e in zip(gs, es)]))
    # (ii) two angles equal, or differing by 180
    for g, g2 in (((4, 3), (12, 5)), ((2, 1), (3, 2)), ((4, 3), (3, 4))):
        for h_ in (g, times90(g, 2)):
            for es in product(range(3), repeat=3):
                cases.append(("equal or opposite angles", [label(g, es[0]), label(h_, es[1]), label(g2, es[2])]))
    # (iii) angles differing by 90, and two consecutive 90's
    for g, g2 in (((4, 3), (12, 5)), ((2, 1), (3, 2)), ((2, 1), (2, -1))):
        for n in (1, 3):
            for es in product(range(3), repeat=3):
                cases.append(("difference 90", [label(g, es[0]), label(times90(g, n), es[1]), label(g2, es[2])]))
    # (iv) half turns meeting the third label: psi = phi1+phi2 = phi3 (mod 180), kappa1 != kappa2
    for a, b in (((4, 3), (12, 5)), ((2, 1), (3, 2)), ((4, 3), (4, 3)), ((12, 5), (4, -3))):
        c = prim(gm(a, b))
        if c[0] * c[1] * (c[0] ** 2 - c[1] ** 2) == 0:
            continue
        for n in (0, 2):
            for kp in product((ONE, QJ), repeat=3):
                for es in product(range(3), repeat=3):
                    cases.append(("phi3 = phi1+phi2", [label(a, es[0], kp[0]), label(b, es[1], kp[1]), label(times90(c, n), es[2], kp[2])]))
    # (v) e all equal, psi = psi' = 90 (mod 180): the last branch of 4.5, not rational unit
    for g in ((2, 1), (4, 3), (3, 2), (5, 1)):
        gb = (g[0], -g[1])
        for n1, n2, n3 in product((0, 2), (0, 2), (1, 3)):
            for kp in ((ONE, ONE, QJ), (QJ, QJ, ONE)):
                for e in range(3):
                    cases.append(("e equal, half turns at 90", [label(times90(g, n1), e, kp[0]), label(times90(g, n2), e, kp[1]),
                                                                label(times90(gb, n3), e, kp[2])]))
    # (vi) kappa1 != kappa2, e1=e2!=e3, phi1-phi3 = +-90: where 4.5 uses rationality for the class-D weights
    for g in ((2, 1), (4, 3), (3, 2), (5, 1)):
        for n1, n2 in product(range(4), repeat=2):
            for kp in product((ONE, QJ), repeat=3):
                for e, e3 in ((0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)):
                    cases.append(("e1=e2, angles differ by multiples of 90", [label(times90(g, n1), e, kp[0]), label(times90(g, n2), e, kp[1]), label(g, e3, kp[2])]))
    # (vii) psi' = -psi: phi1+phi2+2phi3 = 0, e all 0
    for a, b in (((2, 1), (3, 2)), ((4, 3), (12, 5)), ((2, 1), (4, 7))):
        # g3^2 ~ conj(g1 g2): take g1 = a^2, g2 = b^2, g3 = conj(ab)
        g1, g2, g3 = prim(gm(a, a)), prim(gm(b, b)), prim((gm(a, b)[0], -gm(a, b)[1]))
        for n in range(4):
            for kp in ((ONE, ONE, QJ), (QJ, QJ, ONE), (ONE, QJ, QJ), (ONE, ONE, ONE)):
                for es in ((0, 0, 0), (1, 1, 1), (0, 0, 1), (0, 1, 0), (0, 1, 2)):
                    cases.append(("psi' = -psi", [label(g1, es[0], kp[0]), label(g2, es[1], kp[1]), label(times90(g3, n), es[2], kp[2])]))
    stat = {}
    mism = []
    totbad = 0
    for nm, ys in cases:
        if any(split_label(y)[1][0] * split_label(y)[1][1] * (split_label(y)[1][0] ** 2 - split_label(y)[1][1] ** 2) == 0 for y in ys):
            continue
        rays = sorted(addresses(ys))
        ok, r = law_exists(rays, exact=True)
        st = stat.setdefault(nm, [0, 0, 0])
        st[0] += 1
        st[1] += ok
        if ok != pred(ys):
            st[2] += 1
            mism.append(ys)
        if ok and predicted(ys):
            totbad += not forced(rays, groups(ys))
    for nm, st in stat.items():
        print("%-45s sets %4d  with a law %4d  disagreements %d" % (nm, *st))
    print("sets with a law whose six totals are not the closed form:", totbad, "|", round(time.time() - t0), "s")
    for m in mism[:5]:
        print("   ", [show(y) for y in m])
    good = not mism and totbad == 0
print("RESULT: as stated" if good else "RESULT: FAILED")
sys.exit(0 if good else 1)
