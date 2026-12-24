"""Assemblies and actions of the monoid M_4096: products, truth values and power objects (exact, standard library only).

M_4096 is the monoid of coordinatewise F_4-affine maps x -> a*x + b of F_4^3.  A word H = 64a + b codes the map
T_H(x) = (a (.) x) XOR b, where (.) is the coordinatewise product of F_4 = {0, 1, w, w^2} coded 0, 1, 2, 3 and
x = x_1 + 4 x_2 + 16 x_3.  The product is H2 * H1 = 64 (a2 (.) a1) + ((a2 (.) b1) XOR b2), so T_{H2*H1} = T_H2 o T_H1,
and 1344 = (21, 0) is the identity.  I_0 = {0, ..., 63} are the constant maps; the monoid acts on them on the left.

Part 1.  The monoid: identity, the axis decomposition, and the probe map H -> (T_H(0), T_H(21)), which is a bijection
         from M_4096 onto I_0 x I_0 commuting with the left action.
Part 2.  (M_4096, *) has no element k with (k*x)*y = x for all x, y.
Part 3.  Left ideals.  The principal left ideals M*H fall into 8 classes, one for each set of axes on which the
         multiplier is non-zero, each containing one of the 8 homogeneous projectors 64a, a_i in {0, 1}; ordered by
         inclusion they form the Boolean lattice of subsets of three axes.  Hence there are exactly 20 left ideals:
         the truth values of the topos of left M_4096-sets.  Exactly two of them are fixed by the action (the
         global truth values), and the logic is not Boolean.
Part 4.  Right ideals.  The principal right ideals H*M fall into 125 classes, determined by the image of T_H; each
         class contains exactly one idempotent.  The images are the axis-parallel affine subspaces, so the classes
         form the order dual of P_4^3 and the number of right ideals is c(4) (Part 5).
Part 5.  c(n) = number of down-sets of P_n^3, where P_n is a bottom element below n pairwise incomparable elements.
         A closed formula is compared with a direct recursion for n = 1, 2, 3 (and n = 4 with --full).
Part 6.  Power objects of finite left M-sets are P X = Sub(M x X).  On one axis the closure classes of the
         16-element monoid End_aff(F_4) on End_aff(F_4) x F_4 form P_5 (33 subobjects); on two axes they form P_5^2,
         checked by brute force.  Hence |P(I_0)| = c(5).  On one axis the non-constant m-tuples of F_4 fall into
         (4^m - 4)/12 free orbits of the invertible maps, for m = 2, 3, 4.
Part 7.  The universal property Sub(Y x X) = Hom(Y, P X) is checked exhaustively for the full transformation monoid
         on two points and for End_aff(F_4), on several small sets with an action; for M_4096 itself,
         Hom(I_0, Omega) has exactly the two elements of Sub(I_0).
Part 8.  Assemblies whose trackers are elements of M_4096: an exhaustive check on the two-point stand-in that the
         square of the object "each realizer realizes itself" has no candidate product; the two orbit sequences
         used against a natural numbers object; no T_H is a transposition; the probes 0 and 21 realize 1 + 1.

Run:  python3 -B m4096-assemblies-power-objects-certificate.py [--full]      (about one minute; --full adds about
75 seconds and about 6 GB of memory for the n = 4 recursion)
The last line is `RESULT: as stated` and the exit status is 0 when every check below is reproduced."""
import itertools
import random
import sys
import time
from collections import Counter
from functools import lru_cache
from math import comb, factorial

T0 = time.time()
FULL = "--full" in sys.argv
CHECKS = []


def check(name, got, want):
    ok = got == want
    CHECKS.append(ok)
    print(f"  [{'ok' if ok else 'FAIL'}] {name}: {got}" + ("" if ok else f"   expected {want}"))


# ----------------------------------------------------------------------------------------------------------------
# F_4 and the monoid M_4096
# ----------------------------------------------------------------------------------------------------------------
MUL = [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]]


def digits(x):
    return (x & 3, (x >> 2) & 3, (x >> 4) & 3)


def undigits(d):
    return d[0] | (d[1] << 2) | (d[2] << 4)


MUL6 = [[undigits(tuple(MUL[p][q] for p, q in zip(digits(a), digits(b)))) for b in range(64)] for a in range(64)]
ID = 1344


def star(g, h):
    ag, bg, ah, bh = g >> 6, g & 63, h >> 6, h & 63
    return 64 * MUL6[ag][ah] + (MUL6[ag][bh] ^ bg)


def act(h, x):
    return MUL6[h >> 6][x] ^ (h & 63)


def support(h):
    a = digits(h >> 6)
    return frozenset(i for i in range(3) if a[i])


def part1():
    print("Part 1. The monoid")
    check("1344 is a two-sided identity", all(star(ID, h) == h == star(h, ID) for h in range(4096)), True)
    # one axis: End_aff(F_4) with words (a, b), a, b in F_4
    ok = True
    for a2, b2, a1, b1, x in itertools.product(range(4), repeat=5):
        lhs = MUL[MUL[a2][a1]][x] ^ (MUL[a2][b1] ^ b2)
        rhs = MUL[a2][MUL[a1][x] ^ b1] ^ b2
        ok &= lhs == rhs
    check("one axis: T_{H2*H1} = T_H2 o T_H1 on all 16*16*4 cases", ok, True)
    rng = random.Random(4096)
    ok = True
    for _ in range(200000):
        g, h, x = rng.randrange(4096), rng.randrange(4096), rng.randrange(64)
        ok &= act(star(g, h), x) == act(g, act(h, x))
    check("full words: T_{G*H}(x) = T_G(T_H(x)) on 200000 random triples", ok, True)
    probe = {h: (act(h, 0), act(h, 21)) for h in range(4096)}
    check("probe map H -> (T_H(0), T_H(21)) is a bijection onto I_0 x I_0", len(set(probe.values())), 4096)
    check("inverse of the probe map is (e0, e1) -> 64 (e0 XOR e1) + e0",
          all(64 * (e0 ^ e1) + e0 == h for h, (e0, e1) in probe.items()), True)
    ok = True
    for _ in range(200000):
        g, h = rng.randrange(4096), rng.randrange(4096)
        e0, e1 = probe[h]
        ok &= probe[star(g, h)] == (act(g, e0), act(g, e1))
    check("probe map commutes with the left action (200000 random pairs)", ok, True)


def part2():
    print("Part 2. No combinator k")
    # (k*x)*y = x with x = 1344 and y = 0 would give k*0 = 1344, but k*0 is a constant
    bad = [k for k in range(4096) if star(star(k, ID), 0) == ID]
    check("elements k with (k*1344)*0 = 1344", len(bad), 0)


def downset_count(n_elems, leq):
    up = [0] * n_elems
    down = [0] * n_elems
    for i in range(n_elems):
        for j in range(n_elems):
            if leq(i, j):
                up[i] |= 1 << j
            if leq(j, i):
                down[i] |= 1 << j

    @lru_cache(maxsize=None)
    def count(s):
        if s == 0:
            return 1
        i = (s & -s).bit_length() - 1
        return count(s & ~up[i]) + count(s & ~down[i])

    total = count((1 << n_elems) - 1)
    count.cache_clear()
    return total


def part3():
    print("Part 3. Left ideals and the truth values of left M_4096-sets")
    left = {}
    for h in range(4096):
        s = 0
        for g in range(4096):
            s |= 1 << star(g, h)
        left[h] = s
    classes = {}
    for h, s in left.items():
        classes.setdefault(s, []).append(h)
    check("number of classes of principal left ideals", len(classes), 8)
    check("each class is {H : supp(a_H) = S} for one set S of axes",
          sorted(len({support(h) for h in v}) for v in classes.values()), [1] * 8)
    keys = list(classes)
    sup = [support(classes[s][0]) for s in keys]
    check("M*H contained in M*H' iff supp(a_H) is a subset of supp(a_H')",
          all(((keys[i] & ~keys[j]) == 0) == (sup[i] <= sup[j]) for i in range(8) for j in range(8)), True)
    check("class sizes 64 * 3^|S|", sorted(len(v) for v in classes.values()),
          sorted(64 * 3 ** len(s) for s in sup))
    b8 = [0, 64, 256, 320, 1024, 1088, 1280, 1344]
    check("each class contains exactly one homogeneous projector of B_8 = {0, 64, ..., 1344}",
          sorted(sum(1 for h in v if h in b8) for v in classes.values()), [1] * 8)
    ideals = set()
    for mask in range(256):
        chosen = [i for i in range(8) if mask >> i & 1]
        if all((mask >> j & 1) for i in chosen for j in range(8) if sup[j] <= sup[i]):
            u = 0
            for i in chosen:
                u |= keys[i]
            ideals.add(u)
    check("left ideals = down-closed families of axis sets (Dedekind number of 3)", len(ideals), 20)
    full = (1 << 4096) - 1
    closed = all(all((u >> star(g, h)) & 1 for h in range(4096) if u >> h & 1 for g in (0, 21, 1345, 1408, 2730))
                 for u in ideals)
    check("each of the 20 sets is closed under left multiplication by sample generators", closed, True)
    consts = sum(1 << c for c in range(64))
    check("every non-empty left ideal contains all 64 constants",
          all(u & consts == consts for u in ideals if u), True)

    def act_on_ideal(m, u):
        # m . S = {g : g*m in S}
        v = 0
        for g in range(4096):
            if u >> star(g, m) & 1:
                v |= 1 << g
        return v

    sample = [0, 21, 42, 1344, 1345, 1408, 1282, 104, 2730, 4095]
    check("Omega is closed under the action (sample of 10 elements)",
          all(act_on_ideal(m, u) in ideals for m in sample for u in ideals), True)
    fixed = [u for u in ideals if all(act_on_ideal(m, u) == u for m in sample + [64 * 21 + 5, 64 * 20])]
    check("truth values fixed by the action (global elements of Omega)", sorted(bin(u).count("1") for u in fixed),
          [0, 4096])
    # pseudo-complement of the minimal ideal I_0: largest left ideal disjoint from it
    neg = max((u for u in ideals if u & consts == 0), key=lambda u: bin(u).count("1"))
    check("not I_0 = empty, so I_0 or not I_0 = I_0 is not the top (the topos is not Boolean)",
          (neg, bin(consts | neg).count("1") == 4096), (0, False))
    return full


def part4():
    print("Part 4. Right ideals")
    right = {}
    for h in range(4096):
        s = 0
        for g in range(4096):
            s |= 1 << star(h, g)
        right[h] = s
    classes = {}
    for h, s in right.items():
        classes.setdefault(s, []).append(h)
    check("number of classes of principal right ideals", len(classes), 125)
    check("each class contains exactly one idempotent",
          sorted(Counter(sum(1 for h in v if star(h, h) == h) for v in classes.values()).items()), [(1, 125)])
    image = {h: frozenset(act(h, x) for x in range(64)) for h in range(4096)}
    check("H*M = H'*M iff T_H and T_H' have the same image",
          all(len({image[h] for h in v}) == 1 for v in classes.values()) and len(set(image.values())) == 125, True)
    keys = list(classes)
    imgs = [image[classes[s][0]] for s in keys]
    check("H*M contained in H'*M iff image(T_H) is a subset of image(T_H')",
          all(((keys[i] & ~keys[j]) == 0) == (imgs[i] <= imgs[j]) for i in range(125) for j in range(125)), True)
    # each image is a product of one point or the whole line on every axis; label a line by "L"
    def label(img):
        out = []
        for ax in range(3):
            vals = {digits(x)[ax] for x in img}
            out.append("L" if len(vals) == 4 else vals.pop())
        return tuple(out)

    products = all(len(img) == 4 ** sum(1 for t in label(img) if t == "L") for img in imgs)
    labels = [label(img) for img in imgs]

    def below(s, t):  # coordinatewise: a point lies below the line and below itself
        return all(x == y or y == "L" for x, y in zip(s, t))

    check("images are products of points and lines, 125 distinct labels, inclusion = coordinatewise order",
          products and len(set(labels)) == 125 and all((imgs[i] <= imgs[j]) == below(labels[i], labels[j])
                                                       for i in range(125) for j in range(125)), True)


def c_formula(n):
    """Down-sets of P_n^3.  A non-empty down-set contains the bottom and is a family of partial tuples closed under
    restriction: vertex sets V1, V2, V3, bipartite edge sets E12, E13, E23 among chosen vertices, and any subset of
    the t triples all of whose edges are present.  Summing over the third coordinate first gives
    c(n) = 1 + sum_{a,b} C(n,a) C(n,b) sum_{E in [a]x[b]} (1 + S(E))^n,  S(E) = sum_{A in [a], B in [b]} 2^{e_E(A,B)},
    and sum_E S(E)^k = sum_{alpha: [a] -> 2^[k]} ( sum_{tau in 2^[k]} prod_u (1 + 2^{|alpha(u) & tau|}) )^b."""
    sum_s = {}
    for k in range(n + 1):
        w = [[1 + (1 << bin(s & t).count("1")) for t in range(1 << k)] for s in range(1 << k)]
        for a in range(n + 1):
            acc = [0] * (n + 1)
            for ms in itertools.combinations_with_replacement(range(1 << k), a):
                prod = [1] * (1 << k)
                for s in ms:
                    ws = w[s]
                    prod = [p * ws[t] for t, p in enumerate(prod)]
                g = sum(prod)
                weight = factorial(a)
                for m in Counter(ms).values():
                    weight //= factorial(m)
                for b in range(n + 1):
                    acc[b] += weight * g ** b
            for b in range(n + 1):
                sum_s[(k, a, b)] = acc[b]
    total = 1
    for a in range(n + 1):
        for b in range(n + 1):
            f = sum(comb(n, k) * sum_s[(k, a, b)] for k in range(n + 1))
            total += comb(n, a) * comb(n, b) * f
    return total


def c_recursion(n):
    p = ["d"] + list(range(n))
    elems = list(itertools.product(p, repeat=3))

    def le1(x, y):
        return x == y or x == "d"

    return downset_count(len(elems), lambda i, j: all(le1(x, y) for x, y in zip(elems[i], elems[j])))


def part5():
    print("Part 5. Down-sets of P_n^3")
    for n in (1, 2, 3) + ((4,) if FULL else ()):
        check(f"c({n}) by the closed formula equals the direct recursion", c_formula(n) == c_recursion(n), True)
    # brute force of the identity behind the formula for small bipartite graphs
    ok = True
    for a, b, k in itertools.product(range(4), range(4), range(4)):
        pairs = [(u, v) for u in range(a) for v in range(b)]
        brute = 0
        for mask in range(1 << len(pairs)):
            e = [pairs[i] for i in range(len(pairs)) if mask >> i & 1]
            s = 0
            for am in range(1 << a):
                for bm in range(1 << b):
                    s += 1 << sum(1 for (u, v) in e if am >> u & 1 and bm >> v & 1)
            brute += s ** k
        w = [[1 + (1 << bin(s & t).count("1")) for t in range(1 << k)] for s in range(1 << k)]
        closed = 0
        for alpha in itertools.product(range(1 << k), repeat=a):
            g = 0
            for t in range(1 << k):
                pr = 1
                for s in alpha:
                    pr *= w[s][t]
                g += pr
            closed += g ** b
        ok &= brute == closed
    check("sum_E S(E)^k: brute force equals the closed form for a, b, k <= 3", ok, True)
    c = {n: c_formula(n) for n in (1, 4, 5)}
    check("c(1) (left ideals of M_4096)", c[1], 20)
    check("c(4) (right ideals of M_4096)", c[4], 963191384075698683948)
    check("c(5) (elements of the power object P(I_0) of left M_4096-sets)", c[5],
          679239251011112448750894929895195968870)
    check("2^128 < c(5) < 2^129 (bit length of c(5))", c[5].bit_length(), 129)


# ----------------------------------------------------------------------------------------------------------------
# finite monoids acting on finite sets
# ----------------------------------------------------------------------------------------------------------------
class Monoid:
    def __init__(self, elems, mul, unit):
        self.elems, self.mul, self.unit = elems, mul, unit  # mul[g][h] = g after h


class MSet:
    def __init__(self, monoid, size, act_table, name):
        self.m, self.n, self.a, self.name = monoid, size, act_table, name  # a[g][y]


def product(x, y):
    m = x.m
    tab = [[x.a[g][i // y.n] * y.n + y.a[g][i % y.n] for i in range(x.n * y.n)] for g in m.elems]
    return MSet(m, x.n * y.n, tab, f"{x.name} x {y.name}")


def coproduct(x, y):
    m = x.m
    tab = [[x.a[g][i] if i < x.n else x.n + y.a[g][i - x.n] for i in range(x.n + y.n)] for g in m.elems]
    return MSet(m, x.n + y.n, tab, f"{x.name} + {y.name}")


def subobjects(x):
    clo = []
    for i in range(x.n):
        s = 0
        for g in x.m.elems:
            s |= 1 << x.a[g][i]
        clo.append(s)
    seen = {0}
    stack = [0]
    while stack:
        s = stack.pop()
        for i in range(x.n):
            if not s >> i & 1:
                t = s | clo[i]
                if t not in seen:
                    seen.add(t)
                    stack.append(t)
    return sorted(seen)


def closure_classes(x):
    clo = []
    for i in range(x.n):
        s = 0
        for g in x.m.elems:
            s |= 1 << x.a[g][i]
        clo.append(s)
    return sorted(set(clo), key=lambda s: (bin(s).count("1"), s))


def power_object(x):
    """P X = Sub(M x X), with m . R = {(g, x) : (g m, x) in R}."""
    m = x.m
    reg = MSet(m, len(m.elems), [[m.mul[g][h] for h in m.elems] for g in m.elems], "M")
    mx = product(reg, x)
    subs = subobjects(mx)
    index = {s: i for i, s in enumerate(subs)}
    tab = []
    for g in m.elems:
        row = []
        for s in subs:
            t = 0
            for i in range(mx.n):
                gg, xx = divmod(i, x.n)
                if s >> (m.mul[gg][g] * x.n + xx) & 1:
                    t |= 1 << i
            row.append(index[t])
        tab.append(row)
    return MSet(m, len(subs), tab, f"P({x.name})"), subs


def equivariant_maps(y, z):
    gens = []
    covered = 0
    for i in range(y.n):
        if not covered >> i & 1:
            gens.append(i)
            for g in y.m.elems:
                covered |= 1 << y.a[g][i]
    maps = []
    for images in itertools.product(range(z.n), repeat=len(gens)):
        f = [None] * y.n
        ok = True
        for gi, im in zip(gens, images):
            for g in y.m.elems:
                yy, zz = y.a[g][gi], z.a[g][im]
                if f[yy] is None:
                    f[yy] = zz
                elif f[yy] != zz:
                    ok = False
                    break
            if not ok:
                break
        if ok and all(f[y.a[g][i]] == z.a[g][f[i]] for g in y.m.elems for i in range(y.n)):
            maps.append(tuple(f))
    return maps


def check_power_object(x, ys):
    px, subs = power_object(x)
    where = {s: i for i, s in enumerate(subs)}
    m = x.m
    unit = m.unit
    good = True
    for y in ys:
        yx = product(y, x)
        rels = subobjects(yx)
        homs = set(equivariant_maps(y, px))
        chis = set()
        for r in rels:
            chi = []
            for yy in range(y.n):
                s = 0
                for g in m.elems:
                    for xx in range(x.n):
                        if r >> (y.a[g][yy] * x.n + xx) & 1:
                            s |= 1 << (g * x.n + xx)
                good &= s in where  # chi_R(y) is a sub-M-set of M x X
                chi.append(where.get(s, -1))
            chi = tuple(chi)
            back = 0
            for yy in range(y.n):
                for xx in range(x.n):
                    if subs[chi[yy]] >> (unit * x.n + xx) & 1:
                        back |= 1 << (yy * x.n + xx)
            good &= back == r and chi in homs
            chis.add(chi)
        good &= len(chis) == len(rels) == len(homs)
    return good, px.n


def part6():
    print("Part 6. Closure classes behind the power objects of left M_4096-sets")
    n1 = Monoid(list(range(16)), [[4 * MUL[g >> 2][h >> 2] + (MUL[g >> 2][h & 3] ^ (g & 3)) for h in range(16)]
                                  for g in range(16)], 4)
    reg = MSet(n1, 16, [[n1.mul[g][h] for h in range(16)] for g in range(16)], "N")
    f4 = MSet(n1, 4, [[MUL[g >> 2][x] ^ (g & 3) for x in range(4)] for g in range(16)], "F4")
    one_axis = product(reg, f4)
    cls = closure_classes(one_axis)
    sizes = sorted(bin(s).count("1") for s in cls)
    bottom = cls[0]
    check("one axis: closure classes of N x F_4 (sizes of generated subsets)", sizes, [4, 16, 16, 16, 16, 16])
    check("one axis: they form P_5 (a bottom below five incomparable classes)",
          all(bottom & s == bottom for s in cls) and all((s & ~t) != 0 for s in cls[1:] for t in cls[1:] if s != t),
          True)
    check("one axis: |Sub(N x F_4)| = 33", len(subobjects(one_axis)), 33)
    # one axis, m-tuples of F_4: orbits of the 12 invertible maps on the non-constant tuples
    for m in (2, 3, 4):
        tuples = list(itertools.product(range(4), repeat=m))
        nonconst = [t for t in tuples if len(set(t)) > 1]
        orbits = {frozenset(tuple(MUL[g >> 2][x] ^ (g & 3) for x in t) for g in range(4, 16)) for t in nonconst}
        check(f"one axis, m = {m}: free orbits of size 12 on non-constant tuples, (4^m - 4)/12 of them",
              (sorted(Counter(len(o) for o in orbits).items()), len(orbits)), ([(12, (4 ** m - 4) // 12)],
                                                                             (4 ** m - 4) // 12))
    # two axes, brute force on the 256-element monoid N^2 acting on N^2 x F_4^2
    m2 = [(g1, g2) for g1 in range(16) for g2 in range(16)]
    elems = [(h1, h2, x1, x2) for h1 in range(16) for h2 in range(16) for x1 in range(4) for x2 in range(4)]
    pos = {e: i for i, e in enumerate(elems)}

    def act2(g, e):
        (g1, g2), (h1, h2, x1, x2) = g, e
        return (n1.mul[g1][h1], n1.mul[g2][h2], MUL[g1 >> 2][x1] ^ (g1 & 3), MUL[g2 >> 2][x2] ^ (g2 & 3))

    clo = []
    for e in elems:
        s = 0
        for g in m2:
            s |= 1 << pos[act2(g, e)]
        clo.append(s)
    keys = sorted(set(clo))
    check("two axes: number of closure classes of N^2 x F_4^2", len(keys), 36)
    k2 = downset_count(len(keys), lambda i, j: (keys[i] & ~keys[j]) == 0)
    check("two axes: number of subobjects equals the down-sets of P_5^2",
          k2, 1 + sum(comb(5, a) * comb(5, b) * 2 ** (a * b) for a in range(6) for b in range(6)))
    return n1, reg, f4


def part7(n1, reg_n, f4):
    print("Part 7. Universal property of P X = Sub(M x X)")
    # the full transformation monoid on two points: 0 = id, 1 = swap, 2 = const 0, 3 = const 1
    maps = [(0, 1), (1, 0), (0, 0), (1, 1)]
    t2mul = [[maps.index(tuple(maps[g][maps[h][x]] for x in range(2))) for h in range(4)] for g in range(4)]
    t2 = Monoid(list(range(4)), t2mul, 0)
    one = MSet(t2, 1, [[0] for _ in range(4)], "1")
    pts = MSet(t2, 2, [list(maps[g]) for g in range(4)], "F2")
    reg = MSet(t2, 4, [[t2mul[g][h] for h in range(4)] for g in range(4)], "T2")
    small = [one, pts, coproduct(one, one), product(pts, pts), reg, coproduct(pts, one)]
    ok = True
    sizes = []
    for x in small[:4]:
        good, size = check_power_object(x, small)
        ok &= good
        sizes.append(size)
    check("T_2: Sub(Y x X) and Hom(Y, P X) correspond, X among 4 sets, Y among 6", ok, True)
    print(f"        (|P X| for X = 1, F_2, 1+1, F_2 x F_2: {sizes})")
    check("T_2: |Omega| = |P 1| = 3 (left ideals: empty, the two constants, all)", sizes[0], 3)
    one_n = MSet(n1, 1, [[0] for _ in range(16)], "1")
    ys = [one_n, f4, coproduct(one_n, one_n), product(f4, f4), reg_n]
    ok = True
    sizes = []
    for x in (one_n, f4, coproduct(one_n, one_n)):
        good, size = check_power_object(x, ys)
        ok &= good
        sizes.append(size)
    check("End_aff(F_4): Sub(Y x X) and Hom(Y, P X) correspond, X among 3 sets, Y among 5", ok, True)
    check("End_aff(F_4): |Omega| = |P 1| = 3 and |P F_4| = 33", (sizes[0], sizes[1]), (3, 33))
    # M_4096 itself: Hom(I_0, Omega) versus Sub(I_0)
    sub_i0 = set()
    for c in range(64):
        s = 0
        for h in range(4096):
            s |= 1 << act(h, c)
        sub_i0.add(s)
    check("M_4096: the subobjects of I_0 are the empty set and I_0", len(sub_i0 | {0}), 2)
    # an equivariant map I_0 -> Omega is fixed by its value at 0, which must satisfy chi(0) = 0 . chi(0)
    # (0 is the constant map with value 0, so 0 * 0 = 0); 0 acts on Omega by S -> M if 0 in S else empty
    ideals = []
    for mask in range(1 << 8):
        fam = [frozenset(s) for r in range(4) for s in itertools.combinations(range(3), r)]
        chosen = {fam[i] for i in range(8) if mask >> i & 1}
        if all(t in chosen for s in chosen for t in fam if t <= s):
            ideals.append(frozenset(chosen))
    check("M_4096: down-closed families of axis sets", len(ideals), 20)

    def act_family(h, fam):
        sh = support(h)
        return frozenset(t for t in [frozenset(s) for r in range(4) for s in itertools.combinations(range(3), r)]
                         if (t & sh) in fam)

    homs = 0
    for v in ideals:
        f = {}
        ok = True
        for h in range(4096):
            y, val = act(h, 0), act_family(h, v)
            if f.setdefault(y, val) != val:
                ok = False
                break
        if ok:
            homs += 1
    check("M_4096: equivariant maps I_0 -> Omega", homs, 2)


def part8():
    print("Part 8. Assemblies with trackers in a finite monoid")
    maps = [(0, 1), (1, 0), (0, 0), (1, 1)]
    nonempty = [{0}, {1}, {0, 1}]
    found = 0
    for g in itertools.product(nonempty, repeat=4):
        for p, q in itertools.product(maps, repeat=2):
            if all({p[r] for r in g[2 * z1 + z2]} <= {z1} and {q[r] for r in g[2 * z1 + z2]} <= {z2}
                   for z1 in range(2) for z2 in range(2)):
                found += 1
    check("two-point stand-in: candidate products of R with itself (realizer sets and projection trackers)",
          found, 0)
    seq1 = [digits(x)[0] for x in itertools.accumulate(range(6), lambda x, _: act(1345, x), initial=0)][:6]
    seq2 = [digits(x)[0] for x in itertools.accumulate(range(6), lambda x, _: act(1408, x), initial=1)][:6]
    check("axis 1 of T_1345^k(0), k = 0..5 (translation)", seq1, [0, 1, 0, 1, 0, 1])
    check("axis 1 of T_1408^k(1), k = 0..5 (multiplication by w)", seq2, [1, 2, 3, 1, 2, 3])
    check("the six pairs are distinct, more than the 4 values of one axis", len(set(zip(seq1, seq2))), 6)
    moved = Counter()
    for h in range(4096):
        perm = [act(h, x) for x in range(64)]
        if len(set(perm)) == 64:
            moved[sum(1 for x in range(64) if perm[x] != x)] += 1
    check("no T_H moves exactly two points (no transposition is a tracker)", moved[2], 0)
    check("one tracker sends the probes (0, 21) to any pair: 1 + 1 exists",
          all(act(64 * (e0 ^ e1) + e0, 0) == e0 and act(64 * (e0 ^ e1) + e0, 21) == e1
              for e0 in range(64) for e1 in range(64)), True)


part1()
part2()
part3()
part4()
part5()
n1, reg_n, f4 = part6()
part7(n1, reg_n, f4)
part8()
print(f"{sum(CHECKS)} of {len(CHECKS)} checks passed in {time.time() - T0:.0f} s")
print("RESULT: as stated" if all(CHECKS) else "RESULT: MISMATCH")
sys.exit(0 if all(CHECKS) else 1)
