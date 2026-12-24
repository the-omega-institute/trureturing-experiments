#!/usr/bin/env python3
"""Section 6.2 of rh-sentence-choice-elimination.md: finite checks around the 'least closed set' graphs of section 9.1 of rh-sentence-zero-axiom-interpretation.md.

Q1  pi(x,y)=(x+y)^2+x is injective on [0,B]^2 and s^2 <= pi < (s+1)^2.
Q2  The five Step formulas of that section and the uniform Step with the H-table of section 6.2 agree for random sets X,
    for an ARBITRARY relation in place of Gr_pw (so the equivalence is logical, not a property of powers).
Q3  Least closed set below a cut = graph of the function computed by recursion, for the five instances.
Q4  Role of the hypotheses of lemma 6.2.  F = a family of subsets playing layer 1 of the inner model.
    (a) if F lacks the least closed set, Gr^F can be strictly larger than Gr;
    (b) if H is not total, the least closed set is not a function graph, and Gr^F = Gr can fail even though F satisfies
        'H^F = H'.
Finite ranges only; nothing here proves the lemmas.
"""
import itertools
import math
import random


def pi(x, y):
    return (x + y) * (x + y) + x


def q1(B=400):
    seen = {}
    for x in range(B + 1):
        for y in range(B + 1):
            v = pi(x, y)
            s = x + y
            assert s * s <= v < (s + 1) * (s + 1)
            assert v not in seen
            seen[v] = (x, y)
    print('Q1 injective on [0,%d]^2 (%d values)' % (B, len(seen)))


def steps(U, V, Z):
    """returns list of (name, step148, step147) as functions of (X, a, G) ; ranges u<=U, v<=V, z<=Z"""
    R = range

    def pw148(X, a, G):
        return all(pi(u + 1, v * a) in X for u in R(U + 1) for v in R(V + 1) if pi(u, v) in X)

    def uni(H, Y):
        def f(X, a, G):
            return all(pi(u + 1, y) in X for u in R(U + 1) for v in R(V + 1) if pi(u, v) in X
                       for y in R(Y + 1) if H(u, v, y, a, G))
        return f

    def fact148(X, a, G):
        return all(pi(u + 1, v * (u + 1)) in X for u in R(U + 1) for v in R(V + 1) if pi(u, v) in X)

    def A148(X, a, G):
        return all(pi(u + 1, (u + 1) * v + z) in X for u in R(U + 1) for v in R(V + 1) for z in R(Z + 1)
                   if pi(u, v) in X and (u + 1, z) in G)

    def isq148(X, a, G):
        return all(((not (v + 1) ** 2 <= u + 1) or pi(u + 1, v + 1) in X) and
                   ((v + 1) ** 2 <= u + 1 or pi(u + 1, v) in X)
                   for u in R(U + 1) for v in R(V + 1) if pi(u, v) in X)

    def bl148(X, a, G):
        return all(((not z <= u + 1) or pi(u + 1, v + 1) in X) and (z <= u + 1 or pi(u + 1, v) in X)
                   for u in R(U + 1) for v in R(V + 1) for z in R(Z + 1) if pi(u, v) in X and (v, z) in G)
    ymax = max((U + 1) * V + Z, V * 4, V + 1)
    return [
        ('pw', pw148, uni(lambda u, v, y, a, G: y == v * a, ymax)),
        ('fact', fact148, uni(lambda u, v, y, a, G: y == v * (u + 1), ymax)),
        ('A', A148, uni(lambda u, v, y, a, G: any((u + 1, z) in G and y == (u + 1) * v + z for z in R(Z + 1)), ymax)),
        ('isq', isq148, uni(lambda u, v, y, a, G: ((v + 1) ** 2 <= u + 1 and y == v + 1) or
                            (not (v + 1) ** 2 <= u + 1 and y == v), ymax)),
        ('bl', bl148, uni(lambda u, v, y, a, G: any((v, z) in G and ((z <= u + 1 and y == v + 1) or
                                                                     (not z <= u + 1 and y == v)) for z in R(Z + 1)), ymax)),
    ]


def q2():
    rng = random.Random(1)
    U, V, Z = 3, 4, 4
    ymax = (U + 1) * V + Z
    universe = [pi(u, v) for u in range(U + 2) for v in range(ymax + 1)]
    for name, s8, s7 in steps(U, V, Z):
        true = n = 0
        for _ in range(4000):
            a = rng.randint(0, 3)
            G = {(k, z) for k in range(U + 3) for z in range(Z + 1) if rng.random() < rng.choice([0.05, 0.2, 0.5])}
            dens = rng.choice([0.02, 0.1, 0.5, 0.9, 0.98])
            X = {x for x in universe if rng.random() < dens}
            if rng.random() < 0.5:                                  # close X partly, to see true instances
                for u in range(U + 1):
                    for y in range(ymax + 1):
                        if rng.random() < 0.9:
                            X.add(pi(u + 1, y))
            r8, r7 = s8(X, a, G), s7(X, a, G)
            assert r8 == r7, (name, X, a, G)
            true += r8
            n += 1
        print('Q2 %-4s: %d random (X,a,G), Step of section 9.1 = uniform Step of section 6.2; true in %d' % (name, n, true))


def q3():
    N = 12

    def pw(a, k):
        return a ** k

    def fact(k):
        return math.factorial(k)

    def A(e, k):
        r = 1
        for u in range(k):
            r = (u + 1) * r + e ** (u + 1)
        return r

    def bl(k):
        return k.bit_length()
    inst = [('pw 3', 1, lambda u, v: [v * 3], lambda k: pw(3, k)), ('pw 0', 1, lambda u, v: [0], lambda k: pw(0, k)),
            ('fact', 1, lambda u, v: [v * (u + 1)], fact), ('A e=2', 1, lambda u, v: [(u + 1) * v + 2 ** (u + 1)],
                                                             lambda k: A(2, k)),
            ('isq', 0, lambda u, v: [v + 1 if (v + 1) ** 2 <= u + 1 else v], math.isqrt),
            ('bl', 0, lambda u, v: [v + 1 if 2 ** v <= u + 1 else v], bl)]
    for name, g0, H, f in inst:
        least = {(0, g0)}
        front = [(0, g0)]
        while front:
            u, v = front.pop()
            if u >= N:
                continue
            for y in H(u, v):
                if (u + 1, y) not in least:
                    least.add((u + 1, y))
                    front.append((u + 1, y))
        assert least == {(k, f(k)) for k in range(N + 1)}, name
    print('Q3 least closed set = function graph for k<=%d: %s' % (N, ', '.join(i[0] for i in inst)))


def q4():
    # (a) small family: only the full set.  Gr^F(k,y) holds for all y, Gr(k,y) only for y=f(k)
    N, Y = 4, 6
    full = {(k, y) for k in range(N + 1) for y in range(Y + 1)}
    closed = lambda X, H: (0, 1) in X and all((u + 1, y) in X for (u, v) in X if u < N for y in H(u, v) if y <= Y)
    H = lambda u, v: [min(v + 1, Y)]
    F = [full]
    grF = {p for p in full if all(p in X for X in F if closed(X, H))}
    least = {(k, min(1 + k, Y)) for k in range(N + 1)}
    print('Q4a family {full set}: Gr^F has %d pairs, Gr has %d' % (len(grF), len(least)))
    # (b) H with two values at one place: the least closed set is not a graph; F = all sets that are graphs of functions
    #     or full contains no closed graph, so Gr^F = full although H^F = H
    H2 = lambda u, v: [v, v + 1] if u == 0 else [v]
    least2 = {(0, 1), (1, 1), (1, 2)} | {(k, y) for k in range(2, N + 1) for y in (1, 2)}
    assert closed(least2, H2)
    graphs = [set(enumerate(g)) for g in itertools.product(range(Y + 1), repeat=N + 1)]
    F2 = [full] + graphs
    grF2 = {p for p in full if all(p in X for X in F2 if closed(X, H2))}
    print('Q4b two-valued H: Gr has %d pairs (not a function), Gr^F for F = function graphs + full set has %d' %
          (len(least2), len(grF2)))


if __name__ == '__main__':
    q1()
    q2()
    q3()
    q4()
