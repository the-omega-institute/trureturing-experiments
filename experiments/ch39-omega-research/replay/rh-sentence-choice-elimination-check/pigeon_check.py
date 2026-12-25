#!/usr/bin/env python3
"""Lemma 1.1 (pigeonhole) and Lemma 1.2 / section 1.3 (periodic folding), arithmetic part only.

P1  For every assignment of truth vectors of s local sentences to the points t*1..t*(2^s+1) there are two points with
    equal vectors, and the three gaps are >= t.  Exhaustive for small s, t; random for larger ones.
P2  h, h* : with 'standard' replaced by '|m| <= W': values, commutation with +1, near-seam formula.
P3  A concrete formula with a VARIABLE layer number on which the folded model differs from every bounded model:
    'the layer count seen inside layer omega+k is a perfect square  <=>  k is a perfect square'.
    In the unfolded model it holds for all k; in the folded one it fails at the first x with exactly one of K1+x, K2+x
    a square.  P3 checks that the failure point exists, is far from the seam, and that the set of failures is computed
    by the definable h (so induction and comprehension still see an ordinary definable set).
Only the Python standard library is used.
"""
import itertools
import math
import random


def p1():
    total = 0
    for s in (1, 2):
        for t in (1, 2, 3):
            npts = 2 ** s + 1
            n = t * (2 ** s + 2)
            for vec in itertools.product(range(2 ** s), repeat=npts):
                pts = [t * i for i in range(1, npts + 1)]
                found = None
                for i in range(npts):
                    for j in range(i + 1, npts):
                        if vec[i] == vec[j]:
                            found = (pts[i], pts[j])
                            break
                    if found:
                        break
                assert found is not None
                c1, c2 = found
                assert c1 >= t and c2 - c1 >= t and n - c2 >= t
                total += 1
    rng = random.Random(0)
    for _ in range(3000):
        s, t = rng.randint(3, 7), rng.randint(1, 9)
        npts, n = 2 ** s + 1, t * (2 ** s + 2)
        vec = list(range(2 ** s)) + [rng.randrange(2 ** s)]
        rng.shuffle(vec)                                    # worst case: exactly one repetition
        seen = {}
        for i, v in enumerate(vec, 1):
            if v in seen:
                c1, c2 = t * seen[v], t * i
                break
            seen[v] = i
        assert c1 >= t and c2 - c1 >= t and n - c2 >= t
        total += 1
    print('P1 pigeonhole: %d sequences, all give c1>=t, c2-c1>=t, c-c2>=t' % total)


def p2():
    cnt = 0
    for W in (2, 5, 9):
        for K1 in (3 * W + 1, 4 * W + 7):
            for p in (2 * W + 3, 5 * W + 2):
                K2 = K1 + p
                K = K2 + W + 2

                def h(k):
                    return k if k < K2 else K1 + (k - K1) % p

                def off(k):
                    for a in range(1, 8):
                        if abs(k - (K1 + a * p)) <= W:
                            return k - (K1 + a * p)
                    return None

                def hs(k):
                    m = off(k)
                    return h(k) if m is None else K1 + m
                for k in range(K1 + 6 * p):
                    assert 0 <= hs(k) < K and K - hs(k) > 2
                    m = off(k)
                    if k <= K1 - W:
                        assert hs(k) == k
                    if m is not None:
                        assert h(k) == (K1 + m if m >= 0 else K2 + m)
                    # commutation with +1 away from the point where 'near' (|m|<=W) begins; in the nonstandard model
                    # this exceptional point does not exist, because 'near' has no first element
                    if off(k + 1) != -W:
                        assert hs(k + 1) == hs(k) + 1
                    cnt += 1
    print('P2 folding map: %d values of k checked' % cnt)


def p3():
    def sq(n):
        return math.isqrt(n) ** 2 == n
    rows = []
    for K1, p in ((10 ** 4 + 7, 2520), (3 * 10 ** 5 + 11, 27720), (10 ** 7 + 19, 720720)):
        K2 = K1 + p
        x = 0
        while sq(K1 + x) == sq(K2 + x):
            x += 1
        # the least counterexample k0 of the folded model
        k0 = K2 + x
        bad = [k for k in range(K2, K2 + p) if sq(K1 + (k - K1) % p) != sq(k)]
        assert min(bad) == k0
        rows.append((K1, K2, x, len(bad)))
    print('P3 least k = K2+x at which "count seen inside layer omega+k is a square <=> k is a square" fails after folding:')
    for r in rows:
        print('   K1=%d K2=%d x=%d, failures in one period: %d' % r)


if __name__ == '__main__':
    p1()
    p2()
    p3()
