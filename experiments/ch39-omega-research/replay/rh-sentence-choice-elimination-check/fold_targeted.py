#!/usr/bin/env python3
"""Targeted cases for the translation lemma 1.3 (finite analogue, see fold_check.py).

T1  exists v (layer(v)=c0 and chi(v)), chi with one more tower quantifier, c0 at the seams: exercises the FAR case,
    where the undefinable h* is replaced by the definable h.
T2  exists v (f0 in v and v in f1 and ...), layer(f1)=layer(f0)+2: exercises the NEAR case with radius 2R.
T3  'layer c0 has r distinct elements', r=2..5, special blocks of sizes 3/4 or 4/5: shows that hypothesis (3) of
    lemma 1.1 (same local sentences at K1 and K2) is what the far case needs.
T4  sets defined by a formula with a free layer number: {k : layer k of A' has property P} is {k : P at h(k)}.
"""
import random
import sys
import time
import fold_check as fc

out = []


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    out.append(s)


def elems_of(A):
    return [(k, a) for k in range(A.B + 1) for a in range(A.layer_size(k))]


def compare(f, A, core, tow, fv, el, nf=2):
    b = fc.eval_translation(A, f, fv, core, tow, nf)
    a = fc.fast_brute(f, A, core, tow, el)
    return a, b


def t1(seed, tmax, same_local=True):
    rng = random.Random(seed)
    t0 = time.time()
    n = bad = tr = sk = 0
    i = 0
    while time.time() - t0 < tmax:
        if i % 20 == 0:
            A = fc.Tower(rng, same_local=same_local)
            el = elems_of(A)
        i += 1
        body = fc.rand_formula(rng, 1, 0, ['v'], [], 3, [0])
        f = ('ext', 'v', ('and', ('lv', 'v', 'c0'), body))
        s = rng.choice([A.K2, A.K2 + A.p])
        core = {'c0': s + rng.choice([-3, -2, -1, -1, -2, 0, 1, -A.W, -A.W - 1])}
        try:
            a, b = compare(f, A, core, {}, [], el)
        except fc.TooBig:
            sk += 1
            continue
        n += 1
        tr += a
        bad += a != b
    return n, tr, bad, sk


def t2(seed, tmax, nf):
    rng = random.Random(seed)
    t0 = time.time()
    n = bad = tr = sk = 0
    i = 0
    while time.time() - t0 < tmax:
        if i % 20 == 0:
            A = fc.Tower(rng)
            el = elems_of(A)
        i += 1
        k0 = max(0, min(A.B - 2, rng.choice([0, 3, 9, A.K1, A.K2 - 1, A.K2 - 2, A.K2 - A.W - 1, A.K2 - A.W - 2,
                                             A.K2 + A.p - 1, 40]) + rng.randint(-1, 1)))
        tow = {'f0': (k0, rng.randrange(A.layer_size(k0))), 'f1': (k0 + 2, rng.randrange(A.layer_size(k0 + 2)))}
        lit = [('in', 'f0', 'v'), ('in', 'v', 'f1')]
        lit = [x if rng.random() < 0.6 else ('not', x) for x in lit]
        extra = fc.rand_formula(rng, 0, 0, ['f0', 'f1', 'v'], [], 1, [0])
        f = ('ext', 'v', ('and', lit[0], ('and', lit[1], extra)))
        try:
            a, b = compare(f, A, {}, tow, ['f0', 'f1'], el, nf)
        except fc.TooBig:
            sk += 1
            continue
        n += 1
        tr += a
        bad += a != b
    return n, tr, bad, sk


def many(r):
    vs = ['v%d' % i for i in range(1, r + 1)]
    f = fc.T
    for i in reversed(range(r)):
        ne = fc.T
        for j in range(i):
            ne = fc.conj(ne, ('not', ('eq', vs[j], vs[i])))
        f = ('ext', vs[i], fc.conj(('lv', vs[i], 'c0'), fc.conj(ne, f)))
    return f


def t3():
    rng = random.Random(5)
    for small, big in ((3, 4), (4, 5)):
        for r in (2, 3, 4, 5):
            A = fc.Tower(rng, small=small, big=big)
            el = elems_of(A)
            f = many(r)
            res = []
            for m in (-2, -1, 0):
                core = {'c0': A.K2 + m}
                try:
                    a, b = compare(f, A, core, {}, [], el)
                    res.append('m=%d: true value %s, translation %s' % (m, a, b))
                except fc.TooBig:
                    res.append('m=%d: skipped' % m)
            log('T3 blocks %d/%d, "at least %d elements in layer K2+m":' % (small, big, r), '; '.join(res))


def t4(seed, tmax):
    """{c0 : A' |= f(c0)} compared with {c0 : f holds locally at h(c0)}; whole range of c0"""
    rng = random.Random(seed)
    t0 = time.time()
    n = bad = 0
    while time.time() - t0 < tmax:
        A = fc.Tower(rng)
        el = elems_of(A)
        body = fc.rand_formula(rng, 1, 0, ['v'], [], 2, [0])
        f = ('ext', 'v', ('and', ('lv', 'v', 'c0'), body))
        try:
            for c in range(0, A.B - 1):
                a, b = compare(f, A, {'c0': c}, {}, [], el)
                n += 1
                bad += a != b
        except fc.TooBig:
            pass
    return n, bad


if __name__ == '__main__':
    tmax = float(sys.argv[1])
    n, tr, bad, sk = t1(21, tmax)
    log('T1 far case at the seams: %d cases, %d true, %d mismatches, %d skipped' % (n, tr, bad, sk))
    n, tr, bad, sk = t1(22, tmax / 2, same_local=False)
    log('T1 control, windows with different local sentences: %d cases, %d mismatches (expected > 0)' % (n, bad))
    n, tr, bad, sk = t2(23, tmax / 2, 2)
    log('T2 near case, radius 2R: %d cases, %d true, %d mismatches' % (n, tr, bad))
    n, tr, bad, sk = t2(23, tmax / 2, 1)
    log('T2 control, radius R only: %d cases, %d mismatches (expected > 0)' % (n, bad))
    t3()
    n, bad = t4(24, tmax / 2)
    log('T4 sets {k : layer k has property P}: %d values, %d mismatches' % (n, bad))
