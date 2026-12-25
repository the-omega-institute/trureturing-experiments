#!/usr/bin/env python3
"""Search for toy hierarchies (cond_check2.py) in which admissible hulls really move sets, and test Theorem 4.2 there.

Filter: some layer has a 'gap' in its birth stages (a stage without births followed by a later birth).  In such
hierarchies a hull can omit elements of its own members, so the collapse is not the identity on sets.
"""
import collections
import random
import sys
import time
import cond_check2 as c


def gaps(h):
    r = False
    for L in (1, 2, c.W1):
        b = {h.birth[o] for o in range(h.M, len(h.lev)) if h.lev[o] == L and h.birth[o] is not None}
        if b and b != set(range(max(b) + 1)):
            r = True
    return r


def main():
    tmax, seed = float(sys.argv[1]), int(sys.argv[2])
    rng = random.Random(seed)
    t0 = time.time()
    st = collections.Counter()
    ctl = {'no_h4': [0, 0], 'no_F3': [0, 0]}
    ex = None
    failex = None
    while time.time() - t0 < tmax:
        m = rng.choice([2, 3, 4])
        M = 8
        g = c.rand_gamma(rng)
        h = c.Hier(m, M, g, 60)
        st['lists Gamma tried'] += 1
        if not h.ok or not gaps(h):
            continue
        st['with a gap'] += 1
        for z in range(1, M):
            for rep in range(2):
                seeds = {z}
                if rep:
                    seeds.add(rng.randrange(M, len(h.lev)))
                H = c.close(h, seeds, rng)
                f, idx, pi = c.check(h, H)
                st['hulls tested'] += 1
                st['failures'] += bool(f)
                mv = [o for o in H if o >= M and pi[o] != o]
                if f and failex is None:
                    failex = (m, M, [p.f for p in g], sorted(H), f[:3])
                if mv:
                    st['hulls with moved sets'] += 1
                    if ex is None or len(mv) > ex[-1]:
                        ex = (m, M, [p.f for p in g], 'index set of H', idx, 'moved sets', len(mv))
                if idx != list(range(len(idx))):
                    st['hulls with non-initial index set'] += 1
                if any(h.birth[o] is not None and pi[h.birth[o]] != h.birth[o] for o in H if o >= M):
                    st['hulls with moved births'] += 1
                for name, kw in (('no_h4', dict(use_h4=False)), ('no_F3', dict(use_f3=False))):
                    H2 = c.close(h, seeds, rng, **kw)
                    f2, _, _ = c.check(h, H2)
                    ctl[name][0] += 1
                    ctl[name][1] += bool(f2)
    print('seed', seed, dict(st))
    print('  controls [cases, conclusion fails]:', ctl)
    print('  example with most moved sets:', ex)
    if failex:
        print('  FAILURE EXAMPLE:', failex)


if __name__ == '__main__':
    main()
