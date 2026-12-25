#!/usr/bin/env python3
"""Theorem 4.2 of rh-sentence-choice-elimination.md on designed finite toy hierarchies whose births pause and resume.

Uses the hierarchy, closure and test code of cond_check2.py.  The random lists of definitions tried there never gave a
hull with a non-identity collapse on sets.  Here every list Gamma contains
  GROW : {x : x is the least number in no layer-1 set so far, and CLOCK is off}   (new layer-1 sets, one at a time)
  ALL  : {x of layer lambda >= 1 : x has been born}                                (sets that grow with the stage)
  EMPTY
where CLOCK looks only at the last index (did it bear an object of a given layer?).  So births stop and restart, an
admissible hull may skip stages, and sets lose elements under the collapse.  Extra random formulas are added.

The controls build H without one closure condition:
  no_h4 : distinct sets of H need not differ at an element of H (this is what F1 gives in step 2 of the proof)
  no_F3 : birth index and least-definition parameters need not be in H
"""
import collections
import random
import sys
import time
import cond_check2 as c

L0, L1, L2, W0, W1 = 0, 1, 2, c.W0, c.W1


def ex(v, f):
    return ('ex', v, f)


def AND(*fs):
    r = fs[-1]
    for f in reversed(fs[:-1]):
        r = ('and', f, r)
    return r


def NOT(f):
    return ('not', f)


def grow(clock_layer, polarity, second=False):
    uncovered = lambda v: NOT(ex('z', AND(('lev', 'z', L1), ('in', v, 'z'))))
    least = AND(NOT(ex('z', AND(('lev', 'z', L1), ('in', 'x', 'z')))),
                NOT(ex('y', AND(('lev', 'y', L0), ('prec', 'y', 'x'), uncovered('y')))))
    last_bore = ex('y', AND(NOT(ex('z', ('tri', 'y', 'z'))), ex('z', AND(('born', 'z', 'y'), ('lev', 'z', clock_layer)))))
    clock = last_bore if polarity else NOT(last_bore)
    return AND(('lev', 'x', L0), least, clock)


def gamma(rng):
    g = [c.Phi(('not', ('T',)), False), c.Phi(NOT(('lev', 'x', L0)), False),
         c.Phi(grow(rng.choice([L1, L2, L2, W1]), rng.random() < 0.3), False)]
    extra = [
        ex('y', AND(('in', 'x', 'y'), ('lev', 'y', rng.choice([1, 2, W1])))),
        ex('y', AND(('born', 'x', 'y'), NOT(ex('z', ('tri', 'y', 'z'))))),
        ex('y', AND(('born', 'x', 'y'), ex('z', ('tri', 'y', 'z')))),
        AND(NOT(('lev', 'x', L0)), NOT(ex('y', AND(('prec', 'x', 'y'), ('lev', 'y', rng.choice([1, 2, W0])))))),
        c.rand_q(rng),
        c.rand_q(rng),
    ]
    for f in extra:
        if rng.random() < 0.3:
            g.append(c.Phi(f, False))
    if rng.random() < 0.15:
        g.append(c.Phi(('eq', 'x', 'p'), True))
    order = list(range(len(g)))
    rng.shuffle(order)
    return [g[i] for i in order]


class Least:
    """witness rule of F1: always the least witness"""
    @staticmethod
    def choice(seq):
        return seq[0]


def main():
    tmax, seed = float(sys.argv[1]), int(sys.argv[2])
    rng = random.Random(seed)
    t0 = time.time()
    st = collections.Counter()
    ctl = {'no_h4': [0, 0], 'no_F3': [0, 0]}
    ex_moved = failex = exh4 = None
    maxmoved = 0
    while time.time() - t0 < tmax:
        m, M = rng.choice([3, 4, 5]), rng.choice([10, 12, 14])
        g = gamma(rng)
        h = c.Hier(m, M, g, 110)
        st['hierarchies tried'] += 1
        if not h.ok:
            st['too large'] += 1
            continue
        st['hierarchies used'] += 1
        for _ in range(6):
            seeds = {rng.randrange(M)}
            if rng.random() < 0.3:
                seeds.add(rng.randrange(M, len(h.lev)))
            if rng.random() < 0.4:
                seeds.add(rng.randrange(M))
            pick = Least if rng.random() < 0.7 else rng
            H = c.close(h, seeds, pick)
            f, idx, pi = c.check(h, H)
            st['hulls'] += 1
            st['failures'] += bool(f)
            if f and failex is None:
                failex = (m, M, [p.f for p in g], sorted(H), f[:3])
            mv = [o for o in H if o >= M and not f and h.lev[o] in (1, 2, W1) and pi[o] != o]
            st['hulls whose sets move'] += bool(mv)
            st['hulls skipping a stage'] += idx != list(range(len(idx)))
            lost = [o for o in mv if any(e not in H for e in h.el[o])]
            st['hulls with a set that loses elements'] += bool(lost)
            if len(mv) > maxmoved:
                maxmoved = len(mv)
                ex_moved = dict(m=m, M=M, index_set_of_H=idx, moved_sets=len(mv), sets_losing_elements=len(lost),
                                objects_in_H=len(H) - len(idx), objects_total=len(h.lev) - M)
            for name, kw in (('no_h4', dict(use_h4=False)), ('no_F3', dict(use_f3=False))):
                H2 = c.close(h, seeds, pick, **kw)
                f2, _, _ = c.check(h, H2)
                ctl[name][0] += 1
                ctl[name][1] += bool(f2)
                if f2 and name == 'no_h4' and exh4 is None:
                    exh4 = dict(m=m, M=M, index_set_of_H=[o for o in sorted(H2) if o < M], failure=f2[:2])
    print('seed', seed, dict(st))
    print('  controls [hulls, conclusion fails]:', ctl)
    print('  largest example:', ex_moved)
    print('  example where dropping h4 breaks the conclusion:', exh4)
    if failex:
        print('  FAILURE EXAMPLE:', failex)


if __name__ == '__main__':
    main()
