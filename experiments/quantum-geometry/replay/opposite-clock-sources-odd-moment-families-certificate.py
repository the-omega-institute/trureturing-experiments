#!/usr/bin/env python3
"""Opposite clocks with zero drift or vanishing odd moments: box certificates.

Run from the repository root:

    python3 experiments/quantum-geometry/replay/opposite-clock-sources-odd-moment-families-certificate.py

Claims (see ../opposite-clock-sources-odd-moment-families.md):

  (B) every v in R^19 with p1 = 0, p2 = 1, p3 = 0, p4 = 1/5, p6 = 2/35
      satisfies p8 > 3/175;
  (C) every v in R^21 with (p1, ..., p7) = (0, 1, 0, 1/5, 0, 2/35, 0)
      satisfies p8 > 3/175.

Here p_m = sum_j v_j^m.  The note derives, by first- and second-order
optimality conditions, a finite list of multiplicity types that contains a
global minimiser of p8.  For every type this program builds a dyadic
bisection tree of a box containing all candidate points: a floating-point
search proposes the tree, and every leaf is then checked in exact integer
arithmetic.  A leaf is accepted only if, on the whole closed box,
  * some constraint sum_i k_i y_i^m = c_m cannot hold (exact range), or
  * a linear side condition cannot hold, or
  * an ordering y_i <= y_j used to remove symmetric copies fails, or
  * the exact lower bound of sum_i k_i y_i^8 exceeds the threshold, or
  * a combination of the constraints, with dyadic coefficients taken from
    the inverse Jacobian at the box centre, cannot vanish (Taylor bound of
    each univariate piece, exact integers).
The floating-point search never decides anything by itself.

Options:
  --part {all,zero-drift,odd}   which claim to check (default all)
  --n-zero-drift N              number of coordinates for (B) (default 19)
  --n-odd N                     number of coordinates for (C) (default 21)
  --threshold P/Q               threshold for p8 (default 3/175)
  --only K1,K2,...              check only the listed multiplicity types, as
                                printed by a failing run (repeatable); the
                                full claim is then not checked
Raising N to 20 for (B) or 22 for (C), or raising the threshold above the
true minimum, must end with RESULT: FAILED.  For example
  --part zero-drift --n-zero-drift 20
  --part zero-drift --threshold 1716/100000
  --part odd --threshold 1716/100000 --only 1,1,8,1,8,1,1
  --part odd --n-odd 22 --only 1,1,1,1,9,9

Requires numpy.  Typical time: (B) under a minute, (C) a few minutes.
"""
import argparse
import sys
import time
from fractions import Fraction
from itertools import product
from math import comb, frexp, gcd

import numpy as np

FLOAT_MARGIN = 1e-11
PC_MARGIN = 1e-9
PC_WIDTH = 1.0 / 8
MAX_DEPTH = 500
BOX_CAP = 2_000_000

ZERO_DRIFT = {1: Fraction(0), 2: Fraction(1), 3: Fraction(0), 4: Fraction(1, 5),
              6: Fraction(2, 35)}
ODD = {1: Fraction(0), 2: Fraction(1), 3: Fraction(0), 4: Fraction(1, 5),
       5: Fraction(0), 6: Fraction(2, 35), 7: Fraction(0)}


# ---------------------------------------------------------------- type lists

def partitions(n, r):
    """Partitions of n into exactly r positive parts, nondecreasing."""
    out = []

    def rec(prefix, start, rem, left):
        if left == 0:
            if rem == 0:
                out.append(list(prefix))
            return
        x = start
        while x * left <= rem:
            rec(prefix + [x], x, rem - x, left - 1)
            x += 1
    rec([], 1, n, r)
    return out


def class_orders(k):
    """y_i <= y_{i+1} inside each run of equal multiplicities."""
    return [(i, i + 1) for i in range(len(k) - 1) if k[i] == k[i + 1]]


def root_box(k):
    """v -> -v preserves both problems: put a coordinate whose multiplicity
    occurs once into [0, 1]."""
    lo = [-1] * len(k)
    hi = [1] * len(k)
    for i, x in enumerate(k):
        if k.count(x) == 1:
            lo[i] = 0
            break
    return lo, hi


def zero_drift_jobs(n):
    jobs = []
    for r in range(1, 6):
        for k in partitions(n, r):
            lo, hi = root_box(k)
            jobs.append(dict(k=k, lo=lo, hi=hi, order=class_orders(k), lins=[],
                             label='r=%d' % r))
    six = [[1, 1, 1, 1, 1, n - 5]]
    six += [[1, 1, 1, 1, a, n - 4 - a] for a in range(2, (n - 4) // 2 + 1)]

    def is_t(a):        # y_a = t, t = -(y_1 + ... + y_6):  y_a + sum y = 0
        v = [1] * 6
        v[a] += 1
        return v

    def is_minus_t(a):  # y_a = -t:  sum_{i != a} y_i = 0
        v = [1] * 6
        v[a] -= 1
        return v
    for k in six:
        multi = [i for i in range(6) if k[i] >= 2]
        if len(multi) == 1:
            cases = [[is_t(multi[0])], [is_minus_t(multi[0])]]
        else:
            a, b = multi
            cases = [[is_t(a), is_minus_t(b)], [is_minus_t(a), is_t(b)]]
            if k[a] == k[b]:
                cases = cases[:1]
        lo, hi = root_box(k)
        for lins in cases:
            jobs.append(dict(k=k, lo=lo, hi=hi, order=class_orders(k), lins=lins,
                             label='r=6 side'))
    return jobs


def odd_jobs(n):
    jobs = []
    pats = set()
    for a in product(range(1, n), repeat=4):
        if sum(a) == n - 3:
            p = (a[0], 1, a[1], 1, a[2], 1, a[3])
            pats.add(min(p, p[::-1]))
    for p in sorted(pats):
        lo = [-1] * 7
        hi = [1] * 7
        if p == p[::-1]:
            lo[3] = 0
        jobs.append(dict(k=list(p), lo=lo, hi=hi, order=[(i, i + 1) for i in range(6)],
                         lins=[], label='r=7 sorted'))
    for r in range(1, 7):
        for k in partitions(n, r):
            lo, hi = root_box(k)
            jobs.append(dict(k=k, lo=lo, hi=hi, order=class_orders(k), lins=[],
                             label='r=%d' % r))
    return jobs


# ------------------------------------------------------ floating-point search

def pow_range(lo, hi, m):
    a = lo ** m
    b = hi ** m
    if m % 2 == 1:
        return a, b
    mn = np.minimum(a, b)
    mx = np.maximum(a, b)
    return np.where((lo < 0) & (hi > 0), 0.0, mn), mx


def round30(A):
    mant, ex = np.frexp(A)
    return np.ldexp(np.round(mant * 2.0 ** 30), ex - 30)


def alpha_rows(Z, k, exps):
    """Rows of inv(J) (square case) or pinv(J), rounded to 30 bits, and a mask
    of the centres where they were computed.  Any rows give a valid test."""
    J = np.empty((Z.shape[0], len(exps), Z.shape[1]))
    for a, m in enumerate(exps):
        J[:, a, :] = k * m * Z ** (m - 1)
    if len(exps) == Z.shape[1]:
        sign, logdet = np.linalg.slogdet(J)
        good = (sign != 0) & np.isfinite(logdet) & (logdet > -600.0)
        A = np.zeros((Z.shape[0], Z.shape[1], len(exps)))
        if good.any():
            A[good] = np.linalg.inv(J[good])
    else:
        A = np.linalg.pinv(J)
        good = np.all(np.isfinite(A), axis=(1, 2))
        A = np.where(good[:, None, None], A, 0.0)
    return round30(A), good


def float_keep(LO, HI, k, cons, lins, order, thr):
    keep = np.ones(LO.shape[0], dtype=bool)
    for m, c in cons.items():
        mn, mx = pow_range(LO, HI, m)
        keep &= ~((mn @ k > c + FLOAT_MARGIN) | (mx @ k < c - FLOAT_MARGIN))
    mn, _ = pow_range(LO, HI, 8)
    keep &= ~(mn @ k > thr + FLOAT_MARGIN)
    for a in lins:
        a = np.asarray(a, dtype=float)
        lo_s = np.where(a > 0, a * LO, a * HI).sum(axis=1)
        hi_s = np.where(a > 0, a * HI, a * LO).sum(axis=1)
        keep &= ~((lo_s > FLOAT_MARGIN) | (hi_s < -FLOAT_MARGIN))
    for i, j in order:
        keep &= ~(LO[:, i] > HI[:, j])
    return keep


def float_pc_keep(LO, HI, k, exps, cv, chunk=4000):
    keep = np.ones(LO.shape[0], dtype=bool)
    deg = max(exps)
    for s in range(0, LO.shape[0], chunk):
        lo = LO[s:s + chunk]
        hi = HI[s:s + chunk]
        Z = 0.5 * (lo + hi)
        Rho = 0.5 * (hi - lo)
        good = np.all(np.diff(np.sort(Z, axis=1), axis=1) != 0, axis=1)
        idx = np.nonzero(good)[0]
        if idx.size == 0:
            continue
        Z = Z[idx]
        Rho = Rho[idx]
        A, good = alpha_rows(Z, k, exps)
        P = np.zeros((Z.shape[0], Z.shape[1], len(exps), deg + 1))
        for a, m in enumerate(exps):
            for l in range(m + 1):
                P[:, :, a, l] = comb(m, l) * Z ** (m - l)
        d = np.einsum('nja,nial->njil', A, P)
        rp = np.stack([Rho ** l for l in range(deg + 1)], axis=-1)
        rad = np.einsum('nji,i->nj', np.einsum('njil,nil->nji', np.abs(d[..., 1:]), rp[..., 1:]), k)
        base = np.einsum('nji,i->nj', d[..., 0], k)
        const = np.einsum('nja,a->nj', A, cv)
        excl = good & np.any((base - rad - const > PC_MARGIN) | (base + rad - const < -PC_MARGIN), axis=1)
        sub = keep[s:s + chunk]
        sub[idx[excl]] = False
        keep[s:s + chunk] = sub
    return keep


def float_search(job, cons, thr):
    k = np.asarray(job['k'], dtype=float)
    r = len(k)
    exps = sorted(cons)
    cf = {m: float(c) for m, c in cons.items()}
    cv = np.array([cf[m] for m in exps])
    thrf = float(thr)
    LO = np.array([job['lo']], dtype=float)
    HI = np.array([job['hi']], dtype=float)
    levels = []
    for depth in range(MAX_DEPTH):
        if LO.shape[0] == 0:
            return levels, None
        if LO.shape[0] > BOX_CAP:
            return levels, 'box cap reached at depth %d' % depth
        keep = float_keep(LO, HI, k, cf, job['lins'], job['order'], thrf)
        small = keep & (np.max(HI - LO, axis=1) <= PC_WIDTH)
        ids = np.nonzero(small)[0]
        if ids.size:
            kp = float_pc_keep(LO[ids], HI[ids], k, exps, cv)
            keep[ids[~kp]] = False
        levels.append(np.packbits(keep.astype(np.uint8)))
        LO = LO[keep]
        HI = HI[keep]
        dim = depth % r
        mid = 0.5 * (LO[:, dim] + HI[:, dim])
        LO2 = np.repeat(LO, 2, axis=0)
        HI2 = np.repeat(HI, 2, axis=0)
        HI2[0::2, dim] = mid
        LO2[1::2, dim] = mid
        LO, HI = LO2, HI2
    return levels, 'depth limit %d reached' % MAX_DEPTH


# ------------------------------------------------------- exact verification

def int_pow_range(lo, hi, m):
    a = lo ** m
    b = hi ** m
    if m % 2 == 1 or lo >= 0:
        return a, b
    if hi <= 0:
        return b, a
    return 0, max(a, b)


def exact_cheap(lo, hi, E, k, cons, lins, order, thr):
    """Box [lo/2^E, hi/2^E] (integer endpoints)."""
    for i, j in order:
        if lo[i] > hi[j]:
            return True
    for a in lins:
        s_lo = sum(c * (lo[i] if c > 0 else hi[i]) for i, c in enumerate(a))
        s_hi = sum(c * (hi[i] if c > 0 else lo[i]) for i, c in enumerate(a))
        if s_lo > 0 or s_hi < 0:
            return True
    for m, c in cons.items():
        L = U = 0
        for i in range(len(k)):
            a, b = int_pow_range(lo[i], hi[i], m)
            L += k[i] * a
            U += k[i] * b
        scale = 1 << (E * m)
        if L * c.denominator > c.numerator * scale or U * c.denominator < c.numerator * scale:
            return True
    L8 = sum(k[i] * int_pow_range(lo[i], hi[i], 8)[0] for i in range(len(k)))
    return L8 * thr.denominator > thr.numerator * (1 << (8 * E))


def exact_pc(lo, hi, E, k, cons):
    r = len(k)
    exps = sorted(cons)
    deg = max(exps)
    Sz = E + 1                                   # centre and radius over 2^(E+1)
    Z = [lo[i] + hi[i] for i in range(r)]
    P = [hi[i] - lo[i] for i in range(r)]
    if len(set(Z)) < r:
        return False
    A, good = alpha_rows(np.array([[z / 2.0 ** Sz for z in Z]]), np.asarray(k, dtype=float), exps)
    if not good[0]:
        return False
    A = A[0]
    Sa = 0
    ents = []
    for row in A:
        er = []
        for x in row:
            x = float(x)
            if x == 0.0:
                er.append((0, 0))
                continue
            mant, ex = frexp(x)
            er.append((int(mant * 2 ** 53), 53 - ex))
            Sa = max(Sa, 53 - ex)
        ents.append(er)
    Aint = [[mi << (Sa - sh) if mi else 0 for mi, sh in er] for er in ents]
    Q = 1
    for m in exps:
        Q = Q * cons[m].denominator // gcd(Q, cons[m].denominator)
    cQ = [int(cons[m] * Q) for m in exps]
    Zp = [[z ** e for e in range(deg + 1)] for z in Z]
    Pp = [[p ** e for e in range(deg + 1)] for p in P]
    for al in Aint:
        base = rad = 0
        for i in range(r):
            for l in range(deg + 1):
                Dl = 0
                for a, m in enumerate(exps):
                    if l <= m and al[a]:
                        Dl += (al[a] * comb(m, l) * Zp[i][m - l]) << (Sz * (deg - m))
                if l == 0:
                    base += k[i] * Dl
                else:
                    rad += k[i] * abs(Dl) * Pp[i][l]
        const = sum(al[a] * cQ[a] for a in range(len(exps))) << (Sz * deg)
        if Q * (base - rad) - const > 0 or Q * (base + rad) - const < 0:
            return True
    return False


def exact_verify(job, cons, thr, levels):
    k = job['k']
    r = len(k)
    E = 0
    boxes = [(list(job['lo']), list(job['hi']))]
    nodes = pc_leaves = 0
    for depth, packed in enumerate(levels):
        bits = np.unpackbits(packed)
        if len(bits) < len(boxes):
            return False, nodes, pc_leaves
        dim = depth % r
        split = []
        for (lo, hi), bit in zip(boxes, bits[:len(boxes)]):
            nodes += 1
            if bit:
                split.append((lo, hi))
            elif exact_cheap(lo, hi, E, k, cons, job['lins'], job['order'], thr):
                pass
            elif exact_pc(lo, hi, E, k, cons):
                pc_leaves += 1
            else:
                return False, nodes, pc_leaves
        if any((lo[dim] + hi[dim]) % 2 for lo, hi in split):
            E += 1
            split = [([2 * x for x in lo], [2 * x for x in hi]) for lo, hi in split]
        boxes = []
        for lo, hi in split:
            mid = (lo[dim] + hi[dim]) // 2
            boxes.append((lo, hi[:dim] + [mid] + hi[dim + 1:]))
            boxes.append((lo[:dim] + [mid] + lo[dim + 1:], hi))
    return len(boxes) == 0, nodes, pc_leaves


# ---------------------------------------------------------------- driver

def run_part(name, jobs, cons, thr):
    t0 = time.time()
    nodes = pcl = 0
    for idx, job in enumerate(jobs):
        levels, why = float_search(job, cons, thr)
        if why is not None:
            print('  type %s (%s): no certificate, %s' % (job['k'], job['label'], why))
            print('  -> %s: FAILED after %d of %d cases' % (name, idx, len(jobs)))
            return False
        ok, nn, npc = exact_verify(job, cons, thr, levels)
        nodes += nn
        pcl += npc
        if not ok:
            print('  type %s (%s): exact check rejected a leaf' % (job['k'], job['label']))
            print('  -> %s: FAILED' % name)
            return False
    print('  %d cases, %d boxes, %d leaves by the preconditioned test, %.1f s'
          % (len(jobs), nodes, pcl, time.time() - t0))
    print('  -> %s: PASS' % name)
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--part', choices=['all', 'zero-drift', 'odd'], default='all')
    ap.add_argument('--n-zero-drift', type=int, default=19)
    ap.add_argument('--n-odd', type=int, default=21)
    ap.add_argument('--threshold', default='3/175')
    ap.add_argument('--only', action='append', default=[])
    args = ap.parse_args()
    thr = Fraction(args.threshold)
    only = [[int(x) for x in t.split(',')] for t in args.only]

    def select(jobs):
        if not only:
            return jobs
        chosen = [j for j in jobs if j['k'] in only]
        if not chosen:
            sys.exit('no case matches --only')
        print('  only the selected types: %d cases' % len(chosen))
        return chosen
    print('numpy', np.__version__, '| python', sys.version.split()[0])
    print('threshold for p8:', thr)
    ok = True
    if args.part in ('all', 'zero-drift'):
        n = args.n_zero_drift
        jobs = zero_drift_jobs(n)
        print('(B) zero drift, %d coordinates: %d partitions with at most five parts'
              ' and %d six-value cases with side conditions'
              % (n, sum(j['label'] != 'r=6 side' for j in jobs),
                 sum(j['label'] == 'r=6 side' for j in jobs)))
        ok &= run_part('(B) p8 > threshold on the zero-drift slice in R^%d' % n,
                       select(jobs), ZERO_DRIFT, thr)
    if ok and args.part in ('all', 'odd'):
        n = args.n_odd
        jobs = odd_jobs(n)
        print('(C) vanishing odd moments, %d coordinates: %d sorted seven-value patterns'
              ' and %d partitions with at most six parts'
              % (n, sum(j['label'] == 'r=7 sorted' for j in jobs),
                 sum(j['label'] != 'r=7 sorted' for j in jobs)))
        ok &= run_part('(C) p8 > threshold on the odd-moment fibre in R^%d' % n,
                       select(jobs), ODD, thr)
    if ok and only:
        print('RESULT: selected cases pass (the full claim was not checked)')
    else:
        print('RESULT:', 'as stated' if ok else 'FAILED')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
