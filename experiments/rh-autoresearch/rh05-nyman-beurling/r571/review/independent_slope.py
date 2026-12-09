"""Independent finite controls for fixed-cylinder rational-center slope.

Finite supporting examples do not prove the universal inequality, acquire
original physical roots or endpoint phases, or constitute Lean checking.
"""
from __future__ import annotations

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import random

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
counts = {}

def verify(claim, key):
    if not claim:
        raise AssertionError(key)
    counts[key] = counts.get(key, 0) + 1

def ball(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator

def rational(digits):
    # Evaluate inverse branches from the last entry; independent of forward continuants.
    x = Q(0)
    for a in reversed(digits):
        x = 1 / (a + x)
    return x

def exercise(ds):
    r = rational(ds)
    p, q, j = r.numerator, r.denominator, len(ds)
    qprev, qcur = 0, 1
    qs = [0, 1]
    for a in ds:
        qprev, qcur = qcur, a * qcur + qprev
        qs.append(qcur)
    verify(qcur == q, 'denominator_matches_backwards')
    rs = [q, p]
    for a in ds:
        rs.append(rs[-2] - a * rs[-1])
    verify(rs[j] == 1 and rs[j+1] == 0, 'terminal_euclidean_values')
    verify(all(a >= b > 0 for a, b in zip(rs[:j], rs[1:j+1])),
           'ordered_positive_residuals')
    ctx.prec = max(256, 6 * q.bit_length() + 64)
    logarithmic = arb(0)
    reciprocal = Q(0)
    direct_derivative = arb(0)
    for i in range(j):
        a, b = rs[i], rs[i+1]
        verify(qs[i+1] * a + qs[i] * b == q, 'correlated_continuant_identity')
        verify(Q(qs[i], q) <= Q(1, a+b), 'correlated_log_weight_bound')
        x = ball(Q(a, b))
        lx = x.log()
        if a != b:
            verify(lx < (x - 1/x)/2, 'strict_hyperbolic_log_bound')
        else:
            verify(lx.is_exact() and lx == 0, 'equal_residual_log_zero')
        logarithmic += ball(Q(qs[i], q)) * lx
        reciprocal += Q(1, b)
        wa, wb = Q(a, q), Q(b, q)
        sa = 0 if i == 0 else (-1)**(i-1)*qs[i]
        sb = (-1)**i*qs[i+1]
        direct_derivative += (-1)**(i+1) * (sa*lx + sa - ball(wa*sb/wb))
        verify(sa*wb - sb*wa == (-1)**(i+1), 'exact_affine_determinant')
    verify(logarithmic <= ball(Q(1,2)*(1-Q(1,q))), 'telescoped_log_bound')
    fib = [1,1]
    while len(fib) < j:
        fib.append(fib[-1] + fib[-2])
    for k in range(j):
        verify(rs[j-k] >= fib[k], 'reverse_fibonacci_domination')
    verify(reciprocal < Q(209,60), 'finite_reciprocal_bound')
    d = logarithmic + ball(reciprocal)
    verify(d >= 1, 'normalized_slope_lower_one')
    verify(d < ball(Q(239,60)), 'normalized_slope_upper_239_over_60')
    verify(d < 4, 'normalized_slope_upper_four')
    verify((q*d).overlaps(direct_derivative), 'direct_derivative_agrees')
    if j == 1:
        verify(d == 1, 'single_digit_exact_slope')
    else:
        verify(d > 1, 'multidigit_strict_lower')
    if ds[-1] == 1 and j >= 2:
        short = list(ds[:-2]) + [ds[-2] + 1]
        sr = rational(short)
        verify(sr == r, 'terminal_one_shortening_same_value')
        sp, sq = sr.numerator, sr.denominator
        sw = [Q(1), sr]
        ss = [0,1]
        for a in short:
            sw.append(sw[-2] - a*sw[-1])
            ss.append(ss[-2] - a*ss[-1])
        sd = arb(0)
        for i in range(len(short)):
            a,b=sw[i],sw[i+1]
            sd += ((-1)**(i+1) *
                   (ss[i]*(ball(a)/ball(b)).log()+ss[i]-ball(a*ss[i+1]/b)))
        verify((q*d).overlaps(sd+q), 'terminal_one_derivative_adds_q')
    return d

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', type=Path, default=HERE/'independent_slope.json')
    args = ap.parse_args()
    words = []
    for length in range(1,7):
        words.extend(product(range(1,4), repeat=length))
    rng = random.Random(571)
    for _ in range(150):
        words.append(tuple(rng.randint(1,1000) for __ in range(rng.randint(1,60))))
    for length in [11,21,41,101,201]:
        words.append((1,)*length)
    for length in [1,2,3,4,5,9]:
        words.append((10**60,)+(1,)*(length-1))
    maxima = None
    maxword = None
    for word in words:
        d=exercise(word)
        if maxima is None or float(d.mid()) > float(maxima.mid()):
            maxima,maxword=d,word
    result = {
        'status':'supporting_checks_passed',
        'scope':'finite exact/Arb controls; no Lean or physical root acquisition',
        'source_sha256':sha256(Path(__file__).read_bytes()).hexdigest(),
        'fixtures':len(words),
        'counts':counts,
        'assertions':sum(counts.values()),
        'maximum_fixture_slope':str(maxima),
        'maximum_fixture_word':list(maxword),
        'universal_upper':'239/60',
        'sharp_supremum_proved':False,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    print(json.dumps(result,sort_keys=True))

if __name__ == '__main__':
    main()
