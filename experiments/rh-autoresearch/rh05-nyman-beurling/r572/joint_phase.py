"""Exact controls for the joint Bernoulli chord envelope and its acquisition.

Finite supporting arithmetic, not a universal proof, Lean check or root acquisition.
"""
from __future__ import annotations

import hashlib
import json
import random
import sys
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 256
HERE = Path(__file__).resolve().parent
counts = Counter()


def check(p, label):
    assert p, label
    counts[label] += 1


def fract(x):
    return x - x.numerator // x.denominator


def b(x):
    x = fract(x)
    return x*x-x+F(1, 6)


def ball(x):
    return arb(x.numerator) / x.denominator


def head(k, v):
    return sum((b(h*v)/h**2 for h in range(1, k+1)), F())


def chord(k, v, length):
    return (head(k, v+length)-head(k, v))/length


def modulus(k, length):
    return sum((fract(h*length)*(1-fract(h*length))/h**2
                for h in range(1, k+1)), F()) / length


def deficits(k, v, length):
    low = high = F()
    for h in range(1, k+1):
        delta, s, t = fract(h*length), fract(h*v), fract(h*(v+length))
        low += min(delta*s, (1-delta)*(1-s))/h**2
        high += min(delta*(1-t), (1-delta)*t)/h**2
    return 2*low/length, 2*high/length


def phase_seams(k, length):
    return sorted({fract(F(j, h)-shift)
                   for h in range(1, k+1) for j in range(h)
                   for shift in (F(), length)} | {F(0), F(1)})


def width_seams(k, low, high):
    points = {low, high}
    for h in range(1, k+1):
        start = (h*low).numerator // (h*low).denominator
        end = (h*high).numerator // (h*high).denominator
        points.update(F(j, h) for j in range(start, end+1)
                      if low < F(j, h) < high)
    return sorted(points)


def width_extrema(k, low, high):
    seams = width_seams(k, low, high)
    values = [ball(modulus(k, x)) for x in seams]
    minimum = min(modulus(k, x) for x in seams)
    stationary = 0
    for left, right in zip(seams, seams[1:]):
        mid = (left+right)/2
        ks = [(h*mid).numerator // (h*mid).denominator for h in range(1, k+1)]
        c = sum((F(n*(n+1), h*h) for h, n in enumerate(ks, 1)), F())
        constant = sum((F(1+2*n, h) for h, n in enumerate(ks, 1)), F())
        for t in (left, mid, right):
            check(modulus(k, t) == constant-k*t-c/t, 'exact_width_seam_formula')
        if k*left*left < c < k*right*right:
            root = ball(c/k).sqrt()
            value = ball(constant)-2*ball(k*c).sqrt()
            check(root > ball(left) and root < ball(right), 'stationary_inside_seam_cell')
            values.append(value)
            stationary += 1
    # Directed maximum of point enclosures; one winning enclosure need not be isolated.
    upper = max(x.upper() for x in values)
    for a, z in zip(seams, seams[1:]):
        for j in range(9):
            x = a+(z-a)*F(j, 8)
            check(modulus(k, x) >= minimum, 'sample_above_exact_width_minimum')
            check(ball(modulus(k, x)) <= upper, 'sample_below_certified_width_maximum')
    return {'K': k, 'interval': [str(low), str(high)], 'seams': len(seams),
            'stationary_candidates': stationary, 'minimum': str(minimum),
            'maximum_upper': upper.str(65)}


def geometry_fixture(length, upper_extremum):
    # The odd [0;2,3,5] cylinder: p/q=16/37, previous convergent=3/7.
    ds, p, q, pp, qp = [2, 3, 5], 16, 37, 3, 7
    v = F(20)-length if upper_extremum else F(20)
    w = v+length
    image = lambda t: (p*t+pp)/(q*t+qp)
    y, z = image(v), image(w)
    gap = z-y
    inv = 1/(2*gap)
    n = -((-inv.numerator)//inv.denominator)
    check(y < z < F(p, q), 'odd_same_side_actual_interval')
    check(n*gap >= F(1, 2) and n*gap < F(1, 2)+gap, 'literal_original_gap_cutoff')
    check(gap == length/(q*q*(v+F(qp, q))*(w+F(qp, q))), 'exact_inverse_cylinder_gap')
    k = 16
    check(k <= q*(v+F(qp, q))/(2*length), 'uniform_full_head_cutoff_condition')
    for t in (y, (3*y+z)/4, (y+z)/2, (y+3*z)/4, z):
        phase, m = t, n
        for digit in ds:
            check(m*phase >= 1, 'literal_cutoff_reaches_prefix')
            check((1/phase).numerator//(1/phase).denominator == digit, 'actual_ordered_digit')
            m = (m*phase).numerator//(m*phase).denominator
            phase = fract(1/phase)
    sign = 1 if upper_extremum else -1
    check(chord(k, v, length) == sign*modulus(k, length), 'exact_envelope_in_actual_cf_geometry')


def main():
    rng = random.Random(572)
    for a in range(65):
        for j in range(65):
            delta, s = F(a, 65), F(j, 65)
            diff = b(s+delta)-b(s)
            bound = delta*(1-delta)
            check(-bound <= diff <= bound, 'scalar_translation_bound')
            check(bound+diff == 2*min(delta*s, (1-delta)*(1-s)), 'scalar_deficit_identity')
    for _ in range(1800):
        k = rng.randint(1, 32)
        length = F(rng.randint(1, 1000), rng.randint(1, 200))
        v = F(rng.randint(-10000, 10000), rng.randint(1, 200))
        m, s = modulus(k, length), chord(k, v, length)
        dl, du = deficits(k, v, length)
        check(-m <= s <= m, 'joint_envelope')
        check(dl == m+s and du == m-s, 'joint_both_signed_deficits')
        check(chord(k, F(0), length) == -m, 'simultaneous_global_minimum')
        check(chord(k, -length, length) == m, 'simultaneous_global_maximum')
        check(modulus(k, length+1)*(length+1) == m*length, 'periodic_numerator')
        rho = min(fract(length), 1-fract(length))
        dv, dw = min(fract(v), 1-fract(v)), min(fract(v+length), 1-fract(v+length))
        check(dl >= 2*rho*dv/length and du >= 2*rho*dw/length, 'two_scalar_phase_distance_suppliers')
        if fract(length) != 0:
            check((s == -m) == (fract(v) == 0), 'noninteger_width_unique_minimum')
            check((s == m) == (fract(v+length) == 0), 'noninteger_width_unique_maximum')
        tail = modulus(k+17, length)-m
        check(0 <= tail <= F(1, 4*k)/length, 'finite_control_for_uniform_tail')
    for k in (1, 2, 3, 5, 8, 12):
        for length in (F(1, 997), F(1, 7), F(1, 2), F(7, 8), F(1), F(4, 3), F(5, 2)):
            seams = phase_seams(k, length)
            values = [chord(k, v, length) for v in seams]
            check(min(values) == -modulus(k, length), 'complete_phase_seam_sweep_minimum')
            check(max(values) == modulus(k, length), 'complete_phase_seam_sweep_maximum')
            for a, z in zip(seams, seams[1:]):
                check(chord(k, (a+z)/2, length) == (chord(k,a,length)+chord(k,z,length))/2,
                      'piecewise_affine_phase_chord')
    boxes = [width_extrema(k, a, z) for k in (1, 2, 5, 12)
             for a, z in ((F(1, 997), F(3, 4)), (F(1), F(3, 2)), (F(7, 6), F(11, 4)))]
    for k in (1, 2, 5, 16, 37):
        for n in range(4):
            length = n+F(1, 2)
            odd = sum((F(1,h*h) for h in range(1,k+1) if h%2), F())
            check(modulus(k,length) == odd/(4*length), 'half_integer_exact_envelope')
            check(modulus(k,F(n+1)) == 0, 'integer_width_zero_head')
    for length in (F(1, 97), F(1, 2), F(1), F(3, 2), F(7, 3)):
        for upper in (False, True):
            geometry_fixture(length, upper)
    # Exact rational control of the half-integer full-tail symbolic value.
    half_limit = arb.pi()**2/16
    check(half_limit > arb('0.6168502750680849') and half_limit < arb('0.6168502750680850'),
          'half_width_infinite_value')
    original = HERE.parent/'r519/input.json'
    expected = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
    check(hashlib.sha256(original.read_bytes()).hexdigest() == expected, 'unchanged_original_input')
    result = {'scope':'finite supporting controls; no Lean or original-root acquisition',
              'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'input_sha256':expected, 'assertions':dict(sorted(counts.items())),
              'total_assertions':sum(counts.values()), 'width_boxes':boxes,
              'M_infinity_at_half':half_limit.str(70)}
    (HERE/'joint_phase.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'total_assertions':sum(counts.values()),'width_boxes':len(boxes)}))


if __name__ == '__main__':
    main()
