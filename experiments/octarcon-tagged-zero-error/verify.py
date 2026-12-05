"""Exact arithmetic for the shared-label, zero-error cube vertex optimum."""

from fractions import Fraction as Q
from itertools import combinations
from math import comb, factorial

import sympy as sp


def vertices(mask):
    return [i for i in range(8) if mask & (1 << i)]


def subset_weights():
    permanent = {0: Q(1)}
    weights = {0: Q(1)}
    for mask in range(1, 256):
        selected = vertices(mask)
        linear = sum(permanent[mask ^ (1 << i)] for i in selected)
        quadratic = sum(Q((i ^ j).bit_count(), 3) * permanent[mask ^ (1 << i) ^ (1 << j)]
                        for i, j in combinations(selected, 2))
        permanent[mask] = linear - quadratic
        weights[mask] = permanent[mask] / factorial(len(selected))
    return weights


def check_larger_blocks():
    weights = subset_weights()
    septic_weight = weights[254]
    assert septic_weight == Q(41, 2835)
    assert all(weights[255 ^ (1 << i)] == septic_weight for i in range(8))
    results = {2: [], 3: [], 4: []}
    for first in range(1, 255):
        second = 255 ^ first
        k, l = first.bit_count(), second.bit_count()
        if k < 2 or k > l or (k == l and first > second):
            continue
        scale = weights[first] * weights[second] / septic_weight
        pole_norm = Q(9, 2) + Q(l, 2*k)
        scores = {}
        for block, projection in [(first, pole_norm), (second, 16/pole_norm)]:
            size = block.bit_count()
            for i in vertices(block):
                local = Q(4*(size-1), size) * (weights[block ^ (1 << i)] / weights[block] - 1)
                scores[i] = scale * (projection + local)
        minimum = min(scores.values())
        assert minimum >= 7
        results[k].append(minimum)
        if minimum == 7:
            i, j = vertices(first)
            assert i ^ j == 7
            assert all(score == (7 if v in (i, j) else Q(4123, 492))
                       for v, score in scores.items())
            assert pole_norm*scale / 7 == Q(3, 4)
            assert scale * 2 / 7 == Q(1, 4)

    expected = {2: (28, Q(7), 4), 3: (56, Q(1617, 205), 0), 4: (35, Q(322, 41), 0)}
    for size, bounds in results.items():
        observed = len(bounds), min(bounds), bounds.count(7)
        assert observed == expected[size]
        print(f"smaller size {size}: {len(bounds)} cuts, least coefficient {min(bounds)}, "
              f"equality cuts {bounds.count(7)}")
    assert min(s for s in results[2] if s > 7) == Q(3388, 369)


def singleton_pole_and_ring():
    x, y = sp.symbols("X Y", real=True)
    omega = (-1+sp.sqrt(-3))/2
    # One common denominator 27 accounts for the six unit ring spinors.
    forms = [y]
    forms += [sp.sqrt(2)*x + omega**j*y for j in range(3)]
    forms += [x - sp.sqrt(2)*omega**j*y for j in range(3)]
    rows = []
    for i, spinor in enumerate(forms):
        rest = sp.prod(forms[:i] + forms[i+1:])
        transvectant = spinor.diff(x)*rest.diff(y) - spinor.diff(y)*rest.diff(x)
        poly = sp.Poly(transvectant, x, y)
        rows.append([sp.expand_complex(poly.coeff_monomial(x**(5-j)*y**j)).expand()
                     for j in range(6)])

    def inner(left, right):
        scale = sp.Rational(4*2835, 49*41*27**2)
        return sp.simplify(scale * sum(sp.conjugate(a)*b/comb(5, j)
                                       for j, (a, b) in enumerate(zip(left, right))))

    data = [(inner(v, v), sp.re(inner(rows[0], v))) for v in rows]
    predicted = [(Q(18, 7), Q(18, 7))]
    predicted += [(Q(2838, 287), -Q(270, 287))]*3
    predicted += [(Q(1368, 287), Q(24, 287))]*3
    assert data == predicted
    assert data[0][0]/9 < 1  # positivity of the singleton dual
    ring_amplitude = (3*sp.sqrt(2) - 1/sp.sqrt(14))/sp.sqrt(5)
    singleton_score = (3*sp.sqrt(2) + sp.sqrt(sp.Rational(7, 2)))**2 / 5
    assert sp.simplify(singleton_score - 7).is_positive
    for norm, overlap in data:
        score = ring_amplitude**2 + norm + 2*ring_amplitude*overlap/3
        assert sp.simplify(score - 7).is_positive
    print("singleton splits: 8 by rotation, every coefficient strictly above 7")


def check_one_report_and_rate():
    for endpoint in (Q(21, 82), Q(285, 328)):
        assert 70*endpoint - 64*endpoint**2 - Q(49, 4) > 0
    overlap_squared = Q(280, 369)
    worst_correct = Q(1, 4) * overlap_squared / 14
    assert worst_correct == overlap_squared / 56 == Q(5, 369)
    print(f"four equiprobable antipodal axes, worst-vertex correct probability {worst_correct}")


if __name__ == "__main__":
    check_larger_blocks()
    singleton_pole_and_ring()
    check_one_report_and_rate()
