#!/usr/bin/env python3
"""Exact common-spin mass gaps at the native j=1 collision."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt

SPINS = tuple(product((0, 1), repeat=4))
FIELDS = (("Q", 1, 1), ("U", -4, -1), ("D", 2, -1),
          ("L", -3, 1), ("E", 6, -1), ("N", 0, -1))
CHARGES = tuple(sorted(abs(q) for _, q, _ in FIELDS if q))
P = F(1, 5)
HALF = F(1, 2)
LOW = F(7, 40)
CUTOFF = F(39, 200)

# Rows are (b1+b2, b3+b4). Each entry gives (40*C, number of triples)
# for m=n3+n4 even and odd on the +P line.
PROJECTED = {
    (0, 0): ((32, 3), (12, 1)),
    (0, 1): ((47, 3), (7, 1)),
    (0, 2): ((12, 1), (32, 3)),
    (1, 0): ((12, 1), (32, 2)),
    (1, 1): ((47, 3), (7, 1)),
    (1, 2): ((32, 2), (12, 1)),
    (2, 0): ((12, 1), (32, 2)),
    (2, 1): ((27, 1), (27, 3)),
    (2, 2): ((32, 2), (12, 1)),
}
SOURCE_CHARGED = ((12, 7), (12, 7), (12, 27))
SOURCE_NEUTRAL = (16, 6, 6, 16, 16)


def balanced(x, period=1):
    half_period = F(period, 2)
    return (x + half_period) % period - half_period


def distance(x, center, period=1):
    return abs(balanced(x - center, period))


def lattice(shift, period, squared_bound):
    center = balanced(shift, period)
    limit = isqrt(squared_bound.numerator // squared_bound.denominator) // period + 1
    return tuple(x for k in range(-limit, limit + 1)
                 if (x := center + k*period)**2 <= squared_bound)


def projected_energy(u, v, w):
    return u*u + v*v + w*w/2 + (u+v+w)**2


def projected_minimum(bits, sign, parity):
    b1, b2, b3, b4 = bits
    shift = (sign*P + F(b1, 2), sign*P + F(b2, 2),
             2*sign*P + F(b3+b4, 2) + parity)
    u, v, w = (balanced(x, step) for x, step in zip(shift, (1, 1, 2)))
    bound = projected_energy(u, v, w)
    counts = Counter(projected_energy(*p) for p in product(
        lattice(shift[0], 1, bound), lattice(shift[1], 1, bound),
        lattice(shift[2], 2, 2*bound)))
    energy = min(counts)
    return energy, counts[energy]


def norm_squared(p):
    return sum(x*x for x in p) + sum(p)**2


def direct_gap(bits, angle):
    """Independent four-coordinate check, with both signs and spinor rank two."""
    shifts = [tuple(F(b, 2) + sign*P + offset
                    for b, offset in zip(bits, (0, 0, angle, -angle)))
              for sign in (1, -1)]
    bound = min(norm_squared(tuple(map(balanced, shift))) for shift in shifts)
    counts = Counter(norm_squared(p) for shift in shifts
                     for p in product(*(lattice(x, 1, bound) for x in shift)))
    energy = min(counts)
    return energy, 2*counts[energy]


def gap_and_multiplicity(bits, angle):
    h = sum(bits[:2])
    e = sum(bits[2:])
    if e == 1:
        base, usual = (LOW, 2) if h < 2 else (F(27, 40), 8)
        r = distance(angle, F(1, 4), HALF)
        return base + 2*r*r, usual * (2 if r == F(1, 4) else 1)

    branches = PROJECTED[h, e]
    parity = min(range(2), key=lambda j: branches[j][0])
    r = distance(angle, F(parity, 2))
    multiplicity = 4 if r < HALF else 4*(2 + branches[1-parity][1])
    return F(3, 10) + 2*r*r, multiplicity


def check_sources():
    polarization = ((0, 0, 1, -1), (0, 0, 0, 1), (-1, 0, 0, 0), (1, -1, 0, 0))
    t = (F(4, 5), F(3, 5), F(2, 5), F(1, 5))
    pairing = tuple(sum(x*y for x, y in zip(t, col)) for col in zip(*polarization))
    assert pairing == (-P, -P, 4*P, -P)
    color, weak = -2, 3
    assert 3*color + 2*weak == 0
    assert tuple(q for _, q, _ in FIELDS) == (
        color+weak, 2*color, -color, -weak, 2*weak, 0)
    print("native j=1; fields " + " ".join(f"{name}:{q:+d}/{sign:+d}" for name, q, sign in FIELDS))


def check_spins():
    low_spins = []
    for bits in SPINS:
        h, e = sum(bits[:2]), sum(bits[2:])
        expected = tuple((F(c, 40), count) for c, count in PROJECTED[h, e])
        for sign in (1, -1):
            for parity in (0, 1):
                source_parity = parity if sign == 1 else (parity+e) % 2
                assert projected_minimum(bits, sign, parity) == expected[source_parity]
        base = min(c for c, _ in expected)
        assert base == F(SOURCE_CHARGED[h][e % 2], 40)
        for a in (F(k, 8) for k in range(8)):
            assert direct_gap(bits, a) == gap_and_multiplicity(bits, a), (bits, a)
        neutral, multiplicity = direct_gap(bits, F(0))
        assert neutral == F(SOURCE_NEUTRAL[sum(bits)], 20)
        spin = "".join(map(str, bits))
        if base < F(3, 10):
            low_spins.append(spin)
        print(f"{spin} projected={expected[0][0]}({expected[0][1]}),"
              f"{expected[1][0]}({expected[1][1]}); neutral={neutral}({multiplicity})")
    assert low_spins == ["0001", "0010", "0101", "0110", "1001", "1010"]
    print("below 3/10 possible for spins " + " ".join(low_spins))


def check_order_statistics():
    denominators = {2*q for q in CHARGES}
    for p, q in combinations(CHARGES, 2):
        denominators.update((q-p, q+p))
    omega = sorted({F(n, m) for m in denominators for n in range(m//2 + 1)})
    assert len(omega) == 19
    print("Omega=" + ",".join(map(str, omega)))

    for center in (F(0), HALF):
        distances = [sorted(distance(q*z, center) for q in CHARGES) for z in omega]
        assert all(max(row.count(r) for r in row) < 4 for row in distances[1:])
        # Crossing points exhaust ties, also when the constant neutral gap is included.
        fields = sorted((abs(q), name) for name, q, _ in FIELDS)
        ties = {}
        for z in omega:
            values = [(name, distance(q*z, center)) for q, name in fields]
            groups = {}
            for name, value in values:
                groups.setdefault(value, []).append(name)
            large_groups = sorted("".join(group) for group in groups.values() if len(group) >= 3)
            if large_groups:
                ties[z] = large_groups
        assert ties == {
            F(0): ["NQDLUE"], F(1, 5): ["QUE"], F(1, 3): ["NLE", "QDU"],
            F(2, 5): ["QUE"], HALF: ["NDUE"],
        }
        if center == 0:
            print("ties including N (3+): " +
                  "; ".join(f"{z}={','.join(groups)}" for z, groups in ties.items()))
        minima = tuple(map(min, zip(*distances)))
        if center == 0:
            assert minima == (0,)*5
            continue
        assert minima == (0, 0, F(1, 10), F(3, 14), F(3, 10))
        minimizers = tuple(tuple(z for z, row in zip(omega, distances) if row[k] == best)
                           for k, best in enumerate(minima))
        assert minimizers == (
            (F(1, 12), F(1, 8), F(1, 6), F(1, 4), F(3, 8), F(5, 12), HALF),
            (F(1, 4), HALF), (F(2, 5),), (F(3, 7),), (F(1, 5), F(2, 5)),
        )
        rank_floors = tuple(LOW + r*r/2 for r in minima)
        assert rank_floors == (LOW, LOW, F(9, 50), F(97, 490), F(11, 50))
        for k, (mass, phases) in enumerate(zip(rank_floors, minimizers), 1):
            print(f"rank {k}: {mass} at z=" + ",".join(map(str, phases)))
        equal_half = tuple(F(3, 10) + 2*r*r for r in minima)
        assert equal_half == (F(3, 10), F(3, 10), F(8, 25), F(96, 245), F(12, 25))
        print("equal bits with center 1/2: " + ",".join(map(str, equal_half)))
        assert rank_floors[3] - CUTOFF == F(29, 9800)

    witnesses = (F(0), F(1, 36), F(1, 8), F(1, 5))
    for count, d in enumerate(witnesses):
        gaps = [direct_gap((0, 0, 1, 0), q*d)[0] for q in CHARGES]
        assert sum(gap < CUTOFF for gap in gaps) == count
    print("cutoff 39/200: slack 29/9800; counts 0,1,2,3 at d=0,1/36,1/8,1/5")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check_sources()
    check_spins()
    check_order_statistics()
