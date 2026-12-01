#!/usr/bin/env python3
"""Exact marked-torus replay for the opposite-short-line resonance classification."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations, product
from math import gcd, lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EXTENSION = "ch39-three-chiral-vectorlike-resonance-extension"
SOURCE_HASHES = {
    EXTENSION + ".md": "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    EXTENSION + ".py": "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-hypercharge-from-native-short-flavor-line.md":
        "b2bfcb9d5ac4953c386a2717c0fe680da7f23cc74011e59bb585ad45223e7435",
    "ch39-real-zero-clock-flat-twists-three-chiral-modes.md":
        "499b80d3b275da55e1aaf3f72841c330f3a749621ace9034221feef36b76ea3c",
    "ch39-actual-zero-native-gauge-threshold-resonance-density.md":
        "ad397a0a0b8b2a3b679e1422fd3d63c9f601c2f388fc84d91c5c124aece4ead2",
}
ZERO = (F(0), F(0))
HALF = F(1, 2)
BRANCHES = (1, -1)
CLOCK_ORDERS = (1, 2, 3, 6)
COMMON_L = {1: "QUDLEN", 2: "QL", 3: "LEN", 6: "L"}
ORDER_COUNTS = (
    (1, 0, 0, 0), (1, 2, 0, 0), (2, 0, 6, 0),
    (2, 2, 0, 0), (4, 0, 0, 0), (2, 4, 6, 12),
)
BOTH = (
    "QUDLEN/QUDLEN", "UDEN/UDEN QL/QL", "LEN/LEN", "UN/UN DE/DE",
    "N/N UE/Q D/L L/D Q/UE", "EN/EN L/L", "N/N", "N/N D/E U/U E/D",
    "N/N L/E E/L", "N/N", "N/N", "N/N E/E",
)
SINGLE_MULTIPLE = (
    "", "", "-QUD +QUD", "-QL +QL", "", "+UD -UD",
    "-QE +UL -UL +QE", "", "", "-UE +UE", "", "",
)


def torus(pair):
    return tuple(value % 1 for value in pair)


def short_energy(a, b):
    return F(5, 6) * (a + b)**2 + F(1, 2) * (a - b)**2


def long_energy(a, b):
    return 2 * (a - b / 2)**2 + b**2 / 6


def full_norm(coordinates):
    return sum(value**2 for value in coordinates) + sum(coordinates)**2


def nearest_energy(angles, energy):
    # For reduced angles the coordinate rounding bound is at most 7/6.
    # Outside this box the inverse Gram lower bound I/8 gives at least 2.
    x, y = torus(angles)
    return min(energy(x - a, y - b) for a, b in product(range(-3, 5), repeat=2))


def character_order(angles):
    return lcm(*(value.denominator for value in angles))


def matches(phase, fields, z, shift, branch, spin=ZERO):
    return "".join(name for name, charge, sign in fields
                   if torus(a + b for a, b in zip(phase(z, branch, shift, charge, sign), spin)) == ZERO)


def check_common_l(source):
    phase, fields = source["phase"], source["FIELDS"]
    for order, expected in enumerate(ORDER_COUNTS, 1):
        counts = dict.fromkeys(CLOCK_ORDERS, 0)
        for numerator in product(range(order), repeat=2):
            shift = tuple(F(i, order) for i in numerator)
            if character_order(shift) != order:
                continue
            difference = (shift[1] - shift[0]) % 1
            clock_order = difference.denominator
            if clock_order not in CLOCK_ORDERS:
                continue
            counts[clock_order] += 1
            half_phase = (3 * difference) % 1
            z = torus(half_phase - value for value in shift)
            assert (z[0] - z[1]) % 1 == difference
            assert all(matches(phase, fields, z, shift, branch) == COMMON_L[clock_order]
                       for branch in BRANCHES)
        assert tuple(counts.values()) == expected
        print("exact projected order", order, "counts by clock orders 1,2,3,6:", expected)

    for order in (12, 18, 24):
        eligible = [pair for pair in product(range(order), repeat=2)
                    if gcd(order, *pair) == 1 and (pair[0] - pair[1]) % order in
                    (order // 6, 5 * order // 6)]
        assert len(eligible) == {12: 12, 18: 24, 24: 24}[order]

    for spin in product((F(0), HALF), repeat=2):
        counts = []
        for order in range(1, 7):
            eligible = 0
            for numerator in product(range(order), repeat=2):
                shift = tuple(F(i, order) for i in numerator)
                if character_order(shift) != order:
                    continue
                difference = (shift[1] - shift[0] - spin[0] + spin[1]) % 1
                if difference.denominator != 6:
                    continue
                z = torus(3 * difference - a - b for a, b in zip(shift, spin))
                assert all(matches(phase, fields, z, shift, branch, spin) == "L"
                           for branch in BRANCHES)
                native = matches(phase, fields, z, ZERO, 1, spin)
                predicted = "".join(name for name, charge, sign in fields
                                    if shift == torus(((sign * charge + 3) * difference,
                                                       -(sign * charge + 3) * difference)))
                assert native == predicted
                for sx, sy in product((F(0), HALF), repeat=2):
                    assert torus((z[0] + sx, z[1] + HALF + sy)) != ZERO
                eligible += not native
            counts.append(eligible)
        expected = [0, 0, 0, 0, 0, 12] if spin[0] == spin[1] else [0, 0, 4, 0, 0, 4]
        assert counts == expected
        print("short spin", spin, "clean centers by exact projected order 1..6:", counts)


def check_other_resonances(source):
    phase, fields = source["phase"], source["FIELDS"]
    charges = tuple((name, charge * sign) for name, charge, sign in fields)
    assert tuple(r for _, r in charges) == (1, 4, -2, -3, -6, 0)
    assert len({r for _, r in charges}) == len(charges)
    assert max(abs(r + s) for _, r in charges for _, s in charges) == 12
    assert max(abs(r - s) for _, r in charges for _, s in charges) == 10

    for order in range(1, 14):
        both, single_multiple = [], []
        for residue in range(order):
            difference, hx = F(1, order), F(residue, order)
            z = (difference, F(0))
            shift = torus((hx - difference, -hx))
            actual = tuple(matches(phase, fields, z, shift, branch) for branch in BRANCHES)
            predicted = tuple("".join(name for name, r in charges if (residue + branch * r) % order == 0)
                              for branch in BRANCHES)
            assert actual == predicted
            positive, negative = actual
            if positive and negative:
                both.append(positive + "/" + negative)
            elif len(positive + negative) > 1:
                single_multiple.append("+" + positive if positive else "-" + negative)
        expected = (BOTH[order - 1], SINGLE_MULTIPLE[order - 1]) if order <= 12 else ("N/N", "")
        assert (" ".join(both), " ".join(single_multiple)) == expected
        print("clock order", order, "both:", expected[0], "one side multiple:", expected[1] or "none")

    for name, charge, sign in fields:
        r = charge * sign
        for branch in BRANCHES:
            determinant = 1 + 2 * branch * r
            shift = (F(1, 17), F(5, 17))
            roots = set()
            for lift in range(abs(determinant)):
                difference = (shift[1] - shift[0] + lift) / determinant
                z = torus((-(branch * r) * difference - shift[0],
                           (branch * r) * difference - shift[1]))
                assert name in matches(phase, fields, z, shift, branch)
                roots.add(z)
            assert len(roots) == abs(determinant)

    z = (F(1, 5), F(4, 5))
    assert tuple(matches(phase, fields, z, ZERO, branch) for branch in BRANCHES) == ("L", "D")
    # (Name, color triality, weak center weight) in the S(U(3) x U(2)) quotient.
    for (name, q, _), (label, triality, weak) in zip(fields, (
        ("Q", 1, 1), ("U", -1, 0), ("D", -1, 0),
        ("L", 0, 1), ("E", 0, 0), ("N", 0, 0),
    )):
        assert name == label and (2 * triality + 3 * weak + q) % 6 == 0


def check_minimal_order_gaps(source):
    phase, fields = source["phase"], source["FIELDS"]
    other_new_gaps = (F(2, 9), F(1, 18), F(1, 18), F(1, 2), F(1, 2))
    short_costs = (F(1, 27), F(2, 9), F(10, 27), F(10, 27), F(2, 9), F(1, 27))
    full_costs = (F(1, 18), F(7, 18), F(7, 18), F(7, 18), F(7, 18), F(1, 18))
    long_gaps = (F(7, 54), F(2, 27), F(1, 18), F(2, 27), F(7, 54), F(2, 9))
    combined = (F(1, 27), F(1, 18), F(1, 27), F(1, 27), F(1, 18), F(1, 27))
    candidates = set()
    for j in (1, -1):
        for a in range(6):
            shift = (F(a, 6), F((a + j) % 6, 6))
            z = torus(HALF - value for value in shift)
            candidates.add((z, shift))
            assert character_order(z) == character_order(shift) == 6
            assert gcd(*(int(6 * entry) for entry in shift), 6) == 1
            assert tuple(matches(phase, fields, z, shift, branch) for branch in BRANCHES) == ("L", "L")
            assert not matches(phase, fields, z, ZERO, 1)
            native_angles = tuple(torus(phase(z, 1, ZERO, q, sign)) for _, q, sign in fields)
            original_gaps = tuple(nearest_energy(angles, short_energy) for angles in native_angles)
            long_gap = nearest_energy((z[0], z[1] + HALF), long_energy)
            for branch in BRANCHES:
                new_gaps = tuple(nearest_energy(phase(z, branch, shift, q, sign), short_energy)
                                 for name, q, sign in fields if name != "L")
                assert new_gaps == other_new_gaps
            full_cost = min(full_norm((0, 0, shift[0] - i, shift[1] - k))
                            for i, k in product((0, 1), repeat=2))
            row = a if j == 1 else (-a) % 6
            assert nearest_energy(shift, short_energy) == short_costs[row]
            assert full_cost == full_costs[row] < 1
            assert long_gap == long_gaps[row]
            assert min(*original_gaps, long_gap, *other_new_gaps) == combined[row]
            if j == 1:
                print("6 shift", a, (a + 1) % 6, "native short gaps",
                      " ".join(map(str, original_gaps)), "native long gap", long_gap)
            if (z, shift) == (source["CENTER"], source["SHIFT"]):
                assert native_angles == tuple((F(x, 6), F(y, 6)) for x, y in
                                              ((3, 0), (0, 3), (0, 3), (5, 4), (4, 5), (4, 5)))
    assert len(candidates) == 12
    for z, shift in candidates:
        reversed_pair = (torus(-value for value in z), torus(-value for value in shift))
        assert reversed_pair in candidates and reversed_pair != (z, shift)

    # The projected lower bound is sharp on the full allowed circles.
    sharp_z = (F(7, 12), F(5, 12))
    assert nearest_energy(phase(sharp_z, 1, ZERO, -3, 1), short_energy) == F(1, 72)
    assert short_energy(-F(1, 12), F(1, 12)) == full_norm((0, 0, -F(1, 12), F(1, 12))) == F(1, 72)
    full_minimizers = [point for point in product((-1, 0, 1), repeat=4)
                       if abs(point[2] - point[3]) == 1 and full_norm(point) == 2]
    assert len(full_minimizers) == 12


def check_marked_isometries():
    basis = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))
    steps = (*basis, (-1, -1, -1, -1))
    pairs = tuple((i, j) for i in range(4) for j in range(i + 1, 4))
    fluxes = ((1, 0, 0, 0, 0, 0), (0, 1, -1, 1, -1, 3))

    def pullback(flux, columns):
        return tuple(sum(entry * (columns[i][a] * columns[j][b] - columns[i][b] * columns[j][a])
                         for entry, (a, b) in zip(flux, pairs)) for i, j in pairs)

    stabilizer = []
    for perm in permutations(range(5)):
        columns = tuple(steps[perm[i]] for i in range(4))
        if tuple(pullback(flux, columns) for flux in fluxes) == fluxes:
            stabilizer.append(perm)
            assert columns[2:] == basis[2:]
    assert set(stabilizer) == {(0, 1, 2, 3, 4), (1, 4, 2, 3, 0), (4, 0, 2, 3, 1)}
    assert tuple(torus((-2 * F(k, 3), -3 * F(k, 3))) for k in range(3)) == (
        ZERO, (F(1, 3), F(0)), (F(2, 3), F(0)))
    print("flux stabilizer:", stabilizer, "short-period actions with inversion: +I and -I")


def main():
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    source = run_path(str(HERE / (EXTENSION + ".py")))
    check_common_l(source)
    check_other_resonances(source)
    check_minimal_order_gaps(source)
    check_marked_isometries()
    print("All phase, cost, gap and symmetry checks passed using exact arithmetic.")


if __name__ == "__main__":
    main()
