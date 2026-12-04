"""Replay marked-port tomography in the calibrated 64-address experiment.

Run beside waist-exchange-threshold.py with python-flint and assertions enabled.
Every matrix used for a rank calculation has integer entries. Each pair of spin
inputs may be scaled by a common positive factor without affecting its rank test.
"""
from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, fmpz_mat


calibration = run_path(str(Path(__file__).with_name("waist-exchange-threshold.py")))
spin_a, spin_b = calibration["SPIN_A"], calibration["SPIN_B"]
axes = [tuple(int(i == j) for i in range(4)) for j in range(4)]
gates = list(zip(*(calibration["outputs"](e) for e in axes)))
planes = list(combinations(range(4), 2))
addresses = range(64)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def wedge(a, b):
    return tuple(a[i]*b[j] - a[j]*b[i] for i, j in planes)


relative = {(i, j): tuple(dot(x, y) for x in gates[i] for y in gates[j])
            for i, j in combinations(addresses, 2)}
skew = {edge: tuple(u[4*i+j]-u[4*j+i] for i, j in planes) for edge, u in relative.items()}
exceptional = [edge for edge, values in skew.items() if not any(values)]
visible = [edge for edge, values in skew.items() if any(values)]
skew_classes = sorted({skew[edge] for edge in visible})
multiplicities = Counter(skew[edge] for edge in visible)


def missed_classes(setting):
    plane = wedge(*setting)
    return frozenset(c for c in skew_classes if dot(c, plane) == 0)


def parity(x):
    return (x >> 3).bit_count() % 2, (x & 7).bit_count() % 2


def incidence_blocks(nodes, edges, setting=None):
    weights = [1]*len(edges)
    if setting is not None:
        a, b = setting
        probe = tuple(x*y for x in a for y in b)
        weights = [dot(relative[e], probe) for e in edges]
    # The sum of all vertex rows is zero.
    return [[w*((i == v) - (j == v)) for (i, j), w in zip(edges, weights)] for v in nodes[:-1]]


def components():
    for group in product(range(2), repeat=2):
        nodes = [i for i in addresses if parity(i) == group]
        edges = [e for e in exceptional if e[0] in nodes]
        assert len(edges) == 72 and all(j in nodes for _, j in edges)
        yield nodes, edges


def certified_design(settings):
    assert not frozenset.intersection(*(missed_classes(pair) for pair in settings))
    for nodes, edges in components():
        matrix = incidence_blocks(nodes, edges)
        assert fmpz_mat(matrix).rank() == 15
        for pair in settings:
            matrix.extend(incidence_blocks(nodes, edges, pair))
        assert fmpz_mat(matrix).rank() == len(edges)


def common_rational_settings():
    rotors = [
        ((-16, -6, 4, 4), (-9, 6, 0, -2)),
        ((-21, 6, -6, -4), (-16, 6, -4, 4)),
        ((-10, -6, 2, -2), (-12, 0, -6, 4)),
        ((-9, 0, 2, 6), (-5, 2, 4, 2)),
    ]
    multiply = calibration["multiply"]
    for left, right in rotors:
        for q in (left, right):
            assert isqrt(dot(q, q))**2 == dot(q, q)
        conjugate = (right[0], *(-t for t in right[1:]))
        yield tuple(multiply(multiply(left, s), conjugate) for s in (spin_a, spin_b))


def apply_gate(pair, gate):
    images = []
    for spin in pair:
        image = [dot(row, spin) for row in zip(*gates[gate])]
        scale = gcd(*image)
        images.append(tuple(x//scale for x in image))
    if next(x for x in images[0] if x) < 0:
        images = [tuple(-x for x in vec) for vec in images]
    return tuple(images)


def apply_word(word):
    pair = (spin_a, spin_b)
    for gate in word:
        pair = apply_gate(pair, gate)
    return pair


def verify_native_minimum():
    words = [(), *((i,) for i in addresses), *product(addresses, repeat=2)]
    pool = {apply_word(word) for word in words}
    assert len(pool) == 72 and all(apply_gate(pair, i) in pool for pair in pool for i in addresses)
    by_mask = {}
    for pair in pool:
        by_mask.setdefault(missed_classes(pair), []).append(pair)
    assert len(by_mask) == 18 and all(len(group) == 4 for group in by_mask.values())

    nodes, edges = next(components())
    baseline = incidence_blocks(nodes, edges)
    weighted = {pair: incidence_blocks(nodes, edges, pair) for pair in pool}
    ranks = Counter()
    for count in range(1, 5):
        for masks in combinations(by_mask, count):
            missed = frozenset.intersection(*masks)
            if missed:
                total = sum(multiplicities[c] for c in missed) + len(exceptional)
                assert total > 5*63
                continue
            assert count == 4
            for selected in product(*(by_mask[mask] for mask in masks)):
                matrix = baseline.copy()
                for pair in selected:
                    matrix.extend(weighted[pair])
                ranks[fmpz_mat(matrix).rank()] += 1
    assert ranks == {68: 9216, 69: 9216}
    certified_design([apply_word(w) for w in ((22,), (21,), (0, 8), (8, 36), (0, 10))])
    print("First-component ranks for four native settings covering every skew edge:", dict(sorted(ranks.items())))


def one_arm_tag():
    masses = calibration["invisible_pairing_masses"]()
    edges = calibration["INVISIBLE_SUPPORT"]
    a, b = (calibration["outputs"](s) for s in (spin_a, spin_b))
    den = calibration["COST_DEN"]
    charge = [arb(0) for _ in addresses]
    for (i, j), mass in zip(edges, masses, strict=True):
        charge[i] += mass*dot(a[i], b[j])/den
        charge[j] -= mass*dot(a[j], b[i])/den
    # At 57 the incoming and outgoing masses coincide by balance. Their
    # coefficients agree exactly in both orientations.
    incident = [(i, j) for i, j in edges if 57 in (i, j)]
    assert set(incident) == {(32, 57), (57, 50)}
    assert {dot(a[i], b[j]) for e in incident for i, j in (e, e[::-1])} == {-5689192}
    assert [i for i, x in enumerate(charge) if x.contains(0)] == [57]
    mask = sum(1 << i for i, x in enumerate(charge) if x > 0)
    assert mask == 0x9116651f54681ce1
    optimum = sum(x for x in charge if x > 0)
    raw = [abs(sum(x for i, x in enumerate(charge) if i & bit))
           for bit in (32, 16, 8, 4, 2, 1)]
    assert all(raw[3] > x for i, x in enumerate(raw) if i != 3)
    assert arb("0.08961457") < optimum < arb("0.08961458")
    assert arb("0.04142042") < raw[3] < arb("0.04142043")
    print("Zero 660, best first-arm Boolean and raw-bit tag TV:", optimum.str(18), raw[3].str(18))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to verify the certificates.")
    assert len(visible) == 1728 and len(exceptional) == 288
    assert all(((i ^ j) >> 3).bit_count() == ((i ^ j) & 7).bit_count() == 2 for i, j in exceptional)
    assert fmpz_mat([list(sum(gate, ())) for gate in gates]).rank() == 16
    assert all(sum(gate[i][i] for i in range(4)) == 4 for gate in gates)
    one_arm_tag()
    certified_design(list(common_rational_settings()))
    verify_native_minimum()
    print("Minimum spin settings with varying shared tags: four rational common rotations, five native words.")
