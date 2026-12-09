"""Verify the bilateral Walsh coefficients and the fresh-packet schedules."""

from itertools import product
from pathlib import Path
import runpy


archive = Path(__file__).resolve().parent
base = runpy.run_path(str(archive / "native-hidden-address-bit-replay.py"))
sp = base["sp"]
basis = base["QUATERNION_BASIS"]
identity = base["IDENTITY"]
left = base["left"]
right = base["right"]
conjugate = base["conjugate"]


def coefficients(gates):
    return [
        sum(
            ((1 if axis == 0 else signs[axis - 1]) * gate for signs, gate in gates.items()),
            sp.zeros(4),
        ) / len(gates)
        for axis in range(4)
    ]


left_coefficients = coefficients(base["left_gates"])
right_coefficients = coefficients(base["right_gates"])
for a, b in product(range(4), repeat=2):
    selected = 4 * left_coefficients[a] * right_coefficients[b]
    assert selected == left(basis[a]) * right(conjugate(basis[b]))
    assert selected.T * selected == identity
    assert all(value in (-1, 0, 1) for value in selected)

for a, b in product(base["SIGN_TRIPLES"], repeat=2):
    left_mask, right_mask = (1, *a), (1, *b)
    expansion = sum(
        (left_mask[i] * right_mask[j] * left_coefficients[i] * right_coefficients[j]
         for i, j in product(range(4), repeat=2)),
        sp.zeros(4),
    )
    assert expansion == base["left_gates"][a] * base["right_gates"][b]


def schedule(exponents, total_slots):
    slots = [
        (axis, harmonic)
        for axis, exponent in enumerate(exponents, start=1)
        for harmonic in (() if exponent == 0 else
                         (exponent,) if exponent % 2 else (1, exponent - 1))
    ]
    return slots + [(0, 0)] * (total_slots - len(slots))


def prepare(exponents):
    demands = [sum(1 + (r % 2 == 0) for r in side if r) for side in exponents]
    packets = (max(demands) + 2) // 3
    assert packets in (1, 2)
    slots = 3 * packets
    a, b = (schedule(side, slots) for side in exponents)
    for selection, side in zip((a, b), exponents):
        assert tuple(sum(k for i, k in selection if i == p) for p in (1, 2, 3)) == side
    return packets, a, b


def packet_gain(a, b, start):
    gate = identity
    gain = 1
    for slot in range(start, start + 3):
        i, k = a[slot]
        j, l = b[slot]
        component = 4 * left_coefficients[i] * right_coefficients[j]
        gate = (component.T if slot % 3 == 1 else component) * gate
        for harmonic in (k, l):
            if harmonic:
                gain *= 2 * sp.sin(sp.pi * harmonic / 2) / (sp.pi * harmonic)
    seed = basis[0]
    ref = gate * seed
    assert (ref.T * gate * seed)[0] == 1
    return gain / 64


counts = {1: 0, 2: 0}
for exponents in product((0, 1, 2), repeat=6):
    if any(exponents):
        packets, _, _ = prepare((exponents[:3], exponents[3:]))
        counts[packets] += 1

for exponents in (((4, 3, 0), (2, 0, 1)), ((4, 2, 6), (3, 4, 2))):
    packets, a, b = prepare(exponents)
    gain = sp.prod(packet_gain(a, b, start) for start in range(0, 3 * packets, 3))
    assert gain != 0

assert sp.Integer(16)**6 * 2**24 / (sp.Integer(64)**2 * 16 * 2**6) == 2**26

print(f"PASS. All 64 literal gates and {sum(counts.values())} exponent patterns "
      f"({counts[1]} one-packet, {counts[2]} two-packet).")
