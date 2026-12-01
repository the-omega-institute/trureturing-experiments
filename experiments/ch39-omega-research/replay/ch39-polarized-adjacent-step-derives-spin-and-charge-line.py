#!/usr/bin/env python3
"""Replay the polarization, half-character classification, and crossing bounds."""

from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb


HERE = Path(__file__).resolve().parent
FIXED = "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test"
MARKING = "ch39-minimum-cyclic-marking-weierstrass-selection"
OBSTRUCTION = "ch39-equivariant-low-spectrum-spin-gauge-obstruction"
SHORT = "ch39-hypercharge-from-native-short-flavor-line"
SOURCES = {
    f"{FIXED}.md": "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
    f"{FIXED}.py": "57206dc38c2cb87320a221101c19550680a1054c374e827ef1b48709434d4957",
    f"{MARKING}.md": "8dcf8809555ac1b42f97d0ec11d03e99d4f4d26b245e1c7dc4492238dac8f56b",
    f"{MARKING}.py": "398b4b33fa262bd890cc940d76b9a3c2b700e3dd54d71245310530bb545060d7",
    f"{OBSTRUCTION}.md": "53d4b53234c5c851bcf2c6b5b442be15d6e637b2f028d3abd8e56c146b407b3c",
    f"{SHORT}.md": "b2bfcb9d5ac4953c386a2717c0fe680da7f23cc74011e59bb585ad45223e7435",
}


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def rotate(values, power):
    return values[power:] + values[:power]


def balanced_minimum(periods):
    """Exact minimum on five lifts whose sum is zero."""
    residues = sorted(value % 1 for value in periods)
    total = sum(residues)
    assert total.denominator == 1
    cut = len(residues) - int(total)
    lifts = residues[:cut] + [value - 1 for value in residues[cut:]]
    assert sum(lifts) == 0
    return dot(lifts, lifts)


def check_marked_characters(steps, form, norm_squared, fields):
    def contraction(vector):
        return tuple(dot(vector, column) for column in zip(*form, strict=True))

    original = contraction(steps[0])
    assert original == (0, 0, 1, -1)
    expected = (
        (0, 0, 1, 0),
        (-1, 0, 0, 1),
        (0, -1, 0, 0),
        (1, 0, -1, 0),
        (0, 1, 0, -1),
    )
    characters = set()
    for i, step in enumerate(steps):
        marking = tuple(a + b for a, b in zip(step, steps[(i + 1) % 5], strict=True))
        ell = contraction(marking)
        assert ell == expected[i] and norm_squared(ell) == 2
        periods = tuple(dot(ell, point) for point in steps)
        assert sorted(periods) == [-1, 0, 0, 0, 1]
        positive, negative = steps[periods.index(1)], steps[periods.index(-1)]
        metric_dual = tuple(a - b for a, b in zip(positive, negative, strict=True))
        assert metric_dual == tuple(value + sum(ell) for value in ell)
        rotated = rotate((0, 0, 1, 0, -1), (5 - i) % 5)
        assert periods == rotated
        bits = tuple(value % 2 for value in periods)
        assert bits[:4] not in ((0, 0, 0, 0), (0, 0, 1, 1))
        assert not any(a and b for a, b in zip(bits, rotate(bits, 1), strict=True))
        for _, q, _ in fields:
            assert tuple(F((1 + q) * value, 2) % 1 for value in periods) == tuple(
                F((1 - q % 2) * bit, 2) for bit in bits
            )
        characters.add(bits)
        print(f"w{i + 1}: ell={ell}, periods={periods}, spin={''.join(map(str, bits[:4]))}")

    old_periods = tuple(dot(original, point) for point in steps)
    old_bits = tuple(value % 2 for value in old_periods)
    assert characters.isdisjoint(rotate(old_bits, k) for k in range(5))
    # The old short magnetic form is e^1 ^ e^2. Compare the metric-dual loops
    # and record their evaluations against the two fixed flat clock covectors.
    old_loop = tuple(value + sum(original) for value in original)
    new_loop = tuple(value + sum(expected[0]) for value in expected[0])
    assert old_loop == (0, 0, 1, -1) and new_loop == (1, 1, 2, 1)
    assert old_loop[:2] == (0, 0) and new_loop[:2] == (1, 1)
    assert old_loop[2:] == (1, -1) and new_loop[2:] == (2, 1)
    assert F(new_loop[0] * new_loop[1], 2) == F(1, 2)
    assert dot(expected[0], (3, 0, 1, 1)) == 1
    assert dot(original, (3, 0, 1, 1)) == 0
    print("native loop: d=x-y; metric-dual replacement: 2x+y plus magnetic phase")
    return characters


def check_half_characters(steps, form, characters):
    t = tuple(F(k, 5) for k in (4, 3, 2, 1))
    assert {dot(t, tuple(dot(row, step) for row in form)) % 1 for step in steps} == {F(4, 5)}
    expected_flat = {
        0: (0, F(4, 5), F(6, 5)),
        2: (F(1, 2), F(3, 10), F(7, 10)),
        4: (1, F(4, 5), F(1, 5)),
    }
    expected_rotations = {
        (0, False): (0, 0),
        (2, False): (F(1, 2), 1),
        (2, True): (1, F(1, 2)),
        (4, False): (F(1, 2), F(1, 2)),
    }
    classes = defaultdict(list)
    for head in product(range(2), repeat=4):
        bits = (*head, sum(head) % 2)
        theta = tuple(F(bit, 2) for bit in bits)
        gaps = []
        for k in (1, 2):
            rotated = rotate(theta, k)
            plus, minus = (
                balanced_minimum(tuple(a + sign * b for a, b in zip(rotated, theta, strict=True)))
                for sign in (1, -1)
            )
            xor_weight = sum(a != b for a, b in zip(bits, rotate(bits, k), strict=True))
            assert plus == minus == F(xor_weight, 4)
            gaps.append(plus)
        weight = sum(bits)
        assert tuple(gaps) == expected_rotations[weight, bits in characters]
        classes[tuple(gaps)].append("".join(map(str, head)))
        for sign, j in product((1, -1), range(3)):
            flat = tuple(value + F(sign * j, 5) for value in theta)
            assert balanced_minimum(flat) == expected_flat[weight][j]

    assert sorted(map(len, classes.values())) == [1, 5, 5, 5]
    for (first, second), spins in classes.items():
        print(f"k=1,2 squared gaps {first},{second}: {' '.join(spins)}")
    for weight, gaps in expected_flat.items():
        print(f"flat weight {weight}, j=0,1,2 squared minima: {','.join(map(str, gaps))}")


def check_stronger_bounds():
    gap = arb(1) / 16
    time = arb(4)
    b2 = (time * gap).exp() * (1 + 2 / (time.exp() - 1))**4
    assert b2 < arb(3) / 2
    assert 4 * gap / (2 - b2) < arb(1) / 2
    print("all 15 nonzero half-characters: smooth even gap > 1/16")

    for minimum, upper in ((F(1, 16), "3e-22"), (F(1, 5), "1e-69"),
                           (F(3, 10), "1e-104"), (F(1, 2), "1e-170")):
        g = arb(minimum.numerator) / minimum.denominator
        tail = 50 * (-799 * g).exp() / (800 * g)
        assert tail < arb(upper)
        print(f"finite-window weight for squared gap {minimum} < {upper}")


def main():
    for name, digest in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    fixed = run_path(str(HERE / f"{FIXED}.py"))
    fixed["main"]()
    marking = run_path(str(HERE / f"{MARKING}.py"))
    marking["main"]()
    geometry = run_path(str(HERE / marking["HALF_STEP"]))
    arithmetic = run_path(str(HERE / marking["ARITHMETIC"]))
    spectrum = run_path(str(HERE / fixed["SPECTRUM"]))
    steps = geometry["STEPS"]
    form = marking["alternating_matrix"](geometry["F"], arithmetic["PAIRS"])
    characters = check_marked_characters(steps, form, spectrum["norm_squared"],
                                         spectrum["source_fields"]())
    check_half_characters(steps, form, characters)
    check_stronger_bounds()


if __name__ == "__main__":
    main()
