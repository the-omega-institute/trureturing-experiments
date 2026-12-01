#!/usr/bin/env python3
"""Exact shifted-lattice spectrum of the conditional cyclic Serre limit."""

from argparse import ArgumentParser
from ast import Assign, Name, literal_eval, parse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = "ch39-three-chiral-vectorlike-resonance-extension"
COLLISION = "ch39-cyclic-serre-integer-phase-bubbling.py"
SOURCE_HASHES = {
    f"{SOURCE}.md": "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    f"{SOURCE}.py": "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-native-nonabelian-instanton-three-modes.md":
        "4fc117aa8156f521cc03b3fdb782bf1bbfa5f02b196ecb3bc101f5c21fed5c31",
    "ch39-cyclic-serre-phase-exception-set.md":
        "cbb8022c53f5b4b7473b87b2d6752fea58cfd3f0440b1d4b5fc324f4254e9c83",
    COLLISION: "8a9e6487c57381a70ee6347367d1a036a3562f4c2f0c0ec9b75510edc7232ef9",
}
STEPS = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))
SHORT = (0, 0, 1, -1)
SPINS = tuple(product((0, 1), repeat=4))


def norm_squared(vector):
    return sum(x * x for x in vector) + sum(vector)**2


def projected_squared(u, v, w):
    return u*u + v*v + w*w/2 + (u + v + w)**2


def balanced(x):
    return (x + F(1, 2)) % 1 - F(1, 2)


def shifted_grid(shift, bounds_squared):
    # If c is balanced then |n+c| <= sqrt(B) implies |n| <= floor(sqrt(B))+1.
    bounds = [isqrt(bound.numerator // bound.denominator) + 1 for bound in bounds_squared]
    grid = product(*(range(-bound, bound + 1) for bound in bounds))
    for n in grid:
        yield tuple(x + y for x, y in zip(n, shift))


def spin_minimum(j, bits, charged):
    u, v, b3, b4 = (F(j, 5) + F(bit, 2) for bit in bits)
    if charged:
        shift = tuple(map(balanced, (u, v, b3+b4)))
        trial = projected_squared(*shift)
        return min(projected_squared(*a) for a in shifted_grid(shift, (trial, trial, 2*trial)))
    shift = tuple(map(balanced, (u, v, b3, b4)))
    trial = norm_squared(shift)
    return min(map(norm_squared, shifted_grid(shift, (trial,) * 4)))


def shell_counts(j, bits, charge, d, radius_squared):
    counts = Counter()
    for sign in (-1, 1):
        shift = tuple(
            balanced(F(sign*j, 5) + F(bit, 2) + charge*d*e)
            for bit, e in zip(bits, SHORT)
        )
        for momentum in shifted_grid(shift, (radius_squared,) * 4):
            energy = norm_squared(momentum)
            if energy <= radius_squared:
                counts[energy] += 2
    return dict(sorted(counts.items()))


def source_fields():
    tree = parse((HERE / f"{SOURCE}.py").read_text(encoding="utf-8"))
    for node in tree.body:
        if isinstance(node, Assign) and any(
            isinstance(target, Name) and target.id == "FIELDS" for target in node.targets
        ):
            return literal_eval(node.value)
    raise AssertionError("FIELDS is missing from the pinned source")


def check_fixed_characters():
    t = tuple(F(k, 5) for k in (4, 3, 2, 1))
    f = ((0, 0, 1, -1), (0, 0, 0, 1), (-1, 0, 0, 0), (1, -1, 0, 0))
    pairings = tuple(sum(t[k]*f[k][i] for k in range(4)) for i in range(4))
    assert pairings == (F(-1, 5), F(-1, 5), F(4, 5), F(-1, 5))
    assert tuple(x % 1 for x in pairings) == (F(4, 5),) * 4
    # R cycles the columns (e1, e2, e3, e4, -1). Equality on the five
    # steps suffices for a character to be fixed.
    steps = (*STEPS, (-1,)*4)
    for j in range(5):
        values = {F(j*sum(step), 5) % 1 for step in steps}
        assert values == {F(j, 5)}
    print("polarization f(T,e_i)=(-1,-1,4,-1)/5; P gives j=1 up to inverse")


def check_gaps(fields):
    # Rows count the first two antiperiodic directions. Columns are the
    # parity of the last two. The displayed integers use denominator 40.
    charged_table = {1: ((12, 7), (12, 7), (12, 27)),
                     2: ((28, 23), (8, 23), (8, 3))}
    neutral_table = {1: (16, 6, 6, 16, 16), 2: (24, 14, 14, 4, 4)}
    expected_shells = {
        1: {F(7, 40): 2, F(27, 40): 4},
        2: {F(3, 40): 2, F(23, 40): 4},
    }
    witnesses = {
        1: ((0, 0, 1, 0), (0, 0, -1, 0), (4, 4, -1, -1)),
        2: ((1, 1, 1, 0), (-1, -1, -1, 0), (-2, -2, 3, 3)),
    }
    for j in (1, 2):
        charged = {}
        neutral = {}
        for bits in SPINS:
            charged[bits] = spin_minimum(j, bits, True)
            neutral[bits] = spin_minimum(j, bits, False)
            assert charged[bits] * 40 == charged_table[j][sum(bits[:2])][sum(bits[2:]) % 2]
            assert neutral[bits] * 20 == neutral_table[j][sum(bits)]
        least_charged = min(charged.values())
        least_neutral = min(neutral.values())
        bits, n, vector = witnesses[j]
        for name, charge, _ in fields:
            if charge == 0:
                neutral_bits = (1, 0, 0, 0) if j == 1 else (1, 1, 1, 1)
                shells = shell_counts(j, neutral_bits, 0, F(0), least_neutral)
                assert list(shells) == [least_neutral], name
                continue
            d = (F(1, 4) / charge) % 1
            momentum = tuple(
                z + F(j, 5) + F(bit, 2) + e*F(1, 4)
                for z, bit, e in zip(n, bits, SHORT)
            )
            assert momentum == tuple(F(x, 20) for x in vector)
            assert norm_squared(momentum) == least_charged
            assert list(shell_counts(j, bits, charge, d, least_charged)) == [least_charged], name
        print(f"j={j}: charged={least_charged}, neutral={least_neutral}; witness p={vector}/20")
        print(f"j={j}: charged spin table /40={charged_table[j]}; neutral /20={neutral_table[j]}")
        shells = shell_counts(j, bits, 1, F(1, 4), F(1))
        assert shells == expected_shells[j]
        print("q=1, d=1/4, m^2/M_KK^2 <= 1:", format_shells(shells))


def format_shells(shells):
    return ", ".join(f"{energy}:{count}" for energy, count in shells.items()) or "(empty)"


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--radius-squared", type=F, help="print all shells up to this value")
    parser.add_argument("--j", type=int, choices=(1, 2), default=1)
    parser.add_argument("--spin", choices=tuple("".join(map(str, s)) for s in SPINS), default="0000")
    parser.add_argument("--charge", type=int, default=1)
    parser.add_argument("--d", type=F, default=F(0), help="short-line angle (e.g. --d=-1/16)")
    args = parser.parse_args()
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    if args.radius_squared is not None:
        if args.radius_squared < 0:
            parser.error("--radius-squared must be nonnegative")
        print(format_shells(shell_counts(
            args.j, tuple(map(int, args.spin)), args.charge, args.d, args.radius_squared
        )))
        return
    run_path(str(HERE / COLLISION), run_name="__main__")
    check_fixed_characters()
    fields = source_fields()
    assert tuple(charge for _, charge, _ in fields) == (1, -4, 2, -3, 6, 0)
    check_gaps(fields)


if __name__ == "__main__":
    main()
