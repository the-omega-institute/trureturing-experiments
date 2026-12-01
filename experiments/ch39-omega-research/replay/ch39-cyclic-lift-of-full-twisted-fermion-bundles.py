#!/usr/bin/env python3
"""Replay the exact C5 character and Standard Model trace calculations."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
FAMILY = "ch39-cyclic-serre-family-characters-and-ckm"
COLLISION = "ch39-instantonic-collision-twist-spectrum"
SOURCE_HASHES = {
    f"{FAMILY}.py": "2a3f3e0bd8fe20c45134288d828834c50f4239eb5481db212779dd830b04c395",
    f"{COLLISION}.py": "bb4d3b5bbe69069643aa52f867a647919edae99a1e028051265355424b25c739",
    "ch39-metric-serre-three-charge-self-dual-bundle.py":
        "39bf55ed3dd7592749bbf38e450bf09604cb18a728d73e84c17f4b4428f225df",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
}


def mod_one(character):
    return tuple(angle % 1 for angle in character)


def fixed_characters(family):
    shift = family["SHIFT"]
    family["check_geometry"]()  # Includes det(g^k - 1) = 5 for each k = 1,...,4.

    def fixed(character):
        pulled_back = family["transform"](tuple(zip(*shift)), character)
        return mod_one(pulled_back) == mod_one(character)

    # Multiplication by det(g - 1) kills every fixed character, by the adjugate.
    invariant = {row for row in product((F(k, 5) for k in range(5)), repeat=4)
                 if fixed(row)}
    assert invariant == {(F(k, 5),) * 4 for k in range(5)}
    return fixed, invariant


def check_short_line(fixed, invariant, spins, short, fields):
    zero = (0,) * 4
    half = (0, 0, F(1, 2), F(1, 2))
    assert {spin for spin in spins if fixed(spin)} == {zero}
    assert short == (0, 0, 1, -1)

    def total(spin, shift, charge):
        return mod_one(a + charge * b for a, b in zip(spin, shift, strict=True))

    allowed = None
    for name, charge, _ in fields:
        # Coordinate 3 has short-line coefficient 1. Equating it to the
        # third coordinate of each fixed character gives all candidate d.
        candidates = {(spin, ((character[2] - spin[2] + k) / charge) % 1)
                      for spin, character, k in product(spins, invariant, range(abs(charge)))}
        lifted = {(spin, d) for spin, d in candidates
                  if fixed(total(spin, (d * entry for entry in short), charge))}
        expected = {(spin, F(2 * k + bit, 2 * abs(charge)))
                    for k in range(abs(charge))
                    for bit, spin in enumerate((zero, half))}
        assert lifted == expected, name
        print(f"{name} q={charge}: {len(lifted)} pairs (sigma,d)")
        allowed = lifted if allowed is None else allowed & lifted
    assert allowed == {(zero, 0)}

    short_example = tuple(F(entry, 7) for entry in short)
    assert not fixed(short_example)
    for character in invariant:
        extra = mod_one(angle - native for angle, native in zip(character, short_example, strict=True))
        assert not fixed(extra)
        combined = mod_one(a + b for a, b in zip(extra, short_example, strict=True))
        assert combined == character
        assert all(fixed(total(zero, combined, charge)) for _, charge, _ in fields)
    print("simultaneous native lift: sigma=0000, d=0")
    print("extra flat hypercharge at d=1/7: 5 fixed totals")


def check_sm(fields):
    charges = {name: charge for name, charge, _ in fields}
    assert charges["D"] - charges["Q"] == 1
    assert charges["D"] - charges["U"] == charges["E"] == 6
    assert charges["Q"] == -charges["D"] - charges["L"]
    # Color-center exponent, weak-center exponent, representation dimensions.
    factors = {"Q": (1, 1, 3, 2), "U": (-1, 0, 3, 1), "D": (-1, 0, 3, 1),
               "L": (0, 1, 1, 2), "E": (0, 0, 1, 1)}
    partial = (F(1, 2),) * len(fields)
    for color, weak, hypercharge in product(range(3), range(2), range(1, 12, 2)):
        phases = mod_one(F(color * factors[name][0], 3) + F(weak * factors[name][1], 2)
                         + F(hypercharge * charge, 12) for name, charge, _ in fields)
        assert phases[-1] == F(1, 2)
        assert (phases[1] - phases[2]) % 1 == F(1, 2)
        assert phases != partial

    beta_rows = []
    for name, charge, _ in fields:
        _, _, color_dim, weak_dim = factors[name]
        beta_rows.append((F(charge**2 * color_dim * weak_dim, 45),
                          F(2 * color_dim, 3) if weak_dim == 2 else 0,
                          F(2 * weak_dim, 3) if color_dim == 3 else 0))
    assert tuple(map(sum, zip(*beta_rows))) == (F(8, 3),) * 3
    b12, b23 = F(109, 15), F(23, 6)
    projected = tuple(b23 * (a - b) - b12 * (b - c) for a, b, c in beta_rows)
    assert projected == (-12, F(134, 15), F(88, 15), F(-88, 15), F(46, 15))
    assert sum(projected) == 0
    a1, a2, a3 = (1 / F(coupling)**2 for coupling in ("0.467453", "0.63811", "1.0583"))
    assert b23 * (a1 - a2) - b12 * (a2 - a3) < 0  # This is J0/(4*pi).
    print("SM center: 0 common fermion minus signs among 36 candidates")
    print("universal Dirac tower: sum(b1,b2,b3)=(8/3,8/3,8/3), Delta J=0, J0<0")


def main():
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    family = run_path(str(HERE / f"{FAMILY}.py"))
    collision = run_path(str(HERE / f"{COLLISION}.py"))
    fields = tuple(row for row in collision["source_fields"]() if row[1])
    assert tuple(row[0] for row in fields) == ("Q", "U", "D", "L", "E")
    spins = tuple(tuple(F(bit, 2) for bit in bits) for bits in collision["SPINS"])
    fixed, invariant = fixed_characters(family)
    print("fixed flat characters: j*(1,1,1,1)/5, j=0,...,4")
    check_short_line(fixed, invariant, spins, collision["SHORT"], fields)
    check_sm(fields)


if __name__ == "__main__":
    main()
