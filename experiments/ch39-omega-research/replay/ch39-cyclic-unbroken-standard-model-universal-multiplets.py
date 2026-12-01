#!/usr/bin/env python3
"""Replay the fifth-root classification and the sharp one-loop spread."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LIFT = "ch39-cyclic-lift-of-full-twisted-fermion-bundles"
FLAT = "ch39-flat-collision-three-gauge-threshold"
SOURCE_HASHES = {
    f"{LIFT}.md": "9ed3f228e4d08448cebdfd8dd81ce69eaddafcc0f8e5dac5a8992776716e5e2d",
    f"{LIFT}.py": "fbc021038da55ecd562979005c0e03d82eb0ecd23acec559c25421dd954e77b7",
    f"{FLAT}.py": "7bf659c9787ee43b767ce82b905c056355115bc419a3e1ba7d77ce6a08479354",
    "ch39-uniform-collision-gauge-window-on-interior.md":
        "c0fb8d8266de7a706451937fea380ec3ac4065c50f611620eaadb5fdd7322255",
    "ch39-global-finite-energy-dirac-threshold-window.md":
        "a681820d4bd909a3f8caa3cf914bc4f9c0253ddd229e1dfff3503941dd0de9f1",
}
ROOTS = range(5)
NAMES = ("Q", "U", "D", "L", "E")
SM_BETA = (F(41, 10), -F(19, 6), -F(7))
G = tuple(map(F, ("0.467453", "0.63811", "1.0583")))
HALF_WIDTHS = tuple(map(F, ("0.000027", "0.00003", "0.0030")))


def fixed_geometry():
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    lift = run_path(str(HERE / f"{LIFT}.py"))
    for name, expected in lift["SOURCE_HASHES"].items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    family = run_path(str(HERE / f"{lift['FAMILY']}.py"))
    spectrum = run_path(str(HERE / f"{lift['COLLISION']}.py"))
    fixed, characters = lift["fixed_characters"](family)
    spins = tuple(tuple(F(bit, 2) for bit in row) for row in spectrum["SPINS"])
    fields = tuple(row for row in spectrum["source_fields"]() if row[1])
    assert tuple(name for name, _, _ in fields) == NAMES
    for character in characters:
        assert [spin for spin in spins if fixed(tuple(map(sum, zip(spin, character))))] == [
            (0, 0, 0, 0)
        ]
    return {name: charge for name, charge, _ in fields}, fixed, spectrum["SHORT"]


def field_exponents(color, weak):
    # Eigenvalues of the defining blocks are encoded as powers of one primitive root.
    return {
        "Q": tuple((c + w) % 5 for c, w in product(color, weak)),
        "U": tuple(sum(pair) % 5 for pair in combinations(color, 2)),
        "D": tuple(-c % 5 for c in color),
        "L": tuple(-w % 5 for w in weak),
        "E": (sum(weak) % 5,),
    }


def multiplicities(exponents):
    return tuple(sorted(Counter(exponents).values(), reverse=True))


def check_holonomy(charges):
    profiles = Counter()
    central = set()
    for color in combinations_with_replacement(ROOTS, 3):
        for weak in combinations_with_replacement(ROOTS, 2):
            if (sum(color) + sum(weak)) % 5:
                continue
            fields = field_exponents(color, weak)
            assert Counter(fields["Q"] + fields["U"] + fields["E"]) == Counter(
                sum(pair) % 5 for pair in combinations(color + weak, 2)
            )
            assert Counter(fields["D"] + fields["L"]) == Counter(
                -value % 5 for value in color + weak
            )
            # D and L recover both defining blocks from their inverse characters.
            assert tuple(sorted(-key % 5 for key in fields["D"])) == color
            assert tuple(sorted(-key % 5 for key in fields["L"])) == weak
            color_type, weak_type = multiplicities(color), multiplicities(weak)
            dimension = sum(size**2 for size in color_type + weak_type) - 1
            profiles[color_type, weak_type, dimension] += 1
            if dimension == 12:
                h = (color[0] + weak[0]) % 5
                assert color == (-2 * h % 5,) * 3 and weak == (3 * h % 5,) * 2
                assert all(set(fields[name]) == {charge * h % 5}
                           for name, charge in charges.items())
                assert all(set(fields[name]) == {h} for name in ("Q", "U", "E"))
                assert all(set(fields[name]) == {2 * h % 5} for name in ("D", "L"))
                central.add(h)
    expected = {
        ((3,), (2,), 12): 5,
        ((3,), (1, 1), 10): 10,
        ((2, 1), (2,), 8): 20,
        ((2, 1), (1, 1), 6): 40,
        ((1, 1, 1), (2,), 6): 10,
        ((1, 1, 1), (1, 1), 4): 20,
    }
    assert profiles == expected and central == set(ROOTS)
    print("5 central classes: Q,U,E -> j; D,L -> 2j (mod 5); spin = 0000")
    for (color, weak, dimension), count in expected.items():
        print(f"color={color}, weak={weak}: dim={dimension}, classes={count}")


def check_beta(charges):
    dimensions = ((3, 2), (3, 1), (3, 1), (1, 2), (1, 1))
    beta = {}
    for (name, charge), (color, weak) in zip(charges.items(), dimensions, strict=True):
        beta[name] = (F(charge**2 * color * weak, 45),
                      F(2 * color, 3) if weak == 2 else F(0),
                      F(2 * weak, 3) if color == 3 else F(0))
    assert tuple(beta.values()) == (
        (F(2, 15), 2, F(4, 3)), (F(16, 15), 0, F(2, 3)),
        (F(4, 15), 0, F(2, 3)), (F(2, 5), F(2, 3), 0), (F(4, 5), 0, 0),
    )
    assert tuple(map(sum, zip(beta["Q"], beta["U"], beta["E"]))) == (2, 2, 2)
    assert tuple(map(sum, zip(beta["D"], beta["L"]))) == (F(2, 3),) * 3
    print("Dirac beta sums: 10 -> (2,2,2); bar5 -> (2/3,2/3,2/3)")
    return beta


def log_bounds(value):
    # log(value) = 2 atanh(x); bound the positive tail by a geometric series.
    assert 1 <= value <= 2
    x = (value - 1) / (value + 1)
    terms = 28
    lower = 2 * sum(x**(2 * k + 1) / (2 * k + 1) for k in range(terms))
    tail = 2 * x**(2 * terms + 1) / ((2 * terms + 1) * (1 - x**2))
    return lower, lower + tail


def assert_interval(lower, value_lo, value_hi, upper):
    assert F(lower) < value_lo <= value_hi < F(upper), (lower, upper)


def check_running(pi_lo, pi_hi, beta, charges, fixed, short):
    b12 = SM_BETA[0] - SM_BETA[1]
    b23 = SM_BETA[1] - SM_BETA[2]
    span = b12 + b23
    assert (b12, b23, span) == (F(109, 15), F(23, 6), F(111, 10))
    log2_lo, log2_hi = log_bounds(F(2))
    log5_4_lo, log5_4_hi = log_bounds(F(5, 4))
    log10_lo = 3 * log2_lo + log5_4_lo
    log10_hi = 3 * log2_hi + log5_4_hi
    a1, a2, a3 = (1 / coupling**2 for coupling in G)
    j_hat = b23 * (a1 - a2) - b12 * (a2 - a3)
    assert j_hat < 0
    assert_interval("-40.58190070120", 4 * pi_hi * j_hat,
                    4 * pi_lo * j_hat, "-40.58190070118")
    assert_interval("3.65602709019", -4 * pi_lo * j_hat / span,
                    -4 * pi_hi * j_hat / span, "3.65602709021")
    # This representative saturates the affine bound, up to any common shift.
    spread_hat = -j_hat / span
    witness = (0, spread_hat, 0)
    assert sum(x * w for x, w in zip(witness, (b23, -span, b12))) == j_hat
    roots = ((a1 - a2) / b12, (a1 - a3) / span, (a2 - a3) / b23)
    assert roots[0] < roots[1] < roots[2]
    root_lo, root_hi = (8 * pi**2 * roots[1] for pi in (pi_lo, pi_hi))
    assert_interval("14.37933380423", 3 + root_lo / log10_hi,
                    3 + root_hi / log10_lo, "14.37933380425")
    # Compare with log(2 * 10**11 * r) for two rational bounds on r.
    e_lo = log_bounds(F("1.19757799815"))[1] + log2_hi + 11 * log10_hi
    e_hi = log_bounds(F("1.19757799820"))[0] + log2_lo + 11 * log10_lo
    assert e_lo < root_lo <= root_hi < e_hi
    minimum = a1 - SM_BETA[0] * roots[1]
    assert minimum == a3 - SM_BETA[2] * roots[1]
    assert a2 - SM_BETA[1] * roots[1] - minimum == spread_hat
    assert_interval("40.41110081092", 4 * pi_lo * minimum,
                    4 * pi_hi * minimum, "40.41110081095")
    for signs in product((-1, 1), repeat=3):
        a, b, c = (1 / (g + sign * step)**2
                   for g, sign, step in zip(G, signs, HALF_WIDTHS, strict=True))
        spread = (b12 * (b - c) - b23 * (a - b)) / span
        t13 = (a - c) / span
        assert_interval("3.609", 4 * pi_lo * spread, 4 * pi_hi * spread, "3.703")
        assert_interval("14.361", 3 + 8 * pi_lo**2 * t13 / log10_hi,
                        3 + 8 * pi_hi**2 * t13 / log10_lo, "14.397")
    print("center J0 in (-40.58190070120,-40.58190070118)")
    print("sharp spread in (3.65602709019,3.65602709021)")
    print("unique minimum: mu/GeV in (239515599630000,239515599640000)")
    print("SM inverse coupling at the outer crossing in (40.41110081092,40.41110081095)")
    print("input box: minimum spread in (3.609,3.703); log10(mu/GeV) in (14.361,14.397)")

    half_short = tuple(F(entry, 2) % 1 for entry in short)
    two_blocks = {name: tuple((1 + q) * entry % 1 for entry in half_short)
                  for name, q in charges.items()}
    assert {name for name, theta in two_blocks.items() if fixed(theta)} == {"Q", "L"}
    odd_beta = tuple(map(sum, zip(beta["Q"], beta["L"])))
    p = (5, 3, -8)
    j = (b23, -span, b12)
    assert sum(p) == sum(j) == 0
    assert sum(x * y for x, y in zip(p, odd_beta)) == 0
    assert sum(x * y for x, y in zip(j, odd_beta)) == -F(268, 15)
    assert sum(x * y for x, y in zip(p, SM_BETA)) == 67
    assert sum(x * y for x, y in zip(j, SM_BETA)) == 0
    log_crossing = (5 * a1 + 3 * a2 - 8 * a3) / 67
    assert_interval("14.8260380051", 3 + 8 * pi_lo**2 * log_crossing / log10_hi,
                    3 + 8 * pi_hi**2 * log_crossing / log10_lo, "14.8260380053")
    exposure = -j_hat / F(268, 15)
    assert_interval("14.2714702735", 8 * pi_lo**2 * exposure,
                    8 * pi_hi**2 * exposure, "14.2714702737")
    print("flavor-only at d=1/2, spin=0011: Q,L fixed; U,D,E move")
    print("flavor-only crossing needs log10(mu/GeV) in (14.8260380051,14.8260380053)")
    print("flavor-only crossing needs W_odd-W_even in (14.2714702735,14.2714702737)")


def main():
    charges, fixed, short = fixed_geometry()
    check_holonomy(charges)
    beta = check_beta(charges)
    flat = run_path(str(HERE / f"{FLAT}.py"))
    flat["check_constants"]()
    check_running(flat["PI_LO"], flat["PI_HI"], beta, charges, fixed, short)


if __name__ == "__main__":
    main()
