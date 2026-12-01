#!/usr/bin/env python3
"""Exact arithmetic checks for the periodic heavy-doublet certificate."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import factorial
from pathlib import Path


def cl(columns, vector):
    index, coefficient = vector
    target, factor = columns[index]
    return target, factor * coefficient


def verify_clifford():
    # Exterior basis 1, e1, e2, e1^e2. Python complex arithmetic here
    # involves only exact operations on Gaussian integers of modulus one.
    gamma = (
        ((1, 1), (0, 1), (3, 1), (2, 1)),
        ((1, 1j), (0, -1j), (3, 1j), (2, -1j)),
        ((2, 1), (3, -1), (0, 1), (1, -1)),
        ((2, 1j), (3, -1j), (0, -1j), (1, 1j)),
    )
    for g, h in product(range(4), repeat=2):
        for index in range(4):
            vector = (index, 1)
            target, left = cl(gamma[g], cl(gamma[h], vector))
            other, right = cl(gamma[h], cl(gamma[g], vector))
            assert target == other and left + right == 2 * (g == h)
            if g == h:
                assert target == index

    # The real matrix in the anti-unitary J, on exterior degrees 0, 1, 2.
    reality = ((3, 1), (2, 1), (1, -1), (0, -1))
    for index in range(4):
        assert cl(reality, cl(reality, (index, 1))) == (index, -1)
        for matrix in gamma:
            a, value = cl(matrix, (index, 1))
            left = cl(reality, (a, value.conjugate()))
            assert left == cl(matrix, cl(reality, (index, 1)))

    assert cl(gamma[0], (3, 1)) == (2, 1)
    assert cl(gamma[2], (0, 1)) == (2, 1)
    return {"direct_spin_overlap": 0, "J_squared": -1}


def verify_landau_and_remainder():
    flux_x, flux_z = 6, 18
    k_x, k_z = flux_x - 1, flux_z - 1
    labels = list(product(range(flux_x), range(flux_z)))
    mates = {
        (r, s): ((k_x - r) % flux_x, (k_z - s) % flux_z)
        for r, s in labels
    }
    for label, mate in mates.items():
        assert mate != label and mates[mate] == label
        assert tuple(a + b for a, b in zip(label, mate)) == (k_x, k_z)

    center_x = Fraction(k_x, 2 * flux_x)
    center_z = Fraction(k_z, 2 * flux_z)
    radius = Fraction(1, 64)
    # Lower bound the t=0 resolvent moment and upper bound the sum
    # of both winding tails, splitting at |d| = 1/4.
    assert sum(Fraction(6**n, factorial(n)) for n in range(16)) > 400
    moment_bounds = []
    for s in range(flux_z):
        displacement = abs(Fraction(2 * s - k_z, 2 * flux_z))
        assert Fraction(1, 36) <= displacement <= Fraction(17, 36)
        assert min(2 * displacement, 2 - 3 * displacement) >= displacement
        tail_rate = 9 if displacement <= Fraction(1, 4) else 1
        assert 2 * flux_z * (1 - 2 * displacement) >= 2 * tail_rate
        winding_tail = Fraction(4, 400**tail_rate - 1)
        moment_bounds.append(displacement / 16 - winding_tail)
    assert min(moment_bounds) > Fraction(1, 1024)

    exponent_bound = 2 * Fraction(22, 7) * (
        flux_x * (radius**2 + center_x**2)
        + flux_z * (radius**2 + center_z**2)
    )
    assert exponent_bound < 35
    plateau_area = radius**2
    assert plateau_area == Fraction(1, 4096)
    assert 0 < center_x - radius < center_x + radius < 1
    assert 0 < center_z - radius < center_z + radius < 1

    c = Fraction(1, flux_z * 1024 * 16384 * 3**35)
    assert c == Fraction(1, 4 * flux_z) * Fraction(1, 1024) * plateau_area / 3**35
    # The following rational bounds certify the cosine and heat factors
    # on the bump, including the integration subinterval [1/4, 1/2].
    pi_upper = Fraction(22, 7)
    assert 1 - (2 * pi_upper * radius) ** 2 / 2 >= Fraction(3, 4)
    assert 1 - pi_upper / (2 * flux_z) >= Fraction(3, 4)
    assert Fraction(3, 4) ** 2 >= Fraction(1, 2)
    assert Fraction(1, 4) >= Fraction(1, 2) ** 3
    assert Fraction(1, 4) * Fraction(1, 2) * Fraction(1, 2) == Fraction(1, 16)
    assert Fraction(flux_x, flux_z) == Fraction(1, 3)
    epsilon = c / 32
    gap = c * epsilon**2 / 8
    assert 0 < c < 1 and 2 * epsilon < 1
    # ||R0|| < 1/8 and ||V|| <= 2 imply
    # ||S + epsilon^2 P V R0 V P|| < epsilon^3 / 4.
    inverse_gap_bound = Fraction(1, 8)
    norm_v = 2
    assert 4 * 3 * 6 > 8**2
    assert norm_v**3 * inverse_gap_bound**2 / (
        1 - epsilon * norm_v * inverse_gap_bound
    ) < Fraction(1, 4)
    assert epsilon / 4 < c / 2
    assert (1 + epsilon * norm_v * Fraction(1, 4)) ** 2 < 2
    assert gap < c * epsilon**2 / 4

    return {
        "fluxes_per_weak_component": [flux_x, flux_z],
        "indices": [2 * len(labels), 2 * len(labels)],
        "full_rank_per_weak_component": len(labels),
        "signed_pairs_per_weak_component": len(labels) // 2,
        "product_exponent_upper_bound": str(exponent_bound),
        "relative_moment_lower_bound": str(min(moment_bounds)),
        "second_order_minimum_singular_value_lower_bound": str(c),
        "epsilon": str(epsilon),
        "spectral_gap_lower_bound": str(gap),
    }


def main():
    replay = Path(__file__).resolve().parent
    source = replay / "ch39-three-family-flux-proton-remnant-mass-obstruction.md"
    digest = sha256(source.read_bytes()).hexdigest()
    assert digest == "9a666d3e1b655105b3edf1cdd48fd3d464634f2b8d84a7db5e70a56a8af74571", source

    result = {
        "source_sha256": {source.name: digest},
        "clifford": verify_clifford(),
        "landau_certificate": verify_landau_and_remainder(),
    }
    print(json.dumps(result, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
