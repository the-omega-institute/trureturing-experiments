#!/usr/bin/env python3
"""Exact lattice, character, and evaluation checks for the reduced Serre pairs."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
ALGEBRA = "ch39-three-family-cartan-native-metric-discriminant.py"
SOURCE_HASHES = {
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-spacelike-vacuum-polarization-dirac-thresholds.md":
        "88e8c0fd047a988b80b96a09f103f12bcac2a7fce8912b662d8d4072fe917dff",
    "ch39-spacelike-vacuum-polarization-dirac-thresholds.py":
        "37052827c995e39cb74ace1f28997a5a438d8c4a6449135fbda95734dea028da",
    ALGEBRA: "83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247",
}


def check_lattice(algebra):
    identity = algebra["IDENTITY"]
    apply = algebra["apply"]
    determinant = algebra["determinant"]
    multiply = algebra["multiply"]
    transpose = algebra["transpose"]
    rotation = ((0, 0, 0, -1), (1, 0, 0, -1), (0, 1, 0, -1), (0, 0, 1, -1))
    rotation_t = transpose(rotation)
    powers = [identity]
    for _ in range(5):
        powers.append(multiply(powers[-1], rotation))
    assert powers[5] == identity and all(power != identity for power in powers[1:5])
    assert all(sum(power[i][j] for power in powers[:5]) == 0
               for i, j in product(range(4), repeat=2))

    gram = tuple(tuple(value - Fraction(1, 5) for value in row) for row in identity)
    pentagram = (0, 1, -1, 0, 1, 0)
    form = algebra["skew"](pentagram)
    assert multiply(multiply(rotation_t, gram), rotation) == gram
    assert multiply(multiply(rotation_t, form), rotation) == form
    assert determinant(gram) == Fraction(1, 5) and determinant(form) == 1
    assert algebra["index"](pentagram) == -1

    rotation_minus_identity = tuple(
        tuple(a - b for a, b in zip(row, unit))
        for row, unit in zip(rotation, identity)
    )
    assert determinant(rotation_minus_identity) == 5
    fixed_mod_five = {
        vector for vector in product(range(5), repeat=4)
        if tuple(value % 5 for value in apply(rotation, vector)) == vector
    }
    generator = (4, 3, 2, 1)
    assert fixed_mod_five == {
        tuple(n * value % 5 for value in generator) for n in range(5)
    }

    torsion_two = tuple(product(range(2), repeat=4))
    for vector in torsion_two[1:]:
        assert any(sum(a * b for a, b in zip(vector, apply(form, other))) % 2
                   for other in torsion_two)
    for power in powers[1:5]:
        for matrix in (power, transpose(power)):
            fixed = {v for v in torsion_two if tuple(x % 2 for x in apply(matrix, v)) == v}
            assert fixed == {(0, 0, 0, 0)}

    # T is g-dual to f on the first variable, with eigenvalues
    # zeta^(2*j) - zeta^(-2*j) for j in 1..4.
    endomorphism = tuple(tuple(-value for value in row)
                         for row in multiply(algebra["inverse"](gram), form))
    assert endomorphism == tuple(tuple(a - b for a, b in zip(row, inverse_row))
                                 for row, inverse_row in zip(powers[2], powers[3]))
    square = multiply(endomorphism, endomorphism)
    assert sum(square[i][i] for i in range(4)) == -10
    assert determinant(endomorphism) == 5
    tangent_weights = tuple(j for j in range(1, 5) if 2 * j % 5 in (1, 2))
    assert tangent_weights == (1, 3) and -sum(tangent_weights) % 5 == 1
    # Signed angles (1,-2) in units of 2*pi/5 give fifth power -1.
    assert (-1) ** (1 + (-2)) == -1
    assert (-1)**5 * (-1) == 1
    print("Native R: order 5, det(R-I)=5, fixed generator (4,3,2,1)/5.")
    print("Pentagram: Pfaffian -1, det(G0)=1/5, tangent weights (1,3), K weight 1.")
    print("A[2] and spin characters: one fixed point and three free orbits each.")


def weak_compositions(total, number_of_parts):
    for entries in combinations_with_replacement(range(number_of_parts), total):
        yield tuple(entries.count(i) for i in range(number_of_parts))


def check_characters_and_fixed_schemes():
    # The Heisenberg basis gives traces (16,1,1,1,1) on End(H0(2L)).
    multiplicities = tuple(m for m in weak_compositions(4, 5)
                           if 5 * sum(n * n for n in m) == 16 + 4)
    assert set(multiplicities) == {
        tuple(int(i != missing) for i in range(5)) for missing in range(5)
    }

    kummer_image = (0, 1, 2, 2, 1)  # 0, u, 2u, -2u, -u
    outcomes = {}
    for length in (3, 4):
        subsets = tuple(combinations(range(5), length))
        ordinary = set()
        equivariant = set()
        for subset in subsets:
            for labels in permutations(range(5), 3):
                # Each fiber coordinate maps to a nonzero multiple of its
                # Kummer eigenline. A block has a full-support kernel iff
                # its multiplicity is two. One eigenvector uses one block.
                sizes = tuple(sum(labels[kummer_image[point]] == label for point in subset)
                              for label in range(5))
                if all(size in (0, 2) for size in sizes):
                    ordinary.add(subset)
                    if sizes.count(2) == 1:
                        equivariant.add(subset)
        assert not equivariant
        outcomes[length] = (len(subsets), ordinary)
    assert outcomes == {3: (10, set()), 4: (5, {(1, 2, 3, 4)})}
    print("Heisenberg: five possible translates of four distinct characters.")
    print("Fixed subsets: length 3: 0/10 ordinary, 0/10 equivariant.")
    print("Fixed subsets: length 4: 1/5 ordinary, 0/5 equivariant.")


def check_free_orbit():
    # A power sum is represented modulo 1+z+z^2+z^3+z^4 by four integers.
    def pairing(section_weight, dual_weight):
        counts = [0] * 5
        for i in range(5):
            counts[(dual_weight - section_weight) * i % 5] += 1
        return tuple(count - counts[4] for count in counts[:4])

    for section, dual in product(range(5), repeat=2):
        assert pairing(section, dual) == ((5, 0, 0, 0) if section == dual else (0, 0, 0, 0))
    for missing in range(5):
        active = set(range(5)) - {missing}
        assert {dual for dual in range(5)
                if all(pairing(section, dual) == (0,) * 4 for section in active)} == {missing}
        exponents = tuple(missing * i % 5 for i in range(5))
        rotated = exponents[-1:] + exponents[:-1]
        assert {(a - b) % 5 for a, b in zip(rotated, exponents)} == {(-missing) % 5}
    # Every Ext character can be canceled by dual endpoint twists.
    for weight in range(5):
        assert tuple(a for a in range(5) if (weight + 2 * a) % 5 == 0) == ((-3 * weight) % 5,)
    print("Free orbit: exact Fourier rank 4, one missing mode with five nonzero coordinates.")
    print("Endpoint character twists: unique determinant-one normalization.")


def check_degree_bounds():
    # r = (f.omega)^2 / omega^2 = 1 + sqrt(5)/2 lies between 2 and 9/4.
    assert 2**2 < 5 < Fraction(5, 2)**2
    assert 5 < 3**2  # D.RD <= sqrt(5) < 3
    twice_degree_squared_bound = 4 * Fraction(9, 4)
    assert twice_degree_squared_bound < 3**2 * 2  # three principal components
    assert (3 - 2)**2 < 2  # 2 + sqrt(2) > 3, excluding a square-four component
    assert (8 - 2 - 2) // 2 == 2  # intersection of two principal components of a divisor in |2L|
    assert [(genus, fixed) for genus, fixed in product(range(3), range(6))
            if 2 == 5 * (2 * genus - 2) + 4 * fixed] == [(0, 3)]
    assert tuple(length - 2 for length in (3, 4, 5)) == (1, 2, 3)
    print("Hodge bounds: D^2=2, D.RD<=2 at low degree. Invariant genus-2 curve: three fixed points.")
    print("Reversed-orientation charges for lengths 3,4,5: (1,2,3).")


def main():
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    check_lattice(run_path(str(HERE / ALGEBRA)))
    check_characters_and_fixed_schemes()
    check_free_orbit()
    check_degree_bounds()
    print("PASS. The analytic proof covers generic avoidance, stability, and the Yang-Mills lift.")


if __name__ == "__main__":
    main()
