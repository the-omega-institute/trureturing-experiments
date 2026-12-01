#!/usr/bin/env python3
"""Replay the finite C5 and rational-lattice checks for the three-point smoothing."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
GEOMETRY = "ch39-cyclic-serre-family-characters-and-ckm.py"
LATTICE = "ch39-metric-serre-three-charge-self-dual-bundle.py"
SOURCE_HASHES = {
    GEOMETRY: "2a3f3e0bd8fe20c45134288d828834c50f4239eb5481db212779dd830b04c395",
    LATTICE: "39bf55ed3dd7592749bbf38e450bf09604cb18a728d73e84c17f4b4428f225df",
    "ch39-cyclic-serre-explicit-first-zero-theta.md":
        "fc99fffabae4789d2cc6f2aa11139da92e20da48d543b707a0fcce0adefe93b7",
    "ch39-cyclic-five-step-orbit-serre-index.md":
        "63e211c675e583be119ee5faba98deb65df1308d8a6f6d953d2ec027710883b5",
    "ch39-cyclic-serre-punctual-charge-two.md":
        "69037c6b3c5491e521c963f4bc4f293dabdc9fd5d7268fd60af519104a2a8440",
    "ch39-cyclic-serre-invariant-moduli-dimension.md":
        "588883e0bdafe7b2fde3baf65b2dfa9b5e4624f6fc089dd194bd662a802b5bc4",
    "ch39-cyclic-fixed-fiber-charge-congruence.md":
        "d3da8d469b943728c30452af714865398cde628e804f2c7cb77c4298466affaa",
    "ch39-cyclic-serre-integer-phase-bubbling.md":
        "b740378480da9a87d731b8f20257524b68c6e1cf99b6c32035fe8bb95b7c418b",
    "ch39-cyclic-serre-flat-double-dual-at-collision.md":
        "4b17d69e1fba34be41f76e1359110af3ea8a210112d5a5c61a496f424c58fdd5",
    "ch39-instantonic-collision-twist-spectrum.md":
        "ba5272a7f605d3a4b24fd4f66a6f7e5adf28af8a1f0e8a91ad51b42bf669069f",
}


def check_star(geometry, lattice):
    multiply = lattice["multiply"]
    inverse = tuple(tuple(int(i == j) + 1 for j in range(4)) for i in range(4))
    wedge = tuple(
        tuple(lattice["permutation_sign"](ab + cd) if not set(ab) & set(cd) else 0
              for cd in lattice["PAIRS"])
        for ab in lattice["PAIRS"]
    )
    star = multiply(wedge, lattice["exterior_square"](inverse))
    assert all(type(entry) is int for row in star for entry in row)
    assert multiply(star, star) == tuple(
        tuple(5 * int(i == j) for j in range(6)) for i in range(6)
    )
    f = geometry["PENTAGRAM"]
    p = (1, 0, 0, 1, 0, 1)
    assert geometry["transform"](star, f) == tuple(-a - 2 * b for a, b in zip(p, f))
    assert geometry["transform"](star, p) == tuple(2 * a - b for a, b in zip(p, f))
    assert -2 * lattice["pfaffian"](f) == 2
    print("physical star: integer numerator S, S^2=5I; complex f^2=2")


def check_characters(geometry):
    tangent, canonical, spin, old_theta_weights = geometry["check_geometry"]()
    functions = tuple(-weight % 5 for weight in tangent)
    assert (tangent, functions, canonical, spin) == ((1, 3), (4, 2), 1, 3)
    theta_weights, = geometry["lefschetz"](tangent, old_theta_weights, 1, 0)
    squared_weights, = geometry["lefschetz"](tangent, old_theta_weights, 2, 0)
    missing, = set(range(5)) - squared_weights
    lift, = [shift for shift in range(5) if (missing + canonical + 2 * shift) % 5 == 0]
    assert (theta_weights, missing, lift) == ({2}, 2, 1)
    theta_section = (next(iter(theta_weights)) + lift) % 5
    lifted = [(weight + lift) % 5 for weight in old_theta_weights]
    bubble_points = tuple(j for j, weight in enumerate(lifted) if weight != theta_section)
    assert bubble_points == (0, 1, 4)

    ideal_weight, free_weight = (2, 3)
    assert (ideal_weight + free_weight) % 5 == 0
    generators = tuple((ideal_weight + weight) % 5 for weight in functions)
    relation = (ideal_weight + sum(functions)) % 5
    assert generators == (1, 4) and relation == free_weight
    smoothed = [
        tuple(sorted(generators if j in bubble_points else (ideal_weight, free_weight)))
        for j in range(5)
    ]
    assert smoothed == [tuple(sorted((weight, -weight % 5))) for weight in lifted]
    degree_mod_5 = -sum(a * a for a, _ in smoothed) * pow(tangent[0] * tangent[1], -1, 5) % 5
    assert degree_mod_5 == len(bubble_points) == 3
    print("tangent/function/K:", tangent, functions, canonical)
    print("fixed fibers p0,...,p4:", smoothed, "c2 residue:", degree_mod_5)

    # H^1(O) has the tangent weights by conjugating H^0(Omega^1).
    h1_structure = tangent
    h2_structure = sum(tangent) % 5
    eval_cokernel = (0,) * (len(bubble_points) - 1)
    hom_to_k = (canonical, canonical, (free_weight - ideal_weight + canonical) % 5)
    missing_hom = (ideal_weight - free_weight + canonical) % 5
    assert 0 not in hom_to_k and missing_hom == 0  # H^0(I_Z)=0.
    assert all((w + free_weight - ideal_weight) % 5 for w in h1_structure)
    assert (h2_structure + free_weight - ideal_weight) % 5 == 0
    residues = (1, 1, -2)
    assert len(residues) == len(bubble_points) and all(residues) and sum(residues) == 0
    opposite_weights = tuple((w + ideal_weight - free_weight) % 5
                             for w in (*eval_cokernel, *h1_structure))
    assert opposite_weights == (4, 4, 0, 2)
    section_obstruction = (opposite_weights[2] + free_weight) % 5
    assert section_obstruction == (h1_structure[0] + ideal_weight) % 5 == free_weight
    print("Ext2 invariant dimension: 0; local residue vector:", residues)
    print("opposite Ext1 weights:", opposite_weights, "section obstruction weight:", section_obstruction)

    invariant_section = (theta_section + ideal_weight) % 5
    second_section = (theta_section + free_weight) % 5
    eval_weights = [(lifted[j] + ideal_weight) % 5 for j in bubble_points]
    assert (invariant_section, second_section, eval_weights) == (0, 1, [3, 1, 1])
    serre_dual = {(canonical + w + 2 * lift) % 5 for w in squared_weights}
    assert serre_dual == {1, 2, 3, 4}
    print("twisted central H^0 weights:", (invariant_section, second_section),
          "H^1 weights:", eval_weights, "free orbit invariant Serre Ext dimension: 1")


def check_resonances(geometry):
    geometry["check_flat_orbits"]()
    spins = tuple(product((Fraction(0), Fraction(1, 2)), repeat=4))
    for charge in (1, -4, 2, -3, 6):
        abs_charge = abs(charge)
        # If zero momentum occurs, 2qd is integral, so this grid is exhaustive.
        angles = tuple(Fraction(j, 2 * abs_charge) for j in range(2 * abs_charge))
        zeros = {(spin, angle) for spin, angle in product(spins, angles)
                 if all((s + charge * angle * e) % 1 == 0
                        for s, e in zip(spin, (0, 0, 1, -1)))}
        for half in (0, 1):
            spin = (0, 0, Fraction(half, 2), Fraction(half, 2))
            resonances = sorted(angle for s, angle in zeros if s == spin)
            assert resonances == [Fraction(2 * j + half, 2 * abs_charge)
                                  for j in range(abs_charge)]
            print(f"q={charge:2} a={spin[2]}:", ", ".join(map(str, resonances)))
        assert len(zeros) == 2 * abs_charge
    assert [spin for spin in spins if all(s % 1 == 0 for s in spin)] == [(0, 0, 0, 0)]
    print("neutral resonance: periodic spin, every short-line angle; boundary multiplicity: 4")


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    print("source SHA-256 matches:", len(SOURCE_HASHES))
    geometry = run_path(str(HERE / GEOMETRY))
    lattice = run_path(str(HERE / LATTICE))
    check_star(geometry, lattice)
    check_characters(geometry)
    check_resonances(geometry)


if __name__ == "__main__":
    main()
