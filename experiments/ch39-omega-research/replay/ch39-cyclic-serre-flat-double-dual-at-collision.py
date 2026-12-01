#!/usr/bin/env python3
"""Exact orbit algebra, residues, and fixed-fiber weights at the collision."""

from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
SOURCE_HASHES = {
    "ch39-cyclic-serre-family-characters-and-ckm.py":
        "2a3f3e0bd8fe20c45134288d828834c50f4239eb5481db212779dd830b04c395",
    "ch39-metric-serre-three-charge-self-dual-bundle.py":
        "39bf55ed3dd7592749bbf38e450bf09604cb18a728d73e84c17f4b4428f225df",
}
BASIS = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1))
NAMES = ("1", "x", "y", "x^2", "xy")
FIVE = range(5)


def orbit_weight(monomial, tangent):
    return sum(power * weight for power, weight in zip(monomial, tangent)) % 5


def orbit_normal_form(monomial, tangent):
    """Return (basis index, power of t) by exact evaluation on the orbit."""
    weight = orbit_weight(monomial, tangent)
    index = next(
        i for i, term in enumerate(BASIS) if orbit_weight(term, tangent) == weight
    )
    power = sum(monomial) - sum(BASIS[index])
    assert power >= 0
    return index, power


def check_algebra(tangent, canonical, geometry):
    relation_terms = ((0, 2), (3, 0), (2, 1))
    assert [orbit_normal_form(term, tangent) for term in relation_terms] == [
        (1, 1), (2, 2), (0, 3)
    ]
    weights = [(canonical + 2 - orbit_weight(m, tangent)) % 5 for m in BASIS]
    assert weights == [3, 2, 0, 1, 4]
    y = weights.index(0)

    # Coefficient of y on evaluations is the third Fourier mode divided by t.
    for index, term in enumerate(BASIS):
        delta = int(index == y)
        fourier = geometry["cyclotomic"](
            (j * (orbit_weight(term, tangent) - tangent[1]), 1) for j in FIVE
        )
        assert fourier == (5 * delta, 0, 0, 0)

    # Form the central multiplication and residue matrices over the integers.
    multiplication = []
    for left in BASIS:
        row = []
        for right in BASIS:
            monomial = tuple(a + b for a, b in zip(left, right))
            index, power = orbit_normal_form(monomial, tangent)
            row.append(index if power == 0 else None)
        multiplication.append(row)
    residue = [tuple(int(index == y) for index in row) for row in multiplication]
    zeros = (0,) * 5
    assert residue == [(0, 0, 1, 0, 0), zeros, (1, 0, 0, 0, 0), zeros, zeros]
    annihilator = [i for i, row in enumerate(residue) if not any(row)]
    residual = [i for i in FIVE if i not in annihilator]
    assert residual == [0, y] and multiplication[y][y] is None
    image_of_x = [index for index in multiplication[1] if index is not None]
    assert annihilator == image_of_x
    surviving = tuple(BASIS[i] for i, term in enumerate(multiplication[1]) if term is not None)
    assert surviving == BASIS[:3]
    for generator in ((2, 0), (1, 1), (0, 2)):
        shifted = (generator[0] + 1, generator[1])
        assert orbit_normal_form(shifted, tangent)[1] > 0

    defect_weights = tuple((weights[i] - canonical - 1) % 5 for i in annihilator)
    assert defect_weights == (0, 4, 2)
    print("orbit basis:", ", ".join(NAMES))
    print("orbit relations: y^2=t*x, x^3=t^2*y, x^2*y=t^3")
    print("K L^2 evaluation weights:", *weights)
    print("central residue: [y]; multiplication pairing rank 2; radical basis x, x^2, xy")
    print("residual ideal (x,y^2); defect O/(x,y)^2 with weights", *defect_weights)


def check_theta_and_lift(tangent, canonical, fiber, geometry):
    (section,) = geometry["lefschetz"](tangent, fiber, 1, 0)
    (square,) = geometry["lefschetz"](tangent, fiber, 2, 0)
    assert section == {2} and square == {0, 1, 3, 4}
    (theta_weight,) = section
    global_weights = {(weight + canonical + 2) % 5 for weight in square}
    assert global_weights == {1, 2, 3, 4}

    section_weights = [(theta_weight + 1 - fiber[k]) % 5 for k in FIVE]
    through_origin = [k for k, weight in enumerate(section_weights) if weight != 1]
    assert through_origin == [0, 1, 4]
    assert [r for r in range(3) if 2 == 5 * (2 * r - 2) + 4 * len(through_origin)] == [0]
    assert [(-weight + 1) % 5 for weight in tangent] == [0, 3]
    assert [d for d in range(1, 8) if tangent[1] * d % 5 == tangent[0]] == [2, 7]

    # The P_{kp} fiber at jp has weight jk in the lift of weight zero at 0.
    for j, k in product(FIVE, repeat=2):
        assert (fiber[(j + k) % 5] - fiber[j] - fiber[k]) % 5 == j * k % 5

    punctured_weights = [(weight + 1) % 5 for weight in fiber]
    assert punctured_weights == [1, 4, 3, 3, 4]
    def weight_pair(value):
        return {value % 5, (-value) % 5}

    allowable_shifts = [
        shift for shift in FIVE
        if all(weight_pair(shift + j) == weight_pair(punctured_weights[j]) for j in range(1, 5))
    ]
    assert allowable_shifts == [0]
    intersection = -2 * geometry["pfaffian"](geometry["PENTAGRAM"])
    assert intersection == 2
    print("global K L^2 weights:", *sorted(global_weights))
    print("L P_{kp} section weights for k=0..4:", *section_weights)
    print("theta intersection number 2; common tangent y; first allowed graph degree 2")
    print("punctured Serre fixed-fiber pairs: +/-", *punctured_weights)
    print("flat holonomy exponents on all marked generators: +/-1 mod 5; lift at 0: (0,0)")
    print("complex-oriented c2:", len(BASIS) - intersection, "-> 0; cycle: 3[0]")


def main():
    for name, expected in SOURCE_HASHES.items():
        actual = sha256((HERE / name).read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"Certificate SHA-256 mismatch for {name}: {actual}")
    geometry = run_path(str(HERE / "ch39-cyclic-serre-family-characters-and-ckm.py"))
    tangent, canonical, _, fiber = geometry["check_geometry"]()
    check_algebra(tangent, canonical, geometry)
    check_theta_and_lift(tangent, canonical, fiber, geometry)


if __name__ == "__main__":
    main()
