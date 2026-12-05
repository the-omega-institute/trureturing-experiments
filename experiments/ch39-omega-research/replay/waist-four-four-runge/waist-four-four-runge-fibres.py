"""Check Runge's condition over the two exceptional transport fibres."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import fmpz_poly


HERE = Path(__file__).resolve().parent
RECONSTRUCTION = run_path(str(HERE / "waist-four-four-equal-first-elimination.py"))
PROJECTIONS = run_path(str(HERE / "waist-four-four-global-finiteness.py"))
GENUS = run_path(str(HERE / "waist-four-four-component-genus.py"))


def specialized_fibre(primitive, transport):
    numerator, denominator = transport.numerator, transport.denominator
    degree = max(index for _, _, index in primitive)
    powers = [numerator**index*denominator**(degree-index) for index in range(degree+1)]
    coefficients = [0]*49
    for (first, second, power), coefficient in primitive.items():
        assert second == 0
        coefficients[first] += coefficient*powers[power]
    return fmpz_poly(coefficients)


def verify_places(polynomial):
    content, factors = polynomial.factor()
    reconstructed = fmpz_poly([content])
    simple = []
    for factor, multiplicity in factors:
        reconstructed *= factor**multiplicity
        if multiplicity == 1:
            simple.append(factor.degree())
    assert reconstructed == polynomial
    assert len(simple) >= 2 and sorted(simple)[-2] >= 4
    assert 24 <= max(simple) <= 40
    # A remaining irreducible factor, or the first-control point at infinity,
    # contributes a separate closed point before normalization.
    assert len(factors) + (polynomial.degree() < 48) >= 4
    return simple


def main():
    checked = 0
    for order, mounting in product((Q(3, 14), Q(1, 3)), (-1, 1)):
        center = PROJECTIONS["REFLECTED"][order, mounting]
        systems = PROJECTIONS["phase_systems"](RECONSTRUCTION, order, mounting)
        for ring, reset, signs, branch, phase, exceptional in systems:
            projection, _ = PROJECTIONS["main_projection"](
                reset, phase, 1, ring, GENUS, exceptional)
            assert projection.degrees()[2] <= 52
            primitive = GENUS["integer_primitive"](projection)
            first = verify_places(specialized_fibre(primitive, center))
            second = verify_places(specialized_fibre(primitive, -1/center))
            print(order, mounting, signs, branch, first, second, flush=True)
            checked += 1
    assert checked == 32
    print("Both rational centres give at least four closed points and a simple factor of "
          "degree 24 to 40 in all 32 projections of transport degree at most 52.")


if __name__ == "__main__":
    main()
