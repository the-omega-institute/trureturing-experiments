"""Certify a finite exceptional set for the two Kummer square classes."""

from itertools import combinations, product
from math import comb, gcd, lcm
from pathlib import Path
from runpy import run_path
import argparse
import json

from flint import fmpq_poly, fmpz_poly


HERE = Path(__file__).resolve().parent


def integral_primitive(poly):
    denominator = lcm(*(int(value.denominator) for value in poly))
    coefficients = [int(denominator*value) for value in poly]
    content = gcd(*coefficients)
    return fmpz_poly([value//content for value in coefficients])


def exceptional_integers(rows, boundary):
    def taylor_coefficient(order):
        return fmpz_poly([sum(comb(i, order)*value*boundary**(i-order)
                              for i, value in enumerate(row) if i >= order)
                          for row in rows])

    fibre = taylor_coefficient(0)
    assert fibre.degree() == 20
    factors = [(integral_primitive(factor), multiplicity)
               for factor, multiplicity in fmpq_poly(fibre).factor()[1]]
    assert all(quadratic.degree() == 2 for quadratic, _ in factors)
    assert sorted(multiplicity for _, multiplicity in factors) == [2, 4, 4]
    integers = [fibre.leading_coefficient()]
    for quadratic, multiplicity in factors:
        integers.append(quadratic.resultant(quadratic.derivative()))
        integers.append(quadratic.resultant(taylor_coefficient(multiplicity//2)))
    for (first, _), (second, _) in combinations(factors, 2):
        integers.append(first.resultant(second))
    assert all(integers)
    return [abs(int(value)) for value in integers]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--matrices', type=Path)
    args = parser.parse_args()
    result = []
    if args.matrices:
        components = ((target, middle,
                       json.loads((args.matrices / f'component-{target}-{middle}.json').read_text()))
                      for target, middle in product((4,6), (-1,1)))
    else:
        components = run_path(str(HERE / 'waist-three-six-projective-fibre-bound.py'))['select_components']()
    for target, middle, rows in components:
        transpose = list(zip(*rows))
        for label, coords in (('a', rows), ('b', transpose)):
            for boundary in (-1,1):
                integers = exceptional_integers(coords, boundary)
                result.append(dict(target=target, middle=middle, coordinate=label,
                                   boundary=boundary, integers=integers))
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
