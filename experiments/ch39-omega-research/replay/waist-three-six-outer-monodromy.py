"""Check primitivity and gonality bounds for the fixed six-edge projections."""

from itertools import product
from pathlib import Path
from runpy import run_path

from flint import nmod_poly


HERE = Path(__file__).resolve().parent
MODEL = run_path(str(HERE / "waist-three-six-outer-projection.py"))
LONG_PRIME_CYCLES = {11, 13, 17, 19}


def primitive_fibre(poly, prime):
    rows = [[0]*21 for _ in range(21)]
    for (a, b, c), term in poly.to_dict().items():
        assert c == 0
        rows[b][a] = int(term.numerator)*pow(int(term.denominator), -1, prime) % prime
    rows = [nmod_poly(row, prime) for row in rows]
    for a in range(prime):
        fibre = nmod_poly([row(a) for row in rows], prime)
        if fibre.degree() != 20 or fibre.gcd(fibre.derivative()).degree():
            continue
        cycles = tuple(sorted(factor.degree() for factor, _ in fibre.factor()[1]))
        if any(length in LONG_PRIME_CYCLES for length in cycles):
            return a, cycles
    raise AssertionError((prime, "no large prime cycle"))


if __name__ == "__main__":
    for index in (4, 6):
        ring, reset, phase, _ = MODEL["equations"](index)
        observed = []
        for a, b, c, third, fifth in product((-1, 1), repeat=5):
            signs = a, b, c, 1, third, fifth
            factors = MODEL["projected_factors"](reset, phase(signs), ring)
            geometer = [factor for factor, exp in factors
                        if exp == 1 and factor.degrees() == (20, 20, 0)]
            assert len(geometer) == 2
            for factor in geometer:
                prime, _, branches, genus = MODEL["genus_bound"](factor)
                coordinate, cycles = primitive_fibre(factor, prime)
                gonality = (genus + 18)//19+1
                assert gonality >= 6
                observed.append(gonality)
                print(index, signs, prime, coordinate, cycles, branches, genus, gonality, flush=True)
        print(index, "components", len(observed), "minimum certified gonality", min(observed),
              "gonality at least seven", sum(bound >= 7 for bound in observed), flush=True)
