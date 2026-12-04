"""Verify the boundary Galois groups and the denominator-prime densities."""

from fractions import Fraction
from math import factorial
from pathlib import Path
from runpy import run_path

from flint import fmpz_poly, nmod_poly


HERE = Path(__file__).resolve().parent
PATTERNS = (
    (43, (1, 2, 3, 5, 6, 31), (1, 2, 2, 5, 5, 33)),
    (59, (1, 2, 45), (1, 1, 2, 4, 9, 31)),
    (223, (1, 1, 19, 27), (1, 2, 3, 17, 25)),
    (251, None, (48,)),
    (1901, (48,), None),
)


def reduction_pattern(polynomial, prime):
    reduced = nmod_poly([int(c) % prime for c in polynomial.coeffs()], prime)
    assert reduced.degree() == 48 and reduced.gcd(reduced.derivative()).degree() == 0
    unit, factors = reduced.factor()
    reconstructed = nmod_poly([unit], prime)
    for factor, power in factors:
        assert power == 1
        reconstructed *= factor
    assert reconstructed == reduced
    return tuple(sorted(factor.degree() for factor, _ in factors))


def main():
    source = run_path(str(HERE / "waist-four-four-degree48-residues.py"))
    _, _, projection = source["reconstruct_models"]()
    terms = {(i, j): value for (i, _, j), value in source["primitive_terms"](projection).items()}
    first_boundary = fmpz_poly([terms.get((48, j), 0) for j in range(53)])
    other_boundary = fmpz_poly([terms.get((i, 52), 0) for i in range(49)])
    pole_factors = first_boundary.factor()[1]
    (first,) = (factor for factor, power in pole_factors if factor.degree() == 48 and power == 1)
    assert sorted((factor.degree(), power) for factor, power in pole_factors) == [(1, 2), (1, 2), (48, 1)]

    signs = []
    for prime, first_pattern, other_pattern in PATTERNS:
        expected = first_pattern, other_pattern
        actual = tuple(reduction_pattern(poly, prime) if pattern is not None else None
                       for poly, pattern in zip((first, other_boundary), expected, strict=True))
        assert actual == expected
        print(f"Mod {prime}: {actual}")
        if None not in actual:
            square_class = pow(9012089, (prime-1)//2, prime)
            assert square_class in (1, prime-1)
            signs.append((len(actual[0]) % 2, len(actual[1]) % 2, int(square_class != 1)))
    assert signs == [(0, 0, 1), (1, 0, 0), (0, 1, 0)]

    previous, derangements = 1, 0
    for degree in range(2, 49):
        previous, derangements = derangements, (degree-1)*(previous+derangements)
    rootless_density = Fraction(derangements, factorial(48))
    joint_density = rootless_density**2/2
    assert Fraction(367879, 10**6) < rootless_density < Fraction(367880, 10**6)
    assert Fraction(67667, 10**6) < joint_density < Fraction(67668, 10**6)
    print(f"Transport pole density {float(rootless_density):.12f}; joint restriction density {float(joint_density):.12f}")


if __name__ == "__main__":
    main()
