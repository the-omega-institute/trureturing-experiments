"""Clock moment determinants for occupied proper times 0, s, 3s."""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product


def determinant_terms(times):
    """Expand det T in powers of (c,z), with mu[1]=c and mu[2]=mu[3]=cz."""
    terms = Counter()
    for columns in permutations(times):
        inversions = sum(a > b for i, a in enumerate(columns) for b in columns[i+1:])
        gaps = [row-col for row, col in zip(times, columns)]
        degree = sum(gap != 0 for gap in gaps)
        winding = sum((gap > 1) - (gap < -1) for gap in gaps)
        terms[degree, winding] += (-1)**inversions
    return {power: value for power, value in terms.items() if value}


def real_determinant(terms, c, cosine):
    """Conjugate pairs reduce z + conj(z) to 2 cos(arg z)."""
    for degree, winding in terms:
        assert abs(winding) <= 1
        assert terms[degree, winding] == terms[degree, -winding]
    return sum(k * c**degree * (cosine if winding else 1)
               for (degree, winding), k in terms.items())


def fifth_root_moment(gaps):
    """Compute products of moments in Q[zeta_5] for weights (1,2,2)/5."""
    coefficients = [0]*5
    for labels in product((0, 1, -1), repeat=len(gaps)):
        weight = 2**sum(label != 0 for label in labels)
        power = sum(k*label for k, label in zip(gaps, labels))
        coefficients[power % 5] += weight
    # 1 + zeta + zeta^2 + zeta^3 + zeta^4 = 0.
    return tuple(Fraction(x - coefficients[4], 5**len(gaps)) for x in coefficients[:4])


def main():
    fourth = determinant_terms((0, 1, 2, 3))
    leading = determinant_terms((0, 1, 2))
    assert fourth == {(0, 0): 1, (2, 0): -6, (3, 0): 4, (4, 0): 1,
                      (3, -1): 2, (3, 1): 2, (4, -1): -2, (4, 1): -2}
    assert leading == {(0, 0): 1, (2, 0): -3, (3, 1): 1, (3, -1): 1}

    # Both extrema are polynomials of degree at most four. Five distinct
    # rational samples verify the factorizations identically.
    for c in map(Fraction, ("0", "1/4", "1/2", "3/4", "1")):
        assert real_determinant(fourth, c, -1) == (1-c*c)*(1-5*c*c)
        assert real_determinant(fourth, c, 1) == (1-c)**3*(1+3*c)
    c = Fraction(1, 2)
    cosine = -Fraction(1, 4)
    assert real_determinant(fourth, c, cosine) == 0
    assert real_determinant(leading, c, cosine) == (1-c)**2*(1+c)/2

    first = fifth_root_moment([1])
    assert fifth_root_moment([2]) == fifth_root_moment([3]) == tuple(-x for x in first)
    assert fifth_root_moment([1, 1]) == (Fraction(1, 5), 0, 0, 0)
    print("Fixed times 0,s,3s. Determinant extrema and the rank-three completion at c=1/2 pass.")
    print("Three occupied fifth-root modes give mu2=mu3=-mu1 and mu1^2=1/5.")


if __name__ == "__main__":
    main()
