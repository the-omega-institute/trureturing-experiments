"""Check charge residues and an exact two-site Ward response."""
from fractions import Fraction
from itertools import product


def representative(frequency):
    return (0, 1, -1)[frequency % 3]


def counterexample_mode(sites):
    mode = [1]*sites
    if sites % 3 == 0:
        mode[-1] = -1
    return tuple(mode)


def main():
    for sites in range(1, 13):
        witness = counterexample_mode(sites)
        assert sum(witness) % 3 != 0 and all(j % 3 for j in witness)
    for mode in product(range(-5, 6), repeat=3):
        charges = tuple(map(representative, mode))
        neutral = tuple((j-c)//3 for j, c in zip(mode, charges))
        assert tuple(3*k+c for k, c in zip(neutral, charges)) == mode
        assert sum(mode) % 3 == sum(charges) % 3
        assert sum(c != 0 for c in charges) == sum(j % 3 != 0 for j in mode)
    p1 = sum((1, 24, 90, 80, 15))
    derivative = sum(j*a for j, a in enumerate((1, 24, 90, 80, 15)))
    eps = Fraction(1, 4)
    response = eps*Fraction(derivative, p1)**2
    assert response == Fraction(36, 25)
    # Independent check using the uniform 12th roots at each site.
    # The root sum of a monomial selects exponents divisible by 12.
    def integrated(mode):
        def haar(pair):
            return int(all(j % 12 == 0 for j in pair))
        return (haar(mode) + eps*haar([j+1 for j in mode])
                + eps*haar([j-1 for j in mode]))
    assert integrated((-1, -1)) == eps and integrated((0, 0)) == 1
    for k, ell in product(range(-3, 4), repeat=2):
        for mode in ((3*k, 3*ell), (3*k+1, 3*ell), (3*k, 3*ell-1)):
            assert integrated(mode) == int(all(j % 12 == 0 for j in mode))
    print("All 1,331 modes on the three-site frequency box decompose exactly.")
    print("Two charged sites at unit modulus: coherent response =", response)


if __name__ == "__main__":
    main()
