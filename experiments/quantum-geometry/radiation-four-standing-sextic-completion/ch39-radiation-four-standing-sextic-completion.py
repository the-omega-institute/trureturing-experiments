"""Check the radial Wick sextic and a finite isometry endpoint fixture."""

from itertools import product
from math import factorial
from collections import defaultdict


def falling(n, degree):
    return factorial(n) // factorial(n-degree) if n >= degree else 0


def normal_diagonal(occupations):
    diagonal = 0
    for degrees in product(range(4), repeat=4):
        if sum(degrees) != 3:
            continue
        numerator, denominator = 6, 1
        for n, degree in zip(occupations, degrees, strict=True):
            numerator *= falling(n, degree)
            denominator *= factorial(degree)
        diagonal += numerator // denominator
    return diagonal


def verify_sextic():
    for occupations in product(range(5), repeat=4):
        total = sum(occupations)
        assert normal_diagonal(occupations) == falling(total, 3)
    for total in (3, 6, 16, 128):
        radial = falling(total, 3)
        assert 0 < radial <= (1+total)**3
        if total >= 6:
            assert 8*radial >= (1+total)**3
    print("625 radial Wick diagonal checks and oscillator graph bounds")


def norm_squared(vector):
    return sum(abs(coefficient)**2 for coefficient in vector.values())


def verify_endpoint():
    state = {0: 2+1j, 1: 3j, 2: -1, 3: 2-1j, 7: 4}
    weak_limit = {k//2: v for k, v in state.items() if k % 2 == 0}
    defect = sum(abs(v)**2 for k, v in state.items() if k % 2 == 1)
    for size in (8, 16, 32, 64):
        images = [2*k for k in range(size)] + [2*k+1 for k in range(size)]
        assert sorted(images) == list(range(2*size))
        inverse = {image: source for source, image in enumerate(images)}
        approximant = {inverse[k]: value for k, value in state.items()}
        difference = defaultdict(complex, approximant)
        for k, value in weak_limit.items():
            difference[k] -= value
        assert norm_squared(approximant) == norm_squared(state)
        assert all(approximant.get(k, 0) == weak_limit.get(k, 0) for k in range(size))
        assert abs(norm_squared(difference)-defect) < 1e-12
    print("four unitary permutation cutoffs preserve norm with the exact adjoint defect")


if __name__ == "__main__":
    verify_sextic()
    verify_endpoint()
