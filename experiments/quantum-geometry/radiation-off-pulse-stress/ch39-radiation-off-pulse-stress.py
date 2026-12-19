"""Replay the Wick contraction cancellation and the radiation Ward identities."""

from fractions import Fraction
from hashlib import sha256
from math import prod
from pathlib import Path
import sys


SIGN = (-1, 1, 1, 1)


def verify_flat_contractions():
    for displacement in ((3, 1, 1, 0), (1, 2, -1, 0)):
        lower = [sign * x for sign, x in zip(SIGN, displacement, strict=True)]
        square = Fraction(sum(x * y for x, y in zip(displacement, lower, strict=True)))
        derivative = [-2 * value / square**2 for value in lower]
        gradient_square = sum(s * v * v for s, v in zip(SIGN, derivative, strict=True))

        for a in range(4):
            for b in range(4):
                metric = SIGN[a] if a == b else 0
                minimal = 2 * derivative[a] * derivative[b] - metric * gradient_square
                hessian_wick = -4 * metric / square**3 + 24 * lower[a] * lower[b] / square**4
                improved = (metric * 8 / square**3 - hessian_wick) / 3
                assert minimal + improved == 0


def jet(terms, point, axes=(), inverse_time=0, outer_axes=()):
    derivative = 0
    for coefficient, powers in terms:
        exponents = list(powers)
        value = coefficient
        for axis in axes:
            value *= exponents[axis]
            exponents[axis] -= 1
        exponents[0] -= inverse_time
        for axis in outer_axes:
            value *= exponents[axis]
            exponents[axis] -= 1
        derivative += value * prod(x**p for x, p in zip(point, exponents, strict=True))
    return derivative


def christoffel(upper, first, second, hubble):
    return hubble * (
        int(upper == first and second == 0)
        + int(upper == second and first == 0)
        + int(upper == 0 and first == second) * SIGN[first]
    )


def bracket(terms, point, a, b, axes=()):
    def read(*derivatives, inverse_time=0):
        return jet(terms, point, derivatives, inverse_time, axes)

    laplacian = sum(read(j, j) for j in range(1, 4))
    if a == b == 0:
        return 3 * read(inverse_time=2) + 3 * read(0, inverse_time=1) - laplacian
    if a == 0 or b == 0:
        space = max(a, b)
        return -read(0, space) + read(space, inverse_time=1)
    result = -read(a, b)
    if a == b:
        result += read(inverse_time=2) - read(0, 0) - read(0, inverse_time=1) + laplacian
    return result


def verify_radiation_ward_identities():
    terms = ((1, (4, 2, 0, 0)), (2, (2, 1, 1, 0)), (-3, (3, 0, 0, 1)))
    for point in ((2, 1, -1, 3), (3, -2, 1, 1)):
        point = tuple(map(Fraction, point))
        hubble = 1 / point[0]
        tensor = [[bracket(terms, point, a, b) for b in range(4)] for a in range(4)]
        scaled_box = (
            -jet(terms, point, (0, 0))
            - 2 * hubble * jet(terms, point, (0,))
            + sum(jet(terms, point, (a, a)) for a in range(1, 4))
        )
        assert sum(SIGN[a] * tensor[a][a] for a in range(4)) == 3 * scaled_box

        for b in range(4):
            divergence = 0
            for a in range(4):
                derivative = bracket(terms, point, a, b, (a,))
                for k in range(4):
                    derivative -= christoffel(k, a, a, hubble) * tensor[k][b]
                    derivative -= christoffel(k, a, b, hubble) * tensor[a][k]
                divergence += SIGN[a] * derivative
            assert divergence == 0

        normalized_wick = ((5, (4, 0, 0, 0)), (-2, (1, 0, 0, 0)))
        physical_wick = tuple(
            (coefficient, (powers[0] - 2, *powers[1:])) for coefficient, powers in normalized_wick
        )
        energy = -point[0]**2 * bracket(physical_wick, point, 0, 0) / 6
        expected = (
            -hubble * jet(normalized_wick, point, (0,))
            + hubble**2 * jet(normalized_wick, point)
        ) / 2
        assert energy == expected


def main():
    root = Path(__file__).resolve().parent.parent
    sources = (
        ("radiation-spatial-conformal-wick", "651868452487283c291a4e6d645f2c96d21b44e833bdd9505543d580dee57daf"),
        ("radiation-conformal-retarded-kernel", "7791c73c73aad9da17d8a028d6d2f2bf3dc80ce753dbdaa07db7a9be31a45d4a"),
    )
    paths = [Path(path) for path in sys.argv[1:]] or [root / slug / "README.md" for slug, _ in sources]
    for path, (_, digest) in zip(paths, sources, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_flat_contractions()
    verify_radiation_ward_identities()
    print("Exact improved Wick cancellation, covariant divergence, trace and energy passed")


if __name__ == "__main__":
    main()
