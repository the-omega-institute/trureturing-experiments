"""Replay ordered retarded resolvent variations on rational matrices."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import sys


def add(left, right):
    return tuple(a + b for a, b in zip(left, right, strict=True))


def scale(coefficient, matrix):
    return tuple(coefficient * entry for entry in matrix)


def multiply(left, right):
    a, b, c = left
    d, e, f = right
    return a * d, b * d + c * e, c * f


def inverse(matrix):
    a, b, c = matrix
    return 1 / a, -b / (a * c), 1 / c


def norm(matrix):
    return max(abs(entry) for entry in matrix)


def verify_resolvent_variations():
    base = (Fraction(5), Fraction(2), Fraction(3))
    first = (Fraction(1), Fraction(2), Fraction(0))
    second = (Fraction(0), Fraction(1), Fraction(0))
    mixed = (Fraction(2), Fraction(1), Fraction(-1))

    for mass in (Fraction(-1), Fraction(0), Fraction(4), Fraction(30)):
        operator = add(base, (mass, 0, mass))
        resolvent = inverse(operator)
        assert multiply(operator, resolvent) == (1, 0, 1)

        first_product = multiply(multiply(resolvent, first), resolvent)
        second_product = multiply(multiply(resolvent, second), resolvent)
        forward = multiply(multiply(first_product, second), resolvent)
        backward = multiply(multiply(second_product, first), resolvent)
        connection = multiply(multiply(resolvent, mixed), resolvent)
        assert forward != backward
        predicted = add(add(forward, backward), scale(-1, connection))

        def perturbed(x, y):
            variation = add(add(scale(x, first), scale(y, second)), scale(x * y, mixed))
            return inverse(add(operator, variation))

        errors = []
        remainder_ratios = []
        for epsilon in (Fraction(1, 32), Fraction(1, 64), Fraction(1, 128)):
            shifted = perturbed(epsilon, 0)
            actual_remainder = add(add(shifted, scale(-1, resolvent)), scale(epsilon, first_product))
            expected_remainder = scale(
                epsilon**2, multiply(multiply(multiply(shifted, first), resolvent), multiply(first, resolvent))
            )
            assert actual_remainder == expected_remainder
            remainder_ratios.append(norm(actual_remainder) / epsilon**2)

            cross_difference = add(
                add(perturbed(epsilon, epsilon), resolvent),
                scale(-1, add(shifted, perturbed(0, epsilon))),
            )
            divided = scale(1 / epsilon**2, cross_difference)
            errors.append(norm(add(divided, scale(-1, predicted))))
        assert all(later < earlier / Fraction(19, 10) for earlier, later in zip(errors, errors[1:]))
        assert max(remainder_ratios) < 2 * min(remainder_ratios)


def main():
    root = Path(__file__).resolve().parent.parent
    source = Path(sys.argv[1]) if len(sys.argv) > 1 else root / "radiation-covariant-frozen-inverse" / "README.md"
    assert sha256(source.read_bytes()).hexdigest() == "3fda8780eca1e61aeaae0b2b20a089d7891442261539b7a29d9209828d1e8ef8"
    verify_resolvent_variations()
    print("Exact resolvent remainder and mixed derivative passed on four signed masses")


if __name__ == "__main__":
    main()
