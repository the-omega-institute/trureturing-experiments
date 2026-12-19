"""Exact time integrals for the residual Wick covariance."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
EXPECTED = (
    ("wick.md", "d270ccab6fa0ce5f7535e219b500af8afdb0a887fb5087a7ba42591e6ad3e7c9"),
    ("compact.md", "8de2bc3327c54a97445a9cc6b19780575d6e8c27841b20143785df21d34ac78e"),
)


def check_sources(arguments):
    paths = (tuple(map(Path, arguments)) if arguments
             else tuple(HERE / "pinned" / name for name, _ in EXPECTED))
    if len(paths) != len(EXPECTED):
        raise SystemExit("Supply the general Wick and compact-metric READMEs.")
    for path, (_, expected) in zip(paths, EXPECTED):
        actual = sha256(path.read_bytes()).hexdigest()
        if actual != expected:
            raise SystemExit(f"{path} had digest {actual}; expected {expected}")


def product(left, right):
    coefficients = [Q(0)] * (len(left) + len(right) - 1)
    for i, first in enumerate(left):
        for j, second in enumerate(right):
            coefficients[i + j] += first * second
    return coefficients


def derivative(coefficients):
    return [n * value for n, value in enumerate(coefficients) if n]


def integral_on_unit_interval(coefficients):
    return sum(value / degree for degree, value in enumerate(coefficients, start=1))


def main(arguments):
    check_sources(arguments)

    # The pulse p=z^3(1-z)^3 on s=2+z, 0<=z<=1, extends
    # by zero with two continuous derivatives. Observe at T=4.
    p = [Q(0), Q(0), Q(0), Q(1), Q(-3), Q(3), Q(-1)]
    sq = [Q(2), Q(1)]
    travel_time = [Q(2), Q(-1)]
    scaled_pulse = product(sq, p)
    direct = integral_on_unit_interval(
        product(travel_time, product(p, derivative(derivative(scaled_pulse))))
    )
    first_slope = derivative(p)
    norm = integral_on_unit_interval(
        product(product(sq, travel_time), product(first_slope, first_slope))
    )
    assert norm == Q(24, 5005)
    assert direct == -norm

    observation, rank_one_weight = Q(4), Q(2)
    for beta, expected in ((Q(0), Q(0)), (Q(1), Q(0)),
                           (Q(1, 2), Q(192, 5005)), (Q(-1), Q(-1536, 5005))):
        second_coefficient = beta * (beta - 1) * direct
        wick_second = 4 * rank_one_weight * observation * second_coefficient
        assert wick_second == expected

    print(f"positive pulse integral={norm}")
    print(f"normalized second Wick response for beta=1/2 is {Q(192, 5005)}")
    print("pinned inputs, pulse identity, and coupling classification fixtures passed")


if __name__ == "__main__":
    main(sys.argv[1:])
