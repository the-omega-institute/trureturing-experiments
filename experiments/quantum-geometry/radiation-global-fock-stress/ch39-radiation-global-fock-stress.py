"""Rational fixtures for spatial averages and the stress inverse."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import sys


SOURCE_DIGEST = "bb27accd5357799b85009bcf69bfe1b1c5ca148fe5e0998ce06766e6b3b9219d"


def check_source(arguments):
    if len(arguments) > 1:
        raise SystemExit("Supply only the pinned constant-slot stress README.")
    source = Path(arguments[0]) if arguments else Path(__file__).parent / "pinned" / "stress.md"
    if sha256(source.read_bytes()).hexdigest() != SOURCE_DIGEST:
        raise SystemExit(f"{source} does not match the pinned source.")


def smear(test, data):
    return sum(weight * value for weight, value in zip(test, data))


def covariance(first, second, kernel):
    return sum(
        first_weight * second_weight * kernel[first_index][second_index]
        for first_index, first_weight in enumerate(first)
        for second_index, second_weight in enumerate(second)
    )


def check_averages():
    values = (Q(3, 2), Q(-2), Q(7, 4))
    kernel = tuple(tuple(x + y for y in values) for x in values)
    average = (Q(1, 2), Q(1, 3), Q(1, 6))
    test = (Q(2), Q(-1), Q(1, 2))
    assert sum(average) == 1
    diagonal = covariance(average, average, kernel)
    mixed = covariance(average, test, kernel)
    assert diagonal == 2 * smear(average, values)
    assert mixed == smear(test, values) + diagonal * sum(test) / 2
    assert mixed - diagonal * sum(test) / 2 == Q(47, 8)


def check_norms():
    for radius in map(Q, (1, 2, 4, 8)):
        volume_scale = radius**-3
        field_norm_squared = volume_scale * radius
        energy_norm_squared = volume_scale * radius**2
        assert field_norm_squared == radius**-2
        assert energy_norm_squared == radius**-1


def main(arguments):
    check_source(arguments)
    check_averages()
    check_norms()
    print("pinned source, spatial norm scaling, and constant-slot subtraction passed")


if __name__ == "__main__":
    main(sys.argv[1:])
