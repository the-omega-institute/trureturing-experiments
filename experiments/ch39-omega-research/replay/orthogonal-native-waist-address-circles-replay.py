"""Exact separation of 64 rationally registered normal circles."""

from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from runpy import run_path
from typing import NamedTuple


full_clock = run_path(str(Path(__file__).with_name("orthogonal-native-full-clock-replay.py")))
history = full_clock["source"]["native"]["history"]
dot = full_clock["dot"]
add = history["add"]
scale = history["scale"]


class Circle(NamedTuple):
    center: tuple
    cosine: tuple
    sine_scaled: tuple
    axis: tuple
    squared_normal_length: int


def advance(address, point):
    return history["action"](*full_clock["catalogue"][address], point)


def exact_waist_seed(address):
    representative = min(address, address ^ 63)
    start = dict(full_clock["SINGLE_PAIR_STARTS"])[representative]
    forward = advance(address, start)
    reverse = advance(address ^ 63, start)
    center = scale(Q(1, 3), add(start, add(forward, reverse)))
    axis = full_clock["cross4"](full_clock["pulse_coefficients"](
        start, *full_clock["catalogue"][address]
    ))
    return Circle(
        center, add(start, scale(-1, center)), add(forward, scale(-1, reverse)),
        axis, dot(start, start),
    )


def rotate_center(circle, parameter):
    center_squared = dot(circle.center, circle.center)
    axis_squared = dot(circle.axis, circle.axis)
    denominator_offset = center_squared * axis_squared * parameter**2
    cosine = (1 - denominator_offset) / (1 + denominator_offset)
    sine_coefficient = 2 * parameter / (1 + denominator_offset)
    return circle._replace(
        center=add(scale(cosine, circle.center),
                   scale(sine_coefficient * center_squared, circle.axis)),
        axis=add(scale(cosine, circle.axis),
                 scale(-sine_coefficient * axis_squared, circle.center)),
    )


def wedge(first, second):
    return first[0] * second[1] - first[1] * second[0]


def radical_zero(constant, coefficient, radicand):
    return (constant == coefficient == 0 or
            (constant * coefficient < 0 and constant**2 == coefficient**2 * radicand))


def projection_may_hit(candidate, previous):
    # Use inner products with the two orthogonal fixed-plane axes.
    def project(vector):
        return (dot(candidate.center, vector), dot(candidate.axis, vector))

    target = project(candidate.center)
    offset = scale(-1, project(previous.center))
    cosine = project(previous.cosine)
    sine = project(previous.sine_scaled)
    radicand = Q(previous.squared_normal_length, candidate.squared_normal_length)
    determinant = wedge(cosine, sine)
    if determinant:
        constant = (wedge(offset, sine) / determinant, wedge(cosine, offset) / determinant)
        coefficient = (wedge(target, sine) / determinant, wedge(cosine, target) / determinant)
        # The sine column is sqrt(3) times its circular radius vector.
        a, b = constant
        c, d = coefficient
        return radical_zero(a*a + 3*b*b + radicand*(c*c + 3*d*d) - 1,
                            2*(a*c + 3*b*d), radicand)
    direction = cosine if any(cosine) else sine
    if any(direction):
        # A consistent rank-one projection is conservatively excluded.
        return radical_zero(wedge(direction, offset), wedge(direction, target), radicand)
    return all(radical_zero(a, b, radicand) for a, b in zip(offset, target))


def check_circle(address, circle):
    center, cosine, sine, axis, squared_length = circle
    assert 3 * dot(center, center) == 2 * squared_length
    assert 3 * dot(cosine, cosine) == dot(sine, sine) == squared_length
    assert all(dot(first, second) == 0 for first, second in combinations(circle[:4], 2))
    assert advance(address, center) == center and advance(address, axis) == axis
    start = add(center, cosine)
    forward = advance(address, start)
    reverse = advance(address ^ 63, start)
    assert 2 * dot(start, forward) == 2 * dot(start, reverse) == squared_length
    assert add(forward, scale(-1, reverse)) == sine
    assert add(start, add(forward, reverse)) == scale(3, center)


def main():
    accepted = []
    parameters = []
    for address in range(64):
        seed = exact_waist_seed(address)
        odd = bin(address).count("1") % 2
        assert seed.squared_normal_length in ((9, 36) if odd else (18,))
        for parameter in range(4 * address + 1):
            candidate = rotate_center(seed, parameter)
            if all(not projection_may_hit(candidate, previous) for previous in accepted):
                check_circle(address, candidate)
                accepted.append(candidate)
                parameters.append(parameter)
                break
        else:
            raise AssertionError(f"No separated circle for address {address}")
    assert len(accepted) == 64
    for axis in history["native"]["basis"]:
        total = tuple(sum(column) for column in zip(*(advance(s, axis) for s in range(64))))
        assert total == scale(16, axis)
    print("PASS. All 64 exact-waist circles have disjoint projected intersection certificates.")
    print(f"Largest selected Cayley parameter: {max(parameters)}.")
    print("PASS. The 64-gate average is I/4, excluding one common exact-waist axis.")
    print("PASS. Prepared starts use two rational squared-norm classes.")


if __name__ == "__main__":
    main()
