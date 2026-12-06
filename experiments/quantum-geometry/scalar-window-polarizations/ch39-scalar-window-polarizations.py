"""Exact scalar interval and two-landmark reconstruction controls."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

previous = run_path(str(
    Path(__file__).resolve().parent.parent / "world-operator-holonomy-markings"
    / "ch39-world-operator-holonomy-markings.py"
))
apply = previous["apply"]
pairing = previous["pairing"]
null_rotation = previous["null_rotation"]
null_leg = previous["NULL_LEG"]


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def subtract(left, right):
    return tuple(a - b for a, b in zip(left, right))


def distance_squared(left, right):
    delta = subtract(left, right)
    return dot(delta, delta)


def scalar_readout(integral, offset, clock):
    a, b = integral
    shift = apply(((a, b), (b, -a)), offset)
    assert pairing(clock, clock) == -1
    normalization = -pairing(clock, null_leg)
    assert normalization > 0 and dot(offset, offset) > 0
    image = apply(null_rotation(*shift), clock)
    scalar = -2 * (pairing(clock, image) + 1)
    return scalar / (normalization**2 * dot(offset, offset))


def gram_entry(read, first, second):
    return (read(0, first) + read(0, second) - read(first, second)) / 2


def recover_coefficients(read, point, landmarks):
    first, second = landmarks
    aa = gram_entry(read, first, first)
    ab = gram_entry(read, first, second)
    bb = gram_entry(read, second, second)
    determinant = aa * bb - ab**2
    assert determinant > 0
    p, q = (gram_entry(read, anchor, point) for anchor in landmarks)
    return ((bb * p - ab * q) / determinant, (aa * q - ab * p) / determinant)


def check_holonomy_and_ranks():
    times = (Q(0), Q(1, 4), Q(1, 2), Q(3, 4), Q(1))
    offsets = ((Q(2, 5), Q(0)), (Q(1, 3), Q(-2, 5)))
    alpha, x, y = Q(3, 2), Q(2, 3), Q(-1, 4)
    clock = (alpha, (1 + x*x + y*y) / (2 * alpha), x, y)
    standard_clock = previous["CLOCK"]
    assert -pairing(clock, null_leg) == alpha
    profiles = (
        lambda u: (Q(0), Q(0)),
        lambda u: (Q(3, 5) * u, Q(4, 5) * u),
        lambda u: (u, u*u),
    )
    for rank, profile in enumerate(profiles):
        def read(a, b):
            return scalar_readout(subtract(profile(b), profile(a)), offsets[0], clock)

        for a, b in product(times, repeat=2):
            expected = distance_squared(profile(a), profile(b))
            assert read(a, b) == expected
            assert scalar_readout(subtract(profile(b), profile(a)), offsets[1], standard_clock) == expected
            assert gram_entry(read, a, b) == dot(profile(a), profile(b))

        first, second = times[2], times[-1]
        if rank == 0:
            assert all(read(0, t) == 0 for t in times)
        elif rank == 1:
            for t in times:
                coefficient = gram_entry(read, first, t) / read(0, first)
                assert tuple(coefficient * component for component in profile(first)) == profile(t)
        else:
            assert read(0, first) * read(0, second) - gram_entry(read, first, second)**2 == Q(1, 16)
            for t in times:
                coefficients = recover_coefficients(read, t, (first, second))
                actual = apply(tuple(zip(profile(first), profile(second))), coefficients)
                assert actual == profile(t)

    print("Ranks zero, one, and two replay with two offsets and two clock normalizations.")


def check_fixed_window():
    def first(u):
        return (u, Q(0))

    def second(u):
        return (u, u * (1-u))

    for displacement in ((Q(3, 7), Q(2, 5)), (Q(0), Q(1))):
        clock = previous["CLOCK"]
        assert scalar_readout(first(Q(1)), displacement, clock) == scalar_readout(
            second(Q(1)), displacement, clock
        )
        assert scalar_readout(first(Q(1, 2)), displacement, clock) < scalar_readout(
            second(Q(1, 2)), displacement, clock
        )
    print("A full-window collision separates at the half-window.")


def check_noisy_landmarks():
    clean = ((Q(0), Q(0)), (Q(1), Q(0)), (Q(0), Q(2)), (Q(3, 5), Q(4, 5)))
    noisy = ((Q(0), Q(0)), (Q(101, 100), Q(0)),
             (Q(0), Q(199, 100)), (Q(61, 100), Q(79, 100)))
    error_cap, minimum_eigenvalue = Q(1, 20), Q(1)
    assert error_cap <= minimum_eigenvalue / 6

    def measured_read(a, b):
        return distance_squared(noisy[a], noisy[b])

    for a, b in product(range(4), repeat=2):
        assert abs(measured_read(a, b) - distance_squared(clean[a], clean[b])) <= error_cap

    assert gram_entry(measured_read, 1, 2) == 0
    roots = (Q(101, 100), Q(199, 100))
    assert tuple(gram_entry(measured_read, i, i) for i in (1, 2)) == tuple(x*x for x in roots)
    reconstructed = tuple(gram_entry(measured_read, i, 3) / root for i, root in zip((1, 2), roots))
    assert reconstructed == noisy[-1]
    assert dot(clean[-1], clean[-1]) == 1
    squared_error = distance_squared(reconstructed, clean[-1])
    bound = 3 * error_cap + 3 * error_cap / minimum_eigenvalue
    assert squared_error == Q(1, 5000) <= bound**2
    print("Landmark noise leaves squared reconstruction error 1/5000 within the certified bound.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_holonomy_and_ranks()
    check_fixed_window()
    check_noisy_landmarks()
