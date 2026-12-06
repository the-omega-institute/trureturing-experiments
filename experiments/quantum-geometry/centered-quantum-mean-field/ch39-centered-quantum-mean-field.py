"""Exact two-mode coherence and parity-number calculations."""

from fractions import Fraction
from math import comb


ONE = (Fraction(1), Fraction(0))
P = Fraction(4, 5)
COHERENCE = Fraction(2, 5)
# Each amplitude pair has the common normalization sqrt(5).
BRANCHES = ((2, 1), (1, -2))
REVERSED_BRANCHES = tuple((left, -right) for left, right in BRANCHES)


def multiply(left, right):
    real_left, imaginary_left = left
    real_right, imaginary_right = right
    return (
        real_left * real_right - imaginary_left * imaginary_right,
        real_left * imaginary_right + imaginary_left * real_right,
    )


def power(base, exponent):
    if exponent < 0:
        base = (base[0], -base[1])
        exponent = -exponent
    result = ONE
    for _ in range(exponent):
        result = multiply(result, base)
    return result


def occupation_probability(size, count, probability):
    return comb(size, count) * probability**count * (1 - probability)**(size - count)


def occupation_sum(rest, phase, probability):
    real = Fraction(0)
    imaginary = Fraction(0)
    for count in range(rest + 1):
        weight = occupation_probability(rest, count, probability)
        phase_real, phase_imaginary = power(phase, 2 * count - rest)
        real += weight * phase_real
        imaginary += weight * phase_imaginary
    return real, imaginary


def mixture_coherence(rest, phase, branches):
    real = Fraction(0)
    imaginary = Fraction(0)
    for left, right in branches:
        weight = Fraction(left * right, 10)
        branch_real, branch_imaginary = occupation_sum(rest, phase, Fraction(left**2, 5))
        real += weight * branch_real
        imaginary += weight * branch_imaginary
    return real, imaginary


def parity_count_distribution(size, branches):
    return tuple(
        sum(occupation_probability(size, count, Fraction(left**2, 5))
            for left, _ in branches) / 2
        for count in range(size + 1)
    )


def verify(rest):
    # The phase equals exp(2 i arctan(1/(2M))), so M times its angle tends to one.
    tangent = Fraction(1, 2 * rest)
    phase = ((1 - tangent**2) / (1 + tangent**2), 2 * tangent / (1 + tangent**2))
    assert multiply(phase, (phase[0], -phase[1])) == ONE

    multiplier_base = (phase[0], (2 * P - 1) * phase[1])
    multiplier = power(multiplier_base, rest)
    assert occupation_sum(rest, phase, P) == multiplier
    assert occupation_sum(rest, phase, 1 - P) == (multiplier[0], -multiplier[1])

    particle_count = rest + 1
    distribution = parity_count_distribution(particle_count, BRANCHES)
    assert distribution == parity_count_distribution(particle_count, REVERSED_BRANCHES)
    assert sum(distribution) == 1
    assert sum(count * weight for count, weight in enumerate(distribution)) == Fraction(particle_count, 2)
    assert (2 * P - 1)**2 == Fraction(9, 25)
    assert mixture_coherence(rest, ONE, BRANCHES) == mixture_coherence(rest, ONE, REVERSED_BRANCHES) == (0, 0)

    positive = mixture_coherence(rest, phase, BRANCHES)
    negative = mixture_coherence(rest, phase, REVERSED_BRANCHES)
    assert positive == (0, COHERENCE * multiplier[1])
    assert negative == (0, -positive[1])
    trace_distance = abs(positive[1] - negative[1])
    assert trace_distance > Fraction(2, 5)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable the exact checks.")

    for rest in (4, 8, 16, 32):
        verify(rest)
        print(f"N = {rest + 1}: identical parity distribution, trace distance > 2/5.")


if __name__ == "__main__":
    main()
