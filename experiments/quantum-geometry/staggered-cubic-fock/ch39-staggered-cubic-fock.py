"""Replay a nonzero, nonresonant staggered scalar–TT Wick matrix element."""

from fractions import Fraction as Q
from itertools import product


AXES = range(3)
PERIOD = 4
SPACING = (2, 2, 2)
ROOTS = ((1, 0), (0, 1), (-1, 0), (0, -1))
POLARIZATION = ((1, 1, 0), (1, 1, 0), (0, 0, -2))


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def cosine_frequency(momentum):
    """The momentum coordinates here are integer multiples of pi."""
    shell = sum(Q(value % 2, spacing ** 2) for value, spacing in zip(momentum, SPACING, strict=True))
    return 1 - 2 * shell


def bilocal_pairing(first, second, metric, mu, nu):
    """A single ordered Wick placement, in real and imaginary rational parts."""
    total_real = 0
    total_imag = 0
    for vertex in product(range(PERIOD), repeat=3):
        # Use doubled coordinates. Off-diagonal components have two half offsets.
        center = [2 * coordinate for coordinate in vertex]
        if mu != nu:
            center[mu] += 1
            center[nu] += 1
        for shift_mu, shift_nu in product((-1, 1), repeat=2):
            left = center.copy()
            right = center.copy()
            left[mu] += shift_mu
            left[nu] += shift_nu
            right[mu] -= shift_mu
            right[nu] -= shift_nu
            exponent = dot(first, left) + dot(second, right) - dot(metric, center)
            real, imag = ROOTS[exponent % 4]
            total_real -= shift_mu * shift_nu * real
            total_imag -= shift_mu * shift_nu * imag
    denominator = 4 * SPACING[mu] * SPACING[nu] * PERIOD ** 3
    return Q(total_real, denominator), Q(total_imag, denominator)


def read_tt(first, second, metric):
    contractions = [
        (POLARIZATION[mu][nu], bilocal_pairing(first, second, metric, mu, nu))
        for mu in AXES for nu in AXES
    ]
    return tuple(sum(weight * pair[part] for weight, pair in contractions) for part in range(2))


def check_wick_element():
    incoming = (1, 0, 0)
    outgoing = (0, 1, 0)
    outgoing_negative = (0, -1, 0)
    graviton = (1, -1, 0)
    assert tuple(p - q for p, q in zip(incoming, outgoing, strict=True)) == graviton
    assert sum(Q(1, spacing ** 2) for spacing in SPACING) == Q(3, 4) < 1
    assert cosine_frequency(incoming) == cosine_frequency(outgoing) == Q(1, 2)
    assert cosine_frequency(graviton) == 0
    # On (0, pi), these cosines give pi/3 and pi/2. The scalar difference is zero.
    assert sum(POLARIZATION[mu][mu] for mu in AXES) == 0
    assert all(dot(row, graviton) == 0 for row in POLARIZATION)
    assert sum(dot(row, row) for row in POLARIZATION) == 8

    b = (Q(1, 2), Q(1, 2), 0)
    form_factor = dot(b, tuple(dot(row, b) for row in POLARIZATION))
    assert form_factor == 1
    direct = read_tt(incoming, outgoing_negative, graviton)
    swapped = read_tt(outgoing_negative, incoming, graviton)
    assert direct == swapped == (form_factor, 0)
    # The opposite representative of the TT mode rephases the x and y offsets together.
    assert read_tt(incoming, outgoing_negative, (-1, 1, 0)) == direct
    assert read_tt(incoming, outgoing_negative, (1, -1, 1)) == (0, 0)
    assert tuple((a + b) / 2 for a, b in zip(direct, swapped, strict=True)) == (1, 0)

    # Acting with a_p, a_q†, then b_k† on (1,0,0) gives (0,1,1).
    # Every oscillator factor is one and both states survive total cutoff two.
    initial, final = (1, 0, 0), (0, 1, 1)
    assert sum(initial) <= 2 and sum(final) == 2
    assert tuple(b - a for a, b in zip(initial, final, strict=True)) == (-1, 1, 1)

    assert tuple(sum(root[j] for root in ROOTS) for j in range(2)) == (0, 0)
    real, imag = 0, 0
    squared_partial_sums = []
    for phase_real, phase_imag in ROOTS:
        squared_partial_sums.append(real ** 2 + imag ** 2)
        real += phase_real
        imag += phase_imag
    assert (real, imag) == (0, 0)
    assert squared_partial_sums == [0, 1, 2, 1]
    print("Strict CFL 3/4. Staggered TT form factor 1 before unit polarization normalization.")
    print("Both Wick placements, opposite Nyquist phase, and cutoff-two transition verified.")
    print("Time multiplier i. Squared partial sums repeat (0, 1, 2, 1).")


if __name__ == "__main__":
    check_wick_element()
