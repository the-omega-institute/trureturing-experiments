"""Vacuum resolvents and transfer envelopes for the isolated cubic triad.

Run with Python 3. The occupation cutoff includes n=0 through n=N.
The continued fraction uses the convention m_N=<0,(J_N-i)^(-1)0>.
The deficiency-solution data are finite numerical checks.
"""

from fractions import Fraction as Q
from itertools import product
from cmath import phase
from math import atan2, factorial, pi, sqrt, tau


def vacuum_imaginary(cutoff, one):
    tail = one
    for n in range(cutoff, 0, -1):
        tail = one / (one + n**3 * tail)
    return tail


def separated_limit_bound():
    """Exact lower bound for the difference of parity limits."""
    # The continuant D_n has D_n=D_{n-1}+n^3 D_{n-2}. Removing
    # the parity product P_n=n^3 P_{n-2} gives F_n=D_n/P_n.
    d_before, d_previous = 1, 1
    p_before, p_previous = 1, 1
    for n in range(1, 513):
        d_current = d_previous + n**3 * d_before
        p_current = n**3 * p_before
        d_before, d_previous = d_previous, d_current
        p_before, p_previous = p_previous, p_current
    F = max(Q(d_before, p_before), Q(d_previous, p_previous))

    # If A_m=binom(2m,m)/4^m then 1/sqrt(4m+1)<=A_m<=1/sqrt(m+1).
    # Verify the polynomial differences in the two induction steps.
    for m in (1, 2, 3, 257):
        assert (2*m - 1)**2 * (4*m + 1) - (2*m)**2 * (4*m - 3) == 1
        assert (2*m)**2 * m - (2*m - 1)**2 * (m + 1) == 3*m - 1
        assert (2*m + 1)**2 - m * (4*m + 1) == 3*m + 1
    # Thus P_{2m-1}/P_{2m}=A_m^3 and P_{2m}/P_{2m+1}
    # are each at most m^-3/2. The tail past 512 is at most
    # 2 sum_{m>=256} m^-3/2 <= 2/256^(3/2) + 4/sqrt(256).
    tail_bound = Q(2, 256 * 16) + Q(4, 16)
    # max(F_n,F_{n-1}) grows by at most 1+P_{n-1}/P_n per step.
    # Its remaining product is <=exp(tail_bound)<=1/(1-tail_bound).
    cap = F / (1 - tail_bound)
    # The absolute adjacent-convergent difference is
    # (n!)^3/(D_n D_{n-1}) = 1/(F_n F_{n-1}).
    assert p_before * p_previous > 0
    return 1 / cap**2


def check_resolvents():
    exact = [vacuum_imaginary(n, Q(1)) for n in range(41)]
    numerator_before, numerator = 0, 1
    denominator_before, denominator = 1, 1
    for n in range(1, len(exact)):
        numerator_before, numerator = numerator, numerator + n**3 * numerator_before
        denominator_before, denominator = denominator, denominator + n**3 * denominator_before
        assert exact[n] == Q(numerator, denominator)
        gap = Q(factorial(n)**3, denominator * denominator_before)
        assert (exact[n] - exact[n - 1]) * (-1)**n == gap
    for n in range(2, len(exact)):
        assert (exact[n] - exact[n - 2]) * (-1)**n < 0
    bound = separated_limit_bound()
    assert bound > Q(1, 25)
    print(f"Exact lower bound for the even-minus-odd limit gap {float(bound):.9f}.")
    even, odd = 1., 0.
    for cutoff in (16, 256, 4096, 65536, 262144, 1048576):
        next_even = vacuum_imaginary(cutoff, 1.)
        next_odd = vacuum_imaginary(cutoff + 1, 1.)
        assert odd < next_odd < next_even < even
        assert next_even - next_odd >= float(bound)
        even, odd = next_even, next_odd
        print(f"N={cutoff:7d}, even Im m={even:.10f}, odd Im m={odd:.10f}.")
    for cutoff, limit in ((1048576, even), (1048577, odd)):
        assert abs(vacuum_imaginary(cutoff + 524288, 1.) - limit) < 4e-5


def moving_form(t, v, w):
    return abs(v)**2 + abs(w)**2 - t * (v * w.conjugate()).real


def exact_form(t, v, w):
    return sum(a*a + b*b - t*a*b for a, b in zip(v, w))


def check_form():
    for t, v, w in product((Q(-3, 2), Q(0), Q(5, 7)), ((Q(2, 3), Q(3, 7)), (Q(-1), Q(1, 2))),
                          ((Q(1, 3), Q(-2)), (Q(0), Q(1)))):
        moved = tuple(t*a - b for a, b in zip(v, w))
        assert exact_form(t, moved, v) == exact_form(t, v, w)
        squared = sum(a*a + b*b for a, b in zip(v, w))
        assert (1 - abs(t)/2)*squared <= exact_form(t, v, w) <= (1 + abs(t)/2)*squared
    print("The real-coefficient transfer preserves the moving quadratic form in exact rational fixtures.")


def check_deficiency(diagonal):
    counts = (256, 1024, 4096, 16384, 65536)
    starts = ((1. + 0j, 1j), (0j, 1. + 0j))
    # The first solution satisfies a_0*u_1+(b_0-i)*u_0=0.
    assert starts[0][1] - 1j*starts[0][0] == 0
    unscaled = [
        (u1, ((1j - diagonal)*u1 - u0) / 2**1.5) for u0, u1 in starts
    ]
    normalized = [(v1, 2**.75*v2) for v1, v2 in unscaled]
    base_determinant = normalized[0][1]*normalized[1][0] - normalized[1][1]*normalized[0][0]
    determinant_product = 1.
    shells = [[0., 0.] for _ in counts]
    min_form, max_form = float("inf"), 0.
    for n in range(2, 2*counts[-1]):
        coefficient = (1j - diagonal*n) / (n*(n+1))**.75
        determinant = (n*n/(n*n - 1))**.75
        if n < 48:
            unscaled = [
                (u, ((1j - diagonal*n)*u - n**1.5*w) / (n+1)**1.5)
                for w, u in unscaled
            ]

        for index, (previous, current) in enumerate(normalized):
            if abs(coefficient.real) <= .5:
                form = moving_form(coefficient.real, current, previous)
                min_form, max_form = min(min_form, form), max(max_form, form)
            for j, cutoff in enumerate(counts):
                if cutoff <= n < 2*cutoff:
                    shells[j][index] += abs(current)**2 / n**1.5
            next_value = coefficient*current - determinant*previous
            normalized[index] = current, next_value
            if n < 48:
                assert abs(next_value - (n+1)**.75*unscaled[index][1]) < 1e-11

        determinant_product *= determinant
        if n in counts:
            telescoped = (2*n/(n+1))**.75
            assert abs(determinant_product - telescoped) < 1e-11
            actual = normalized[0][1]*normalized[1][0] - normalized[1][1]*normalized[0][0]
            assert abs(actual/base_determinant - telescoped) < 1e-8

    scaled = [[sqrt(cutoff)*value for value in row] for cutoff, row in zip(counts, shells)]
    for column in zip(*scaled):
        assert min(column) > 0 and max(column)/min(column) < 1.25
    assert 0 < min_form <= max_form < 1e3
    print(f"nu={diagonal:g}, moving form range [{min_form:.6f}, {max_form:.6f}].")
    for cutoff, row in zip(counts, scaled):
        print(f"N={cutoff:5d}, sqrt(N) shell squared norms {row[0]:.8f}, {row[1]:.8f}.")


def check_positive_diagonal_phases():
    # At z=i, q+mp solves the forced vacuum equation. The hard right
    # boundary gives m_N=-q_{N+1}/p_{N+1}. The real z=0 row describes
    # the projective direction of that same boundary in real coordinates.
    p = 1j, (-2 - 1j) / 2**.75
    q = 1., (1j - 1) / 2**.75
    real_p = 0., -1 / 2**.75
    real_q = 1., -1 / 2**.75
    norm_p, norm_q, overlap = 1., 0., 0j
    blocks = ((16_384, 25_000), (65_536, 82_000))
    samples = {(index, parity): [] for index in range(len(blocks)) for parity in (0, 1)}
    max_cutoff = blocks[-1][1]
    for n in range(1, max_cutoff + 1):
        if n >= 2:
            scale = (n*(n+1))**.75
            coefficient = (1j - n) / scale
            determinant = (n*n/(n*n - 1))**.75
            p = p[1], coefficient*p[1] - determinant*p[0]
            q = q[1], coefficient*q[1] - determinant*q[0]
            real_p = real_p[1], coefficient.real*real_p[1] - determinant*real_p[0]
            real_q = real_q[1], coefficient.real*real_q[1] - determinant*real_q[0]
        norm_p += abs(p[0])**2 / n**1.5
        norm_q += abs(q[0])**2 / n**1.5
        overlap += p[0]*q[0].conjugate() / n**1.5
        value = -q[1] / p[1]
        if n in (1, 10, 256, 2048):
            continued = 1 / (n - 1j)
            for j in range(n - 1, -1, -1):
                continued = 1 / (j - 1j - (j+1)**3 * continued)
            assert abs(value - continued) < 1e-12
        for index, (lower, upper) in enumerate(blocks):
            if lower <= n <= upper:
                angle = atan2(real_q[1], real_p[1]) % pi
                samples[index, n % 2].append((angle, value))

    # Im m = sum |q_j+m p_j|^2 on the finite Weyl circle. Use the
    # resulting final-cutoff circle for both parities and both bands.
    center = (.5j - overlap.conjugate()) / norm_p
    radius = sqrt(abs(center)**2 - norm_q / norm_p)
    assert abs(radius - 1/(2*norm_p)) < 1e-12
    previous_deviation = {}
    for (index, parity), points in samples.items():
        angles, values = zip(*points)
        turn = sum(
            (current - previous + pi/2) % pi - pi/2
            for previous, current in zip(angles, angles[1:])
        ) / pi
        assert abs(turn) > 3
        radius_error = max(abs(abs(value-center) / radius - 1) for value in values)
        circle_bins = {int(32 * ((phase(value-center) % tau) / tau)) for value in values}
        assert len(circle_bins) == 32
        assert radius_error < .03
        if index:
            assert radius_error < previous_deviation[parity]
        previous_deviation[parity] = radius_error
        print(f"nu=1, cutoff band {blocks[index]}, parity {parity}, winding {turn:+.3f}, "
              f"32 circle bins, maximum relative radial error {radius_error:.6f}.")
    print(f"Common finite Weyl circle center {center:.8f}, radius {radius:.8f}.")


if __name__ == "__main__":
    check_resolvents()
    check_form()
    for nu in (.5, 1.5, 3.):
        check_deficiency(nu)
    check_positive_diagonal_phases()
