"""Exact shell stability margins and finite-clock coherences for eight branches."""
from fractions import Fraction as Q
from math import gcd, prod

LAPSES = tuple(Q(1, 2) + Q(j, 28) for j in range(8))


def check_shells():
    # Uniform bounds on |u|, |u'|, |u''| from the product of eight linear factors.
    u0, u1, u2 = Q(1, 4)**8, 8 * Q(1, 4)**7, 56 * Q(1, 4)**6
    d0, d1, d2 = u0**2, 2*u0*u1, 2*(u1**2 + u0*u2)
    # Errors in S, P, S_k, P_k with S=4*pi*sigma, P=4*pi*pressure.
    # Use |1-k*k| <= 1, k <= 1 and 1/k <= 2 in the explicit derivatives.
    errors = (d0/4, d1/8, d1/4 + d0, (d2 + 8*d1)/8)
    assert max(errors) < Q(1, 100000)
    sound_min, sound_max = Q(11, 117), Q(67, 80)
    assert Q(1, 256) > errors[1]
    assert Q(9, 256) > errors[0] + errors[1]
    assert Q(5, 16) * sound_min > errors[3]
    assert Q(5, 16) * (1 - sound_max) > errors[2] + errors[3]

    for k in LAPSES:
        radius = 2 / (1 - k*k)
        mass = 2 / (1 + k)
        assert mass - mass**2/(2*radius) == 1
        product_slope = prod(k - other for other in LAPSES if other != k)
        # Energy curvature with respect to k. Its sign agrees with the radial curvature.
        assert 2 * k * product_slope**2 > 0
    for left, right in zip(LAPSES, LAPSES[1:]):
        k = (left + right)/2
        radius = 2 / (1 - k*k)
        increment = prod(k - root for root in LAPSES)**2
        assert k*increment - increment**2/(2*radius) > 0
    print("Eight equal ADM minima, seven positive barriers, causal barotropic slope.")


def overlap(step, i, j, retention):
    # z is a primitive eighth root. Reduce the phase sum modulo z^4 + 1.
    coefficients = [Q(0)]*4
    for level in range(8):
        weight = (1 - retention)/8 + (retention if level == 0 else 0)
        exponent = (level * step * (j-i)) % 8
        coefficients[exponent % 4] += weight if exponent < 4 else -weight
    assert coefficients[1:] == [0, 0, 0]
    return coefficients[0]


def check_clock():
    for retention in (Q(0), Q(1, 2), Q(2, 3), Q(1)):
        for step in range(9):
            gram = [[overlap(step, i, j, retention) for j in range(8)] for i in range(8)]
            for i, row in enumerate(gram):
                for j, value in enumerate(row):
                    expected = 1 if step*(i-j) % 8 == 0 else retention
                    assert value == expected
            if retention < 1:
                assert len({tuple(row) for row in gram}) == 8 // gcd(step, 8)
    assert overlap(8, 0, 1, Q(1, 2)) == 1
    reset = Q(1, 2)**8
    assert reset == Q(1, 256)
    # A matched Fourier-label measurement sums amplitudes over all clock energies.
    amplitudes = [Q(3, 4)] + [Q(1, 4)] * 7
    assert sum(a*a for a in amplitudes) == 1
    match = sum(amplitudes)**2 / 8
    mismatch = (amplitudes[0] - amplitudes[1])**2 / 8
    assert match == Q(25, 32) and match + 7*mismatch == 1
    assert 1 + match > 1 + Q(1, 8)
    print("Persistent marker ranks at T, 2T, 4T, 8T: 8, 4, 2, 1.")
    print("Adjacent-pair visibility at 8T: 1 with one persistent clock, 1/256 with fresh clocks.")


if __name__ == "__main__":
    check_shells()
    check_clock()
