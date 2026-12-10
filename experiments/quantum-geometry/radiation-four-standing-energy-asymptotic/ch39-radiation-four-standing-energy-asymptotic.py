"""Verify the core Riccati identities and sample the universal energy profile."""

from fractions import Fraction as Q
from math import exp, isclose, sqrt


def quadrature(function, left, right, steps):
    width = (right - left) / steps
    total = function(left) + function(right)
    for step in range(1, steps):
        total += (4 if step % 2 else 2) * function(left + step * width)
    return width * total / 3


def profile(s, integral_steps):
    turning = sqrt(11 / 7)
    turning_value = sqrt(21) / 2
    turning_exponential = exp(5 * turning**2 / 4)
    integrand = lambda t: exp(5 * t*t / 4)
    if s <= turning:
        center_term = turning_exponential / (turning_value - 1.5 * turning)
        denominator = center_term + quadrature(integrand, s, turning, integral_steps) / 2
        value = 1.5 * s + exp(5 * s*s / 4) / denominator
    else:
        center_term = turning_exponential / (turning_value + 1.5 * turning)
        denominator = center_term + quadrature(integrand, turning, s, integral_steps) / 2
        value = -1.5 * s + exp(5 * s*s / 4) / denominator
    return exp(-s*s / 2) * value


def verify():
    for branch in (1, -1):
        for step in range(1, 19):
            s, difference = Q(step, 10), Q(step + 3, 10)
            base = branch * Q(3, 2) * s
            f = base + difference
            potential = Q(21, 4) * s*s - 3
            exact = s*f + branch*(f*f - potential)/2
            predicted = branch*Q(3, 2) + Q(5, 2)*s*difference + branch*difference**2/2
            assert exact == predicted
    k = Q(11, 7)
    assert 33 - 21*k == 0
    assert Q(21, 4)*k - 3 == Q(21, 4)
    assert Q(21, 4) - Q(9, 4)*k == Q(12, 7)
    assert isclose(profile(sqrt(float(k)), 64), sqrt(21) / 2 * exp(-float(k)/2))
    first = 2 * quadrature(lambda s: profile(s, 120), 0, 8, 400)
    second = 2 * quadrature(lambda s: profile(s, 240), 0, 8, 800)
    assert abs(first - second) < 2e-4
    print("36 exact Riccati fixtures and three exact turning identities passed")
    print(f"profile sample Y(0)={profile(0, 240):.8f}, integral={second:.8f}")


if __name__ == "__main__":
    verify()
