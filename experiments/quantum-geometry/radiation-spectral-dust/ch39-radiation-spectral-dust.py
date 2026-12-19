"""Check the cut Mellin moment and the continuum dust coefficient."""

from math import exp, gamma, log, pi


def matched_weight(s):
    if s <= 4:
        return 1 - 2*max(0, 1-1/s)**2.5 + max(0, 1-2/s)**2.5
    coefficient = 1.0
    inverse_power = 1/s
    total = 0.0
    for order in range(1, 49):
        coefficient *= -(3.5-order)/order
        if order >= 2:
            total += coefficient*(2**order-2)*inverse_power
        inverse_power /= s
    return total


def integrate(function, breakpoints, panels):
    result = 0.0
    for first, last in zip(breakpoints, breakpoints[1:]):
        step = (last-first)/panels
        middle = sum((4 if j%2 else 2)*function(first+j*step) for j in range(1, panels))
        result += (function(first)+middle+function(last))*step/3
    return result


def check_mellin():
    # x=(0,1,2), weights (1,-2,1), at p=5/4.
    p = 1.25
    beta = gamma(2-p)*gamma(1.5)/gamma(3.5-p)
    expected = 15*beta/(4*p*(p-1))*(2**p-2)
    bounds = (-64, 0, log(2), log(4), 64)
    integrand = lambda y: exp(p*y)*matched_weight(exp(y))
    result = integrate(integrand, bounds, 16384)
    assert abs(result - integrate(integrand, bounds, 8192)) < 2e-10
    assert abs(result-expected) < 2e-10
    print(f"Mellin weight {result:.12f}, exact beta expression {expected:.12f}")


def check_dust():
    # A=1 and base mass m=1. Include the signed massive terms only.
    number = lambda mass: 4*pi*integrate(
        lambda k: k*k*exp(-pi*k*k/mass), (0, 2, 10), 8192)
    first, second = number(1), number(2**0.5)
    assert abs(first-1) < 2e-12
    assert abs(second-2**0.75) < 2e-12
    signed = -2*first + 2**0.5*second
    assert 0 < signed and abs(signed-(2**1.25-2)) < 3e-12
    print(f"Signed dust coefficient before Fourier normalization {signed:.12f}")


if __name__ == "__main__":
    check_mellin()
    check_dust()
