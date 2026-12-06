"""Reconstruct the finite frequency-moment test from two moving shell packets."""

from cmath import exp as cexp
from fractions import Fraction
from math import ceil, exp, log, pi, sqrt

from sudden_ramsey import ROOTS, number_evolution, potential_residual, shell_scale


def coherent(beta, levels):
    amplitudes = [exp(-abs(beta)**2/2)]
    for n in range(1, levels):
        amplitudes.append(amplitudes[-1]*beta/sqrt(n))
    return amplitudes


def analytic(beta, theta, g):
    displacement = g*(1-cexp(1j*theta))
    return cexp(g*g*(cexp(-1j*theta)-1)
                + displacement*beta.conjugate() - displacement.conjugate()*beta)


def main():
    g = sqrt(log(2))
    b = pi/(8*g)
    for sign in (-1, 0, 1):
        beta = sign*b*(1-1j)
        previous = {}
        for levels, steps in ((24, 1024), (32, 2048)):
            direct = number_evolution(g, levels, steps, coherent(beta, levels))
            for hold, value in direct.items():
                theta = hold*pi/2
                # The number integrator already removes the fixed-radius carrier.
                direct[hold] = value*cexp(-1j*g*g*theta)
                assert abs(direct[hold]-analytic(beta, theta, g)) < 2e-7
                if previous:
                    assert abs(direct[hold]-previous[hold]) < 2e-7
            previous = direct
        quarter = direct[1]*cexp(1j*g*g)
        witness = 2*direct[2].imag**2 + direct[4].real - 1
        assert abs(quarter-0.5) < 2e-8
        assert abs(witness-(0.125 if sign else 0)) < 2e-7
        print(f"kick {sign:+d}: calibrated quarter={quarter:.8f}  "
              f"half={direct[2]:.8f}  full={direct[4]:.8f}  W={witness:.8f}")

    h = 1e-19
    _, inertia, omega = shell_scale(ROOTS[3])
    width = sqrt(h/(2*inertia*omega))
    load = g*h*omega/width
    # Coherent amplitudes in either displaced arm stay within |beta| + 2g.
    span = (2*(sqrt(2)*b+2*g)+6)*width
    window = Fraction(ceil(span*1e9), 10**9)
    bound = potential_residual(ROOTS[3], window, Fraction.from_float(load))
    print(f"load={load:.9g}  six-width radius window={float(window):.9g}  "
          f"one-arm potential phase bound within window={float(bound)*2*pi/(h*omega):.8f}")


if __name__ == "__main__":
    main()
