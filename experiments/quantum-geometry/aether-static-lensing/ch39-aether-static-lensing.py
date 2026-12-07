from cmath import exp, phase
from fractions import Fraction as Q
from math import cos, cosh, isclose, pi, sin, sqrt


def integrate_half_line(function):
    intervals = 4096
    step = 16 / intervals
    weighted = sum((4 if i % 2 else 2) * function(step * i) for i in range(1, intervals))
    return step * (function(0) + weighted + function(16)) / 3


p = sqrt((2 * sqrt(2) - 1) / 8)
q = sqrt((2 * sqrt(2) + 1) / 8)
mu = complex(p, -q)


def projected_deflection(impact):
    return -(mu * integrate_half_line(lambda t: exp(-mu * impact * cosh(t)) * cosh(t))).real / pi


def optical_gradient_deflection(impact):
    # Substitute the unperturbed line coordinate z=b sinh(t).
    def integrand(t):
        c = cosh(t)
        radius = impact * c
        radial_derivative = (p + 1 / radius) * cos(q * radius) + q * sin(q * radius)
        return exp(-p * radius).real * radial_derivative / c

    return -integrate_half_line(integrand) / pi


def main():
    for y in (Q(0), Q(1, 4), Q(1)):
        denominator = 2 * y**2 - y + 1
        time_response = (1 - 2 * y) / denominator
        conformal_response = 2 * y / denominator
        assert time_response - conformal_response == (1 - 4 * y) / denominator

    impact = 0.001
    assert isclose(-pi * impact * projected_deflection(impact), 1, rel_tol=1e-5)
    for index in (5, 6, 7, 8):
        impact = (index * pi - phase(mu) / 2) / q
        bend = projected_deflection(impact)
        assert isclose(bend, optical_gradient_deflection(impact), rel_tol=1e-10, abs_tol=1e-22)
        assert bend > 0 if index % 2 else bend < 0
        print(f"b={impact:.6f}  signed metric deflection={bend:+.9e}")


if __name__ == "__main__":
    main()
