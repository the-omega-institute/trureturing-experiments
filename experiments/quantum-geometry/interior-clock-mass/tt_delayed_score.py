"""A bounded positive-drive test from six calibrated harmonics at one delay."""

from cmath import exp as cexp, phase
from math import exp, fsum, pi, sin, sqrt

from tt_delayed_packet import fringe_pair


def squared_polynomial_coefficients(a):
    # Coefficients of F(y) with z=exp(iy), sin(y)=(z-z^-1)/(2i).
    # F(y)=-4 sin³(y)+2a sin²(y)+3a² sin(y)-a³.
    positive = [a-a**3, -1.5j*(a*a-1), -a/2, -0.5j]
    coeff = {k: value for k,value in enumerate(positive)}
    coeff.update({-k: positive[k].conjugate() for k in (1, 2, 3)})
    return {k: sum(coeff[j] * coeff.get(k-j, 0) for j in coeff) for k in range(7)}


def replay(s, d=0.35):
    spread = pi/600
    overlap = sqrt(s) * cexp(1j*pi/6) * sin(spread)/spread
    u = abs(overlap) * d
    a = 2*u
    coefficients = squared_polynomial_coefficients(a)
    score_terms = [coefficients[0].real]
    error_gain = 0.0
    ring_score_terms = [coefficients[0].real]
    for k in range(1, 7):
        blank = exp(-(k*d)**2/2)
        ring, modified = fringe_pair(k*d, overlap)
        score_terms.append(2*(coefficients[k]*modified/blank).real)
        ring_score_terms.append(2*(coefficients[k]*ring/blank).real)
        error_gain += 2*abs(coefficients[k])/blank

    def square_at(alpha):
        x = sin(a * sin(alpha))/a
        return (2*x*x - 1 - (4*x**3 - 3*x))**2

    for angles in (256, 512):
        ring_integral = fsum(square_at(2*pi*i/angles) for i in range(angles))/angles
        correction = sin(3*phase(overlap)) * (5+u*u) * exp(-1)
        predicted = a**6 * (ring_integral - correction)
        assert abs(fsum(ring_score_terms) - a**6*ring_integral) < 3e-14
        assert abs(fsum(score_terms) - predicted) < 3e-14
    assert predicted < 0
    print(f"s={s:g} score={predicted:.10g} ring={a**6*ring_integral:.10g} "
          f"vacuum-scaled error gain={error_gain:.8f} "
          f"raw complex error tolerance={-predicted/error_gain:.7g}")


if __name__ == "__main__":
    for overlap in (0.5, 0.1, 0.000167):
        replay(overlap)
