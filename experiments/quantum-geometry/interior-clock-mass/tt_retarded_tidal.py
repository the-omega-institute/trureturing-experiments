"""Free one-packet overlap and local retarded quadrupole transfer, in SI units."""

from math import pi

import numpy as np
from scipy.integrate import quad
from scipy.special import roots_hermite, spherical_jn


C = 299_792_458.0
OMEGA = 2*pi*18_740
WIDTH = 600/OMEGA
RADIUS = 0.1


def angular(y):
    return spherical_jn(0, y) - 10*spherical_jn(2, y)/7 + spherical_jn(4, y)/14


def retarded(y):
    return 1 + 2j/y - 3/y**2 - 3j/y**3 + 3/y**4


def frequency_average(distance, order):
    # The conserved real Gaussian source has a negligible negative-carrier tail.
    x, weights = roots_hermite(order)
    omega = OMEGA + x/WIDTH
    assert min(omega) > 0
    p = weights * (omega/OMEGA)**5 * np.exp(-(omega*RADIUS/C)**2)
    p /= p.sum()
    y = omega*distance/C
    a = angular(y)
    shifted = p @ (np.exp(-1j*y)*a)
    best = p @ a**2
    np.testing.assert_allclose(a, 2.5*np.imag(np.exp(1j*y)*retarded(y))/y,
                               rtol=1e-12, atol=1e-16)
    return shifted, best


def angular_integral(y):
    # QAWO integrates the azimuth-averaged squared TT projection with cos(y*mu).
    integral, _ = quad(lambda mu: 0.25 + 1.5*mu**2 + 0.25*mu**4, -1, 1,
                       weight="cos", wvar=y, epsabs=1e-14)
    return integral/(8/5)


if __name__ == "__main__":
    for km in (100, 1000, 4000, 10000):
        distance = 1000*km
        y = OMEGA*distance/C
        assert abs(angular(y)-angular_integral(y)) < 2e-14
        g, best = frequency_average(distance, 160)
        coarse, best_coarse = frequency_average(distance, 96)
        assert abs(g-coarse) < 5e-15 and abs(best-best_coarse) < 5e-15
        assert 0 < abs(g)**2 <= best <= 1
        print(f"D={km:5d} km  y={y:.6f}  |H-1|={abs(retarded(y)-1):.7g}  "
              f"Γ={g.real:.8g}{g.imag:+.8g}j  |Γ|²={abs(g)**2:.10g}  best={best:.10g}")
