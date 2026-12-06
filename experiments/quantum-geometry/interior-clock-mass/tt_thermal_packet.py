"""Independent phase-space integral and finite-sample bounds for a thermal mode."""

from decimal import Decimal, localcontext
from math import ceil, exp, log, log1p, pi

import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_hermitenorm


def calibration(n, s):
    r2 = brentq(lambda u: (1 - s*u) * exp(-(n + 0.5)*u) - 0.5,
                0, log(2)/(n + 0.5))
    t = s*r2
    b = -log1p(-t)/(2*t)
    blank = exp(-(n + 0.5)*r2)
    assert 0.5 < b < 1
    assert abs(blank * exp(-2*t*b) - 0.5) < 2e-12
    return r2, b, blank


def gaussian_moments(h, b):
    # Extra precision preserves the fourth-order residual after subtracting one.
    with localcontext() as ctx:
        ctx.prec = 64
        h, b = Decimal(str(h)), Decimal(str(b))
        vx, vy = 1 + 2*h*(1-b), 1 + 2*h*b
        tx, ty = vx/(2*vx-1), vy/(2*vy-1)
        mass = vx*vy/((2*vx-1)*(2*vy-1)).sqrt()
        mean = 1 - h + h*(tx+ty)/2
        return float(mass*(mean**2 + h*h*(tx*tx + ty*ty)/2) - 1)


def integrate(h, b, order):
    # Integrate (P_Q - P_C)^2/P_C over both real phase-space coordinates.
    nodes, weights = roots_hermitenorm(order)
    x2, y2 = nodes[:, None]**2, nodes[None, :]**2
    dx, dy = 2*h*(1-b), 2*h*b
    log_c = (x2*dx/(1+dx) + y2*dy/(1+dy) - log1p(dx) - log1p(dy))/2
    log_q = np.log1p(h*((x2+y2)/2 - 1))
    integrand = np.exp(log_c) * np.expm1(log_q-log_c)**2
    return (weights @ integrand @ weights)/(2*pi)


def design(n, s, error):
    r2, b, blank = calibration(n, s)
    h = s/n
    chi2 = gaussian_moments(h, b)
    for order in (32, 64):
        assert np.isclose(integrate(h, b, order), chi2, rtol=2e-7, atol=0)
    t = s*r2
    blank2 = blank**4
    quantum = ((1-t)*blank, (1-4*t)*blank2)
    gap = 2*t*t*blank**2*blank2
    statistic = (blank2+quantum[1])*blank**2 - 2*quantum[0]**2*blank2
    assert abs(statistic + gap) < 1e-13
    lower = ceil(log1p(4*(1-2*error)**2)/log1p(chi2))
    per_block = ceil(2*(22/gap)**2*log(8/error))
    return chi2, lower, per_block


if __name__ == "__main__":
    for n in (0.2, 1.0, 3.0):
        r0sq = log(2)/(n+0.5)
        limit = 1 + (n*r0sq/2)**2
        for h in (0.1, 0.01, 0.001):
            s = n*h
            chi2, lower, per_block = design(n, s, 0.05)
            print(f"n={n:g} s={s:g}  chi2/h^4={chi2/h**4:.8f}  limit={limit:.8f}"
                  f"  necessary={lower}  sufficient/block={per_block:.4g}")
        assert abs(chi2/h**4-limit) < 0.005*limit
