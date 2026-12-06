"""Compact tensor readout, an acoustic causal window and sharp phase-noise tolerance."""
from math import acos, comb, cos, cosh, exp, factorial, pi, sin, sinh, sqrt

import numpy as np
from numpy.polynomial import Polynomial
from scipy.optimize import brentq
from scipy.special import roots_legendre, spherical_jn


CARRIER = 128 * pi  # Carrier angular frequency times drive duration.
ENVELOPE = Polynomial([1, 0, -1]) ** 8


def pulse(s, order=0):
    u = 2*s - 1
    value = sum(comb(order, j) * (-1j*CARRIER) ** (order-j)
                * 2**j * ENVELOPE.deriv(j)(u) for j in range(order+1))
    return (np.exp(-1j*CARRIER*(s-.5)) * value).real


def envelope_transform(z):
    t = abs(z) / 2
    return 2**8 * factorial(8) * spherical_jn(8, t) / t**8


def composite_rule(lo, hi, cells, order):
    q, w = roots_legendre(order)
    h = (hi-lo) / cells
    points = lo + h * (np.arange(cells)[:, None] + (1 + q)/2)
    return points.ravel(), np.tile(h*w/2, cells)


def spectral(order):
    y, w = composite_rule(0, 2, 256, order)
    f = (envelope_transform(CARRIER*(y-1)) + envelope_transform(CARRIER*(y+1))) / 2
    p = w * y**5 * f**2
    number = p.sum()
    b = (p @ ((6+(6-y*y)**2/5)/11)) / number
    cross = 5/44 * np.exp(1j*y) * (18/y-2*y-42/y**3 + 1j*(42/y**2-4))
    return number, b, (p @ cross)/number


def spectral_tail():
    t_min = CARRIER / 2
    hankel_sum = sum(factorial(8+k) / (factorial(k)*factorial(8-k)*(2*t_min)**k)
                     for k in range(9))
    coefficient = 2**8 * factorial(8) * hankel_sum
    return 10 * coefficient**2 * (4/CARRIER)**18 / (8 * 2**8)


def retarded_check(number):
    ell = 1/CARRIER
    s, w = composite_rule(ell, 1, 256, 12)
    ds = s-ell
    delayed = (2*ell*pulse(ds,6) + 4*pulse(ds,5) + 18/ell*pulse(ds,4)
               + 42/ell**2*pulse(ds,3) + 42/ell**3*pulse(ds,2))
    return (5*pi/44) * ((w*pulse(s)) @ delayed) / (CARRIER**6 * number)


def worst_horizontal(m, c, d):
    cutoff = sqrt((c-d)/(c+d))
    if abs(m) <= cutoff:
        return 2*sqrt((c-d)*(c+d))*abs(m) - c
    return (c+d)*m*m - d


def attaining_ensemble(m, c, yy):
    d = abs(yy)
    cutoff = sqrt((c-d)/(c+d))
    if m == 0:
        v, u = 0, 0
    else:
        v = sqrt(min(1, m/cutoff))
        u = m/v
    alpha, beta = acos(u)+acos(v), acos(u)-acos(v)
    # Reflect and interchange so both first moments are m and purely real.
    sign = -1 if yy > 0 else 1
    return [(r*a, r*sign*b) for a,b in [(alpha,beta),(beta,alpha)] for r in (-1,1)]


def main():
    number, ratio, cross = spectral(12)
    np.testing.assert_allclose(spectral(8), (number,ratio,cross), rtol=3e-12, atol=2e-14)
    tail = spectral_tail()
    assert tail/number < 1e-20
    assert abs(retarded_check(number)-cross.real) < 1e-11
    n = .2
    nb, phase, covariance = n*ratio, n*cross.real, n*cross.imag
    common = exp(-(n+nb)/2)
    c, yy = common*cosh(covariance), common*sinh(covariance)
    yz = -exp(-n/2)*sin(phase/2)
    def score(m):
        return yz*m + worst_horizontal(m,c,abs(yy))
    threshold = brentq(lambda m: score(m)-1,0,1)
    for m in (0, .5, .9, .99, 1):
        atoms = attaining_ensemble(m,c,yy)
        for k in (0,1):
            assert abs(sum(np.exp(1j*z[k])/4 for z in atoms)-m) < 1e-14
        observed = sum((c*cos(a)*cos(b)+yy*sin(a)*sin(b)+yz*cos(a))/4 for a,b in atoms)
        assert abs(score(m)-observed) < 1e-14
    omega = 2*pi*18740
    distance = 299792458/omega
    print(f"D={distance:.3f} m, drive {1e3*CARRIER/omega:.6f} ms, "
          f"material travel (6000 m/s) {1e3*distance/6000:.3f} ms")
    print(f"number integral {number:.9g}, absolute spectral tail < {tail:.3g}")
    print(f"N_B={nb:.9f}, phase={phase:.9f}, covariance={covariance:.9f}")
    print(f"XX={c:.9f}, YY={yy:.9f}, YZ={yz:.9f}, ideal sum={score(1):.9f}")
    print(f"equal material visibility threshold {threshold:.9f}, worst score at 0.90={score(.9):.9f}")


if __name__ == '__main__':
    main()
