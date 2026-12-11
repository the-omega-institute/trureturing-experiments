"""Exact arithmetic and finite lattice transfer diagnostics for the bare cutoff."""
from collections import Counter
from ctypes import CDLL, c_double
from fractions import Fraction as F
from math import exp, hypot, isqrt, log, pi, sqrt
import sys

if not __debug__:
    raise RuntimeError("Run with python3 -IB; assertions must be enabled.")

libm = CDLL("libm.so.6")
for name in ("j0", "j1"):
    fn = getattr(libm, name)
    fn.argtypes = (c_double,)
    fn.restype = c_double

MASS = 0.2


def disk(q):
    """Count all signed two-dimensional integer points of squared radius <= q."""
    return sum(2 * isqrt(q - i*i) + 1 for i in range(-isqrt(q), isqrt(q)+1))


def slice_counts(q):
    return disk(q)-1, 2*sum(disk(q-h*h) for h in range(1, isqrt(q)+1))


def grouped_lattice(q):
    """Mode multiplicities by h and K squared, counting the signed vectors."""
    modes = Counter()
    representatives = Counter()
    for i in range(-isqrt(q), isqrt(q)+1):
        for j in range(-isqrt(q-i*i), isqrt(q-i*i)+1):
            bound = isqrt(q-i*i-j*j)
            for k in range(-bound, bound+1):
                if i == j == k == 0:
                    continue
                key = abs(i), j*j+k*k
                modes[key] += 1
                if next(value for value in (i, j, k) if value) > 0:
                    representatives[key] += 1
    assert modes == Counter({key: 2*count for key, count in representatives.items()})
    return modes


def atan_bounds(denominator, terms):
    assert terms % 2 == 0
    lower = sum(F((-1)**j, (2*j+1)*denominator**(2*j+1)) for j in range(terms))
    return lower, lower + F(1, (2*terms+1)*denominator**(2*terms+1))


def exact_checks():
    # Rational enclosures of pi from Machin's identity and alternating series.
    a, b = atan_bounds(5, 8)
    c, d = atan_bounds(239, 4)
    pi_lo, pi_hi = 16*a-4*d, 16*b-4*c
    lo, hi = F(314159, 100000), F(314160, 100000)
    assert lo < pi_lo < pi_hi < hi

    ell_max = F(1, 12)
    r_min = 1-ell_max/2
    assert r_min == F(23, 24)
    assert ell_max/r_min == F(2, 23)
    assert 1-ell_max/r_min == F(21, 23)
    assert F(2, 3)-ell_max > 0
    assert 2*r_min-ell_max > 0
    exponents = [
        r_min/4,
        F(1, 2),
        2-(2-2*r_min)/4,
        F(2, 3)-(1+F(2, 3))/4,
        2-(2-r_min)/4,
    ]
    assert exponents == [F(23, 96), F(1, 2), F(95, 48), F(1, 4), F(167, 96)]
    assert min(exponents) > F(1, 5)
    assert 2-F(1, 5) == F(9, 5)
    for ell in (ell_max, F(1, 128), F(1, 256), F(1, 1000000)):
        L = 1/(1-3*ell/2)
        r = 1-ell/2
        charge_sq = F(2, 3)*(L*L-1)
        assert ell*L*(L+1) == charge_sq
        assert 6*ell+4/L == 6*r-2/L == 4

    for q in [1, 2, 3, 7, 16, 25, 65, 100, 144]:
        modes = grouped_lattice(q)
        assert slice_counts(q) == (
            sum(count for (h, _), count in modes.items() if h == 0),
            sum(count for (h, _), count in modes.items() if h > 0),
        )
    print("EXACT rational identities, matching exponents, and signed-mode pairing PASS")
    for R in (8, 32, 128, 256):
        plane, off = slice_counts(R*R)
        # One bounds the unit cell half diagonal in dimensions 2 and 3.
        assert lo*(R-1)**2 <= plane+1 <= hi*(R+1)**2
        assert F(4, 3)*lo*(R-1)**3 <= plane+off+1 <= F(4, 3)*hi*(R+1)**3
        print(f"EXACT R={R:3d} plane={plane:8d} off={off:10d}")


class Mode:
    """Normalized #3027 geometry, including h=0 and Q<=1."""

    def __init__(self, ell, h, k_sq):
        self.ell = float(ell)
        self.r = 1-self.ell/2
        self.L = 1/(1-1.5*self.ell)
        g_star = (hypot(self.L, 1)+self.L)/(2*self.L)
        c = g_star**(-1/self.L)
        P = h*c*c/self.L
        Q = sqrt(k_sq)/(self.L*c)
        self.log_x0 = -log(max(1, Q))/self.r
        self.p = P*exp(self.ell*self.log_x0)
        self.beta = min(1, Q)
        self.mass = MASS/self.L*exp(self.log_x0)
        self.radiation = exp(2*self.log_x0/3)/(4*self.L*self.L)
        self.T_star = -self.log_x0-3*log(g_star)
        expected = (h*h+k_sq+MASS*MASS)/(self.L*self.L)
        assert abs(self.frequency_sq(self.T_star)/expected-1) < 1e-12

    def frequency_sq(self, T):
        # Solving the exact clock identity yields g=(1-radiation*exp(2T/3))^-1.
        g = 1/(1-self.radiation*exp(2*T/3))
        return (g**4*((self.p*exp(self.ell*T))**2 +
                       (self.beta*exp(self.r*T))**2) +
                (self.mass*exp(T))**2*g**6)

    def endpoint(self, past, step_limit, phase_limit):
        # Integrate the real regular solution from the longitudinal Bessel seed.
        T = past
        z = self.p/self.ell*exp(self.ell*T)
        value = libm.j0(z)
        velocity = -self.ell*z*libm.j1(z)
        q = self.frequency_sq(T)
        while T < self.T_star:
            dt = min(step_limit, phase_limit/max(1, sqrt(q)), self.T_star-T)
            qm = self.frequency_sq(T+dt/2)
            qe = self.frequency_sq(T+dt)
            a1, b1 = velocity, -q*value
            a2 = velocity+dt*b1/2
            b2 = -qm*(value+dt*a1/2)
            a3 = velocity+dt*b2/2
            b3 = -qm*(value+dt*a2/2)
            a4 = velocity+dt*b3
            b4 = -qe*(value+dt*a3)
            value += dt*(a1+2*a2+2*a3+a4)/6
            velocity += dt*(b1+2*b2+2*b3+b4)/6
            T += dt
            q = qe
        w = sqrt(q)
        # Exact physical slice Wronskian with the instantaneous state.
        return pi/self.ell*(velocity*velocity+w*w*value*value)/(2*w)


def diagnostics():
    radii = (4, 8, 12)
    modes = grouped_lattice(max(radii)**2)
    print("HEURISTIC RK4 diagnostics, two past cuts and steps, exact future slice")
    print("ell R off/(4pi R^3/3) plane/(pi r R^2/ell) instant(t*)/quartic max_mode_change")
    for ell in (F(1, 12), F(1, 128), F(1, 256)):
        ratios = {}
        largest_change = 0.0
        for (h, k_sq) in modes:
            mode = Mode(ell, h, k_sq)
            coarse = mode.endpoint(-30, 0.12, 0.16)
            finer = mode.endpoint(-42, 0.06, 0.08)
            change = abs(coarse/finer-1)
            largest_change = max(largest_change, change)
            ratios[h, k_sq] = finer
        assert largest_change < 0.002
        r = 1-float(ell)/2
        for R in radii:
            off = plane = energy = 0.0
            for (h, k_sq), count in modes.items():
                if h*h+k_sq > R*R:
                    continue
                ratio = count*ratios[h, k_sq]
                if h:
                    off += ratio
                else:
                    plane += ratio
                energy += count*sqrt(h*h+k_sq+MASS*MASS)
            # On the normalized physical slice a=b=v=1. The quartic coefficient
            # is pi^2/(ell*L), since integral_{unit ball} |z| dz = pi.
            print(f"{str(ell):>5} {R:2d} {off/(4*pi*R**3/3):.7f} "
                  f"{plane/(pi*r*R**2/float(ell)):.7f} "
                  f"{energy/(pi*R**4):.7f} {largest_change:.3g}")
    print("PASS finite diagnostics and exact arithmetic; analytic proof establishes the limits")


if __name__ == "__main__":
    exact_checks()
    diagnostics()
