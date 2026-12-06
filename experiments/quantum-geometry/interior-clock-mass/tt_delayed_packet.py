"""Compare free radiative packets with identical tidal covariance and number statistics."""

from cmath import exp as cexp, phase
from math import cos, exp, factorial, fsum, log, pi, sin, sqrt

KAPPA = exp(-1) / sqrt(6)


def bessel(order, u):
    """J_order(2u) from its absolutely convergent power series at our settings."""
    term = u**order / factorial(order)
    terms = [term]
    for k in range(1, 50):
        term *= -u**2 / (k * (order + k))
        terms.append(term)
    return fsum(terms)


def half_fringe(s):
    low, high = 0.0, sqrt(2 * log(2))
    for _ in range(60):
        mid = (low + high) / 2
        if exp(-mid**2 / 2) * bessel(0, mid * sqrt(s)) > 0.5:
            low = mid
        else:
            high = mid
    return (low + high) / 2


def packet_overlap(s, delay_phase, bandwidth, bins):
    return sqrt(s) * sum(cexp(1j * delay_phase * (1 + bandwidth * (2*(i+0.5)/bins-1)))
                         for i in range(bins)) / bins


def fringe_pair(r, overlap):
    z = r * overlap
    blank = exp(-r*r / 2)
    ring = blank * bessel(0, abs(z))
    return ring, ring + 2j * KAPPA * blank * (z**3).imag / sqrt(6)


def integrate_wavefunctions(r, overlap, points, cutoff):
    """Rotate the measured quadrature, then Fourier-integrate both densities."""
    z = r * overlap
    theta = phase(z) - pi/2
    step = 28 / points
    ring, modified = 0j, 0j
    for j in range(points):
        y = -14 + step * (j + 0.5)
        psi = [exp(-y*y / 4) / (2*pi)**0.25]
        psi.append(y * psi[0])
        for n in range(1, cutoff-1):
            psi.append((y*psi[n] - sqrt(n)*psi[n-1]) / sqrt(n+1))
        density = fsum(exp(-1) * p*p / factorial(n) for n,p in enumerate(psi))
        extra = 2*KAPPA*cos(3*theta)*psi[0]*psi[3]
        assert density + extra >= -1e-16
        sample = cexp(1j * abs(z) * y) * step
        ring += density * sample
        modified += (density + extra) * sample
    other_vacuum = exp(-(r*r-abs(z)**2)/2)
    return ring * other_vacuum, modified * other_vacuum


def classical_phase_law(r, overlap, modulation, angles=512):
    z = r * overlap
    result = 0j
    for i in range(angles):
        phi = 2*pi*i/angles
        weight = 1 + 2 * modulation * cos(3*phi)
        assert weight >= 0
        result += weight * cexp(2j * (z * cexp(-1j*phi)).imag)
    return exp(-r*r/2) * result / angles


def replay(s):
    r = half_fringe(s)
    delay = pi/6
    bandwidth = 0.01
    spread = delay * bandwidth
    g = sqrt(s) * cexp(1j*delay) * sin(spread)/spread
    for bins in (128, 256):
        assert abs(packet_overlap(s, delay, bandwidth, bins) - g) < 3e-10
    assert (g**3).imag >= s**1.5 * cos(spread)**3 * cos(3*spread)
    initial = fringe_pair(r, sqrt(s))
    assert max(abs(value - 0.5) for value in initial) < 4e-15
    for strength, overlap in ((r, sqrt(s)), (r, g), (sqrt(3), g)):
        expected = fringe_pair(strength, overlap)
        for points, cutoff in ((280, 18), (560, 24)):
            actual = integrate_wavefunctions(strength, overlap, points, cutoff)
            assert max(abs(a-b) for a,b in zip(actual, expected)) < 3e-14

    u = r * abs(g)
    modulation = exp(-1) * u**3 / (6 * bessel(3, u))
    first_mimic = classical_phase_law(r, sqrt(s), modulation)
    delayed = fringe_pair(r, g)[1]
    assert abs(first_mimic - 0.5) < 2e-15
    assert abs(classical_phase_law(r, g, modulation) - delayed) < 2e-15
    strong_r = 2.1 / abs(g)
    strong_normalized = 2 * KAPPA * ((strong_r*g)**3).imag / sqrt(6)
    assert strong_normalized > 1
    print(f"s={s:g} r={r:.9f} delayed click={0.5+delayed.imag/2:.12f} "
          f"mimic coefficient={modulation:.8f} strong r={strong_r:.6f} "
          f"log vacuum contrast={-strong_r**2/2:.6f}")


if __name__ == "__main__":
    for s in (0.5, 0.1, 0.000167):
        replay(s)
