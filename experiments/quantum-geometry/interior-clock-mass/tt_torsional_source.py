"""Absolute magnetic quadrupole branch-record number of an enveloped torsional mode."""
from math import comb, hypot, pi, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from scipy.special import jv

G, C, HBAR = 6.67430e-11, 299792458., 1.054571817e-34
DENSITY, RADIUS, SHEAR_SPEED = 3000., 0.020, 3000.
FREQUENCY, CYCLES, STRAIN = 18740., 64, 1.e-3
OMEGA = 2*pi*FREQUENCY
LENGTH, DURATION = SHEAR_SPEED/(2*FREQUENCY), CYCLES/FREQUENCY
MASS = DENSITY*pi*RADIUS**2*LENGTH
OUTER = hypot(RADIUS, LENGTH/2)
INERTIA = MASS*RADIUS**2/4
JZZ = DENSITY*RADIUS**4*LENGTH**2/pi
KAPPA2 = 1.5*JZZ**2
FLUX = 16*G/(45*C**7)


def volume_check():
    # Independent cylindrical quadrature of x_(i (x cross v)_j) for unit angle rate.
    roots, weights = leggauss(12)
    moment = np.zeros((3, 3))
    momentum = np.zeros(3)
    angular_momentum = np.zeros(3)
    inertia = 0.
    for u, wu in zip(roots, weights):
        z = LENGTH*u/2
        for v, wv in zip(roots, weights):
            r = RADIUS*(1+v)/2
            for k in range(12):
                phi = 2*pi*k/12
                x = np.array([r*np.cos(phi), r*np.sin(phi), z])
                velocity = np.array([-x[1], x[0], 0])*np.sin(pi*z/LENGTH)
                ell = np.cross(x, velocity)
                dm = DENSITY*r*(2*pi/12)*wu*wv*RADIUS*LENGTH/4
                moment += dm*(np.outer(x, ell)+np.outer(ell, x))/2
                inertia += dm*(velocity @ velocity)
                momentum += dm*velocity
                angular_momentum += dm*ell
    np.testing.assert_allclose(moment/JZZ, np.diag([-.5, -.5, 1]), atol=2e-13)
    np.testing.assert_allclose(inertia/INERTIA, 1., rtol=2e-13)
    assert np.linalg.norm(momentum) < 1e-13*MASS*RADIUS
    assert np.linalg.norm(angular_momentum) < 1e-13*MASS*RADIUS*OUTER


def stress_flux_check():
    # Retain the exact transverse Fourier transforms of the cylinder at the carrier.
    cos_theta, weights = leggauss(24)
    sin_theta = np.sqrt(1-cos_theta**2)
    p = OMEGA/C
    radial = p*RADIUS*sin_theta
    axial = p*LENGTH*cos_theta/pi
    form = 8*jv(2, radial)/radial**2 * np.cos(pi*axial/2)/(1-axial**2)
    shear_modulus = DENSITY*SHEAR_SPEED**2
    polar_area = pi*RADIUS**4/2
    cross = 2*shear_modulus*polar_area*p*angle*sin_theta**2*form
    power = G*OMEGA**2/(8*pi*C**5)*2*pi*(weights @ cross**2)
    quadrupole = FLUX*KAPPA2*OMEGA**8*angle**2/2
    ratio = power/quadrupole
    assert 1-(p*OUTER)**2 <= ratio <= 1
    return ratio


# On -1/2 <= t/T <= 1/2, q/q0 = cos(pi*t/T)^8 cos(2*pi*CYCLES*t/T).
harmonics = np.array([sign*CYCLES+j-4 for sign in [-1, 1] for j in range(9)])
coeff = np.tile([comb(8, j)/512 for j in range(9)], 2)
angle = STRAIN*LENGTH/(pi*RADIUS)


def even_moment(order):
    # Integral |d^(order/2) q / dt^(order/2)|^2 dt, including both lobes.
    return DURATION*angle**2*sum(coeff**2*(2*pi*harmonics/DURATION)**order)


def spectral_number(low, high):
    # Direct continuum transform of the zero-extended pulse, x=f*T.
    def integrand(x):
        transform = angle*DURATION*(coeff @ np.sinc(x-harmonics))
        return x**7*transform**2
    breaks = np.arange(np.floor(low)+1, high)
    integral, error = quad(integrand, low, high, points=breaks, epsabs=0.,
                           epsrel=3e-11, limit=len(breaks)+60)
    assert error < 1e-9*integral
    one_side = 2*(2*pi/DURATION)**7/DURATION
    return 4*FLUX*KAPPA2/HBAR*one_side*integral


def main():
    volume_check()
    flux_ratio = stress_flux_check()
    m2, m4, m6, m8 = [even_moment(k) for k in (2, 4, 6, 8)]
    prefactor = 4*FLUX*KAPPA2/HBAR  # opposite branches double J, quadrupling N
    lower = prefactor*m6*sqrt(m6/m4)
    upper = prefactor*sqrt(m6*m8)
    near_total = spectral_number(0, 2*CYCLES)
    band = spectral_number(.99*CYCLES, 1.01*CYCLES)
    assert lower < near_total < upper and 0 < band < near_total
    avg_kinetic = INERTIA*m2/(2*DURATION)
    band_per_joule = 4*FLUX*(1.01*OMEGA)**5*MASS*OUTER**4*DURATION/HBAR
    assert band < band_per_joule*avg_kinetic

    gamma = FLUX*KAPPA2*OMEGA**6/INERTIA
    gamma_max = FLUX*MASS*OUTER**4*OMEGA**6/2
    assert 0 < gamma < gamma_max
    carrier_energy = INERTIA*(angle*OMEGA)**2/2
    speed_bound = RADIUS*angle*(OMEGA+8*pi/DURATION)
    print(f"mass {MASS:.9f} kg, outer radius {OUTER:.9f} m, T {DURATION*1e3:.9f} ms")
    print(f"carrier finite-stress / magnetic quadrupole power {flux_ratio:.12f}")
    print(f"single-mode energy damping {gamma:.9e}/s, general harmonic bound {gamma_max:.9e}/s")
    print(f"carrier energy {carrier_energy:.9g} J, mean kinetic {avg_kinetic:.9g} J, speed <= {speed_bound:.6g} m/s")
    print(f"opposite branches, N(all) bracket [{lower:.9e}, {upper:.9e}], finite integral {near_total:.9e}")
    print(f"N(1% band) {band:.9e}; spectral fraction {band/upper:.6f} to {band/lower:.6f}")
    print(f"general band ceiling {band_per_joule*avg_kinetic:.9e}, required mean kinetic for .2 in band {0.2/band_per_joule:.9e} J")
    print(f"formal carrier energy for .2 across spectrum >= {0.2*carrier_energy/upper:.9e} J; rest energy {MASS*C**2:.9e} J")


if __name__ == "__main__":
    main()
