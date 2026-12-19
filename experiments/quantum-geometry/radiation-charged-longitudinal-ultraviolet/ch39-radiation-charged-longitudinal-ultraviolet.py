#!/usr/bin/env python3
"""Check rescaled longitudinal transfer and the vacuum cutoff law."""

import argparse
from cmath import exp as complex_exp, log as complex_log
from hashlib import sha256
from math import ceil, exp, log, pi, sqrt
from pathlib import Path


GAMMA = 0.5772156649015329


def bessel_state(z):
    """Evaluate J0, Y0 and their first derivatives by convergent series."""
    term = 1.0
    j, j_prime = 1.0, 0.0
    y_series, y_prime_series, harmonic = 0.0, 0.0, 0.0
    for n in range(1, 100):
        term *= -z*z/(4*n*n)
        harmonic += 1/n
        j += term
        j_prime += 2*n*term/z
        y_series -= harmonic*term
        y_prime_series -= 2*n*harmonic*term/z
        if abs(term) < 1e-17:
            break
    offset = log(z/2) + GAMMA
    y = 2/pi*(offset*j + y_series)
    y_prime = 2/pi*(j/z + offset*j_prime + y_prime_series)
    root = sqrt(z)
    return (root*j, root*y, root*j_prime+j/(2*root), root*y_prime+y/(2*root))


def transfer(h, remainder):
    """Propagate a constant L1 remainder, which changes k² to h²+R."""
    h_eff = sqrt(h*h+remainder)
    # For the constant perturbation use exact Bessel data at z=1, then
    # integrate the exact fundamental matrix up to the observation slice.
    values = bessel_state(1.0)
    steps = ceil((h_eff-1)/0.02)
    step = (h_eff-1)/steps

    def rhs(z, v):
        j, y, j_prime, y_prime = v
        frequency2 = 1+1/(4*z*z)
        return j_prime, y_prime, -frequency2*j, -frequency2*y

    for index in range(steps):
        z = 1+index*step
        a = rhs(z, values)
        b = rhs(z+step/2, tuple(x+step*v/2 for x, v in zip(values, a)))
        c = rhs(z+step/2, tuple(x+step*v/2 for x, v in zip(values, b)))
        d = rhs(z+step, tuple(x+step*v for x, v in zip(values, c)))
        values = tuple(x+step*(va+2*vb+2*vc+vd)/6
                       for x, va, vb, vc, vd in zip(values, a, b, c, d))
    j, y, j_prime, y_prime = values
    determinant = j*y_prime-y*j_prime
    assert abs(determinant-2/pi)<1e-6
    # Use sqrt(h) normalization in both rows and convert the derivative to h_eff*eta.
    plane_wave = complex_exp(-1j*h)/sqrt(2)
    second = (-1j*h/h_eff*j-j_prime)*plane_wave/determinant
    target = -1j*sqrt(pi)/2*complex_exp(-1j*pi/4)
    return abs(second-target)


def characteristic(n, u):
    norm = sqrt(2*n)
    log_phi = -1j*u*n/norm
    for mode in range(1, n+1):
        mean = 1+1/(3*mode)
        log_phi -= complex_log(1-2j*u*mean/norm)/2
    return complex_exp(log_phi)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    sources = {
        "radiation-stiff-horizon-instability":
            "de2c83913726b6e852223482017736eff16402621f970e24009b5512af0edda3",
        "radiation-charged-endpoint-test-field":
            "4cd5e1d4e7b17337e611de889aefba74697e870ebfeb58703b321578f8397876",
    }
    for slug, digest in sources.items():
        assert sha256((root/slug/"README.md").read_bytes()).hexdigest()==digest
    for remainder in (0.0, 0.7, 2.4):
        errors = [transfer(h, remainder) for h in (24, 96, 384)]
        assert errors[-1] < errors[0]/8, errors
        assert errors[-1] < 0.006, errors
        print("Log-coefficient errors:", *(f"{error:.5g}" for error in errors))
    for u in (0.2, 0.8, 1.8, 3.0):
        expected = exp(-u*u/2)
        early = abs(characteristic(128, u)-expected)
        late = abs(characteristic(32768, u)-expected)
        assert late < early/3, (u, early, late)
        assert late < 0.008, (u, late)
    print("Nine Bessel transfers and four cutoff characteristic checks passed")


if __name__ == "__main__":
    main()
