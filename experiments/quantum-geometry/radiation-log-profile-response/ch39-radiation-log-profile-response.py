#!/usr/bin/env python3
"""Check the curvature response to an inverse-logarithm profile coefficient."""

import argparse
from fractions import Fraction
from hashlib import sha256
from pathlib import Path


def geometric_coefficients(z, gamma, order, change):
    # z=1/log(t0/t), and d/d(log t)=z²d/dz.
    h = Fraction(1, 2) - gamma*z + order*change*z**(order+1)
    h_first = -gamma*z**2 + order*(order+1)*change*z**(order+2)
    h_second = -2*gamma*z**3 + order*(order+1)*(order+2)*change*z**(order+3)
    h_third = -6*gamma*z**4 + order*(order+1)*(order+2)*(order+3)*change*z**(order+4)
    curvature = 6*(h_first-h+2*h**2)
    curvature_first = 6*(h_second-h_first+4*h*h_first)
    curvature_second = 6*(h_third-h_second+4*h_first**2+4*h*h_second)
    ricci_time = -3*(h_first-h+h**2)
    curvature_dot = curvature_first-2*curvature
    curvature_ddot = curvature_second-5*curvature_first+6*curvature
    box_curvature = -curvature_ddot-3*h*curvature_dot
    energy = (2*curvature*ricci_time+curvature**2/2+6*h*curvature_dot)/72
    trace = box_curvature/12
    pressure = (trace+energy)/3
    return energy, pressure, trace


def check_profile_response():
    gamma = -Fraction(1, 720)
    for order in (1, 2, 4, 7):
        for change in (Fraction(-3, 5), Fraction(2, 7)):
            for z in (Fraction(1, 1024), Fraction(1, 4096)):
                original = geometric_coefficients(z, gamma, order, 0)
                shifted = geometric_coefficients(z, gamma, order, change)
                expected = tuple(-order*change*weight/8 for weight in (3, 5, 12))
                for first, second, target in zip(original, shifted, expected):
                    measured = (second-first) / z**(order+1)
                    assert abs(measured-target) < abs(target)*50*z
    print("Sixteen exact-rational response fixtures passed")


def check_first_coefficient():
    gamma = -Fraction(1, 720)
    for logarithm, coupling in (
        (Fraction(-1), Fraction(1, 24)),
        (Fraction(0), Fraction(0)),
        (Fraction(2, 5), Fraction(-1, 32)),
    ):
        correction = -gamma*(logarithm-Fraction(49, 36)+96*coupling)
        trace = gamma*(49-36*logarithm)/192-3*correction/16
        assert trace == 18*gamma*coupling
    print("Three first-coefficient balances passed")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    sources = {
        "radiation-log-endpoint-trace-correction": "c1238041421ed23bff60659cbec537dc84069dfb358fd678ae8922f49b43ae76",
    }
    for slug, digest in sources.items():
        assert sha256((root / slug / "README.md").read_bytes()).hexdigest() == digest
    check_profile_response()
    check_first_coefficient()


if __name__ == "__main__":
    main()
