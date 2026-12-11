#!/usr/bin/env python3
"""Replay the exact null-coordinate change and limiting curvature powers."""
import argparse
from fractions import Fraction
from hashlib import sha256
from math import exp, log, sqrt
from pathlib import Path


SOURCE = "radiation-homogeneous-areal-boundary"
DIGEST = "9c98af8135d967bbb9b22c389ceedcc94b6fead5d0ba99863d69719818c10cf2"


def coordinate_values(s, ac, lam, k, m2):
    a = ac+s
    nu = k/(2*m2*ac)
    r = s**3*exp(3*s/ac)
    r_s = r*(3/s+3/ac)
    bx2 = lam**3*k**3*s**3/a
    f = lam**3*k**3*exp(-3*s/ac)/a
    d_eta = 3*m2*a/(k*s)
    assert abs(r_s/(2*nu*r)-d_eta) < 1e-10*max(1,d_eta)
    assert abs(f*r-bx2) < 1e-12*max(1,bx2)
    cross = -f/(2*nu)
    assert cross < 0 and f > 0
    rho = 1/(lam**2*a*a*k*k*s*s)
    stress = rho*bx2/(3*nu*nu*r*r)
    transverse_derivative = 2*a/r_s
    return r, f, stress, transverse_derivative


def verify():
    count = 0
    for ac in (0.5, 1.0, 3.0):
        for lam in (0.7, 1.0, 2.0):
            for k, m2 in ((1.0, 1.0), (2.0, 0.4)):
                first = coordinate_values(ac*1e-5, ac, lam, k, m2)
                second = coordinate_values(ac*1e-6, ac, lam, k, m2)
                ratio = log(second[0]/first[0])
                power_stress = log(second[2]/first[2])/ratio
                power_derivative = log(second[3]/first[3])/ratio
                assert abs(power_stress+5/3)<1e-4
                assert abs(power_derivative+2/3)<1e-4
                limit = lam**3*k**3/ac
                assert abs(second[1]/limit-1)<1e-5
                count += 1
    return count


def jacobi_fixtures():
    # F_0=1, a_c=1, K=lambda=1 in the affine normalization.
    # The exact relation is d ell / ds = F(r(s)) dr/ds = 3s².
    # Thus ell=s³, a=1+ell^(1/3), J_2=a*integral a^-2 d ell.
    count = 0
    for xi in (1e-3, 1e-6, 1e-9, 1e-12):
        a = 1+xi**(1/3)
        ap = xi**(-2/3)/3
        app = -2*xi**(-5/3)/9
        # Positive tidal contraction and exact Wronskian.
        assert -app/a > 0
        steps = 1024
        integral = sum((1+(xi*(j+0.5)/steps)**(1/3))**-2
                       for j in range(steps))*xi/steps
        j2 = a*integral
        j2prime = ap*integral+1/a
        assert abs(a*j2prime-ap*j2-1)<1e-12
        assert abs(j2/xi-1)<0.1
        count += 1
    return count


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    assert sha256((root/SOURCE/"README.md").read_bytes()).hexdigest() == DIGEST
    assert Fraction(-5,3)<-1<Fraction(-2,3)
    print("Pinned source: 1")
    print("Null-coordinate and limiting power fixtures:", verify())
    print("Transverse Jacobi fixtures:", jacobi_fixtures())


if __name__=="__main__":
    main()
