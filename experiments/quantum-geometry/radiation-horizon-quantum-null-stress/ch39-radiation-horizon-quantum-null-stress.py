#!/usr/bin/env python3
"""Check normalization and excitation coefficients of the regular scalar pair."""
import argparse
from hashlib import sha256
from math import pi, sin, cos, sqrt, log
from pathlib import Path


SOURCE = "radiation-null-horizon-scalar-flux"
DIGEST = "64d33a80125c81823e989104441a543dec3b86c88883d1ad9aaf5f8f7e3f6447"


def check_spatial_norm():
    count = 0
    length = 2 * pi
    size = 256
    for k in (1, 2, 7):
        for derivative in (1+0j, 2-3j, -0.5+0.7j):
            for x, y in ((1, 0), (0, 1), (2, -3)):
                integ = 0.0
                for i in range(size):
                    angle = k*length*i/size
                    mode = derivative * complex(cos(angle), sin(angle))
                    value = sqrt(2/length)*(x*mode.real+y*mode.imag)
                    integ += length*value*value/size
                expected = abs(derivative)**2*(x*x+y*y)
                assert abs(integ-expected) < 1e-9*max(1,expected)
                count += 1
    return count


def check_oscillator():
    checks = 0
    for hbar, ac, k in ((1, 1, 1), (0.3, 2, 4), (2, 0.7, 0.25)):
        kappa = hbar/(2*ac*ac*k)
        for n in range(17):
            # Squared coordinate norms on a number state using ladder elements.
            lowering = sqrt(kappa*n/2)
            raising = sqrt(kappa*(n+1)/2)
            norm_x2 = lowering**2+raising**2
            norm_y2 = lowering**2+raising**2
            assert abs(norm_x2+norm_y2-kappa*(2*n+1))<1e-12*max(1,kappa*(2*n+1))
            assert abs(norm_x2+norm_y2-kappa-2*kappa*n)<1e-12*max(1,kappa*(2*n+1))
            checks += 1
    return checks


def check_cutoff():
    checks = 0
    for k in (0.25, 1, 4):
        for ac, d, nu in ((1, 1, 1), (0.7, 1.2, 2), (3, 0.5, 0.2)):
            slope = -3j*k*d/(ac*(nu+3j*k))
            coefficient = k*k*d*d/(ac*ac*(nu*nu+9*k*k))
            assert abs(abs(slope/3)**2-coefficient)<1e-12
            for eps in (1e-6, 1e-9, 1e-12, 1e-15):
                integral = 3*coefficient*(eps**(-1/3)-1)
                assert abs(integral*eps**(1/3)/(3*coefficient)-(1-eps**(1/3)))<1e-12
                assert abs(integral*eps**(1/3)/(3*coefficient)-1)<0.011
                checks += 1
    return checks


def check_zero_mode():
    checks = 0
    # Leading derivative model f' = D, g' = 1/(a_c² ξ).
    # The exact source proof uses stable asymptotics of the derivatives.
    for ac, derivative in ((1, -2), (2, -0.1), (0.5, -3)):
        reading = 1.0
        for eps in (1e-6, 1e-9, 1e-12):
            a = derivative**2*(reading-eps)
            b = derivative/ac**2*log(reading/eps)
            c = (1/eps-1/reading)/ac**4
            determinant = a*c-b*b
            assert determinant>0
            limit = derivative**2*reading/ac**4
            assert abs(eps*determinant/limit-1)<0.001
            checks += 1
    return checks


def check_both_branches():
    count=0
    for a,b,c in ((3,2,0.4),(1,1,0.8),(0.3,4,0.2)):
        assert c*c < a*b
        for eps in (1e-9,1e-12,1e-15):
            alpha=a*eps**(-1/3)
            beta=b/eps
            gamma=c*eps**(-2/3)
            lower=beta*(1-(gamma/beta)**2)
            upper=alpha+beta
            assert 0<lower<=upper
            assert alpha-gamma*gamma/beta>=0
            assert abs(lower/beta-1)<1e-5
            assert abs(upper/beta-1)<1e-5
            count+=1
    return count


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    assert sha256((root/SOURCE/"README.md").read_bytes()).hexdigest()==DIGEST
    print("Pinned sources: 1")
    print("Spatial normalization fixtures:",check_spatial_norm())
    print("Oscillator form fixtures:",check_oscillator())
    print("Affine cutoff fixtures:",check_cutoff())
    print("Zero-mode Gram fixtures:",check_zero_mode())
    print("Two-branch form fixtures:",check_both_branches())


if __name__=="__main__":
    main()
