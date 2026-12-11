#!/usr/bin/env python3
"""Verify the degree-four and degree-five maximizing witnesses."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from math import cos, sin, pi, sqrt
from pathlib import Path


PINS = {
    "radiation-two-harmonic-polynomial-spectrum": "ff20ab8288155faf75b6cf166c8bce3bb134052b1df0e54a24cc78842586895e",
    "radiation-degree-two-growth-exponent": "37a13b12415ac57f133eaab4096c51f7d2b07d87613720693f92ab3f5b8456ce",
}


def exact_bounds():
    assert F(11,5)**2 < 5 < F(7,3)**2
    assert F(4,5) < (1+F(11,5))/4 or F(4,5) == (1+F(11,5))/4
    assert F(256,189) < F(7,5)
    assert F(7,4)**2 > 3
    assert F(5,4) < F(4,3)
    assert F(3,16) > 1-F(6,7)
    return 6


def check_momentum(m):
    theta = pi/(m+1)
    a=cos(theta)
    coeffs=[sin(j*theta) for j in range(1,m+1)]
    adjacent=sum(x*y for x,y in zip(coeffs,coeffs[1:]))
    assert abs(adjacent-a*sum(x*x for x in coeffs))<1e-12
    assert (1-a)*sum(coeffs)**2>0


def check_profiles():
    count=0
    for m in (4,5):
        a=cos(pi/(m+1))
        c=(sqrt(5)-1)/4
        if m==4:
            def f(z):
                return (z+1)*(z+c)**2*(2-z)/((a+1)*(a+c)**2*(2-a))
        else:
            def f(z):
                return z*z*(z+a)**2*(1.5-z)/(a*a*(2*a)**2*(1.5-a))
        check_momentum(m)
        assert abs(sum(f(cos((2*j+1)*pi/(m+1))) for j in range(m+1))-2)<1e-12
        for j in range(-5000,5001):
            z=j/5000
            val=f(z)
            assert val>=-1e-12 and val<=1+2/(m+1)+1e-12
            if z>a:
                assert val>=1-1e-12
            count+=1
        assert abs(f(a)-1)<1e-12
    return count


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("source_directory",nargs="?",type=Path,
                        default=Path(__file__).resolve().parent.parent)
    args=parser.parse_args()
    for slug,digest in PINS.items():
        assert sha256((args.source_directory/slug/"README.md").read_bytes()).hexdigest()==digest
    print("Pinned sources:",len(PINS))
    print("Rational bounds:",exact_bounds())
    print("Grid and profile fixtures:",check_profiles())


if __name__=="__main__":
    main()
