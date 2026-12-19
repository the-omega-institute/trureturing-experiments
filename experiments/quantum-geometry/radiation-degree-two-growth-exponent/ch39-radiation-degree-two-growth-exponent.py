#!/usr/bin/env python3
"""Verify the rational degree-two fixture and exact grid identity."""
import argparse
from fractions import Fraction
from math import sqrt
from hashlib import sha256
from pathlib import Path


SOURCE = "radiation-two-harmonic-polynomial-spectrum"
DIGEST = "ff20ab8288155faf75b6cf166c8bce3bb134052b1df0e54a24cc78842586895e"


def check_profiles():
    half = Fraction(1,2)
    third = Fraction(1,3)
    def q(z):
        return Fraction(1,6)+z/2-z*z/3
    def p(z):
        return (z-half)*(1+z)
    assert q(Fraction(-1)) == -2*third
    assert q(Fraction(3,4)) == Fraction(17,48)
    assert q(half) == q(Fraction(1)) == third
    for i in range(-1000,1001):
        z = Fraction(i,1000)
        assert p(z) == z*z+z/2-half
        assert -2*third <= q(z) <= Fraction(17,48)
        if p(z)>0:
            assert z>half and q(z)>=third
    return 2001


def check_maximizing_family():
    checks=0
    for i in range(0,21):
        a=Fraction(1,2)+Fraction(i,60)
        for j in range(-100,101):
            z=Fraction(j,100)
            q=a*z+(a-Fraction(2,3))*(2*z*z-1)
            factor=(z-Fraction(1,2))*(2*(a-Fraction(2,3))*z+2*a-Fraction(2,3))
            assert q-Fraction(1,3)==factor
            assert -Fraction(2,3)<=q<=1
            if z>Fraction(1,2):
                assert q>=Fraction(1,3)
            checks+=1
    return checks


def check_degree_three():
    h=1/sqrt(2)
    assert abs(0.5*(0.5+h*h)-0.5)<1e-14
    assert abs(2*h-2*h*h*h-h)<1e-14
    assert 0.25+h<1
    for j in range(-1000,1001):
        z=j/1000
        q=(z+h)**2/2-0.5
        p=(z-h)*(1+2*h*z)**2
        assert -0.5<=q<=1
        if p>0:
            assert q>0.5
    return 2001


def check_quadrature():
    checks=0
    for m in range(1,41):
        for k in range(-m,m+1):
            assert (k%(m+1)==0)==(k==0)
            checks+=1
        assert Fraction(m-1,m+1)==1-Fraction(2,m+1)
        checks+=1
    assert Fraction(2-1,2+1) == Fraction(1,3)
    assert 4*Fraction(1,3) == Fraction(4,3)
    return checks


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("source_directory",nargs="?",type=Path,
                        default=Path(__file__).resolve().parent.parent)
    args=parser.parse_args()
    assert sha256((args.source_directory/SOURCE/"README.md").read_bytes()).hexdigest()==DIGEST
    print("Pinned source: 1")
    print("Exact profile fixtures:",check_profiles())
    print("Exact maximizing-family fixtures:",check_maximizing_family())
    print("Degree-three checks:",check_degree_three())
    print("Exact grid and bound checks:",check_quadrature())


if __name__=="__main__":
    main()
