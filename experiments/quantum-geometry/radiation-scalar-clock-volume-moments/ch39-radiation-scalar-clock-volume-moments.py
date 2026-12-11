#!/usr/bin/env python3
"""Finite polynomial and cutoff checks for the scalar-clock moment threshold."""
import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import cos, isclose, log, pi
from pathlib import Path


def hankel_coefficients(e2, highest):
    values = [Fraction(1)]
    for n in range(1, highest + 1):
        values.append(values[-1] * (-16 * e2 - (2*n-1)**2) / (8*n))
    return values


def integrate_monomial(power):
    # The interval is E in [1,2].
    return Fraction(2**(power+1)-1, power+1)


def inner(left, right):
    return sum(a*b*integrate_monomial(2*(i+j))
               for i,a in enumerate(left) for j,b in enumerate(right))


def orthogonal_polynomials(highest):
    result = []
    for n in range(highest+1):
        p = [Fraction(0)]*n+[Fraction(1)]
        for q in result:
            projection = inner(p,q)/inner(q,q)
            for j,coeff in enumerate(q):
                p[j] -= projection*coeff
        result.append(p)
    return result


def hankel_polynomials(highest):
    # Polynomials in E², with ℏ=1.
    result = [[Fraction(1)]]
    for n in range(1,highest+1):
        prev=result[-1]
        poly=[Fraction(0)]*(n+1)
        for j,c in enumerate(prev):
            poly[j] -= c*Fraction((2*n-1)**2,8*n)
            poly[j+1] -= c*Fraction(16,8*n)
        result.append(poly)
    return result


def leading_integral(m, s, theta, cutoff):
    # Retain the leading positive periodic factor, with c_V=|C_m|=1.
    # The factor is 2+2 cos(2z+theta+m*pi).
    start = 5.0
    steps = 64
    total = 0.0
    index = 0
    step = pi/steps
    while start+(index+0.5)*step < cutoff:
        z = start+(index+0.5)*step
        total += 4*z**(3*s-2*m-2)*(1+cos(2*z+theta+m*pi))*step
        index += 1
    return total


def replay():
    checks = 0
    polys = hankel_polynomials(6)
    ortho = orthogonal_polynomials(6)
    for n, e2 in product(range(7), (Fraction(1),Fraction(3,2),Fraction(4))):
        value = sum(c*e2**j for j,c in enumerate(polys[n]))
        assert value == hankel_coefficients(e2,6)[n]
        assert len(polys[n])==n+1 and polys[n][-1]!=0
        checks += 2
    for m in range(7):
        for n in range(m):
            assert inner(ortho[m],polys[n])==0
            checks += 1
        assert inner(ortho[m],polys[m])!=0
        checks += 1

    for m, theta in product(range(4),(0.0,0.7,2.3)):
        critical=(2*m+1)/3
        low, high=200*pi,400*pi
        difference=leading_integral(m,critical,theta,high)-leading_integral(m,critical,theta,low)
        assert isclose(difference,4*log(2),rel_tol=3e-3), difference
        s=critical+1
        a,b=leading_integral(m,s,theta,high),4*high**3/3
        assert isclose(a,b,rel_tol=4e-3), (a,b)
        checks += 2

    print(f"{checks} finite fixtures passed")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("source_directory",nargs="?",type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root=parser.parse_args().source_directory
    sources={
        "radiation-scalar-clock-reflection":"76ecfd444f2aecf14d315b569d3dd98bdda3a8b69022386583cd86e9aba26d1d",
        "radiation-volume-clock-wdw-frequency":"5b32adafce39cf1b40abff48232d93a658a722438f934e159502ebd4463f4388",
    }
    for name,digest in sources.items():
        assert sha256((root/name/"README.md").read_bytes()).hexdigest()==digest
    print("Pinned sources verified:",len(sources))
    replay()
