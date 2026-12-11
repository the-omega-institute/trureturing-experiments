#!/usr/bin/env python3
"""Relational-area backflow in the exact homogeneous volume clock."""
import argparse
from hashlib import sha256
from itertools import product
from math import cosh, exp, isclose, pi, sinh, sqrt, sin
from pathlib import Path


def divided(k, l, m):
    return 1+(k+l)/(sqrt(k*k+m*m)+sqrt(l*l+m*m))


def coefficients(k1, k2, m):
    d1, d2 = divided(k1,k1,m), divided(k2,k2,m)
    c = divided(k1,k2,m)
    norm = sqrt(d2*d2+c*c)
    return (d2/norm, -c/norm), d1*d2-c*c


def packet_quadrature(centers, width, weights, steps=100):
    # Compact polynomial bump, positive and vanishing at its edges.
    # The written proof uses C-infinity bumps; these finite quadratures
    # approximate the same narrow-support form.
    points = []
    for center, coef in zip(centers, weights):
        for i in range(steps):
            z = -1 + 2*(i+0.5)/steps
            value = coef*(1-z*z)**3
            points.append((center+width*z, value))
    normalization = sqrt(sum(value**2 for _,value in points)*2*width/steps)
    return [(k, value/normalization*2*width/steps) for k,value in points]


def flux(points,m):
    return sum(v*w*divided(k,l,m) for k,v in points for l,w in points)/(2*pi)


def clock_phase(k, csj2, d, q0, q1, steps=64):
    total = 0
    for i in range(steps):
        q = q0 + (q1-q0)*(i+0.5)/steps
        total += sqrt(k*k+csj2+d*exp(q))+k
    return total*(q1-q0)/steps


def transfer(points, csj2, d, q0, delta):
    # The integrated half-line derivative at distinct momenta is
    # sin(phase(k)-phase(l))/(k-l), with the continuous diagonal limit.
    phases = [clock_phase(k,csj2,d,q0,q0+delta) for k,_ in points]
    total = 0
    for i,(k,v) in enumerate(points):
        for j,(l,w) in enumerate(points):
            if k==l:
                ratio = sum(divided(k,k,sqrt(csj2+d*exp(q0+delta*(h+0.5)/64)))
                            for h in range(64))*delta/64
            else:
                ratio = sin(phases[i]-phases[j])/(k-l)
            total += v*w*ratio
    return total/(2*pi)


def replay():
    count = 0
    for m,b,d in product((0.4,1.0,3.0),(-2.0,-0.3,1.2),(0.15,0.7,1.4)):
        k1,k2 = m*sinh(b+d),m*sinh(b-d)
        val = divided(k1,k2,m)
        assert isclose(val,exp(b)/cosh(b),rel_tol=1e-12)
        _,determinant = coefficients(k1,k2,m)
        expected = exp(2*b)*(1/(cosh(b)**2+sinh(d)**2)-1/cosh(b)**2)
        assert determinant<0 and isclose(determinant,expected,rel_tol=1e-10)
        count += 2

    for m in (0.4,1.0,3.0):
        centers=(-0.3*m,-2.0*m)
        weights,determinant=coefficients(*centers,m)
        for width in (0.02*m,0.005*m):
            points=packet_quadrature(centers,width,weights)
            assert flux(points,m)<0
            count += 1

    q0=0.0
    csj2,d=0.4,0.6
    m=sqrt(csj2+d)
    centers=(-0.3*m,-2.0*m)
    weights,_=coefficients(*centers,m)
    points=packet_quadrature(centers,0.015*m,weights)
    f0=flux(points,m)
    for delta in (0.001,0.002,0.004):
        change=transfer(points,csj2,d,q0,delta)
        assert change<0
        assert isclose(change/delta,f0,rel_tol=0.02)
        count += 2
    print(f"{count} numerical fixtures passed; initial probability derivative {f0:.8g}")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("source_directory",nargs="?",type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root=parser.parse_args().source_directory
    path=root/"radiation-charged-volume-clock"/"README.md"
    assert sha256(path.read_bytes()).hexdigest()=="49cda35ae8b8b2a330b12de9a5edf32c77862e787d6d7774cdf8877f32f7e82c"
    print("Pinned source verified: 1")
    replay()
