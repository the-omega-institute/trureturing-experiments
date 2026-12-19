#!/usr/bin/env python3
"""Check the exact scalar-clock phase derivative and its asymptotics."""
import argparse
from cmath import exp as cexp, log as clog
from hashlib import sha256
from itertools import product
from math import cos, exp, isclose, log, pi, sin, sqrt
from pathlib import Path


def phase_factor(energy, hbar, theta):
    t=exp(-2*pi*energy/hbar)
    a=1j*cexp(1j*theta)
    return (a-t)/(1-a*t)


def boundary_term(energy, hbar, theta):
    t=exp(-2*pi*energy/hbar)
    return 4*pi*t*cos(theta)/(1+2*t*sin(theta)+t*t)


def real_digamma(lam):
    # Recurrence to a large real part, followed by Bernoulli expansion.
    z=1-1j*lam
    correction=0j
    for _ in range(30):
        correction+=1/z
        z+=1
    value=(clog(z)-1/(2*z)-1/(12*z*z)
           +1/(120*z**4)-1/(252*z**6)+1/(240*z**8))
    return (value-correction).real


def replay():
    count=0
    for energy,hbar,theta in product((0.03,0.2,0.8,1.5),(0.6,1.4),(-2.0,-0.7,0.2,1.5,3.0)):
        step=1e-6*energy
        r=phase_factor(energy,hbar,theta)
        derivative=(phase_factor(energy+step,hbar,theta)-phase_factor(energy-step,hbar,theta))/(2*step)
        actual=-hbar*(derivative/r).imag
        expected=boundary_term(energy,hbar,theta)
        t=exp(-2*pi*energy/hbar)
        assert isclose(actual,expected,rel_tol=2e-6,abs_tol=2e-9)
        assert abs(expected)<=4*pi*t/(1-t*t)+1e-12
        assert abs(abs(r)-1)<1e-12
        count+=3
    for lam in (10.0,30.0,90.0,150.0):
        value=real_digamma(lam)
        assert abs(value-log(lam)-1/(12*lam**2))<0.02/lam**4
        count+=1
    assert isclose(real_digamma(0),-0.5772156649015329,rel_tol=1e-12)
    count+=1
    for energy, radiation, clock in product((0.4,1.2,2.1),(0.7,2.3),(-12,-16)):
        h=sqrt(energy**2+radiation*exp(clock))
        exact=2*log(h+energy)-log(radiation)-clock
        estimate=2*log(2*energy/sqrt(radiation))-clock
        assert abs(exact-estimate)<radiation*exp(clock)/energy**2
        count+=1
    for b in (0.01,0.002,0.0005):
        for ratio in (-2.0,0.5,1.0,3.0):
            delta=ratio*b
            term=boundary_term(b/(2*pi),1,-pi/2+delta)
            prediction=4*pi*delta/(delta*delta+b*b)
            assert isclose(term,prediction,rel_tol=1e-3)
            count+=1
    print(f"{count} finite checks passed")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("source_directory",nargs="?",type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root=parser.parse_args().source_directory
    path=root/"radiation-scalar-clock-reflection"/"README.md"
    assert sha256(path.read_bytes()).hexdigest()=="76ecfd444f2aecf14d315b569d3dd98bdda3a8b69022386583cd86e9aba26d1d"
    print("Pinned source verified: 1")
    replay()
