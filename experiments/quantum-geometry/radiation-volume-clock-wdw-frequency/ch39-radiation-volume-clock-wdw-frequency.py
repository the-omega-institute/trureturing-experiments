#!/usr/bin/env python3
"""Finite-mode checks of the ordinary Wheeler–DeWitt comparison."""

import argparse
from cmath import exp as cexp
from hashlib import sha256
from itertools import product
from math import cosh, exp, expm1, isclose, log, pi, sinh, sqrt, tanh
from pathlib import Path


def incoming_series(energy, hbar, d, z):
    # The Gamma factor cancels in the normalized incoming power series.
    lam = 2*energy/hbar
    phase = cexp(-1j*lam*log(z*hbar/(2*sqrt(d))))/sqrt(2*energy)
    term = 1+0j
    value, first, second = 1+0j, -0.5j*lam, (-0.5j*lam)**2
    for n in range(1, 96):
        term *= -z*z/(4*n*(n-1j*lam))
        power = n-0.5j*lam
        value += term
        first += power*term
        second += power**2*term
        if abs(term)*(1+abs(power)**2)<1e-16:
            break
    return phase*value, phase*first, phase*second


def replay():
    checks = 0
    for energy,hbar,d,z in product((0.1,0.4,1.5),(0.6,1.2),(0.4,2.0),(0.02,0.5,2.0,5.0)):
        val,deriv,second = incoming_series(energy,hbar,d,z)
        omega2=(energy/hbar)**2+z*z/4
        current=(1j*hbar*(val.conjugate()*deriv-deriv.conjugate()*val)).real
        assert isclose(current,1,rel_tol=1e-9)
        assert abs(second+omega2*val)<1e-8
        assert abs(val)**2+abs(deriv)**2/omega2<=1/energy+1e-9
        phase_rate=1/(2*abs(val)**2)
        assert phase_rate>0
        checks += 4

    for energy,hbar,phase in product((0.01,0.1,0.4,2.0),(0.7,1.4),(0,pi/4,pi/2,3*pi/4)):
        lam=2*energy/hbar
        beta=1/sqrt(expm1(2*pi*lam))
        alpha=1j*sqrt(1+beta**2)
        mixing=abs(alpha*cexp(-1j*phase)+beta*cexp(1j*phase))**2
        expected=cosh(pi*lam)/sinh(pi*lam)+sin2(phase)/sinh(pi*lam)
        assert isclose(mixing,expected,rel_tol=1e-9)
        assert isclose(abs(alpha)**2-beta**2,1,rel_tol=1e-10)
        assert isclose(abs(beta/alpha),exp(-pi*lam),rel_tol=1e-10)
        assert isclose((abs(alpha)+beta)**2,1/tanh(pi*lam/2),rel_tol=1e-10)
        checks += 4

    for hbar in (0.6,1.5):
        energy=1e-6
        beta2=1/expm1(4*pi*energy/hbar)
        assert isclose(energy*beta2,hbar/(4*pi),rel_tol=2e-5)
        # Power criterion in radial E: E^(dimension-1-2s), weighted by E^-1.
        for dimension,s in ((1,0),(2,0.25),(2,0.75)):
            plain=dimension-1-2*s
            weighted=plain-1
            assert plain>-1
            assert (weighted>-1)==(dimension==2 and s<0.5)
            checks += 1
        checks += 1

    # The two extremal normalized ordinary slice weights differ.
    low,high,hbar=0.2,1.0,1.0
    plus=1/tanh(pi*low/hbar)
    plus_high=1/tanh(pi*high/hbar)
    minus=tanh(pi*low/hbar)
    minus_high=tanh(pi*high/hbar)
    assert plus/(plus+plus_high)>minus/(minus+minus_high)
    checks += 1
    print(f"{checks} finite checks passed")


def sin2(phase):
    return (cexp(2j*phase)).imag


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("source_directory",nargs="?",type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root=parser.parse_args().source_directory
    path=root/"radiation-charged-volume-clock"/"README.md"
    assert sha256(path.read_bytes()).hexdigest()=="49cda35ae8b8b2a330b12de9a5edf32c77862e787d6d7774cdf8877f32f7e82c"
    print("Pinned source verified: 1")
    replay()
