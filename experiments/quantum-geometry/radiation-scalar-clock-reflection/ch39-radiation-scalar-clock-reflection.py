#!/usr/bin/env python3
"""Check scalar-clock endpoint phase and the exact charged frequency reflection."""
import argparse
from cmath import exp as cexp
from hashlib import sha256
from itertools import product
from math import exp, expm1, isclose, log, pi, sqrt
from pathlib import Path


def reflection(alpha, beta, theta):
    boundary_phase = cexp(1j*theta)
    return (boundary_phase*alpha-beta)/(alpha.conjugate()-boundary_phase*beta.conjugate())


def scalar_interval(energy, charge, coefficient, radiation, reading):
    hamiltonian = sqrt(energy**2+radiation*exp(reading))
    return coefficient*charge/energy*log((hamiltonian+energy)/(hamiltonian-energy))


def replay():
    checks = 0
    for energy, hbar, theta, phase in product(
        (0.02,0.15,0.7,2.0),(0.6,1.5),(-pi/2,0.2,1.2,pi),(-0.6,0.3)
    ):
        beta_abs=1/sqrt(expm1(4*pi*energy/hbar))
        alpha=cexp(1j*(phase+pi/4))*sqrt(1+beta_abs**2)
        beta=cexp(1j*(phase-pi/4))*beta_abs
        r=reflection(alpha,beta,theta)
        a,b=alpha+r*beta.conjugate(),beta+r*alpha.conjugate()
        assert isclose(abs(r),1,rel_tol=1e-12)
        assert abs(b-cexp(1j*theta)*a)<1e-12*(1+abs(a))
        assert isclose(abs(a),abs(b),rel_tol=1e-11)
        t=exp(-2*pi*energy/hbar)
        simplified=cexp(2j*phase)*(1j*cexp(1j*theta)-t)/(1-1j*cexp(1j*theta)*t)
        assert abs(r-simplified)<1e-12
        checks += 4

    for theta in (-pi/2,0.0,0.2,pi):
        t=exp(-2*pi*1e-9)
        r=(1j*cexp(1j*theta)-t)/(1-1j*cexp(1j*theta)*t)
        assert abs(r-(1 if theta==-pi/2 else -1))<1e-6
        for n in (2,4,8):
            nu=-(theta+pi/2)/pi+n
            assert nu>0
            assert abs(cexp(-1j*(pi*nu+pi/2))-cexp(1j*theta))<1e-12
            checks += 1
        checks += 1

    for shear,charge,coefficient,radiation,reading in product(
        (-0.8,1.1),(-0.3,0.7),(0.6,1.4),(0.7,2.0),(-2,0.4)
    ):
        energy=sqrt(shear**2+coefficient*charge**2)
        interval=scalar_interval(energy,charge,coefficient,radiation,reading)
        step=1e-4
        derivative=(scalar_interval(energy,charge,coefficient,radiation,reading+step)
                    -scalar_interval(energy,charge,coefficient,radiation,reading-step))/(2*step)
        assert interval*charge>0
        assert isclose(derivative,-coefficient*charge/sqrt(energy**2+radiation*exp(reading)),rel_tol=1e-7)
        assert abs(scalar_interval(energy,charge,coefficient,radiation,reading+20))<abs(interval)*1e-3
        checks += 3
    print(f"{checks} finite checks passed")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("source_directory",nargs="?",type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root=parser.parse_args().source_directory
    sources={
        "radiation-charged-volume-clock":"49cda35ae8b8b2a330b12de9a5edf32c77862e787d6d7774cdf8877f32f7e82c",
        "radiation-volume-clock-wdw-frequency":"5b32adafce39cf1b40abff48232d93a658a722438f934e159502ebd4463f4388",
    }
    for slug,digest in sources.items():
        assert sha256((root/slug/"README.md").read_bytes()).hexdigest()==digest
    print("Pinned sources verified:",len(sources))
    replay()
