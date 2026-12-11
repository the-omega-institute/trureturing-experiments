#!/usr/bin/env python3
"""Finite Fourier-comparison checks in the positive-charge scalar clock."""
import argparse
from cmath import exp as cexp
from hashlib import sha256
from itertools import product
from math import cos, isclose, sqrt
from pathlib import Path


def charge(energy, shear, coefficient):
    return sqrt((energy**2-shear**2)/coefficient)


def velocity(energy, shear, coefficient):
    return energy/(sqrt(coefficient)*sqrt(energy**2-shear**2))


def amplitude(energy, low, high):
    if not low < energy < high:
        return 0.0
    x=(energy-low)/(high-low)
    return x*x*(1-x)**2


def integrate(function, low, high, steps=4096):
    width=(high-low)/steps
    return width*sum(function(low+(index+0.5)*width) for index in range(steps))


def characteristic(shear, coefficient, low, high, clock, test, sign):
    hbar=0.7
    step=sign*hbar*test/clock
    def integrand(energy):
        shifted=energy+step
        if shifted<=abs(shear):
            return 0.0
        product_amp=amplitude(energy,low,high)*amplitude(shifted,low,high)
        phase=clock*(charge(shifted,shear,coefficient)-charge(energy,shear,coefficient))/hbar
        # One nonconstant, unit-modulus reflection phase in the comparison.
        if sign<0:
            phase+=0.4*(shifted**2-energy**2)
        return product_amp*cexp(1j*phase)
    norm=integrate(lambda e: amplitude(e,low,high)**2,low,high)
    actual=integrate(integrand,low,high)/norm
    expected=integrate(lambda e: amplitude(e,low,high)**2 *
                       cexp(1j*sign*test*velocity(e,shear,coefficient)),low,high)/norm
    return abs(actual-expected)


def replay():
    checks=0
    for shear, coefficient, offset in product((-1.2,0.0,0.8),(0.4,1.5),(0.2,0.7,3.0)):
        energy=abs(shear)+offset
        step=1e-6
        derivative=(charge(energy+step,shear,coefficient)-charge(energy-step,shear,coefficient))/(2*step)
        expected=velocity(energy,shear,coefficient)
        assert expected>=1/sqrt(coefficient)-1e-13
        assert isclose(derivative,expected,rel_tol=1e-8)
        checks+=2

    for shear, coefficient, test, sign in product((0.0,0.8),(0.6,1.4),(-0.9,0.6),(-1,1)):
        low,high=abs(shear)+0.5,abs(shear)+2
        error=characteristic(shear,coefficient,low,high,2000.0,test,sign)
        past_error=characteristic(shear,coefficient,low,high,-2000.0,test,sign)
        assert error<0.002 and past_error<0.002, (error,past_error)
        checks+=2
    # The leading reflected density is 4*(1+cos(2z+theta))/z².
    # The positive tail asymptotic follows after the oscillatory integral.
    for cutoff, theta in product((100.0, 300.0), (0.2, 1.5, 3.0)):
        far = 40*cutoff
        steps = int((far-cutoff)*24)
        tail = integrate(lambda z: 4*(1+cos(2*z+theta))/z**2,
                         cutoff, far, steps)
        tail += 4/far
        assert isclose(cutoff*tail, 4, rel_tol=0.01)
        checks += 1
    print(f"{checks} finite checks passed")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("source_directory",nargs="?",type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root=parser.parse_args().source_directory
    sources={
        "radiation-scalar-clock-reflection":"76ecfd444f2aecf14d315b569d3dd98bdda3a8b69022386583cd86e9aba26d1d",
        "radiation-scalar-clock-volume-moments":"20d8529ed8418ba5345a5ed5b0e268a00b8b88367d2102fdac119c45ef7c8008",
    }
    for name,digest in sources.items():
        assert sha256((root/name/"README.md").read_bytes()).hexdigest()==digest
    print("Pinned sources verified:",len(sources))
    replay()
