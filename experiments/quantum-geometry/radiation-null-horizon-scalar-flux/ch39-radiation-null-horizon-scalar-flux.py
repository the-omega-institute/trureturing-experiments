#!/usr/bin/env python3
"""Replay the scalar regular-singular equation and null current."""
import argparse
from hashlib import sha256
from math import log
from cmath import exp
from pathlib import Path


SOURCE = "radiation-positive-area-null-extension"
DIGEST = "a64e5efef961f80eac3d6a97e393045985652d279e78af84d15252c0e979ecdd"


def series(k, transverse2, mass2, ac, d, nu, order=18):
    # Multiply equation (2) by a=ac+d*s.
    a = [ac, d]
    a_squared = [ac*ac, 2*ac*d, d*d]
    derivative = [ac+3j*k*a_squared[0]/(nu*ac),
                  2*d+3j*k*a_squared[1]/(nu*ac),
                  3j*k*a_squared[2]/(nu*ac)]
    potential = [3j*k*d/nu, 3j*k*d*d/(nu*ac),
                 9*(transverse2+mass2*a_squared[0])/(4*nu*nu*ac),
                 9*mass2*a_squared[1]/(4*nu*nu*ac),
                 9*mass2*a_squared[2]/(4*nu*nu*ac)]
    coefficients = [1+0j]
    for n in range(order):
        prior = d*n*(n-1)*coefficients[n]
        for j in range(1,min(n+1,len(derivative))):
            prior += derivative[j]*(n-j+1)*coefficients[n-j+1]
        for j in range(min(n+1,len(potential))):
            prior += potential[j]*coefficients[n-j]
        leading = (n+1)*(a[0]*n+derivative[0])
        coefficients.append(-prior/leading)
    return coefficients


def evaluate(coefficients,s):
    v = sum(c*s**j for j,c in enumerate(coefficients))
    vs = sum(j*c*s**(j-1) for j,c in enumerate(coefficients) if j)
    vss = sum(j*(j-1)*c*s**(j-2) for j,c in enumerate(coefficients) if j>=2)
    return v,vs,vss


def check():
    count=0
    for k in (-3,0,1,5):
        for ac,d,nu in ((1,0.6,1),(2,1.1,0.4),(0.7,0.5,2)):
            for transverse2,mass2 in ((0,0),(2,0.3)):
                coeff=series(k,transverse2,mass2,ac,d,nu)
                expected=-3j*k*d/(ac*(nu+3j*k))
                assert abs(coeff[1]-expected)<1e-12
                if k==0:
                    assert abs(coeff[1])+abs(coeff[2])<1e-14
                for s in (1e-3,1e-4):
                    a=ac+d*s
                    v,vs,vss=evaluate(coeff,s)
                    residual=(s*vss+(1+s*d/a+3j*k*a/(nu*ac))*vs
                              +(3j*k*d/(nu*ac)
                                 +9*s*s*(transverse2+mass2*a*a)/(4*nu*nu*ac*a))*v)
                    assert abs(residual)<1e-10
                    xi=s**3
                    current=a*a*(-4*nu*nu*xi*ac/a*vs/(3*s*s)-2j*nu*k*v)
                    assert abs(current+2j*nu*k*ac*ac)<0.05
                if k:
                    derivatives=[evaluate(coeff,s)[1]/(3*s*s) for s in (1e-4,1e-5)]
                    power=log(abs(derivatives[1]/derivatives[0])**2)/log(1e-3)
                    assert abs(power+4/3)<0.001
                else:
                    assert abs(evaluate(coeff,1e-5)[1]/(3e-10))<50
                count+=1
    return count


def check_current():
    count = 0
    for k in (-4, -1, 1, 3):
        for ac, nu in ((1, 1), (2, 0.3), (0.3, 2)):
            for regular, oscillatory in ((1, 0), (0, 1), (1+2j, 3-1j)):
                for xi in (1e-2, 1e-5, 1e-8):
                    phase = exp(-1j*k*log(xi)/nu)
                    v = regular+oscillatory*phase
                    scaled_derivative = -1j*k*oscillatory*phase/nu
                    current = ac*ac*((v.conjugate()*scaled_derivative).imag
                                     + k*abs(v)**2/(2*nu))
                    expected = k*ac*ac*(abs(regular)**2-abs(oscillatory)**2)/(2*nu)
                    assert abs(current-expected)<1e-8*max(1,abs(expected))
                    count += 1
    return count


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?",type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root=parser.parse_args().source_directory
    assert sha256((root/SOURCE/"README.md").read_bytes()).hexdigest()==DIGEST
    print("Pinned source: 1")
    print("Series, current and null-flux fixtures:",check())
    print("Frobenius current cancellation fixtures:",check_current())


if __name__=="__main__":
    main()
