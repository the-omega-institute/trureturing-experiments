"""Replay the scaled dissipation identity for actual shifted radiation sections."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import numpy as np
from numpy.polynomial.polynomial import polypow, polymul
from scipy.integrate import solve_ivp

FROZEN_SHA = '7194a13957a226e4b41d3a3f33c48151f44142a964dca51f6fa0d298060c5975'
DRIFT_SHA = '7a71f87d1ea22320973cd2bc44a96c5b74ac0fe870f762c19265826f39bb0ed8'
C = 600.0
SCALAR = 1e7
TC = np.sqrt(.109821497)


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    parser.add_argument('frozen', nargs='?', type=Path, default=sibling/'radiation-frozen-resolvent-average'/'ch39-radiation-frozen-resolvent-average.py')
    parser.add_argument('drift', nargs='?', type=Path, default=sibling/'radiation-energy-drift'/'ch39-radiation-energy-drift.py')
    args = parser.parse_args()
    assert sha256(args.frozen.read_bytes()).hexdigest() == FROZEN_SHA
    assert sha256(args.drift.read_bytes()).hexdigest() == DRIFT_SHA
    frozen = run_path(str(args.frozen))
    matrix = run_path(str(args.drift))['matrix']
    omega, rows = frozen['OMEGA'], frozen['ROWS']

    def generator(z, cutoff):
        t = TC+np.log1p(C*z)/C
        b = 1/(omega*t)
        a = np.array([-2*b-1j, -2*b+1j])/np.sqrt(2)
        w = 3*np.array([b+1j, b-1j])/np.sqrt(2)
        x = t*t
        raw = rows@np.array([1,x,x*x,x*x*x])
        coefficients = sum(raw[l]*polymul(polypow(a,4-l),polypow(w,l)) for l in range(5))
        return matrix(coefficients,cutoff,1,omega)/(1+C*z)+SCALAR*z*np.eye(cutoff+1)

    def tau(t):
        return np.expm1(C*(t-TC))/C

    start,end=tau(.3313),tau(.332)
    for cutoff in (32,64):
        errors=[]
        for delta in (4e-5,2e-5,1e-5):
            initial=np.zeros(cutoff+3,complex)
            initial[0]=1

            def rhs(r,state):
                u=state[:-2]
                a=generator(r-1j*delta,cutoff)-SCALAR*r*np.eye(cutoff+1)
                # Centered real derivative, independent of the imaginary shift.
                h=1e-7
                derivative=(generator(r+h,cutoff)-generator(r-h,cutoff))/(2*h)
                return np.concatenate((-1j*a@u,[-2*np.vdot(u,a@u).imag,
                    2*delta*np.vdot(u,derivative@u).real]))

            result=solve_ivp(rhs,(start,end),initial,rtol=1e-11,atol=1e-13,method='DOP853')
            assert result.success
            u=result.y[:-2,-1]
            exact,scaled=result.y[-2:,-1].real
            deficit=1-np.vdot(u,u).real
            assert abs(deficit-exact)<1e-9 and scaled>=0
            errors.append(abs(exact-scaled))
            print(f'K={cutoff}, delta={delta:g}: loss={deficit:.9g}, scaled={scaled:.9g}, difference={errors[-1]:.4g}')
        assert errors[-1]<errors[0]/8
    print('finite shifted measure identity checks passed')


if __name__=='__main__':
    main()
