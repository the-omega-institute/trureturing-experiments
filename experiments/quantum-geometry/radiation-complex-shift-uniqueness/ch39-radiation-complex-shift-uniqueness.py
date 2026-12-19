"""Replay the analytic common-shift contraction of the radiation Wick matrices."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import numpy as np
from numpy.polynomial.polynomial import polypow, polymul
from scipy.integrate import solve_ivp
from scipy.linalg import eigvalsh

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

    def coefficients(t):
        # Continue the two quadrature coefficients separately as holomorphic functions.
        b = 1/(omega*t)
        a = np.array([-2*b-1j, -2*b+1j])/np.sqrt(2)
        w = 3*np.array([b+1j, b-1j])/np.sqrt(2)
        x = t*t
        raw = rows@np.array([1,x,x*x,x*x*x])
        return sum(raw[l]*polymul(polypow(a,4-l),polypow(w,l)) for l in range(5))

    def tau(t):
        return np.expm1(C*(t-TC))/C

    def generator(z, cutoff):
        t = TC+np.log1p(C*z)/C
        return matrix(coefficients(t),cutoff,1,omega)/(1+C*z)+SCALAR*z*np.eye(cutoff+1)

    for t in (.3313,.3314,.3317,.332):
        for cutoff in (64,256,1024):
            delta=1e-6
            z=tau(t)-1j*delta
            a=generator(z,cutoff)
            assert np.max(abs(generator(z.conjugate(),cutoff)-a.conj().T))<1e-3
            weights=1+np.arange(cutoff+1)
            loss=-(a-a.conj().T)/(2j*delta)/weights[:,None]/weights[None,:]
            minimum=eigvalsh(loss,subset_by_index=[0,0])[0]
            assert minimum>10
            print(f't={t:.4f}, K={cutoff}: normalized dissipative minimum={minimum:.7g}')

    start,end=tau(.3313),tau(.332)
    for delta in (1e-6,1e-5,4e-5):
        outputs=[]
        for cutoff in (32,64,128):
            initial=np.zeros(cutoff+2,complex)
            initial[0]=1

            def rhs(r,state):
                u=state[:-1]
                # Factor out the known real scalar phase; keep its imaginary damping.
                a=generator(r-1j*delta,cutoff)-SCALAR*r*np.eye(cutoff+1)
                return np.append(-1j*a@u,-2*np.vdot(u,a@u).imag)

            result=solve_ivp(rhs,(start,end),initial,rtol=1e-9,atol=1e-11,method='DOP853')
            assert result.success
            u=result.y[:-1,-1]
            error=abs(np.vdot(u,u).real+result.y[-1,-1].real-1)
            assert error<1e-8 and np.linalg.norm(u)<=1
            outputs.append(u[0])
            print(f'delta={delta:g}, K={cutoff}: norm={np.linalg.norm(u):.10f}, balance error={error:.3g}')
        assert abs(outputs[-1]-outputs[-2])<1e-8
    print('complex-shift form and finite propagation checks passed')


if __name__=='__main__':
    main()
