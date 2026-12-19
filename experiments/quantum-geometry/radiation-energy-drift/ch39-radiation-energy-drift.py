"""Check the radiation drift symbol, finite forms and endpoint energy balance."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigvalsh
from numpy.polynomial.polynomial import polyroots

DYNAMIC_SHA = '25f87e0326683d18e9a7ac65651a5b8e5d06cbc9b7cbe6a85cabcad6ab88f8a2'
FROZEN_SHA = '7194a13957a226e4b41d3a3f33c48151f44142a964dca51f6fa0d298060c5975'
DRIFT = 600


def matrix(coefficients, cutoff, free, omega):
    occupations = np.arange(cutoff+1)
    result = np.diag(free*omega*(occupations+.5)).astype(complex)
    for l in range(5):
        shift = 4-2*l
        rows = occupations[(occupations+shift>=0)&(occupations+shift<=cutoff)]
        source = rows+shift
        intermediate = source-4+l
        valid = intermediate>=0
        rows,source,intermediate = rows[valid],source[valid],intermediate[valid]
        factor = np.ones_like(rows,dtype=float)
        for j in range(4-l):
            factor *= source-j
        for j in range(1,l+1):
            factor *= intermediate+j
        result[rows,source] += coefficients[l]*np.sqrt(factor)
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    parser.add_argument('dynamic',nargs='?',type=Path,default=sibling/'radiation-dynamic-boundary-distribution'/'ch39-radiation-dynamic-boundary-distribution.py')
    parser.add_argument('frozen',nargs='?',type=Path,default=sibling/'radiation-frozen-resolvent-average'/'ch39-radiation-frozen-resolvent-average.py')
    args = parser.parse_args()
    assert sha256(args.dynamic.read_bytes()).hexdigest()==DYNAMIC_SHA
    assert sha256(args.frozen.read_bytes()).hexdigest()==FROZEN_SHA
    dynamic = run_path(str(args.dynamic))
    frozen = run_path(str(args.frozen))
    precise_coefficients = dynamic['wick_coefficients']
    coefficients = frozen['wick_coefficients']
    omega = float(dynamic['OMEGA'])
    shifts = 2-np.arange(5)
    for time in ('.3314','.3317','.332'):
        t=mp.mpf(time)
        derivative=np.array([complex(mp.diff(lambda r:precise_coefficients(r)[l],t)) for l in range(5)])
        drift_coefficients=derivative-DRIFT*coefficients(float(t))
        stationary=polyroots((1j*shifts*drift_coefficients)[::-1])
        assert np.all(abs(abs(stationary)-1)<1e-7)
        values=[np.real(np.sum(drift_coefficients*np.exp(1j*shifts*np.angle(root)))) for root in stationary]
        assert min(values)>.0014
        for cutoff in (64,256,1024):
            weights=1+np.arange(cutoff+1)
            drift=matrix(drift_coefficients,cutoff,-DRIFT,omega)
            assert np.max(abs(drift-drift.conj().T))<1e-4
            normalized=(drift+1e9*np.eye(cutoff+1))/weights[:,None]/weights[None,:]
            assert eigvalsh(normalized,subset_by_index=[0,0])[0]>0
        print(f't={time}: min stationary drift symbol={min(values):.8g}')

    source,target=.3314,.332
    results=[]
    for cutoff in (16,32,64):
        weights=1+np.arange(cutoff+1)
        initial=np.zeros(cutoff+3,complex)
        initial[0]=1

        def rhs(t,state):
            u=state[:-2]
            h=matrix(coefficients(t),cutoff,1,omega)
            # Independent finite-difference derivative for the energy integral.
            step=1e-6
            derivative=(coefficients(t+step)-coefficients(t-step))/(2*step)
            drift=matrix(derivative-DRIFT*coefficients(t),cutoff,-DRIFT,omega)
            factor=np.exp(-DRIFT*(t-source))
            return np.concatenate((-1j*h@u,[factor*np.vdot(weights*u,weights*u),factor*np.vdot(u,drift@u)]))

        result=solve_ivp(rhs,(source,target),initial,rtol=1e-10,atol=1e-12,method='DOP853')
        assert result.success
        u=result.y[:-2,-1]
        moment,integral=result.y[-2:,-1].real
        energy=np.vdot(u,matrix(coefficients(target),cutoff,1,omega)@u).real
        gain=np.exp(-DRIFT*(target-source))*energy-omega/2
        assert abs(np.linalg.norm(u)-1)<1e-8 and abs(gain-integral)<1e-6
        assert moment>0
        results.append(energy)
        print(f'K={cutoff}: E={energy:.9g}, M={moment:.9g}, energy balance error={abs(gain-integral):.3g}')
    assert abs(results[-1]-results[-2])<1e-6
    print('finite radiation energy drift replay passed')


if __name__=='__main__':
    main()
