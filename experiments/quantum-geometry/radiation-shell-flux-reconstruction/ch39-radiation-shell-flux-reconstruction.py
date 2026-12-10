"""Replay shell Gram saturation and probability flux with the radiation coefficients."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np


FROZEN_SHA = '7194a13957a226e4b41d3a3f33c48151f44142a964dca51f6fa0d298060c5975'
DYNAMIC_SHA = '25f87e0326683d18e9a7ac65651a5b8e5d06cbc9b7cbe6a85cabcad6ab88f8a2'


def cutoff(x):
    t = np.clip(x-1,0,1)
    return 1-10*t**3+15*t**4-6*t**5


def weight(x):
    t = np.clip(x-1,0,1)
    return 30*t*t*(1-t)**2


def matrix_entry(coefficients,k,j,parity):
    l = 2-j
    n = 2*k+parity
    source = n+2*j
    intermediate = source-4+l
    factor = np.ones_like(k,dtype=float)
    for r in range(4-l):
        factor *= source-r
    for r in range(1,l+1):
        factor *= intermediate+r
    return coefficients[l]*np.sqrt(factor)


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    parser.add_argument('frozen', nargs='?', type=Path, default=sibling/'radiation-frozen-resolvent-average'/'ch39-radiation-frozen-resolvent-average.py')
    parser.add_argument('dynamic', nargs='?', type=Path, default=sibling/'radiation-dynamic-boundary-distribution'/'ch39-radiation-dynamic-boundary-distribution.py')
    args = parser.parse_args()
    assert sha256(args.frozen.read_bytes()).hexdigest() == FROZEN_SHA
    assert sha256(args.dynamic.read_bytes()).hexdigest() == DYNAMIC_SHA
    frozen = run_path(str(args.frozen))
    dynamic = run_path(str(args.dynamic))
    t = mp.mpf('.3335')
    angles = [mp.findroot(lambda th: dynamic['angular_symbol'](t,th),mp.mpf(seed))
              for seed in ('2.848','2.853')]
    derivatives = np.array([float(dynamic['angular_derivative'](t,th)) for th in angles])
    theta = np.array([float(th) for th in angles])
    coefficients = frozen['wick_coefficients'](float(t))
    amplitudes = np.array([.9+.1j,.3-.2j])
    target_flux = -np.sum(derivatives*abs(amplitudes)**2)
    assert derivatives[0]>0>derivatives[1] and target_flux<0
    for parity in (0,1):
        nu = np.array([float(dynamic['dynamic_exponent'](t,th,parity)) for th in angles])
        previous_error = None
        for L in (10000,50000,200000):
            k = np.arange(L-2,2*L+3,dtype=float)
            weights = weight(k/L)/L

            def rays(index):
                return np.exp(1j*(index[:,None]*theta+np.log(index)[:,None]*nu))

            columns = rays(k)
            gram = columns.conj().T@(weights[:,None]*columns)
            assert np.linalg.norm(gram-np.eye(2)) < 4e-5
            for size,exponent in ((0,0),(.3,.5),(.3,0)):
                def z(index):
                    return rays(index)@amplitudes+size*index**(-exponent)*np.exp(.6j*index)

                values = z(k)
                means = columns.conj().T@(weights*values)
                recovered = np.linalg.solve(gram,means)
                mass = np.sum(weights*abs(values)**2)
                defect = mass-np.vdot(means,recovered).real
                residual = np.sum(weights*abs(values-columns@recovered)**2)
                assert abs(defect-residual)<1e-10 and np.linalg.norm(recovered-amplitudes)<1e-7
                flux = sum(2*np.imag(np.sum((cutoff(k/L)-cutoff((k+j)/L))*
                      np.conj(values/k)*matrix_entry(coefficients,k,j,parity)*z(k+j)/(k+j)))
                      for j in (1,2))
                if size==0:
                    assert abs(defect)<1e-10
                elif exponent==0:
                    # A persistent third ray is excluded by the projection defect.
                    assert abs(defect-.09)<1e-6
                else:
                    err = abs(flux-target_flux)
                    print(f'parity={parity}, L={L}: projection defect={defect:.6g}, flux error={err:.6g}')
                    assert abs(recovered[0]-amplitudes[0])<1e-7
                    if previous_error is not None:
                        assert err<previous_error/3
                    previous_error = err
                    if L==200000:
                        assert defect<4e-7 and err<.006
    print(f'target signed trace flux={target_flux:.9g}; shell reconstruction replay passed')


if __name__=='__main__':
    main()
