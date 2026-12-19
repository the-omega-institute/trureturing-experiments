"""Evaluate the terminal commutator on the constant-coefficient scattering trace."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np


DYNAMIC_SHA = '25f87e0326683d18e9a7ac65651a5b8e5d06cbc9b7cbe6a85cabcad6ab88f8a2'


def edge_defect(alpha, angular):
    width = max(max(abs(j) for j in alpha),max(abs(j) for j in angular))
    retained = np.arange(1-width,1)
    omitted = np.arange(1,width+1)
    j_block = np.array([[alpha.get(l-k,0) for l in omitted] for k in retained])
    f_block = np.array([[angular.get(l-k,0) for l in omitted] for k in retained])
    defect = 1j*(f_block@j_block.conj().T-j_block@f_block.conj().T)
    return retained, defect


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    parser.add_argument('dynamic', nargs='?', type=Path, default=sibling/'radiation-dynamic-boundary-distribution'/'ch39-radiation-dynamic-boundary-distribution.py')
    args = parser.parse_args()
    assert sha256(args.dynamic.read_bytes()).hexdigest()==DYNAMIC_SHA
    core = run_path(str(args.dynamic))
    t = mp.mpf('.3335')
    coefficients = core['wick_coefficients'](t)
    alpha = {2-l:complex(4*c) for l,c in enumerate(coefficients)}
    angles = [mp.findroot(lambda th:core['angular_symbol'](t,th),mp.mpf(seed))
              for seed in ('2.848','2.853')]
    outgoing,incoming = (complex(mp.exp(1j*th)) for th in angles)

    def principal(root):
        return sum(4*c*root**(2-l) for l,c in enumerate(coefficients))

    growing = complex(mp.findroot(principal,mp.mpc('-.56','1.0')))
    assert abs(growing)>1
    incoming_amplitude = -outgoing*(outgoing-growing)/(incoming*(incoming-growing))
    growing_amplitude = -(outgoing+incoming_amplitude*incoming)/growing
    p_out,p_in = (float(core['angular_derivative'](t,th)) for th in angles)
    assert p_out>0>p_in
    assert abs(p_out+p_in*abs(incoming_amplitude)**2)<1e-12
    for k in (1,2):
        assert abs(outgoing**k+incoming_amplitude*incoming**k+growing_amplitude*growing**k)<1e-12
    for degree in (1,2,3,5):
        phase = np.exp(-1j*degree*float(angles[0]))/2
        angular = {degree:phase,-degree:phase.conjugate()}
        retained,defect = edge_defect(alpha,angular)
        trace = outgoing**retained+incoming_amplitude*incoming**retained+growing_amplitude*growing**retained
        actual = np.vdot(trace,defect@trace)
        expected = p_out*(np.cos(degree*float(angles[1]-angles[0]))-1)
        assert abs(actual-expected)<1e-12 and actual.real<0
        print(f'angular degree={degree}: edge expectation={actual.real:.9g}, flux formula={expected:.9g}')
    retained,defect = edge_defect({-1:1,1:1},{-1:-.5j,1:.5j})
    assert tuple(retained)==(0,) and abs(np.vdot([2],defect@[2])+4)<1e-12
    print('Width-one sign and actual radiation edge expectations passed')


if __name__=='__main__':
    main()
