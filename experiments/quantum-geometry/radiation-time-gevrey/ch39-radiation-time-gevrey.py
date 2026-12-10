"""Replay the ordered Dyson remainder on the actual radiation Wick matrices."""
from argparse import ArgumentParser
from hashlib import sha256
from math import factorial, sqrt
from pathlib import Path
from runpy import run_path

import numpy as np
from scipy.integrate import solve_ivp

DRIFT_SHA = '7a71f87d1ea22320973cd2bc44a96c5b74ac0fe870f762c19265826f39bb0ed8'
FROZEN_SHA = '7194a13957a226e4b41d3a3f33c48151f44142a964dca51f6fa0d298060c5975'


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    parser.add_argument('drift', nargs='?', type=Path, default=sibling/'radiation-energy-drift'/'ch39-radiation-energy-drift.py')
    parser.add_argument('frozen', nargs='?', type=Path, default=sibling/'radiation-frozen-resolvent-average'/'ch39-radiation-frozen-resolvent-average.py')
    args = parser.parse_args()
    assert sha256(args.drift.read_bytes()).hexdigest() == DRIFT_SHA
    assert sha256(args.frozen.read_bytes()).hexdigest() == FROZEN_SHA
    matrix = run_path(str(args.drift))['matrix']
    frozen = run_path(str(args.frozen))
    coeff = frozen['wick_coefficients']
    omega = frozen['OMEGA']
    source = .3335
    cutoff = 48
    state = np.zeros(cutoff+1, complex)
    state[0] = 1
    H = matrix(coeff(source),cutoff,1,omega)
    power = state.copy()
    for order in range(1,9):
        power = H@power
        highest = (-1j)**order * power[4*order]/factorial(order)
        formula = (-1j*coeff(source)[4])**order * sqrt(factorial(4*order))/factorial(order)
        assert abs(highest/formula-1)<1e-10
        assert abs(highest)>=abs(coeff(source)[4])**order * factorial(order)*(1-1e-12)
    # Each auxiliary block integrates the next ordered insertion exactly as an ODE.
    # The last block is the full finite propagator acting on the same vacuum.
    order = 5
    initial = np.zeros((order+1,cutoff+1),complex)
    initial[0]=state
    initial[-1]=state
    for direction in (-1,1):
        errors=[]
        for step in (.0005,.00025):
            def rhs(t, flat):
                blocks=flat.reshape(initial.shape)
                h=matrix(coeff(t),cutoff,1,omega)
                derivative=np.zeros_like(blocks)
                derivative[1:order]=-1j*(h@blocks[:order-1].T).T
                derivative[-1]=-1j*h@blocks[-1]
                return derivative.ravel()
            result=solve_ivp(rhs,(source,source+direction*step),initial.ravel(),rtol=2e-12,atol=1e-14,method='DOP853')
            assert result.success
            final=result.y[:,-1].reshape(initial.shape)
            error=np.linalg.norm(final[-1]-np.sum(final[:-1],axis=0))
            tail=np.linalg.norm(final[-1,4*(order-1)+1:])
            assert tail<=error*(1+1e-10)
            assert abs(np.linalg.norm(final[-1])-1)<1e-10
            errors.append(error)
            print(f'direction={direction:+d}, h={step:g}, order={order}: remainder={error:.6g}, occupation tail={tail:.6g}')
        assert errors[1] < errors[0]/20
    print('highest-occupation identity and ordered remainder checks passed')


if __name__=='__main__':
    main()
