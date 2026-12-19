"""Check the common-shift derivative and the actual principal angular symbol."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import numpy as np
from numpy.polynomial.polynomial import polypow, polymul, polyroots
from scipy.integrate import solve_ivp

FROZEN_SHA = '7194a13957a226e4b41d3a3f33c48151f44142a964dca51f6fa0d298060c5975'
DRIFT_SHA = '7a71f87d1ea22320973cd2bc44a96c5b74ac0fe870f762c19265826f39bb0ed8'
C = 600.
SCALAR = 1e7
TC = np.sqrt(.109821497)


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    parser.add_argument('frozen', nargs='?', type=Path,
                        default=sibling/'radiation-frozen-resolvent-average'/'ch39-radiation-frozen-resolvent-average.py')
    parser.add_argument('drift', nargs='?', type=Path,
                        default=sibling/'radiation-energy-drift'/'ch39-radiation-energy-drift.py')
    args = parser.parse_args()
    assert sha256(args.frozen.read_bytes()).hexdigest() == FROZEN_SHA
    assert sha256(args.drift.read_bytes()).hexdigest() == DRIFT_SHA
    frozen = run_path(str(args.frozen))
    matrix = run_path(str(args.drift))['matrix']
    omega, rows = frozen['OMEGA'], frozen['ROWS']

    def coefficients(t):
        b = 1/(omega*t)
        a = np.array([-2*b-1j, -2*b+1j])/np.sqrt(2)
        w = 3*np.array([b+1j, b-1j])/np.sqrt(2)
        x = t*t
        raw = rows@np.array([1, x, x*x, x*x*x])
        return sum(raw[l]*polymul(polypow(a, 4-l), polypow(w, l)) for l in range(5))

    def tau(t):
        return np.expm1(C*(t-TC))/C

    def generator(z, cutoff):
        t = TC+np.log1p(C*z)/C
        return matrix(coefficients(t), cutoff, 1, omega)/(1+C*z)+SCALAR*z*np.eye(cutoff+1)

    source, target = tau(.3313), tau(.332)
    K = 32
    initial = np.zeros(K+1, complex)
    initial[0] = 1

    def propagate(delta, data):
        shape = data.shape

        def rhs(r, flat):
            # Remove a real scalar phase independent of the common shift.
            a = generator(r-1j*delta, K)-SCALAR*r*np.eye(K+1)
            return (-1j*a@flat.reshape(shape)).ravel()

        result = solve_ivp(rhs, (source,target), data.ravel(),
                           rtol=2e-12, atol=1e-13, method='DOP853')
        assert result.success
        return result.y[:, -1].reshape(shape)

    for delta in (1e-5, 4e-5):
        source_image = generator(source-1j*delta,K)@initial
        # Rescale the extra transported vector to avoid a large numerical norm.
        scale = np.linalg.norm(source_image)
        u, source_action = propagate(delta, np.column_stack((initial,source_image/scale))).T
        predicted = -generator(target-1j*delta,K)@u+scale*source_action
        step = 1e-9
        derivative = (propagate(delta+step,initial)-propagate(delta-step,initial))/(2*step)
        relative = np.linalg.norm(predicted-derivative)/np.linalg.norm(derivative)
        assert relative<1e-6
        print(f'delta={delta:g}: common-shift derivative relative discrepancy={relative:.4g}')

    time = .3317
    z = tau(time)
    scaled = coefficients(time)/(1+C*z)
    roots = polyroots(scaled[::-1])
    angles = [np.angle(root) for root in roots if abs(abs(root)-1)<1e-7]
    assert len(angles)==2
    shifts = 2-np.arange(5)
    off_angle = .2
    off_symbol = abs(np.sum(scaled*np.exp(1j*shifts*off_angle)))
    assert off_symbol>1
    for parity in (0,1):
        root_errors = []
        for M in (80,160,320):
            K = 6*M+parity
            weights = 1+np.arange(K+1)
            B = generator(z,K)/weights[:,None]/weights[None,:]
            indices = np.arange(M,2*M)
            # A normalized smooth envelope in the parity-occupation index.
            envelope = np.sin(np.pi*(indices-M+.5)/M)**2
            envelope /= np.linalg.norm(envelope)

            def packet(theta):
                v = np.zeros(K+1, complex)
                v[2*indices+parity] = envelope*np.exp(1j*theta*indices)
                return v

            error = max(np.linalg.norm(B@packet(theta)) for theta in angles)
            off_error = abs(np.linalg.norm(B@packet(off_angle))-off_symbol)
            root_errors.append(error)
            print(f'parity={parity}, M={M}: root-symbol residual={error:.5g}, off-angle discrepancy={off_error:.5g}')
        assert root_errors[-1]<root_errors[0]/2
        assert off_error<off_symbol/10
    print('finite derivative and principal-symbol diagnostics passed')


if __name__ == '__main__':
    main()
