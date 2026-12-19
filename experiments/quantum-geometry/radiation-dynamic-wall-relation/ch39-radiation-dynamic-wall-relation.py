"""Replay the modulated growing-root correction at the actual occupation wall."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import mpmath as mp


CORE_SHA = '25f87e0326683d18e9a7ac65651a5b8e5d06cbc9b7cbe6a85cabcad6ab88f8a2'


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    parser.add_argument('core', nargs='?', type=Path,
                        default=sibling/'radiation-dynamic-boundary-distribution'/'ch39-radiation-dynamic-boundary-distribution.py')
    args = parser.parse_args()
    assert sha256(args.core.read_bytes()).hexdigest() == CORE_SHA
    core = run_path(str(args.core))
    coefficients = core['wick_coefficients']
    omega = core['OMEGA']
    symbol = core['angular_symbol']
    angular_derivative = core['angular_derivative']
    velocity = core['angle_velocity']
    dynamic_exponent = core['dynamic_exponent']

    def principal(t, r):
        return sum(4*c*r**(2-l) for l,c in enumerate(coefficients(t)))

    def subprincipal(t, r, parity):
        beta = []
        for l,c in enumerate(coefficients(t)):
            offsets = [4-2*l-j for j in range(4-l)] + [-l+j for j in range(1,l+1)]
            beta.append(c*(sum(offsets)+4*parity))
        beta[2] += 2*omega
        return sum(c*r**(2-l) for l,c in enumerate(beta))

    def matrix_entry(t, k, j, parity):
        l = 2-j
        n = 2*k+parity
        source = n+2*j
        intermediate = source-4+l
        factors = [source-r for r in range(4-l)] + [intermediate+r for r in range(1,l+1)]
        result = coefficients(t)[l]*mp.sqrt(mp.fprod(factors))
        if j == 0:
            result += omega*(n+mp.mpf('.5'))
        return result

    t = mp.mpf('.3335')
    theta_o = mp.findroot(lambda th: symbol(t,th), mp.mpf('2.848'))
    theta_i = mp.findroot(lambda th: symbol(t,th), mp.mpf('2.853'))
    growing = mp.findroot(lambda r: principal(t,r), mp.mpc('-.56','1.0'))
    assert abs(growing)>1 and angular_derivative(t,theta_o)>0>angular_derivative(t,theta_i)
    outgoing, incoming = mp.exp(1j*theta_o), mp.exp(1j*theta_i)
    growing_derivative = -mp.diff(lambda time: principal(time,growing),t)/mp.diff(lambda r: principal(t,r),growing)
    incoming_velocity = velocity(t,theta_i)
    for parity in (0,1):
        nu_i = dynamic_exponent(t,theta_i,parity)
        nu_o = dynamic_exponent(t,theta_o,parity)
        nu_derivative = (mp.diff(lambda time: dynamic_exponent(time,theta_i,parity),t)
                         + incoming_velocity*mp.diff(lambda th: dynamic_exponent(t,th,parity),theta_i))

        def modulated_exponent(time, root, angle):
            return -(subprincipal(time,root,parity)+velocity(time,angle))/(root*mp.diff(lambda r: principal(time,r),root))

        zeta = modulated_exponent(t,growing,theta_i)
        zeta_derivative = (mp.diff(lambda time: modulated_exponent(time,growing,theta_i),t)
                           + growing_derivative*mp.diff(lambda r: modulated_exponent(t,r,theta_i),growing)
                           + incoming_velocity*mp.diff(lambda th: modulated_exponent(t,growing,th),theta_i))
        expected_lambda = (growing-incoming)/(growing-outgoing)
        expected_sigma = (incoming-outgoing)/(growing-outgoing)
        errors = []
        for cutoff in (1000,10000,100000):
            M = cutoff+1

            def branch_ratio(k, root, exponent):
                return root**(k-M)*(mp.mpf(k)/cutoff)**exponent

            def wall(root, exponent):
                first = matrix_entry(t,cutoff-1,2,parity)*branch_ratio(M,root,exponent)
                last = (matrix_entry(t,cutoff,1,parity)*branch_ratio(M,root,exponent)
                        + matrix_entry(t,cutoff,2,parity)*branch_ratio(M+1,root,exponent))
                return mp.matrix([first/cutoff,last/cutoff])

            vector_o = wall(outgoing,-1+1j*nu_o)
            vector_i = wall(incoming,-1+1j*nu_i)
            vector_g = wall(growing,zeta)
            basis = mp.matrix([[vector_o[0],vector_g[0]],[vector_o[1],vector_g[1]]])
            lam,sigma = mp.lu_solve(basis,vector_i)
            assert mp.norm(lam*vector_o+sigma*vector_g-vector_i)<mp.mpf('1e-50')

            def residual(k):
                value = branch_ratio(k,growing,zeta)/cutoff
                action = sum(matrix_entry(t,k,j,parity)*branch_ratio(k+j,growing,zeta)/cutoff
                             for j in range(-2,3))
                time_derivative = 1j*value*(1j*M*incoming_velocity+1j*nu_derivative*mp.log(cutoff)
                                           +(k-M)*growing_derivative/growing
                                           +zeta_derivative*mp.log(mp.mpf(k)/cutoff))
                return action-time_derivative

            # A fixed last-100-row window of the exponentially localized test.
            residual_norm = mp.sqrt(sum(abs(residual(cutoff-d))**2 for d in range(100)))
            error = max(abs(lam-expected_lambda),abs(sigma-expected_sigma))
            errors.append((error,residual_norm))
            print(f'parity={parity}, K={cutoff}: phase coefficient error={float(error):.6g}, '
                  f'localized residual={float(residual_norm):.6g}')
        assert errors[-1][0]<mp.mpf('.005') and errors[-1][0]<errors[0][0]/100
        assert errors[-1][1]<7 and errors[-1][1]<errors[0][1]/50
    print('dynamic wall relation checked for both parity sectors')


if __name__ == '__main__':
    main()
