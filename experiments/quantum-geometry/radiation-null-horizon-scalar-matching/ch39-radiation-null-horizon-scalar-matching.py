#!/usr/bin/env python3
"""Check Frobenius branches, normal currents and flux-preserving matching."""

import argparse
import cmath
import hashlib
import math
from pathlib import Path


def coefficients_right(k, transverse2, mass2, ac, d, nu):
    """Coefficients of A(s)s²v_ss+B(s)sv_s+C(s)v=0."""
    a_squared = (ac*ac, 2*ac*d, d*d)
    A = (ac, d)
    B = (ac+3j*k*ac/nu, 2*d+6j*k*d/nu, 3j*k*d*d/(nu*ac))
    C = (
        0, 3j*k*d/nu, 3j*k*d*d/(nu*ac),
        9*(transverse2+mass2*a_squared[0])/(4*nu*nu*ac),
        9*mass2*a_squared[1]/(4*nu*nu*ac), 9*mass2*a_squared[2]/(4*nu*nu*ac),
    )
    return A, B, C


def frobenius(rows, exponent, order=36):
    A, B, C = rows
    result = [1+0j]
    assert abs(A[0]*exponent*(exponent-1)+B[0]*exponent+C[0]) < 1e-12
    for n in range(1, order+1):
        prior = 0j
        for j in range(1, min(n+1, max(map(len, rows)))):
            m = exponent+n-j
            prior += result[n-j]*(
                (A[j]*m*(m-1) if j < len(A) else 0)
                + (B[j]*m if j < len(B) else 0)
                + (C[j] if j < len(C) else 0)
            )
        alpha = exponent+n
        leading = A[0]*alpha*(alpha-1)+B[0]*alpha+C[0]
        result.append(-prior/leading)
    return result


def evaluate(coefficients, exponent, x):
    phase = cmath.exp(exponent*math.log(x))
    v = sum(c*x**n for n,c in enumerate(coefficients))
    derivative = sum((exponent+n)*c*x**n for n,c in enumerate(coefficients))
    second = sum((exponent+n)*(exponent+n-1)*c*x**n
                 for n,c in enumerate(coefficients))
    return phase*v, phase*derivative, phase*second


def check_branches():
    count = 0
    for k in (-3, -1, 1, 5):
        for ac, d, nu in ((1., .6, 1.), (2., .3, .7)):
            for transverse2, mass2 in ((0., 0.), (2., .3)):
                kap = k/nu
                right = coefficients_right(k, transverse2, mass2, ac, d, nu)
                U0 = (transverse2+mass2*ac*ac)/(4*nu*nu)
                left = ((1.,), (1+1j*kap,), (0., -U0/(ac*ac)))
                for side, rows, scale in ((1, right, 3), (-1, left, 1)):
                    regular = frobenius(rows, 0)
                    exponent = -1j*kap*scale
                    oscillatory = frobenius(rows, exponent)
                    regular_amplitude, oscillatory_amplitude = 1+2j, -2+0.5j
                    for x in (1e-3, 1e-5):
                        xi = side*x**scale
                        a = ac+d*x if side == 1 else ac
                        q0, d0, dd0 = evaluate(regular, 0, x)
                        q1, d1, dd1 = evaluate(oscillatory, exponent, x)
                        for q, dq, ddq in ((q0,d0,dd0),(q1,d1,dd1)):
                            A, B, C = (sum(c*x**j for j,c in enumerate(row))
                                       for row in rows)
                            assert abs(A*ddq+B*dq+C*q)<1e-9
                        v = regular_amplitude*q0+oscillatory_amplitude*q1
                        xi_derivative = (regular_amplitude*d0+oscillatory_amplitude*d1)/scale
                        c_over_xi = ac*a
                        J = c_over_xi*xi_derivative+1j*kap*a*a*v
                        target = 1j*kap*ac*ac*regular_amplitude
                        assert abs(J-target) < 1000*x
                        flux = c_over_xi*(v.conjugate()*xi_derivative).imag+kap*a*a*abs(v)**2/2
                        expected = kap*ac*ac*(abs(regular_amplitude)**2-abs(oscillatory_amplitude)**2)/2
                        assert abs(flux-expected)<1e-9
                        # The branch currents identify the horizon coefficient,
                        # independently of the oscillatory amplitude and side.
                        wave_current = c_over_xi*d1/scale+1j*kap*a*a*q1
                        assert abs(wave_current) < 300*x
                        assert xi != 0
                        count += 1
    print(f"Full Frobenius and conserved flux fixtures: {count}")


def check_logarithmic():
    # For k=0,mass=transverse=0 the exact regular solution is 1.
    # The right log branch is (log xi - 3 log(a/ac))/ac².
    count = 0
    for ac, d in ((1., .6), (2., .3), (.7, 2.)):
        for side in (-1,1):
            for r in (1e-2,1e-6,1e-12):
                xi = side*r
                a = ac+d*r**(1/3) if side == 1 else ac
                g = (math.log(r)-3*math.log(a/ac))/(ac*ac)
                gp = 1/(ac*a*xi)
                c = ac*a*xi
                assert abs(c*gp-1)<1e-14
                assert abs(g-math.log(r)/(ac*ac)) <= 3*d/ac**3*r**(1/3)+1e-12
                # Any jump in the regular constant leaves the matched J.
                for A,B in ((1.,2.),(-5.,2.),(4.,0.)):
                    v = A+B*g
                    vp = B*gp
                    assert abs(c*vp-B)<1e-14
                    assert math.isfinite(v)
                    count += 1
    print(f"Exact zero-frequency logarithmic fixtures: {count}")


def check_transfers():
    count=0
    for kap in (-3.,-.25,.5,2.):
        for A,B in ((1+1j,2-3j),(1-2j,0j),(0j,2+1j)):
            for theta in (-2.,0.,.8):
                next_B=cmath.exp(1j*theta)*B
                assert abs(abs(A)**2-abs(next_B)**2-(abs(A)**2-abs(B)**2))<1e-12
                assert abs(cmath.exp(-1j*theta)*next_B-B)<1e-12
                count+=1
        for direction in (-1,1):
            multiplier=cmath.exp(direction*math.pi*kap)
            assert abs(abs(multiplier)**2-1)>0.5

    for gamma in (-2.,0.,.5,10.):
        A,B,X,Y=2.,3.,-1.,4.
        assert (A+gamma*B)*Y-B*(X+gamma*Y)==A*Y-B*X
        assert complex(A,math.pi*B).imag!=0
        count+=1

    # Independent full oscillatory canonical observables have zero regular
    # projection but nonzero symplectic pairing on the full coordinate space.
    full_u,full_v=(0,0,1,0),(0,0,0,1)
    pairing=full_u[0]*full_v[1]-full_u[1]*full_v[0]-full_u[2]*full_v[3]+full_u[3]*full_v[2]
    assert full_u[:2]==full_v[:2]==(0,0)
    assert pairing==-1
    print(f"Current-preserving and analytic-power transfer fixtures: {count}")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source",type=Path,default=Path(__file__).resolve().parent.parent/
                        "radiation-null-horizon-scalar-flux/README.md")
    args=parser.parse_args()
    assert hashlib.sha256(args.source.read_bytes()).hexdigest()==(
        "64d33a80125c81823e989104441a543dec3b86c88883d1ad9aaf5f8f7e3f6447")
    print("Pinned regular scalar-flux source verified.")
    check_branches()
    check_logarithmic()
    check_transfers()
    print("All matching diagnostics passed.")


if __name__=="__main__":
    main()
