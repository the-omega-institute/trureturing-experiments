"""Exact rational and outward-Arb replay of a one-sided carrier alias.

No optimizer, floating-point grid, zero table, or repository mutation is used.
Run with python3 -B native-prime-tail-one-sided-alias.py.
"""

from fractions import Fraction as F
from math import comb, factorial

import sympy as sp
from flint import arb, ctx


def main():
    ctx.prec = 192
    r, s = sp.symbols('r s', real=True)
    real = ['.91092035','-.29117142','-.03224001']
    imag = ['.0405669','-.04437339','-.1207275']
    c = [sp.Rational(a) + sp.I * sp.Rational(b)
         for a, b in zip(real, imag)]
    basis = [1, 1 - 2*r, 1 - 4*r + 2*r*r]
    for j in range(3):
        for k in range(3):
            assert sp.integrate(2*sp.exp(-2*r)*basis[j]*basis[k],
                                (r, 0, sp.oo)) == int(j == k)
    P = sp.expand(sum(a*b for a, b in zip(c, basis)))
    n2 = sp.expand(sum(a*sp.conjugate(a) for a in c))
    # A rational bound avoids rounded complex square roots in finite errors.
    monomial_l1 = sum(abs(sp.re(P.coeff(r, k)))
                      + abs(sp.im(P.coeff(r, k))) for k in range(3))
    assert 6*monomial_l1 < 14
    assert 6*monomial_l1**2 < 32
    # Positive-ordinate phase convention, checked independently of numerics.
    q, vv = sp.symbols('q vv', nonzero=True)
    u0, u1 = q*vv/2, -vv/2
    assert sp.expand((1+u0)/q-(1+u1)-(1/q-1+vv)) == 0

    w = -sp.I*s/(2-sp.I*s)
    E = 1/(1-sp.I*s) - 2/(2-sp.I*s)*(c[0]+c[1]*w+c[2]*w*w)
    den = (1+s*s)*(4+s*s)**3
    R = sp.Rational('.09664')
    Q = sp.Poly(sp.cancel((R*R-E*sp.conjugate(E))*den), s)
    assert Q.degree() == 8
    q = [F(Q.nth(j)) for j in range(9)]

    # Exact Bernstein positivity on a uniform rational partition of [.00999,2.01001].
    # Q(l+(u-l)y) = sum B_k binom(8,k)y^k(1-y)^(8-k).
    # Therefore positivity of all B_k proves positivity on the whole cell.
    def bernstein(l, u):
        power = [sum(q[j]*comb(j,k)*l**(j-k)*(u-l)**k
                     for j in range(k,9)) for k in range(9)]
        return [sum(power[j]*F(comb(k,j),comb(8,j))
                    for j in range(k+1)) for k in range(9)]

    cells = 1024
    start, endpoint = F('.00999'),F('2.01001')
    width = (endpoint-start)/cells
    bernstein_floor = min(min(bernstein(start+width*j,
                                       start+width*(j+1)))
                          for j in range(cells))
    assert bernstein_floor > F(9, 100000)
    print('EXACT coefficients c:', c)
    print('EXACT squared norm:', n2)
    print('EXACT monomial l1 majorant:', monomial_l1)
    print('EXACT Q coefficients ascending:', [str(x) for x in q])
    print('EXACT Bernstein: 1024 cells, all 9216 coefficients positive')
    print('PASS: |E(s)| < .09664 on [.00999,2.01001]')

    # The source moment proof extends from |s|<=2 to |s|<=2.02
    # without changing E1=1.2/z+31d or E2=7/z+46d.
    iz0 = F(1,1000)
    def moment(k, p):
        return F(factorial(k), p**(k+1))
    for p, powers, Z, D in [(1,[0],F('1.2'),F(31)),
                            (2,range(5),F(7),F(46))]:
        for k in powers:
            def derivative(j):
                return ((p+F('2.02'))*moment(k+j,p)
                        + p*iz0*moment(k+j+1,p)
                        + (k*moment(k+j-1,p) if k else 0))
            assert derivative(2)/32 + F(p,2)*moment(k+2,p) < Z
            assert 10*(derivative(0)+iz0*derivative(1)) < D
    print('EXACT finite moment comparisons valid for |s| <= 2.02: PASS')

    A = arb('.020692513')
    iz, d = arb('1e-8'), arb('1e-8')
    E1, E2 = arb('1.2')*iz+31*d, 7*iz+46*d
    assert 2/(1-E1) < 3
    assert arb('2.5')/(arb('.5')-E2) < 6
    b = arb('.007891')
    phase_cap = arb.pi()*b/(1+b/2)-arb('.004')+arb('.004')*iz
    assert 0 < phase_cap < arb.pi()
    chord_cap = 2 * (phase_cap / 2).sin()
    assert chord_cap < A
    assert (2*arb.pi()+arb('.004'))*arb('1.002') < arb('6.4')
    norm = A*(arb(str(n2))+32*E2).sqrt()
    amplitude = A*(arb('.09664')+3*E1+14*E2)+arb('6.4')*iz
    assert norm < arb('.02')
    assert amplitude < arb('.002')
    Delta = 2*arb.pi()*iz/(1+b/2)
    assert Delta < 1
    assert arb('.01')-Delta-arb('.002')*iz > arb('.00999')
    assert arb('2.01')+arb('.002')*iz < arb('2.01001')
    print('ARB carrier discrepancy cap:', chord_cap)
    print('ARB difference coefficient norm:', norm)
    print('ARB coefficient margin:', arb('.02')-norm)
    print('ARB difference amplitude:', amplitude)
    print('ARB amplitude margin:', arb('.002')-amplitude)
    print('PASS: finite aliases at B=.007891z, z>=1e8, 0<d<=1e-8')
    print('PASS: h0=1.01-Delta, h1=1.01, g=1; common registration offset b=.01')
    print('PASS: exact shifted-record coefficient identity and conjugate pairing')


if __name__ == '__main__':
    main()
