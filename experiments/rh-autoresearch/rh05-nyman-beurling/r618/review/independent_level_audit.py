"""Independent exact controls for the external-parent local level estimates.

No owner checker is imported. Bernstein polynomial source families test the
complete integral operator and forced two-root algebra. These finite controls
do not establish the BBLS theorem, actual roots, or Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx
import sympy as sp

assert sys.version_info >= (3, 12)
HERE = Path(__file__).resolve().parent
COUNT = Counter()


def ck(p, name):
    assert p, name
    COUNT[name] += 1


def ab(x):
    x = F(x)
    return arb(x.numerator)/x.denominator


def integral(poly, x, moment=0):
    return sum((c*x**(j+moment+1)/(j+moment+1)
                for j, c in enumerate(poly)), F(0))


def value(poly, x):
    return sum((c*x**j for j, c in enumerate(poly)), F(0))


def remainder(poly, d, Q):
    return Q**3*(d**3*value(poly, d)-6*integral(poly, d, 2)
                 +2*d*integral(poly, d, 1))


def independent_algebra():
    x, y, Q = sp.symbols('x y Q', positive=True)
    a, b, u, v = sp.symbols('a b u v')
    gap = x-y
    mu = x*y*(a-b)/(Q*gap)
    m = -mu+x*y/2+(y*u-x*v)/gap
    lt = (x*a-y*b)/gap-Q*(x+y)/2-Q*(u-v)/gap
    ck(sp.cancel(m+x*(lt-a)/Q+x*x/2+u) == 0,
       'larger_distance_root_identity')
    ck(sp.cancel(m+y*(lt-b)/Q+y*y/2+v) == 0,
       'smaller_distance_root_identity')
    c, d, t = sp.symbols('c d t', positive=True)
    ck(sp.integrate(t*(3*t-d), (t, 0, d)) == d**3/2,
       'source_constant_annihilation')
    # The two signed pieces meet at t=d/3.
    antideriv = t**3-d*t*t/2
    ck(sp.expand(antideriv.subs(t, d)-2*antideriv.subs(t, d/3)) == 29*d**3/54,
       'complete_absolute_kernel_mass')
    ck(F(56, 27)*F(1, 48) == F(7, 162), 'cubic_centered_coefficient')
    ck(F(1, 34)+F(1, 8)+F(125, 867) < F(1, 3), 'uniform_level_budget')
    ck(F(1, 16)+F(3875, 144*17**2)+F(15, 4*17*5) < F(1, 4),
       'uniform_entropy_budget')
    ck(F(1, 16)+F(5, 2*17*5)+F(25, 2*17**2) < F(1, 6),
       'uniform_envelope_exponent')


def arbitrary_operator():
    # Quadratic Bernstein sources are bounded by their three coefficients.
    # This verifies the inequalities for nearly coincident pairs as well.
    M = F(5, 24)
    for Q, d1 in ((1, F(1, 10)), (5, F(1, 500)), (17, F(1, 10000))):
        for ratio in (F(2), F(5, 2), F(11, 10), F(1000000001, 1000000000)):
            d2 = d1/ratio
            gap = d1-d2
            for c0, c1, c2 in product((-M, F(0), M), repeat=3):
                p = (c0, 2*(c1-c0)/d1, (c0-2*c1+c2)/d1**2)
                r1, r2 = remainder(p, d1, Q), remainder(p, d2, Q)
                gd = abs(value(p, d1)-value(p, d2))
                bs = F(8, 3)*M*Q**3*gap*(d1*d1+d1*d2+d2*d2)+Q**3*d2**3*gd
                bl = 4*M*Q**3*gap*(d1+d2)+Q**3*d2*d2*gd
                ck(abs(r1-r2) <= bs, 'correlated_polynomial_secant')
                ck(abs(r1/d1-r2/d2) <= bl, 'correlated_polynomial_level')
                for d, r in ((d1, r1), (d2, r2)):
                    ck(abs(r) <= F(56, 27)*M*Q**3*d**3,
                       'centered_polynomial_cubic')
                pp = (p[0]+13, p[1], p[2])
                ck(remainder(pp, d1, Q) == r1 and remainder(pp, d2, Q) == r2,
                   'arbitrary_constant_source_invariance')


def chart_and_forced_roots():
    ctx.prec = 256
    M = F(5, 24)
    cases = 0
    for q in range(1, 19):
        for q0 in range(1, q+1):
            for k in (4, 5, 10, 100, 10000):
                s = 4*k+1
                a = F(k, s)-F(1, 16*s*s)
                b = F(k, s)+F(1, 8*s)
                da, db, de = q+q0*a, q+q0*b, q+F(q0, 4)
                Q = 4*q+q0
                x = (F(1, 4)-a)/(de*da)
                y = (F(1, 4)-b)/(de*db)
                ck(x-y == (b-a)/(da*db), 'exact_original_chart_distances')
                ck(2 < x/y < F(5, 2), 'comparable_distances_in_chart')
                ck(Q*Q*x < F(5, s), 'actual_parent_denominator_scale')
                # A fixed nonconstant bounded source with two derivative-extreme
                # smooth errors; all values and integrals are rational.
                p = (M, -4*M/x, 4*M/x**2)
                rx, ry = remainder(p, x, Q), remainder(p, y, Q)
                eps = F(1, 16*Q)
                for sign in (-1, 1):
                    ux = sign*eps*(x-x*x/x)
                    uy = sign*eps*(y-y*y/x)
                    ex, ey = ux-rx, uy-ry
                    gap = x-y
                    lnr = ab(x/y).log()
                    mu = ab(x*y/(Q*gap))*lnr
                    m = -mu+ab(x*y/2+(y*ex-x*ey)/gap)
                    lt = (ab(x)*ab(x).log()-ab(y)*ab(y).log())/ab(gap)
                    lt -= ab(Q*(x+y)/2+Q*(ex-ey)/gap)
                    tau = lt.exp()
                    ck(ab(x) < tau, 'forced_roots_entropy_distance_upper')
                    ck(tau/arb(1).exp() < ab(x), 'forced_roots_entropy_distance_lower')
                    ck(-ab(F(-5, 6)).exp()*tau/Q < m < -tau/(3*arb(1).exp()*Q),
                       'forced_roots_strict_negative_level_band')
                    for dd, ee in ((x, ex), (y, ey)):
                        vv = m+ab(dd/Q)*(lt-ab(dd).log())+ab(dd*dd/2+ee)
                        ck(vv.contains(0), 'both_forced_root_equations')
                    cases += 1
    return cases


if __name__ == '__main__':
    independent_algebra()
    arbitrary_operator()
    cases = chart_and_forced_roots()
    out = {'scope': 'independent finite polynomial-source and rational-chart controls',
           'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
           'owner_program_imported': False, 'counts': dict(COUNT),
           'total_assertions': sum(COUNT.values()), 'forced_root_models': cases,
           'actual_original_roots_acquired': False, 'Lean_acceptance_claimed': False,
           'full_BBLS_theorem_numerically_verified': False,
           'quantitative_rational_mismatch_lower_bound_supplied': False}
    (HERE/'independent_level_audit.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({'total_assertions': out['total_assertions'],
                      'forced_root_models': cases, 'Lean_acceptance_claimed': False}))
