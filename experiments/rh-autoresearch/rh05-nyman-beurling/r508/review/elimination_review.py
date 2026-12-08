"""One-anchor constant rank and two-anchor elimination checks.

These support the stated algebra; they do not evaluate the actual large anchor,
prove Baker's theorem, or constitute Lean/kernel evidence.
"""
import json
import math
from fractions import Fraction as F
from pathlib import Path

import sympy as S
from flint import arb, ctx

COUNT = 0


def check(value):
    global COUNT
    assert value
    COUNT += 1


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def algebra():
    b, d, y = S.symbols('b d y', positive=True)
    U, V = b*y+1, d*y+2
    x, x0 = (U+V)/(2*S.sqrt(U*V)), (b+d)/(2*S.sqrt(b*d))
    difference = (d-2*b)*(b*U-d*V)/(4*b*d*U*V)
    check(S.factor(x*x-x0*x0-difference) == 0)
    alpha = -2*(U*V)**S.Rational(3, 2)*(x-x0)
    check(S.simplify(alpha-(U*V*((b+d)*S.sqrt(U*V/(b*d))-(U+V)))) == 0)
    check(S.simplify(S.limit(alpha/y**2, y, S.oo)-(d-2*b)*(d-b)/2) == 0)
    s = S.symbols('s', positive=True)
    check(S.simplify(S.diff((s+1)/(2*S.sqrt(s)), s)-(s-1)/(4*s**S.Rational(3, 2))) == 0)
    x0, x1, x2, z0, z1, z2, kappa = S.symbols('x0 x1 x2 z0 z1 z2 kappa')
    a1, a2 = x1-x0, x2-x0
    e1, e2 = a1*kappa+z1-z0, a2*kappa+z2-z0
    J = a2*e1-a1*e2
    matrix = S.Matrix([[x0, 1, z0], [x1, 1, z1], [x2, 1, z2]])
    check(S.expand(J-matrix.det()) == 0)
    check(S.diff(J, kappa) == 0)
    fitted = -(z1-z0)/a1
    check(S.simplify(e1.subs(kappa, fitted)) == 0)
    check(S.simplify(e2.subs(kappa, fitted)+J/a1) == 0)


def rational_charts():
    for b in (2, 3, 1000):
        for sigma in (-1, 1):
            d = 2*b+sigma
            for denominator in (1, 2, 5, 17):
                for numerator in (4*denominator, 4*denominator+1, 13*denominator+7, 111*denominator+2):
                    y = F(numerator, denominator)
                    A, B = y.numerator, y.denominator
                    p, q = b*A+B, d*A+2*B
                    check(math.gcd(p, q) == 1)
                    ss, s0 = F(p, q), F(b, d)
                    check(0 < ss < 1)
                    check(ss-s0 == F(sigma*B, d*q))
                    U, V = b*y+1, d*y+2
                    xsq, x0sq = (ss+2+1/ss)/4, (s0+2+1/s0)/4
                    check(xsq-x0sq == F(sigma)*(b*U-d*V)/(4*b*d*U*V))
                    check(sigma*(xsq-x0sq) < 0)
                    xx = (ball(ss)+1)/(2*ball(ss).sqrt())
                    xx0 = (ball(s0)+1)/(2*ball(s0).sqrt())
                    alpha = -2*(ball(U*V).sqrt()**3)*(xx-xx0)
                    check(sigma*alpha > 0)


def finite_log_rows():
    def row(p, q):
        ss = arb(p)/q
        c = arb(p*q).sqrt()
        w = arb(0)
        for a, n in ((p, q), (q, p)):
            for j in range(1, n):
                angle = arb.pi()*j/n
                w += arb((a*j) % n)/n*angle.cos()/angle.sin()
        return ((p+q)/(2*c), (q-p)*ss.log()/(2*c), -w/(2*c))

    rows = [(p, q) for p, q in ((1, 2), (2, 3), (3, 5), (5, 7), (1, 1))]
    for p, q in rows:
        direct, inverse = row(p, q), row(q, p)
        for aa, bb in zip(direct, inverse):
            check((aa-bb).contains(0))
    kappa = (2*arb.pi()).log()-arb.const_euler()
    r0, r1, r2 = (row(p, q) for p, q in ((1, 2), (2, 3), (3, 5)))
    xx0, yy0, zz0 = r0
    xx1, yy1, zz1 = r1
    xx2, yy2, zz2 = r2
    a1, a2 = xx1-xx0, xx2-xx0
    e1 = a1*kappa+yy1-yy0+arb.pi()*(zz1-zz0)
    e2 = a2*kappa+yy2-yy0+arb.pi()*(zz2-zz0)
    J = a2*(yy1-yy0)-a1*(yy2-yy0)+arb.pi()*(a2*(zz1-zz0)-a1*(zz2-zz0))
    check((a2*e1-a1*e2-J).contains(0))
    check(not J.contains(0))
    check(not e1.contains(0) and not e2.contains(0))


def main():
    ctx.prec = 256
    algebra()
    rational_charts()
    finite_log_rows()
    result = {
        'scope': 'supporting algebraic and directed checks, not Lean/kernel verification',
        'assertions': COUNT,
        'single_anchor_kappa_coefficient_nonzero': True,
        'single_anchor_pure_algebraic_log_form_supplied': False,
        'second_anchor_eliminates_kappa_in_combination_only': True,
        'inverse_parent_adds_independent_row': False,
        'single_actual_anchor_nonzero_established': False,
        'asymptotic_physical_kappa_coefficient': 'sigma*(d-b)*y^2/2',
        'rational_source_to_physical_parameter_map_is_unimodular': True,
    }
    target = Path(__file__).with_name('elimination_review.json')
    target.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result))


if __name__ == '__main__':
    main()
