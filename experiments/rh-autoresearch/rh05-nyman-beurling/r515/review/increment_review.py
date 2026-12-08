"""Complete shared-grid Bernoulli increment diagnostics.

Requires Python >=3.12 and python-flint. Written-mathematics diagnostics;
this program is neither a Lean proof nor an actual-root certificate.
"""
import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 192
checks = {}


def check(group, statement):
    assert statement, group
    checks[group] = checks.get(group, 0) + 1


def ball(x):
    x = F(x)
    return arb(x.numerator) / x.denominator


def b2(x):
    x = F(x) % 1
    return x*x-x+F(1, 6)


def b3(x):
    x = F(x) % 1
    return x*x*x-F(3, 2)*x*x+x/2


def harmonic(k, power=1):
    return sum((F(1, n**power) for n in range(1, k+1)), F(0))


def source(x, a):
    x = F(x) % 1
    s = x.denominator
    phi = sum((ball(b2(n*x))*arb(2).zeta(arb(n)/s)
               for n in range(1, s+1)), arb(0))/s**2
    primitive = sum((ball(b3(n*x))*arb(3).zeta(arb(n)/s)
                    for n in range(1, s+1)), arb(0))/(3*s**3)
    return phi-ball(a)*primitive


def finite_source(x, a, k):
    return sum((b2(n*x)/n**2-a*b3(n*x)/(3*n**3)
                for n in range(1, k+1)), F(0))


def rational_tail_bound(x, a, k):
    x = F(x) % 1
    p, q, digit_sum = x.numerator, x.denominator, 0
    numerator, denominator = p, q
    while denominator:
        digit, remainder = divmod(numerator, denominator)
        digit_sum += digit
        numerator, denominator = denominator, remainder
    mean = F(1, 6*q*q)
    c2, c3 = 2*digit_sum+F(1, 6), digit_sum
    return mean/k+2*c2/(k+1)**2+2*abs(a)*c3/(3*(k+1)**3)


def shared_grid(x, a, k, h, m, r):
    out = arb(0)
    weights = []
    for n in range(1, k+1):
        weight = sum((h*(j*h).exp()**3*(-n*(j*h).exp()).exp()/2
                      for j in range(-m, r+1)), arb(0))
        out += weight*ball(n*b2(n*x)-a*b3(n*x)/3)
        weights.append(weight)
    return out, weights


def four_debits(x1, x2, a1, a2, k, h, m, r):
    d, da, aa = abs(x2-x1), abs(a2-a1), abs(a2)
    db, dab, aab = ball(d), ball(da), ball(aa)
    zden = (2*arb.pi()**2/(3*h)).exp()-1
    strip = 16*(db*ball(harmonic(k))+aab*db*ball(harmonic(k, 2))/6
                +dab*ball(harmonic(k, 3))/24)/zden
    left = (-3*m*h).exp()/6*(db*k*(k+1)*(2*k+1)/6
                            +aab*db*k*(k+1)/12+dab*k/24)
    t = (r*h).exp()
    z = (-t).exp()
    right = z*(t*t+2*t+2)/2*(db*(1+z)/(1-z)**3
                            +aab*db/(6*(1-z)**2)+dab/(24*(1-z)))
    if d == 0:
        phi_tail = arb(0)
    elif 4*k*d <= 1:
        phi_tail = db*(1+(1/(4*k*db)).log())
    else:
        phi_tail = arb(1)/(4*k)
    tail = phi_tail+aab*db/(6*k)+dab/(48*k*k)
    return strip, left, right, tail


def run():
    for q in range(2, 32):
        for p in range(q):
            if math.gcd(p, q) != 1:
                continue
            x = F(p, q)
            check('rational_mean', sum((b2(n*x) for n in range(1, q+1)), F(0)) == F(1, 6*q))
            check('rational_mean', sum((b3(n*x) for n in range(1, q+1)), F(0)) == 0)
            for n in range(1, 16):
                y = x+F(1, 7*q)
                dx = y-x
                check('periodic_lipschitz', abs(b2(n*y)-b2(n*x)) <= min(n*dx, F(1, 4)))
                check('periodic_lipschitz', abs(b3(n*y)-b3(n*x)) <= n*dx/2)
                u = (n*x) % 1
                check('primitive_identity', 3*u*u-3*u+F(1, 2) == 3*b2(n*x))
                a1, a2 = F(-1, 3), F(-1, 3)+dx/5
                delta = n*(b2(n*y)-b2(n*x))-(a2*b3(n*y)-a1*b3(n*x))/3
                check('joint_coefficient', abs(delta) <= dx*n*n+abs(a2)*dx*n/6+abs(a2-a1)/24)
    for k in range(1, 30):
        check('strip_moments', sum((F(n*n, n**3) for n in range(1, k+1)), F(0)) == harmonic(k))
        check('strip_moments', sum((F(n, n**3) for n in range(1, k+1)), F(0)) == harmonic(k, 2))
        check('left_moments', sum(range(1, k+1)) == k*(k+1)//2)
        check('left_moments', sum(n*n for n in range(1, k+1)) == k*(k+1)*(2*k+1)//6)
        q = arb(k)/20
        check('left_geometric', q/((3*q).exp()-1) < arb(1)/3)
    cases = []
    for k, h, m, r in [(4, arb('0.5'), 8, 5), (12, arb('0.25'), 16, 10)]:
        for x1, x2 in [(F(-1, 16), F(0)), (F(-1, 64), F(0)),
                       (F(2, 7), F(3, 10)), (F(1, 3), F(7, 20)),
                       (F(5, 13), F(5, 13)+F(1, 200))]:
            for a1, a2 in [(F(0), F(0)), (F(-1, 3), F(-1, 3)+(x2-x1)/5)]:
                ds = four_debits(x1, x2, a1, a2, k, h, m, r)
                j1, j2 = source(x1, a1), source(x2, a2)
                f1, f2 = finite_source(x1, a1, k), finite_source(x2, a2, k)
                endpoint1 = rational_tail_bound(x1, a1, k)
                endpoint2 = rational_tail_bound(x2, a2, k)
                check('rational_endpoint_tail', abs(j1-ball(f1)) < ball(endpoint1))
                check('rational_endpoint_tail', abs(j2-ball(f2)) < ball(endpoint2))
                check('minimum_tail', abs((j2-j1)-ball(f2-f1))
                      < ds[3].min(ball(endpoint1+endpoint2)))
                q1, w = shared_grid(x1, a1, k, h, m, r)
                q2, _ = shared_grid(x2, a2, k, h, m, r)
                check('complete_source_tail', abs((j2-j1)-ball(f2-f1)) < ds[3])
                check('shared_quadrature', abs(ball(f2-f1)-(q2-q1)) < sum(ds[:3], arb(0)))
                check('complete_joint', abs((j2-j1)-(q2-q1)) < sum(ds, arb(0)))
                g1, g2 = F(13, 7), F(13, 7)+F(1, 17)
                e1, e2 = j1-q1, j2-q2
                bound = ball(g2)*sum(ds, arb(0))+ball(abs(g2-g1))*abs(e1)
                check('weighted_covariance', abs(ball(g2)*e2-ball(g1)*e1) < bound)
                cases.append({'K':k, 'x1':str(x1), 'x2':str(x2),
                              'source_tail':ds[3].str(12),
                              'complete_debit':sum(ds, arb(0)).str(12)})
    for k in range(3, 32):
        actual = arb(2).zeta()/6-ball(finite_source(F(0), F(0), k))
        dropped_mean = arb(1)/(3*(k+1)**2)
        check('mean_omission_negative_control', actual > dropped_mean)
    cusp = []
    k, h, m, r = 4, arb('0.5'), 8, 5
    q0, w = shared_grid(F(0), F(0), k, h, m, r)
    lip = sum(((i+1)**2*wi for i, wi in enumerate(w)), arb(0))
    for den in [16, 32, 64, 128, 256, 512, 1024]:
        d = F(1, den)
        true = source(F(0), F(0))-source(-d, F(0))
        finite, _ = shared_grid(-d, F(0), k, h, m, r)
        check('cusp_lower', true/ball(d) > ball(harmonic(den)-1))
        check('cusp_upper', true/ball(d) < ball(harmonic(den)-F(3, 4)))
        ratio = (true-(q0-finite))/ball(d)
        check('finite_tail_obstruction', ratio > ball(harmonic(den)-1)-lip)
        cusp.append({'denominator':den, 'actual_secant':(true/ball(d)).str(18),
                     'finite_approximant_secant':((q0-finite)/ball(d)).str(18),
                     'residual_secant':ratio.str(18)})
    result = {'status':'written_diagnostics_only', 'checks':checks,
              'total':sum(checks.values()), 'cases':cases, 'cusp':cusp,
              'finite_approximant_Lipschitz_bound':lip.str(18),
              'root_condition':'unacquired; arbitrary rational cusps are not certified actual roots',
              'rational_mean':'sum_period B2=1/(6S), so mean=1/(6S^2); never subtracted',
              'chart_covariance':'G2*D_pair+abs(G2-G1)*E1; actual Green budget remains separate'}
    target = Path(__file__).with_name('increment_review.json')
    target.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'checks':checks, 'total':result['total'], 'output':str(target)}))


if __name__ == '__main__':
    run()
