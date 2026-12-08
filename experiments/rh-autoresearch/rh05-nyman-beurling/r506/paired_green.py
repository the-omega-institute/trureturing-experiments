"""Complete-kernel algebra and original-chart Green increment checks.

Python >=3.12, sympy and python-flint. Supporting written mathematics;
the original actual-graph integral representation remains a supplier.
"""
import hashlib
import json
import sys
from fractions import Fraction as F
from pathlib import Path

import sympy as S
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ROOT = Path(__file__).resolve().parent.parent
COUNT = 0


def check(p):
    global COUNT
    assert p
    COUNT += 1


def ball(x):
    return arb(x.numerator) / x.denominator


def symbolic_checks():
    y, t, b, d = S.symbols('y t b d', positive=True)
    v, u = 1/y, 1/t
    cv, cu, qv, qu = b+v, b+u, d+2*v, d+2*u
    D = 1/cu - 1/cv
    wv = 1/(qv*cv**2)
    M = 1/(qu*cu**2) + 2*D/qu**2
    H = 4/(qu**2*cu**2)+2/(qu*cu**3)+8*D/qu**3
    original = (4*u**4*M-2*u**3*D/qu-u**5*H)/(wv*v**3)
    alpha, beta = 1/b, 2/d
    stable = 2*(y+alpha)*(y+beta)/(alpha-beta) * (
        (y+beta)/(t+beta)**3-(y+alpha)/(t+alpha)**3)
    check(S.factor(original-stable) == 0)
    # Integral over the shift parameter avoids small divided differences.
    s = S.symbols('s', positive=True)
    f = (y+s)/(t+s)**3
    kernel = (3*y+2*s-t)/(t+s)**4
    check(S.factor(-S.diff(f, s)-kernel) == 0)
    check(S.factor(S.diff(kernel, t)-3*(t-4*y-3*s)/(t+s)**5) == 0)
    a = -2*(1/(y+alpha)+1/(y+beta))
    check(S.factor(original.subs(t, y)+a) == 0)
    diag = -6*(alpha**2+alpha*beta+beta**2 +
               3*(alpha+beta)*y+3*y*y)/((y+alpha)**2*(y+beta)**2)
    check(S.factor(S.diff(original, t).subs(t, y)-diag) == 0)
    # Full infinity-tail majorants, integrated exactly; no cutoff is omitted.
    primitive = -1/(3*(t+s)**3)-(y+s)/(t+s)**4
    majorant = ((t+s)+4*(y+s))/(t+s)**5
    check(S.factor(S.diff(primitive, t)-majorant) == 0)
    check(S.limit(primitive, t, S.oo) == 0)
    check(S.factor(-primitive.subs(t, y)-4/(3*(y+s)**3)) == 0)
    check(S.factor(S.integrate((t+s)**(-5), (t, y, S.oo))-1/(4*(s+y)**4)) == 0)
    # Actual residual is Q^3 F, not the unscaled physical residual.
    Q, r, e, ep = S.symbols('Q r e ep', positive=True)
    ell = 1/(y+alpha)+1/(y+beta)
    B = ell/Q**2+3*r/Q
    derivative = 3*r*Q**2*e+Q*ep
    check(S.factor(derivative-B*Q**3*e-Q*(ep-ell*e)) == 0)
    # The original integrating factor cancels the entire moving prefactor L.
    y1, y2 = S.symbols('y1 y2', positive=True)
    inner1 = (t-4*y1-3*s)/(t+s)**5
    inner2 = (t-4*y2-3*s)/(t+s)**5
    check(S.factor(inner1-inner2-4*(y2-y1)/(t+s)**5) == 0)
    check(S.factor(S.diff((t-4*y-3*s)/(t+s)**5, y)+4/(t+s)**5) == 0)
    # Independent complete-tail operator example P=1, Phi=0.
    # This tests the finite signed identity, not a finite source truncation.
    primitive_k = -1/(3*(t+s)**3)+(y1+s)/(t+s)**4
    check(S.factor(S.diff(primitive_k, t)-inner1) == 0)
    finite_pair = 6*(primitive_k.subs(t, y2)-primitive_k.subs(t, y1))
    complete_tail = 6*(y2-y1)/(y2+s)**4
    check(S.factor(finite_pair+complete_tail-
                   4*((y2+s)**(-3)-(y1+s)**(-3))) == 0)
    # For the smooth truncation retain the whole n>=3 power series.
    z, rr, tau, taup = S.symbols('z rr tau taup')
    zp = -z/(y+alpha)
    smooth_derivative = ((z-rr)*tau+(y+beta)*zp*(tau+(z-rr)*taup))/b
    check(S.factor(smooth_derivative - (
        (z-rr)*tau/b+(y+beta)*zp*tau/b+
        (y+beta)*(z-rr)*taup*zp/b)) == 0)
    smooth_value = (y+beta)*(z-rr)*tau/b
    covariant_smooth = -(y+beta)/(b*(y+alpha)) * (
        (2*z-rr)*tau+z*(z-rr)*taup)
    check(S.factor(smooth_derivative-ell*smooth_value-covariant_smooth) == 0)


def rational_checks():
    k = F(1001, 1000)
    osc = (24*k*k+16*k)/32
    check(osc < F(13, 10))
    check(osc+F(1, 1000) < F(3, 2))
    covariant_osc = 24*k*k/32
    check(covariant_osc+F(1, 1000) < F(4, 5))
    # Worst original Y=64; both summands decrease with Y.
    check(F(3, 2)*F(64, 63)**2+F(8, 63) < 2)
    check(F(4, 5)*F(64, 63)**2 < 1)
    for b in (1000, 1001, 1400, 10000):
        rho = F(1, 4*b*(2*b-1))
        check(0 < rho < F(1, 2))
        for sigma in (-1, 1):
            d = 2*b+sigma
            alpha, beta = F(1, b), F(2, d)
            for y in (F(4), F(63), F(64), F(1000), F(10**40)):
                A, BB = y+alpha, y+beta
                check(A <= k*y and BB <= k*y)
                z = F(sigma, d*(b*y+1))
                check(abs(z) <= rho)
                check(abs(z-F(b, d)) < 1)
                # tau<=|z|^3/[5(1-rho)], tau'<=|z|^2/(1-rho).
                smooth_coefficient = F(1, 5)+k*(1+rho/5)
                check(smooth_coefficient < 2)
                check(k*((1+rho)/5+1) < 2)
                smooth_bound = F(2, b**4*d**3)/(1-rho)/y**3
                check(smooth_bound < F(1, 1000)/y**2)
                for shift in (alpha, (alpha+beta)/2, beta):
                    for ratio in (F(1), F(3, 2), F(4), F(20)):
                        t = ratio*y
                        check(abs(t-4*y-3*shift) <= (t+shift)+4*(y+shift))
                        check(F(1, (y+shift)**3) <= 1/y**3)
                        check(F(1, (y+shift)**4) <= 1/y**4)
    # Original-weight cancellation on genuine determinant-one rational charts.
    # A bounded rational test error is used only to test this operator identity.
    for q in (2, 3, 19, 101):
        r = q-1
        for denominator in (10, 100, 10**5, 10**20, 10**60):
            u1, u2 = F(1, 3), F(1, 3)+F(1, denominator)
            y1 = 100+(1+u1)/(q+r*u1)
            y2 = 100+(1+u2)/(q+r*u2)
            Q1, Q2 = q+r*u1, q+r*u2
            check(y2-y1 == (u2-u1)/(Q1*Q2))
            aa, bb = F(1, 1000), F(2, 2001)
            L1, L2 = (y1+aa)*(y1+bb), (y2+aa)*(y2+bb)
            mu = L1*Q1**3/(L2*Q2**3)
            check(0 < mu < 1)
            e1, e2 = F(1, 100)/y1**2, F(1, 100)/y2**2
            paired = mu*Q2**3*e2-Q1**3*e1
            check(paired == Q1**3*(L1*e2/L2-e1))
            # M0>=mu*delta supplies a conservative independent finite check.
            check(abs(paired)/(mu*(u2-u1)) < 2*Q2/F(100)**2)


def directed_original_chart():
    ctx.prec = 280
    raw = (ROOT/'r504'/'farey_strip.json').read_bytes()
    old = json.loads(raw)
    inp = json.loads((ROOT/'r502'/'input.json').read_text())
    lo, hi = (F(int(a), int(b)) for a, b in old['corridor'])
    q, r = (int(inp[x]) for x in ('chart_q', 'chart_r'))
    p, pp = (int(inp[x]) for x in ('chart_P', 'chart_Pprev'))
    check(pp*q-p*r == 1 and 0 <= r < q)
    check(0 < lo < hi < 1)
    Qmax = q+r*hi
    check(Qmax < 2*q)
    log10 = arb(10).log()
    # Reuse the validated parent readout, not a re-evaluated cotangent sum.
    logY = arb(old['log10_Astar'])*log10-(arb(3)*q/4).log()
    Y = logY.exp()
    check(logY > 5000)
    Astar = arb(3)*Y*q/4
    pair_cap = ball(Qmax)/(Y*Y)
    conservative = 3/Y**3
    check(pair_cap/Astar < conservative)
    # Original complete E is kept, alongside its 4/Y^2 uniform majorant.
    Eold = arb(old['actual_complete_green_error'])
    check(0 < Eold < 4/Y**2)
    detailed = ball(Qmax)*(arb(3)/(2*(Y-1)**2)+8/((Y-1)*Y**2))
    check(detailed < 2*pair_cap)
    covariant_detailed = 4*ball(Qmax)/(5*(Y-1)**2)
    check(covariant_detailed < pair_cap)
    return {
        'r504_sha256': hashlib.sha256(raw).hexdigest(),
        'same_chart_determinant': 1,
        'same_corridor_width': str(ball(hi-lo)),
        'log10_Y': str(logY/log10),
        'log10_normalized_physical_pair_cap': str(pair_cap.log()/log10),
        'log10_pair_cap_over_Astar': str((pair_cap/Astar).log()/log10),
        'log10_uniform_ratio_cap_3_over_Ycubed': str(conservative.log()/log10),
        'previous_complete_pointwise_error': str(Eold),
        'previous_independent_chart_allowance': old['log10_E_green_allowance'],
    }


def main():
    symbolic_checks()
    rational_checks()
    actual = directed_original_chart()
    result = {
        'scope': 'supporting exact/directed checks; not Lean acceptance',
        'hypothesis': 'complete physical paired Green error has bounded normalized slope',
        'conditions': 'original complete kernel and smooth reconstruction; b>=1000, d=2b+-1, y>=4',
        'physical_derivative_cap': '3/(2*y^2)',
        'physical_covariant_derivative_cap': 'abs(eprime-ell*e)<4/(5*y^2)',
        'chart_error': '(q+r*u)^3*e(y(u))',
        'original_B': '(1/(y+1/b)+1/(y+2/d))/(q+r*u)^2+3*r/(q+r*u)',
        'normalized_weighted_cap': 'Qmax/Y^2 on y in[Y-1,Y+1], Y>=64',
        'all_infinity_tails_preserved': True,
        'same_height_and_chart': True,
        'other_real_box_endpoint_covariance_budgets_deleted': False,
        'uniqueness_claimed': False,
        'kernel_verification_claimed': False,
        'supporting_assertions': COUNT,
        'actual_original_chart': actual,
    }
    out = Path(__file__).with_suffix('.json')
    out.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
