"""Signed complete-source Fourier diagnostics, not physical-root evidence.

Requires Python >=3.12, sympy and python-flint. Run from any directory;
optional --output chooses the compact result file. The default is beside
this program. All finite-series comparisons retain explicit infinite tails.
"""
import argparse
import json
import sys
from fractions import Fraction as F
from pathlib import Path

import sympy as s
from flint import arb, ctx

assert sys.version_info >= (3, 12)
COUNTS = {}


def check(ok, key):
    assert ok, key
    COUNTS[key] = COUNTS.get(key, 0) + 1


def ball(x):
    x = F(x)
    return arb(x.numerator) / x.denominator


def zero(expr, key):
    check(s.cancel(expr) == 0, key)


def divisors(n):
    a = [0] * (n + 1)
    for k in range(1, n + 1):
        for j in range(k, n + 1, k):
            a[j] += 1
    return a


def b2(x):
    z = x - x.numerator // x.denominator
    return z*z-z+F(1, 6)


def symbolic():
    u, v, d = s.symbols('u v d', positive=True)
    hp, hm, ju, jv, fp, fm = s.symbols('hu hv ju jv fp fm')
    # delta = T-H at each root; no fitted Gamma or actual roots constructed.
    du, dv = u**3*fp+ju-hp, v**3*fm+jv-hm
    source_increment = (hm-hp-(v**3-u**3)*fm-(jv-ju))/u**3
    zero((dv-du)+u**3*(source_increment-(fm-fp)),
         'both_original_root_equations')
    zero((source_increment/d).subs(d, (v-u)/(u*v))
         -v/u**2*((hm-hp)/(v-u)-(u*u+u*v+v*v)*fm
                     -(jv-ju)/(v-u)), 'signed_secant_normalization')
    gu, gv, g0, lu, lv, alpha = s.symbols('gu gv g0 lu lv alpha')
    hu = gu-g0+u*(lu+alpha)+u*u/2
    hv = gv-g0+v*(lv+alpha)+v*v/2
    center = -u*v*(lu-lv)/(v-u)+u*v/2
    dg = (u*(gv-g0)-v*(gu-g0))/(v-u)
    dj = (v*ju-u*jv)/(v-u)
    weighted_atom = u*v*(u*u*fp-v*v*fm)/(v-u)
    zero((v*du.subs(hp, hu)-u*dv.subs(hm, hv))/(v-u)
         -(center+dg+dj+weighted_atom), 'same_anchor_weighted_identity')
    c, pp, pm = s.symbols('c pp pm')
    zero((u*u*fp-v*v*fm).subs({fp:pp-c, fm:pm-c})
         -(u*u*pp-v*v*pm+c*(v*v-u*u)), 'centering_sign')
    t = s.symbols('t', positive=True)
    f, i3, i4 = (s.Function(n) for n in ('f', 'i3', 'i4'))
    j = 2*t*i3(t)-6*i4(t)
    rules = {s.diff(i3(t), t):t*f(t), s.diff(i4(t), t):t*t*f(t)}
    zero(s.diff(j,t).subs(rules)-(2*i3(t)-4*t*t*f(t)),
         'complete_integral_derivative')


def exact_arithmetic():
    tau = divisors(600)
    for m in range(1, 601):
        coefficient = sum((F(1, n*n*(m//n)**2)
                           for n in range(1, m+1) if m % n == 0), F(0))
        check(coefficient == F(tau[m], m*m), 'hyperbolic_regrouping')
    # Actual count D(x), including discontinuities; positive-series Abel
    # summation gives the written infinite tail, not this finite test alone.
    total = 0
    for m in range(1, 601):
        total += tau[m]
        check(total == sum(m//n for n in range(1, m+1)), 'divisor_count')
        check(ball(total) <= m*(1+arb(m).log()), 'count_envelope')
    for b in (13, 14, 20, 50, 100, 1000):
        for zm, zp in ((F(0), F(1)), (F(1,7), F(5,7)),
                       (F(1,2), F(1,2)+F(1,10000))):
            u, v = 1/(b+zp), 1/(b+zm)
            check((v-u)/(u*v) == zp-zm, 'same_child_distance')
            beta = arb.pi()**2/48
            kval = 8*beta/3*ball(u*u+u*v+v*v)
            check(kval < 1, 'complete_tail_force_charge')
            check(ball(v/(u*u))*(2-kval) > b, 'root_conditioned_secant_threshold')


def full_series_diagnostics():
    nmax, mmax = 2048, 4096
    tau = divisors(mmax)
    pi = arb.pi()
    mass = pi**4/36
    accumulated = arb(0)
    for m in range(1, mmax+1):
        accumulated += ball(F(tau[m], m*m))
        if m in (1, 2, 8, 32, 128, 512, 2048, 4096):
            tail = mass-accumulated
            bound = 2*(arb(m).log()+2)/m
            check(tail > 0 and tail < bound, 'exact_complete_fourier_tail_mass')
            check(tail < bound-ball(F(sum(tau[1:m+1]), m*m)),
                  'abel_boundary_tail_refinement')
    tail = mass-accumulated
    for x in (F(0), F(1,7), F(1,2), F(-2,11), F(5,6)):
        # Classical B2 Fourier series, including its rational cusp endpoints.
        bk = sum(((2*pi*k*ball(x)).cos()/k**2
                  for k in range(1, 1025)), arb(0))/pi**2
        check(abs(ball(b2(x))-bk) < 1/(pi**2*1024),
              'bernoulli_fourier_with_complete_tail')
        for d in (F(1,9), F(1,65), F(1,1000)):
            xp = x+d
            native = sum(((b2(n*x)-b2(n*xp))/n**2
                          for n in range(1,nmax+1)), F(0))
            head = 2/pi**2*sum((ball(F(tau[m],m*m))
                    *(pi*m*ball(x+xp)).sin()*(pi*m*ball(d)).sin()
                    for m in range(1,mmax+1)), arb(0))
            complete_error = ball(F(1,4*nmax))+2*tail/pi**2
            check(abs(ball(native)-head) < complete_error,
                  'two_literal_series_complete_tail_comparison')
            alternative = sum((ball(F(tau[m],m*m))
                    *((2*pi*m*ball(x)).cos()-(2*pi*m*ball(xp)).cos())
                    for m in range(1,mmax+1)), arb(0))/pi**2
            check((head-alternative).contains(0), 'signed_fourier_trig_identity')
            a = sum((F(tau[m],m) for m in range(1,mmax+1)),F(0))
            check(abs(head/ball(d)) < 2*ball(a)/pi,
                  'finite_head_derivative_cap')
    return {'native_cutoff':nmax, 'fourier_cutoff':mmax,
            'complete_fourier_mass_tail':str(tail)}


def cutoff_cost():
    # Cost of this sufficient absolute-tail prescription, NOT a lower
    # bound on optimal algorithms or the actual signed Fourier tail.
    pi = arb.pi()
    output = []
    for b in (13, 100, 1000, 10000):
        # Test at the upper permitted root gap. Actual d can be smaller.
        d = (arb(3)/2-b).exp()
        logm = b+2*arb(b).log()+3
        eps = 4*(logm+2)/pi**2*(-logm).exp()/d
        check(eps < 1, 'absolute_tail_sufficient_cutoff')
        small_logm = arb(b)/2
        poor = 4*(small_logm+2)/pi**2*(-small_logm).exp()/d
        check(poor > 1, 'fixed_prescription_unresolved_gap')
        output.append({'b':b,'log_M_sufficient_at_gap_cap':str(logm),
                       'absolute_error_upper_bound':str(eps)})
    # The remainder bound C_M/d diverges with d->0 for every fixed M.
    for m in (8, 64, 512):
        c = 4*(arb(m).log()+2)/(pi**2*m)
        for k in (1, 10, 100):
            e1, e2 = c*k, c*(k+1)
            check(e2 > e1, 'fixed_cutoff_near_diagonal_loss')
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path,
                        default=Path(__file__).with_suffix('.json'))
    args = parser.parse_args()
    ctx.prec = 192
    symbolic()
    exact_arithmetic()
    series = full_series_diagnostics()
    costs = cutoff_cost()
    result = {'evidence':'supporting symbolic/exact/ball diagnostics; no Lean or actual roots',
              'counts':COUNTS,'assertions':sum(COUNTS.values()),
              'series':series,'cutoff_diagnostics':costs,
              'root_equation':'delta=T-H; both endpoints share delta',
              'boundary':'signed actual-root tail/anchor data still unacquired'}
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'assertions':result['assertions'],'counts':COUNTS}))


if __name__ == '__main__':
    main()
