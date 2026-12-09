"""Centered residue Euler certificates for the complete paired Bernoulli tail.

Exact floor moments compute the starting-residue correction without enumerating q.
Directed Hurwitz evaluations check finite rational fixtures. Written mathematics,
not Lean acceptance or a certificate for the original physical roots.
"""

from collections import Counter
from fractions import Fraction as F
from math import comb, factorial, floor, gcd, ceil
from pathlib import Path
import hashlib
import importlib.util
import json
import sys
import time

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(40000)
ctx.prec = 320
HERE = Path(__file__).resolve().parent
COUNTS = Counter()
POWERS = {
    0: {1: F(1)},
    1: {2: F(1, 2), 1: F(-1, 2)},
    2: {3: F(1, 3), 2: F(-1, 2), 1: F(1, 6)},
    3: {4: F(1, 4), 3: F(-1, 2), 2: F(1, 4)},
}


def check(ok, name):
    assert ok, name
    COUNTS[name] += 1


def ball(x):
    x = F(x)
    return arb(x.numerator) / x.denominator


def b(x):
    v = F(x) % 1
    return v*v-v+F(1, 6)


def power_sum(p, n):
    return sum((c*n**i for i, c in POWERS[p].items()), F(0))


def floor_moments(n, a, beta, m):
    """All sum k^p floor((a*k+beta)/m)^r with p+r <= 3.

    Normalization and layer exchange descend one Euclidean branch. The stack
    avoids a Python recursion-depth dependence on very long rational inputs.
    """
    assert n >= 0 and m > 0
    stack = []
    while True:
        qa, aa = divmod(a, m)
        qb, bb = divmod(beta, m)
        top = (aa*(n-1)+bb)//m if n and aa else 0
        stack.append((n, qa, qb, top))
        if not aa or not top:
            break
        n, a, beta, m = top, m, m+aa-1-bb, aa
    child = None
    for n, qa, qb, top in reversed(stack):
        normalized = {}
        for p in range(4):
            normalized[p, 0] = power_sum(p, n)
        for p in range(3):
            for rr in range(1, 4-p):
                value = power_sum(p, n)*top**rr
                if top:
                    assert child is not None
                    for kk in range(rr):
                        for jj, coef in POWERS[p].items():
                            value -= comb(rr, kk)*coef*child[kk, jj]
                normalized[p, rr] = value
        current = {}
        for p in range(4):
            for rr in range(4-p):
                total = F(0)
                for ii in range(rr+1):
                    for kk in range(rr-ii+1):
                        ell = rr-ii-kk
                        mult = factorial(rr)//(factorial(ii)*factorial(kk)*factorial(ell))
                        total += mult*qa**ii*qb**kk*normalized[p+ii, ell]
                assert total.denominator == 1
                current[p, rr] = total.numerator
        child = current
    return child, len(stack)


def endpoint_filter(a, q, n, t):
    """sum_(j=1)^q (1/2-j/q) b(a*(N+j)/q+t), exactly."""
    t = F(t)
    # One floor with an exact rational intercept; no phase is dropped.
    aa = a*t.denominator
    beta = aa*(n+1)+q*t.numerator
    m = q*t.denominator
    moments, levels = floor_moments(q, aa, beta, m)
    slope, intercept = F(aa, m), F(beta, m)
    weights = [F(1, 2)-F(1, q), -F(1, q)]
    total = F(0)
    for pp, weight in enumerate(weights):
        # B2(slope*k+intercept-y), retaining y and y^2.
        total += weight*(
            slope*slope*moments[pp+2, 0]
            +(2*slope*intercept-slope)*moments[pp+1, 0]
            +(intercept*intercept-intercept+F(1, 6))*moments[pp, 0]
            -2*slope*moments[pp+1, 1]
            +(1-2*intercept)*moments[pp, 1]
            +moments[pp, 2])
    return total, levels


def correction(a, q, n, delta, alpha=F(1, 2), beta=F(-1, 2)):
    A = n*delta
    upper, lu = endpoint_filter(a, q, n, alpha*A)
    lower, ll = endpoint_filter(a, q, n, beta*A)
    return delta*(upper-lower)/(A*A), [ll, lu]


def strip_constant(A, q, alpha, beta, c):
    U = abs(alpha)+abs(beta)
    W = alpha*alpha+beta*beta+abs(alpha*alpha-beta*beta)
    return (U*(1+F(2, q)+2/c)/c**2+2*W*A/c**2
            +(1+1/c)/(2*A*c**3))/(16*A*A)


def point_bound(A, q, alpha, beta, r, c):
    U = abs(alpha)+abs(beta)
    W = alpha*alpha+beta*beta+abs(alpha*alpha-beta*beta)
    return (-(r*ball(c))).exp()*r*r/ball(16*A*A)*(
        ball(U*(1+F(2,q)+2/c))+ball(2*W*A/c)/r
        +r*ball((1+1/c)/(4*A)))


def complete_tail(phase, n):
    phase = F(phase) % 1
    q = phase.denominator
    return sum((ball(b((n+j)*phase))*arb(2).zeta(ball(F(n+j, q)))
                for j in range(1, q+1)), arb(0))/(q*q)


def rational_tests():
    for n in [0, 1, 2, 7, 19]:
        for m in range(1, 12):
            for a in [-13, -1, 0, 1, 5, 14]:
                for beta in [-14, -1, 0, 3, 17]:
                    vals, _ = floor_moments(n, a, beta, m)
                    for (p, rr), val in vals.items():
                        direct = sum(k**p*((a*k+beta)//m)**rr for k in range(n))
                        check(val == direct, 'Euclidean_moments_vs_literal_sum')
    for q in range(1, 24):
        for a in range(q):
            if gcd(a, q) != 1:
                continue
            for n in [1, 2, 10**20+7]:
                for t in [F(0), F(1, 4), F(-1, 4), F(7, 13)]:
                    value, _ = endpoint_filter(a, q, n, t)
                    direct = sum(((F(1, 2)-F(j, q))*b(F(a*(n+j), q)+t)
                                  for j in range(1, q+1)), F(0))
                    check(value == direct, 'complete_endpoint_filter_vs_literal_sum')
    # Whole-strip / real-axis constants retain the residue and cusp terms.
    for q in range(1, 101):
        for A in [F(1, 2), F(3, 5), F(7, 4)]:
            C = strip_constant(A, q, F(1,2), F(-1,2), F(1,2))
            check(C <= F(23,2)+F(2,q), 'symmetric_whole_strip_constant')
            C0 = strip_constant(A, q, F(1,2), F(-1,2), F(1))
            check(C0 <= F(11,8)+F(1,2*q), 'symmetric_real_line_constant')


def fixtures():
    rows = []
    for n, a, q, delta in [(99,1,3,F(1,198)), (100,1,3,F(1,200)),
                             (101,1,3,F(1,202)), (100,2,3,F(1,200)),
                             (31,1,1,F(1,62)), (47,2,5,F(1,94)),
                             (51,3,7,F(1,102)), (19,1,3,F(4,151))]:
        A = n*delta
        x, z = F(a,q)-delta/2, F(a,q)+delta/2
        exact = (complete_tail(z,n)-complete_tail(x,n))/ball(delta)
        center, levels = correction(a,q,n,delta)
        radius = (q*delta)**2*strip_constant(A,q,F(1,2),F(-1,2),F(1))
        check(abs(exact-ball(center)) < ball(radius), 'complete_source_inside_centered_Euler_bound')
        row = {'N':n,'a':a,'q':q,'delta':str(delta),'Euler_center':str(center),
               'centered_radius':str(radius),'complete_Hurwitz':exact.str(40),
               'levels':levels}
        if abs(ball(center)) > ball(radius):
            check((exact > 0) if center > 0 else (exact < 0), 'signed_complete_fixture')
        rows.append(row)
    return rows


def physical_diagnostic():
    source = HERE.parent/'r529/review/scale_review.json'
    saved = json.loads(source.read_text())
    a, q = map(int, saved['minimum_fraction'])
    delta = F(*map(int, saved['physical_phase_width']))
    n = ceil(1/(2*delta))
    A = n*delta
    started = time.monotonic()
    center, levels = correction(a,q,n,delta)
    real_radius = (q*delta)**2*strip_constant(A,q,F(1,2),F(-1,2),F(1))
    strip_radius = (q*delta)**2*strip_constant(A,q,F(1,2),F(-1,2),F(1,2))
    cap = F(1,2*q*q)
    relative_plan = centered_schedule(n, delta, 8)
    ell, left, right, relative_radius = relative_plan
    radius = relative_radius*ball((q*delta)**2)
    check(radius < ball(cap)/16, 'centered_plan_radius_below_profile_cap')
    return {'scope':'chosen symmetric scale fixture based on saved width; not certified inside J or at roots',
            'input_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
            'q_digits':len(str(q)),'N_bits':n.bit_length(),'levels':levels,
            'Euler_center':ball(center).str(50),
            'real_remainder_bound':ball(real_radius).str(30),
            'whole_strip_L1_bound':ball(strip_radius).str(30),
            'profile_cap':ball(cap).str(30),
            'real_bound_over_profile_cap':ball(real_radius/cap).str(30),
            'q_squared_delta':ball(q*q*delta).str(30),
            'center_sign_certified':abs(center)>real_radius,
            'relative_quadrature_plan': {'p':8, 'nodes':left+right+1,
                'analytic_radius':radius.str(30),
                'analytic_radius_over_profile_cap':(radius/ball(cap)).str(30),
                'full_quadrature_executed':False},
            'seconds':round(time.monotonic()-started,6)}


def centered_schedule(n, delta, p):
    assert n*delta >= F(1,2) and p >= 1
    ell = F(8,p+16)
    M = int((ball(p+12)*arb(2).log()/ball(ell)).ceil().unique_fmpz())
    R = int((ball(2*(p+12)).log()/ball(ell)).ceil().unique_fmpz())
    small, large = (-M*ball(ell)).exp(), (R*ball(ell)).exp()
    # This routine returns radius divided by (q*delta)^2; caller rescales.
    disc = 27/((2*arb.pi()**2/(3*ball(ell))).exp()-1)
    left = small/8+5*small**2/8+small**3/12
    right = (-large).exp()*(arb(1)/8+5*(large+1)/4+(large**2+2*large+2)/4)
    radius = disc+left+right
    check(radius < arb(2)**(-p-9), 'relative_whole_strip_schedule')
    return ell,M,R,radius


def centered_acquire(n, a, q, p, bits=1536):
    spec = importlib.util.spec_from_file_location('r534_reused', HERE.parent/'r534/scaled_paired_tail.py')
    prior = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(prior)
    ctx.prec = bits
    delta = F(1,2*n)
    center,_ = correction(a,q,n,delta)
    phases = [F(a,q)-delta/2,F(a,q)+delta/2]
    evaluators = [prior.FiniteBernoulli(s.denominator,n+1,s) for s in phases]
    ell,M,R,relative = centered_schedule(n,delta,p)
    started = time.monotonic()
    total = arb(0)
    for j in range(-M,R+1):
        r = (j*ball(ell)).exp()
        t = r/n
        sums = [(-ball(n+1)*t).exp()*ev.evaluate(t)/(-(-ball(s.denominator)*t).expm1())
                for ev,s in zip(evaluators,phases)]
        literal = r*r*(sums[1]-sums[0])/ball(delta*n*n)
        total += literal-r*r*(-r).exp()*ball(center)
    residual = ball(ell)*total
    value = ball(center)+residual
    radius = relative*ball((q*delta)**2)
    check(value.rad() < radius/100, 'centered_directed_rounding_below_analytic_radius')
    check(value-radius > 0 if center > 0 else value+radius < 0,
          'complete_periodic_centered_sign')
    return {'N':str(n),'a':a,'q':q,'p':p,'bits':bits,'nodes':M+R+1,
            'levels':[len(ev.levels) for ev in evaluators],
            'center':str(center),'residual':residual.str(55),
            'value':value.str(55),'analytic_radius':radius.str(30),
            'rounding_radius':value.rad().str(30),
            'complete_periodic_source':True,'seconds':round(time.monotonic()-started,6)}


def main():
    rational_tests()
    rows = fixtures()
    # Recover the earlier huge-cutoff center exactly, without quadrature.
    n = 10**20
    center, levels = correction(1,3,n,F(1,2*n))
    check(center == F(2,9*n), 'huge_cutoff_exact_Euler_center')
    acquisitions = [centered_acquire(100,1,3,12),centered_acquire(10**20,1,3,20)]
    physical = physical_diagnostic()
    result = {'supporting_assertions':sum(COUNTS.values()),'counts':dict(COUNTS),
              'fixtures':rows,'huge_cutoff_center':str(center),
              'physical_diagnostic':physical,'centered_acquisitions':acquisitions,
              'scope':'written mathematical bound; no Lean or actual-root acceptance'}
    (HERE/'centered_tail.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    main()
