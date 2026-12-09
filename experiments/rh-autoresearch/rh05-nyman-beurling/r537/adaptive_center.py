"""Adaptive rational centers for complete Bernoulli-tail quadrature.

Exact finite geometry and directed complete-period fixtures support a written
universal estimate. They do not verify physical roots or supply Lean evidence.
"""

from collections import Counter
from fractions import Fraction as F
from math import ceil, floor, isqrt
from pathlib import Path
import importlib.util
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
HERE = Path(__file__).resolve().parent
COUNTS = Counter()


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


euler = load('adaptive_euler', HERE.parent/'r535/centered_tail.py')
finite = load('adaptive_finite', HERE.parent/'r534/scaled_paired_tail.py')
profile = load('adaptive_profile', HERE.parent/'r529/moving_profile.py')
ctx.prec = 1024
ball, b = euler.ball, euler.b


def check(ok, name):
    assert ok, name
    COUNTS[name] += 1


def dirichlet_center(midpoint, delta):
    """Finite diagnostic selector, not a claimed efficient large-input algorithm."""
    Q = isqrt(delta.denominator//delta.numerator)
    assert Q >= 1
    for k in range(1, Q+1):
        j = floor(k*midpoint+F(1, 2))
        if abs(k*midpoint-j) <= F(1, Q+1):
            return F(j, k), Q
    raise AssertionError('Dirichlet center absent')


def geometry(x, z):
    delta = z-x
    midpoint = (x+z)/2
    r, Q = dirichlet_center(midpoint, delta)
    a, q = r.numerator, r.denominator
    n = ceil(1/(2*delta))
    A, h2 = n*delta, q*q*delta*delta
    alpha, beta = (z-r)/delta, (x-r)/delta
    U, W = abs(alpha)+abs(beta), 2*max(alpha*alpha, beta*beta)
    check(q <= Q and abs(q*midpoint-a) <= F(1, Q+1), 'reduced_Dirichlet_witness')
    check(Q*Q*delta <= 1 < (Q+1)**2*delta, 'exact_inverse_square_root_floor')
    check(h2 <= delta, 'H_squared_budget')
    check(h2*U <= 3*delta, 'linear_offset_product_budget')
    check(h2*W <= F(9, 2)*delta, 'quadratic_offset_product_budget')
    check(A >= F(1, 2), 'original_ceiling_cutoff')
    for c in [F(1), F(3, 4), F(1, 2), F(1, 8)]:
        exact = h2*euler.strip_constant(A, q, alpha, beta, c)
        universal = delta*(F(27, 8)/c**2+F(7, 4)/c**3+F(1, 4)/c**4)
        check(exact <= universal, 'whole_strip_substitution')
    return r, q, n, A, alpha, beta, h2


def laplace_mean(rho, q, A, alpha, beta):
    """Collapsed mean from the complete periodic Laplace formula."""
    lam = rho/ball(A)
    def term(c):
        if not c:
            return (-rho).exp()/(6*lam)
        k = q*abs(c)
        w = (k*A) % 1
        kk = ball(k)
        return (-rho).exp()*(ball(b(w))/lam+kk*ball(2*w-1)/lam**2
            +2*kk**2/lam**3-2*kk*(-lam*ball((1-w)/k)).exp()
            /(lam**2*(-(-lam/kk).expm1())))
    return rho*rho*(term(alpha)-term(beta))/ball(q*q*A*A)


def integral_mean(q, A, alpha, beta):
    def term(c):
        if not c:
            return 1/ball(6*A)
        k = q*abs(c)
        return ball(k)*profile.bernoulli_integral_tail(k*A)
    return (term(alpha)-term(beta))/(q*q)


def schedule(p):
    ell = F(8, p+16)
    left = int((ball(p+12)*arb(2).log()/ball(ell)).ceil().unique_fmpz())
    right = int((ball(2*(p+12)).log()/ball(ell)).ceil().unique_fmpz())
    s, T = (-left*ball(ell)).exp(), (right*ball(ell)).exp()
    terms = [63/((2*arb.pi()**2/(3*ball(ell))).exp()-1),
             ball(F(9,8))*s+ball(F(15,8))*s*s+s**3/12,
             (-T).exp()*(T*T/4+ball(F(17,4))*T+ball(F(43,8)))]
    error = sum(terms, arb(0))
    check(error < arb(2)**(-p-9), 'uniform_adaptive_schedule')
    return ell, left, right, error, terms


def acquire(x, z, p=8):
    r, q, n, A, alpha, beta, h2 = geometry(x, z)
    delta = z-x
    correction, levels = euler.correction(r.numerator, q, n, delta, alpha, beta)
    mean = integral_mean(q, A, alpha, beta)
    ell, left, right, relative, terms = schedule(p)
    evaluators = [finite.FiniteBernoulli(v.denominator, n+1, v) for v in [x,z]]
    total = arb(0)
    for j in range(-left, right+1):
        rho = (j*ball(ell)).exp()
        t = rho/n
        full = [(-ball(n+1)*t).exp()*ev.evaluate(t)/(-(-ball(v.denominator)*t).expm1())
                for ev,v in zip(evaluators,[x,z])]
        f = rho*rho*(full[1]-full[0])/ball(delta*n*n)
        f0 = laplace_mean(rho, q, A, alpha, beta)
        f1 = rho*rho*(-rho).exp()*ball(correction)
        e = f-f0-f1
        envelope = ball(delta)*(-rho).exp()*(ball(F(9,8))*rho+ball(F(15,4))*rho*rho+rho**3/4)
        check(abs(e) < envelope, 'all_retained_nodes_universal_real_envelope')
        total += e
    value = mean+ball(correction)+ball(ell)*total
    analytic = ball(delta)*relative
    check(value.is_finite() and value.rad() < analytic/1000,
          'directed_arithmetic_below_analytic_budget')
    exact = (euler.complete_tail(z,n)-euler.complete_tail(x,n))/ball(delta)
    check(abs(value-exact) < analytic, 'complete_Hurwitz_inside_asymmetric_certificate')
    check(abs(exact-mean-ball(correction)) <= ball(h2*euler.strip_constant(A,q,alpha,beta,F(1))),
          'complete_integral_Euler_bound')
    serialized = arb(value.str(45))
    check(serialized.contains(value) and serialized.rad() < analytic/1000,
          'serialized_center_contains_directed_value')
    enclosure = serialized+arb(0, analytic.upper())
    check(enclosure.contains(exact), 'serialized_complete_enclosure_contains_Hurwitz')
    return {'x':str(x),'z':str(z),'delta':str(delta),'r':str(r),'q':q,'N':n,
            'alpha':str(alpha),'beta':str(beta),'nodes':left+right+1,
            'mean_integral':mean.str(45),'Euler_center':str(correction),
            'quadrature':value.str(45),'complete_Hurwitz':exact.str(45),
            'analytic_radius':analytic.str(25),'arithmetic_radius':value.rad().str(20),
            'serialized_center_radius':serialized.rad().str(20),
            'complete_enclosure':enclosure.str(25),
            'relative_error_terms':[v.str(25) for v in terms],
            'endpoint_filter_levels':levels,
            'complete_period_levels':[len(ev.levels) for ev in evaluators]}


def exact_tests():
    for den in [2,3,4,7,11,25,64,121,400]:
        for num in [-23,-3,0,1,7,den-1,den+3]:
            for delta in [F(1),F(1,2),F(1,3),F(1,16),F(2,49),F(1,121)]:
                x=F(num,den)
                geometry(x,x+delta)
    # A fixed center can have unbounded offsets and still meet product bounds.
    for m in range(4,101):
        x,delta=F(1,m*m),F(1,m**3)
        r,q,n,A,alpha,beta,h2=geometry(x,x+delta)
        check(r==0 and q==1 and beta==m and alpha==m+1,
              'unbounded_offsets_valid_adaptive_center')
    # Coherent finite Bernoulli models, retaining both root equalities.
    for k in range(2,18):
        x,delta,r0=F(1,k),F(1,2*k+1),F(-1,3)
        z=x+delta
        N=ceil(1/(2*delta))
        K=N+11
        phi=lambda u:sum((b(j*u)/j**2 for j in range(1,K+1)),F(0))
        head=lambda u:sum((b(j*u)/j**2 for j in range(1,N+1)),F(0))
        S=lambda u:phi(x)+(u-x)*(phi(z)-phi(x))/delta+(u-x)*(u-z)*F(k,7)
        h=x-r0
        R0=S(r0)-phi(r0)
        CS=(h*(S(z)-S(r0))-(z-r0)*(S(x)-S(r0)))/delta
        BN=CS+head(x)-head(r0)-h*(head(z)-head(x))/delta
        D=((phi(z)-head(z))-(phi(x)-head(x)))/delta
        check(S(x)==phi(x) and S(z)==phi(z),'same_finite_source_two_roots')
        check(abs(R0-BN+h*D)<F(1,4*N),'same_anchor_original_residual')
        eps=delta/F(2**17)
        dhat=D+eps/2
        check(abs(R0-BN+h*dhat)<F(1,4*N)+h*eps,
              'adaptive_tail_original_residual_consumer')
    # Whole-strip constants recomputed independently of sampled source values.
    check(F(27,8)*4+F(7,4)*8+F(1,4)*16==F(63,2),'whole_strip_63_over_2')
    for p in range(1,81):
        schedule(p)
        check((2*p+27)**2<=2**(p+10),'right_tail_schedule_polynomial')


def main():
    exact_tests()
    fixtures=[(F(0),F(1,64)),(F(1,100),F(11,1000)),
              (F(3,10),F(3,10)+F(1,128)),
              (F(-7,20),F(-7,20)+F(1,125)),
              (F(7,13),F(7,13)+F(1,100)),
              (F(1,3),F(1,3)+F(1,81))]
    rows=[acquire(x,z) for x,z in fixtures]
    result={'scope':'supporting finite diagnostics and directed literal-source fixtures; no physical roots or Lean acceptance',
            'supporting_assertions':sum(COUNTS.values()),'counts':dict(COUNTS),
            'fixtures':rows}
    (HERE/'adaptive_center.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
