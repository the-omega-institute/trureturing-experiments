#!/opt/homebrew/opt/python@3.12/libexec/bin/python3
"""Bounded independent audit of R506 (2)--(7), conditional on its suppliers.

This does not execute/import the producer or rebuild a source/cotangent sum.
Assume the complete W integral and the stated smooth reconstruction.  The
previous review's complete primitive certificate supplies P'=Phi, continuity
and ||P||<1/32; its UNSCALED generic-B estimate is not used here.

For fixed s>0, W_t/L=6 k_y and partial_y k_y=-4/(t+s)^5.
All these kernels and their y derivatives are integrable at infinity, locally
uniformly in y.  Integration by parts and Leibniz differentiation therefore
give (3)--(5) without differentiating Phi.  The finite kernel identity holds
pointwise for every t, hence for the entire bounded P, not just test sources.
The boundary mass in (5) is 18/(y+s)^4 and the tail mass is 6/(y+s)^4.

The WHOLE tau series and its differentiated series converge uniformly on
|z|<=rho0<1.  Since 1/(n+2)<=1/5 and n/(n+2)<1 for n>=3,
|tau|<=|z|^3/[5(1-rho0)] and |tau_z|<=|z|^2/(1-rho0).
The finite series checks below retain explicit infinite-tail radii.

For the actual chart, m=L1 Q1^3/(L Q^3) and
(m Q^3 e)'=m Q (e_y-ell e).  Positivity of m and Q gives a weighted
average bounded by (4/5)Qmax/(Y-1)^2 < Qmax/Y^2 for Y>=64.
This proves a conditional reconstruction allowance for every positive
separation, including the coalescing regime.  It does not supply a signed
root-pair source estimate, uniqueness, acquisition of a return, or removal
of endpoint/real-box/covariance debits.  No formal verification is claimed.
"""

import hashlib
import json
import os
import sys
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

import sympy as sp
from flint import arb, ctx


HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
NOTE = Path('/Users/macstudio/omega/research/rh-autoresearch/lanes/'
            'rh05-nyman-beurling/notes-r506.md')
CHECKS = Counter()
INPUTS = {}


def require(group, condition):
    if not bool(condition):
        raise AssertionError(f'{group}, check {CHECKS[group] + 1}')
    CHECKS[group] += 1


def zero(group, expression):
    require(group, sp.cancel(expression) == 0)


def load(path):
    raw = path.read_bytes()
    label = path.name if path == NOTE else str(path.relative_to(BASE))
    INPUTS[label] = hashlib.sha256(raw).hexdigest()
    return json.loads(raw) if path.suffix == '.json' else raw.decode()


def ball(x):
    x = F(x)
    return arb(x.numerator) / x.denominator


def kernel_checks():
    group = 'symbolic_kernel_ibp_covariant_tail'
    y, t, b, d, s = sp.symbols('y t b d s', positive=True)
    alpha, beta = 1/b, 2/d
    v, u = 1/y, 1/t
    cs, cv, qs, qv = b+u, b+v, d+2*u, d+2*v
    D = 1/cs-1/cv
    M = 1/(qs*cs**2)+2*D/qs**2
    H = 4/(qs**2*cs**2)+2/(qs*cs**3)+8*D/qs**3
    W = (4*u**4*M-2*u**3*D/qs-u**5*H)*qv*cv**2/v**3
    L = (y+alpha)*(y+beta)
    f = (y+s)/(t+s)**3
    kernel = (3*y+2*s-t)/(t+s)**4
    zero(group, -sp.diff(f, s)-kernel)
    # Integrate over theta using ds=(alpha-beta)dtheta.  This is only
    # an algebraic check; the theta integral itself has no small divisor.
    divided = 2*L*(f.subs(s, beta)-f.subs(s, alpha))/(alpha-beta)
    zero(group, W-divided)
    ell = 1/(y+alpha)+1/(y+beta)
    zero(group, W.subs(t, y)-2*ell)
    zero(group, -W.subs(t, y)-(-2*ell))  # IBP boundary equals aP.
    k = (t-4*y-3*s)/(t+s)**5
    zero(group, sp.diff(kernel, t)-3*k)
    zero(group, sp.diff(k, y)+4/(t+s)**5)
    zero(group, k.subs(t, y)+3/(y+s)**4)
    require(group, sp.limit(sp.cancel(W), t, sp.oo) == 0)
    require(group, sp.limit(sp.cancel(sp.diff(W, t)), t, sp.oo) == 0)
    tail_primitive = -1/(4*(t+s)**4)
    zero(group, sp.diff(tail_primitive, t)-(t+s)**-5)
    require(group, sp.limit(tail_primitive, t, sp.oo) == 0)
    zero(group, -tail_primitive.subs(t, y)-1/(4*(y+s)**4))
    zero(group, 6*k.subs(t, y)+18/(y+s)**4)
    require(group, F(18)+24*F(1, 4) == 24)
    y1, y2 = sp.symbols('y1 y2', positive=True)
    k1, k2 = k.subs(y, y1), k.subs(y, y2)
    zero(group, 6*(k1-k2)-24*(y2-y1)/(t+s)**5)
    # Three entire rational test sources, with infinity integrated exactly.
    # They support the finite identity; its proof is the kernel equality above.
    for n in (0, 1, 2):
        primitive = -(t+s)**(-3-n)/(3+n)+4*(y+s)*(t+s)**(-4-n)/(4+n)
        zero(group, sp.diff(primitive, t)-k*(t+s)**(-n))
        require(group, sp.limit(primitive, t, sp.oo) == 0)
        p1, p2 = primitive.subs(y, y1), primitive.subs(y, y2)
        finite = 6*(p1.subs(t, y2)-p1.subs(t, y1))
        common = 24*(y2-y1)*(y2+s)**(-4-n)/(4+n)
        zero(group, finite+common-6*(p2.subs(t, y2)-p1.subs(t, y1)))

    group = 'exact_finite_complete_tail'
    for sig in (-1, 1):
        a, bb = F(1, 1000), F(2, 2000+sig)
        for yy in (F(4), F(64)):
            for digits in (1, 60, 100):
                yy2 = yy+F(1, 10**digits)
                L1, L2 = (yy+a)*(yy+bb), (yy2+a)*(yy2+bb)
                lam = L1/L2
                for shift in (a, (a+bb)/2, bb):
                    for n in (0, 1):
                        def antiderivative(t0, y0):
                            return (-1/(F(3+n)*(t0+shift)**(3+n))
                                    +4*(y0+shift)/(F(4+n)*(t0+shift)**(4+n)))
                        R1 = 6*L1*antiderivative(yy, yy)
                        R2 = 6*L2*antiderivative(yy2, yy2)
                        finite = 6*L1*(antiderivative(yy2, yy)-antiderivative(yy, yy))
                        tail = 24*L1*(yy2-yy)/(F(4+n)*(yy2+shift)**(4+n))
                        require(group, lam*R2-R1 == finite+tail)


def smooth_checks():
    group = 'symbolic_complete_smooth_derivative'
    y, a, bb, b, c, z = sp.symbols('y a bb b c z', positive=True)
    tau = sp.Function('tau')(z)
    S = (y+bb)*(z-c)*tau/b
    zp = -z/(y+a)
    ordinary = sp.diff(S, y)+sp.diff(S, z)*zp
    ell = 1/(y+a)+1/(y+bb)
    covariant = -(y+bb)/(b*(y+a))*((2*z-c)*tau+z*(z-c)*sp.diff(tau, z))
    zero(group, ordinary-ell*S-covariant)
    n = sp.symbols('n', integer=True, positive=True)
    zero(group, sp.diff(z**n/(n+2), z)-n*z**(n-1)/(n+2))
    zero(group, 1-n/(n+2)-2/(n+2))
    zero(group, (n+2)-5-(n-3))  # n>=3 proves coefficient <=1/5.

    group = 'uniform_rational_majorants'
    # These are extremal majorants for ALL real b>=1000, not a sampled proof.
    # d>=1999; b/(2b-1) is decreasing; rho(b) is decreasing; y>=4.
    k, rho0, c0 = F(1001, 1000), F(1, 4*1000*1999), F(1000, 1999)
    require(group, F(1, 1000*4) < k-1)
    require(group, F(2, 1999*4) < k-1)
    require(group, 0 < rho0 < 1)
    require(group, c0+rho0 < 1)
    require(group, c0+2*rho0 < 1+rho0)
    cov_coefficient = k*((1+rho0)/5+1)
    ordinary_coefficient = F(1, 5)+k*(1+rho0/5)
    require(group, cov_coefficient < 2)
    require(group, ordinary_coefficient < 2)
    smooth_y2_coefficient = F(2, 1000**4*1999**3*4)/(1-rho0)
    require(group, smooth_y2_coefficient < F(1, 1000))
    osc_cov = F(24, 32)*k*k
    require(group, osc_cov+F(1, 1000) < F(4, 5))
    require(group, (24*k*k+16*k)/32 < F(13, 10))
    require(group, (24*k*k+16*k)/32+F(1, 1000) < F(3, 2))
    require(group, F(4, 5)*F(64, 63)**2 < 1)
    require(group, F(8, 3) < 3)

    group = 'complete_series_rational_enclosures'
    for bv in (1000, 1001, 10**6):
        for sig in (-1, 1):
            dv = 2*bv+sig
            a, bb, c = F(1, bv), F(2, dv), F(bv, dv)
            for yy in (F(4), F(64), F(4)+F(1, 10**60), F(10**40)):
                zz = F(sig, dv)/(bv*yy+1)
                rho = abs(zz)
                require(group, rho <= rho0)
                # Heads n=3..12, with complete tails n>=13.
                N = 12
                th = sum((zz**j/F(j+2) for j in range(3, N+1)), F(0))
                dh = sum((F(j, j+2)*zz**(j-1) for j in range(3, N+1)), F(0))
                tr = rho**(N+1)/(F(N+3)*(1-rho))
                dr = rho**N/(1-rho)
                require(group, abs(th)+tr <= rho**3/(5*(1-rho0)))
                require(group, abs(dh)+dr <= rho**2/(1-rho0))
                pref = -(yy+bb)/(bv*(yy+a))
                ac, bc = pref*(2*zz-c), pref*zz*(zz-c)
                center, radius = ac*th+bc*dh, abs(ac)*tr+abs(bc)*dr
                require(group, abs(center)+radius < 2*rho**3/(bv*(1-rho0)))
                require(group, 2*rho**3/(bv*(1-rho0)) < F(1, 1000)/yy**2)
    return {'rho_upper': str(rho0),
            'osc_covariant_y2_coefficient': str(osc_cov),
            'smooth_y2_coefficient_upper': str(smooth_y2_coefficient),
            'final_cap_slack_at_Y64': str(1-F(4, 5)*F(64, 63)**2)}


def weighted_checks():
    group = 'symbolic_actual_scaled_weight'
    Q, r, e, ep, ell = sp.symbols('Q r e ep ell', positive=True)
    B = ell/Q**2+3*r/Q
    zero(group, (3*r*Q**2*e+Q*ep)-B*Q**3*e-Q*(ep-ell*e))
    u, q, p, m0, a, bb = sp.symbols('u q p m0 a bb', positive=True)
    pp = (1+p*r)/q
    Qc = q+r*u
    yy = m0+(p+pp*u)/Qc
    zero(group, sp.diff(yy, u)-Qc**-2)
    Ly = (yy+a)*(yy+bb)
    ell_y = 1/(yy+a)+1/(yy+bb)
    actual_B = ell_y/Qc**2+3*r/Qc
    denominator = Ly*Qc**3
    zero(group, sp.diff(denominator, u)/denominator-actual_B)
    weight = 1/denominator  # Arbitrary positive constant cancels here.
    zero(group, sp.diff(weight, u)+actual_B*weight)
    zero(group, sp.diff(weight*Qc**3/yy**2, u)
         -weight*Qc*(-2/yy**3-ell_y/yy**2))

    group = 'exact_scaled_weight_close_pairs'
    for sig in (-1, 1):
        aa, bb = F(1, 1000), F(2, 2000+sig)
        for qv in (2, 3, 101):
            rv, uv = qv-1, F(1, 3)
            for digits in (1, 12, 60, 100):
                delta, Y = F(1, 10**digits), F(64)
                u2 = uv+delta
                Q1, Q2 = qv+rv*uv, qv+rv*u2
                y1, y2 = Y+(1+uv)/Q1, Y+(1+u2)/Q2
                L1, L2 = (y1+aa)*(y1+bb), (y2+aa)*(y2+bb)
                mu = L1*Q1**3/(L2*Q2**3)
                e1, e2 = 1/(100*y1**2), 1/(100*y2**2)
                paired = mu*Q2**3*e2-Q1**3*e1
                require(group, y2-y1 == delta/(Q1*Q2))
                require(group, Y-1 < y1 < y2 < Y+1)
                require(group, 0 < mu < 1)
                require(group, paired == Q1**3*(L1*e2/L2-e1))
                # m decreases, so M0 >= mu*delta.  This is deliberately a
                # conservative exact finite quotient, without quadrature.
                require(group, abs(paired)/(mu*delta) < Q2/Y**2)


def original_chart_checks():
    group = 'directed_compact_original_chart'
    ctx.prec = 320
    old = load(BASE/'r504/farey_strip.json')
    inp = load(BASE/'r502/input.json')
    lo, hi = (F(int(a), int(b)) for a, b in old['corridor'])
    q, r, p, pp, mint = (int(inp[k]) for k in
                        ('chart_q', 'chart_r', 'chart_P', 'chart_Pprev', 'chart_integer'))
    require(group, pp*q-p*r == 1 and 0 <= r < q)
    require(group, 0 < lo < hi < 1)
    Qmax = q+r*hi
    require(group, Qmax < 2*q)
    ln10 = arb(10).log()
    logqscale = (arb(3)*arb(q)/4).log()/ln10
    # Work in logarithms, independently of the producer's exp/power route.
    logQ = arb(q).log()/ln10+(1+ball(F(r, q)*hi)).log()/ln10
    logA = arb(old['log10_Astar'])
    logY = logA-logqscale
    logcap, logratio = logQ-2*logY, logQ-3*logY-logqscale
    require(group, logY > 1000)
    require(group, logQ.overlaps(ball(Qmax).log()/ln10))
    cap_bracket = ('-3943.82411504794652', '-3943.82411504794651')
    ratio_bracket = ('-7894.81910335825618', '-7894.81910335825617')
    for val, (left, right) in ((logcap, cap_bracket), (logratio, ratio_bracket)):
        require(group, val > arb(left))
        require(group, val < arb(right))
    require(group, logratio < arb(3).log()/ln10-3*logY)
    require(group, ball(hi-lo) < arb('3.934030e-74'))

    # A second calculation uses only the rational chart and the stated
    # physical band.  If the endpoint chart heights lie in [Y-1,Y+1],
    # then y(lo)-1 <= Y <= y(hi)+1.  This is NOT a fresh band certificate.
    yl = mint+F(p+pp*lo, q+r*lo)
    yh = mint+F(p+pp*hi, q+r*hi)
    require(group, yh-yl == (hi-lo)/((q+r*lo)*(q+r*hi)))
    ly_lower, ly_upper = ball(yl-1).log()/ln10, ball(yh+1).log()/ln10
    require(group, not (ly_lower > logY or ly_upper < logY))
    for multiplier, scale, bracket in ((2, arb(0), cap_bracket),
                                       (3, logqscale, ratio_bracket)):
        bound_lo = logQ-multiplier*ly_upper-scale
        bound_hi = logQ-multiplier*ly_lower-scale
        require(group, bound_lo > arb(bracket[0]))
        require(group, bound_hi < arb(bracket[1]))
    stored = load(BASE/'r506/paired_green.json')['actual_original_chart']
    require(group, logcap.overlaps(arb(stored['log10_normalized_physical_pair_cap'])))
    require(group, logratio.overlaps(arb(stored['log10_pair_cap_over_Astar'])))
    return {'precision_bits': ctx.prec,
            'log10_Y_from_parent_readout': str(logY),
            'log10_Qmax_over_Y2': str(logcap),
            'log10_Qmax_over_Y2_Astar': str(logratio),
            'chart_band_log10_Y_lower': str(ly_lower),
            'chart_band_log10_Y_upper': str(ly_upper),
            'printed_note_brackets_confirmed': True,
            'parent_source_values_revalidated': False,
            'chart_band_independently_proved': False}


def main():
    require('execution_scope', Path.cwd().resolve() == HERE)
    require('execution_scope', sys.version_info[:2] == (3, 12))
    require('execution_scope', os.environ.get('PYTHONDONTWRITEBYTECODE') == '1')
    sys.set_int_max_str_digits(100000)
    load(NOTE)
    load(BASE/'r506/paired_green.py')
    kernel_checks()
    bounds = smooth_checks()
    weighted_checks()
    numerical = original_chart_checks()
    return {
        'verdict': 'accept_conditional',
        'scope': 'R506 equations (2)-(7), complete smooth derivative, scaled actual-B normalized cap',
        'conditions': [
            'Complete W integral and stated smooth reconstruction are exact inherited suppliers.',
            'Complete P is continuous, Pprime=Phi and sup|P|<1/32 (previous review); no unscaled generic-B bound used.',
            'b>=1000, sigma=+/-1, d=2b+sigma, y>=4.',
            'Exact determinant-one chart, Q>0, yprime=Q^-2, errorhat=Q^3 e, B=ell/Q^2+3r/Q, normalized m and M0=int m>0.',
            'Segment in the actual graph domain; y in [Y-1,Y+1], Y>=64; Qmax<2q and Astar=3Yq/4 for the relative cap.',
            'Numerical logs reuse the serialized validated parent readout; source and band certification are not rebuilt.'
        ],
        'certified_derivation': {
            'finite_common_tail_coefficient': 24,
            'smooth_derivative': '-(y+beta)/(b*(y+alpha))*((2z-b/d)*tau+z*(z-b/d)*tauprime)',
            'covariant_bound': '|eprime-ell*e|<4/(5*y^2)',
            'weighted_identity': '(m*Q^3*e)prime=m*Q*(eprime-ell*e)',
            'normalized_cap': '|mu*Q2^3*e2-Q1^3*e1|/M0<Qmax/Y^2<(3/Y^3)*Astar',
            'no_minimum_positive_separation_required': True},
        'corrections_or_counterexamples': [],
        'evidence_limits': [
            'Executable algebra and rational/Arb checks support the written conditional proof, not a source bridge or formal acceptance.',
            'Rational test sources and sampled parameters do not replace the universal kernel identities and uniform majorants.',
            'No uniqueness or actual-return acquisition follows; endpoint, real-box and covariance debits remain.',
            'The old note count 1791 versus producer 1793 is excluded from this audit as requested.'
        ],
        'bounds': bounds, 'numerical': numerical,
        'checks': dict(CHECKS), 'total_checks': sum(CHECKS.values()),
        'smallest_exact_pair_delta': '10^-100',
        'input_sha256': INPUTS,
        'python': sys.version.split()[0], 'sympy': sp.__version__, 'exit_code': 0}


if __name__ == '__main__':
    try:
        result = main()
    except Exception as exc:
        result = {'verdict': 'reject_or_audit_failure', 'error': f'{type(exc).__name__}: {exc}',
                  'checks': dict(CHECKS), 'total_checks': sum(CHECKS.values()),
                  'input_sha256': INPUTS, 'exit_code': 1}
    (HERE/'covariant_audit.json').write_text(json.dumps(result, separators=(',', ':'))+'\n')
    print(json.dumps({'verdict': result['verdict'], 'checks': result['checks'],
                      'total_checks': result['total_checks'], 'error': result.get('error'),
                      'exit_code': result['exit_code']}, separators=(',', ':')))
    sys.exit(result['exit_code'])
