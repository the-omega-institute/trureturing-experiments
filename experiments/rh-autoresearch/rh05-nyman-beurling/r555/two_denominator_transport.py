"""Complete rational Bernoulli cusps and unequal-denominator transport.

Exact finite and Arb complete-source diagnostics for written estimates.
Smooth controls retain their nonzero residuals and are not physical roots.
Requires Python >= 3.12 and python-flint.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import gcd
from pathlib import Path
import json
import sys
import time
from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 256
HERE = Path(__file__).resolve().parent
checks = Counter()


def ck(test, label):
    assert test, label
    checks[label] += 1


def a(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator


def frac(x):
    return x - x.numerator // x.denominator


def b(x):
    x = frac(Q(x))
    return x*x-x+Q(1, 6)


@cache
def phi(x):
    """The COMPLETE source, using reflection of the grouped Hurwitz sum."""
    x = frac(Q(x))
    p, q = x.numerator, x.denominator
    return arb.pi()**2 * (arb(1)/(36*q*q) + sum((
        a(b(Q(p*r, q))) / (arb.pi()*r/q).sin()**2
        for r in range(1, q)), arb(0))/(2*q*q))


@cache
def cot_drift(p, q):
    return arb.pi()/q * sum((
        a(frac(Q(p*r, q))-Q(1, 2))*(arb.pi()*r/q).cot()
        for r in range(1, q)), arb(0))


C = (2*arb.pi()).log()-arb.const_euler()-1


def beta(q):
    return (C+2*arb(q).log())/q


def ell(t):
    return arb(0) if not t else a(t)*(1/a(t)).log()


def omega(t):
    return arb(0) if not t else ell(t)+3*a(t)/2


def physical_P(y):
    y = a(y)
    v = (1000*y+1)/(2001*y+2)
    w = arb(1000)/2001
    c = lambda z: (z.sqrt()+1/z.sqrt())/2
    return (c(w)-c(v))*2*((1000*y+1)*(2001*y+2))**arb('1.5')


def main():
    start = time.monotonic()
    # Each full residue block has exactly zero mean AFTER the multiplication
    # correction. Its head is exactly affine, including integer residues.
    for q in range(2, 24):
        for p in range(1, q):
            if gcd(p, q) != 1:
                continue
            for t in [Q(0), Q(-1, 7), Q(1, 2), Q(8, 5)]:
                ck(sum((b(Q(p*r, q)+t)-b(q*t)/q**2
                    for r in range(1, q+1)), Q(0)) == 0,
                    'exact_corrected_full_block_zero')
            for k in (2, 5):
                h = Q(1, k*q*q)
                M = k*q
                head = sum(((b(Q(p*n, q)+n*h)-b(Q(p*n, q))-
                    (b(q*n*h)-b(0))/q**2)/n**2
                    for n in range(1, M+1)), Q(0))
                linear = h*sum(((2*frac(Q(n*p, q))-1+Q(1, q))/n
                    for n in range(1, M+1)), Q(0))
                ck(head == linear, 'exact_corrected_affine_head')
                ck(sum((2*frac(Q(n*p, q))-1+Q(1, q)
                    for n in range(1, q+1)), Q(0)) == 0,
                    'exact_right_drift_period_sum')
            ck(cot_drift(-p, q).overlaps(-cot_drift(p, q)),
                'complete_signed_drift_oddness')
    # Harmonic mean correction is exact before passage to its limit log(q)/q.
    for q in range(2, 25):
        for m in range(1, 9):
            M = q*m
            H = lambda k: sum((Q(1, n) for n in range(1, k+1)), Q(0))
            ck(sum(((Q(1, q)-(1 if n % q == 0 else 0))/n
                for n in range(1, M+1)), Q(0)) == (H(M)-H(m))/q,
                'exact_even_drift_harmonic_correction')
    # The integer cusp is evaluated as a complete value; both signs included.
    base_samples = []
    for t in [Q(1, m) for m in range(2, 33)] + [Q(2, 7), Q(3, 11)]:
        rem = phi(t)-phi(Q(0))+ell(t)-C*a(t)
        ck(abs(rem) < 4*a(t*t), 'complete_integer_cusp_quadratic')
        base_samples.append({'t': str(t), 'error_over_t_squared': str(rem/a(t*t))})
    # Full rational source coefficients and their quadratic remainder.
    samples = []
    for q, p in [(2, 1), (3, 1), (3, 2), (4, 1), (5, 2),
                 (7, 3), (8, 3), (9, 4)]:
        hurwitz = sum((a(b(Q(p*r, q)))*arb(2).zeta(arb(r)/q)
            for r in range(1, q+1)), arb(0))/(q*q)
        ck(phi(Q(p, q)).overlaps(hurwitz), 'complete_hurwitz_crosscheck')
        for k in (2, 5):
            for sign in (-1, 1):
                h = Q(sign, k*q*q)
                rem = (phi(Q(p, q)+h)-phi(Q(p, q))+ell(abs(h))/q-
                    cot_drift(p, q)*a(h)-beta(q)*a(abs(h)))
                ck(abs(rem) < 30*q*q*a(h*h), 'complete_rational_cusp_quadratic')
                samples.append({'p': p, 'q': q, 'h': str(h),
                    'error_over_q_squared_h_squared': str(rem/(q*q*a(h*h)))})
    # Omitting the even linear term is a false O(q²h²) expansion.
    h = Q(1, 4096)
    incomplete = phi(Q(1, 2)+h)-phi(Q(1, 2))+ell(h)/2
    ck(abs(incomplete) > 30*4*a(h*h), 'missing_even_linear_term_countercontrol')
    missing_linear = {'q': 2, 'h': str(h),
        'incomplete_error_over_h': str(incomplete/a(h)),
        'claimed_quadratic_bound_over_h': str(120*a(h))}
    # Removing just denominator multiples differs from removing the full
    # multiplication mean. The complementary tail has a log(q)|h|/q term.
    complement = (phi(Q(1, 2)+h)-phi(Q(1, 2))-
        (phi(2*h)-phi(Q(0)))/4)
    ck(abs(complement) > 28*4*a(h*h),
        'multiples_only_quadratic_remainder_countercontrol')
    missing_linear['multiples_only_error_over_h'] = str(complement/a(h))
    missing_linear['multiples_only_claimed_bound_over_h'] = str(112*a(h))
    # Unequal physical weights; smooth S is untuned and its residual remains.
    transport_samples = []
    for q, Qden in [(3, 2), (4, 3), (5, 4)]:
        r1, r2 = 1+Q(1, q), 1+Q(1, Qden)
        delta = r2-r1
        W = physical_P(r2)/physical_P(r1)
        R = W-1
        ck(0 < R < 1, 'literal_physical_weight_in_supplier_domain')
        chi = W/q-arb(1)/Qden
        A = W*cot_drift(1, q)-cot_drift(1, Qden)
        B = W*beta(q)-beta(Qden)
        K = 30*(W*q*q+Qden*Qden)
        for sign in (-1, 1):
            h = Q(sign, 3*q*q)
            for e in [Q(0), h/2]:
                x1, x2 = r1+h, r2+h+e
                Y = arb(40)
                S = lambda t: Y*a(t)+7*a(t).sin()
                F = lambda t: S(t)-phi(t)
                D0 = (W*F(r1)-F(r2))/a(delta)
                root_residual = W*F(x1)-F(x2)
                lhs = (a(delta)*D0-root_residual+Y*(R*a(h)-a(e))+
                    chi*ell(abs(h))-A*a(h)-B*a(abs(h)))
                rhs = (14*(W*a(abs(h))+a(abs(h+e)))+
                    K*a(h*h)+omega(abs(e)))
                ck(abs(lhs) < rhs, 'complete_two_denominator_transport_control')
                ck(x2-x1 == delta+e, 'actual_gap_kept_distinct_from_center_gap')
                if abs(h+e) <= Q(1, 2*Qden*Qden):
                    independent_lhs = (a(delta)*D0-root_residual+
                        Y*(W*a(h)-a(h+e))+W*ell(abs(h))/q-
                        ell(abs(h+e))/Qden-W*cot_drift(1, q)*a(h)+
                        cot_drift(1, Qden)*a(h+e)-W*beta(q)*a(abs(h))+
                        beta(Qden)*a(abs(h+e)))
                    independent_rhs = (14*(W*a(abs(h))+a(abs(h+e)))+
                        30*(W*q*q*a(h*h)+Qden*Qden*a((h+e)**2)))
                    ck(abs(independent_lhs) < independent_rhs,
                        'complete_independent_offset_transport_control')
                transport_samples.append({'q': q, 'Q': Qden, 'h': str(h),
                    'e': str(e), 'chi': str(chi), 'residual_over_bound': str(abs(lhs)/rhs)})
    # Unlike common denominator grids, neighboring reduced denominators have
    # a radius proportional to their center gap. No actual roots asserted.
    for n in range(2, 300):
        q, Qden = n+1, n
        r1, r2 = 1+Q(1, q), 1+Q(1, Qden)
        delta = r2-r1
        k = r2.numerator*q-r1.numerator*Qden
        radius = Q(1, 2*max(q, Qden)**2)
        ck(delta == Q(k, q*Qden), 'exact_reduced_center_gap_determinant')
        ck(radius == delta*Q(min(q, Qden), 2*k*max(q, Qden)),
            'exact_linear_domain_ratio')
        ck(radius/delta == Q(n, 2*(n+1)), 'sharp_neighbor_linear_domain')
        ck(radius > delta*delta/2, 'squared_gap_bound_does_not_extend_to_unequal_denominators')
        ck(n*(n+2)**2-(n+1)**3 == n*n+n-1 > 0,
            'exact_physical_cusp_sign_supplier')
        ck(Q(2, n+2)+Q(1, n*(n+2)**2) < 1,
            'exact_negative_normalized_cusp_upper_bound')
    ck(Q(1, 1001) > Q(2, 2001**2), 'exact_physical_log_derivative_sharpening')
    result = {'assertions': sum(checks.values()), 'by_label': dict(checks),
        'precision_bits': ctx.prec, 'seconds': time.monotonic()-start,
        'constant_C': str(C), 'base_cusps': base_samples,
        'rational_cusps': samples, 'missing_even_linear_term': missing_linear,
        'physical_weight_controls': transport_samples,
        'scope': 'Finite and complete rational-source diagnostics; no Lean, actual original root containment, determinant exclusion, or novelty claim.'}
    (HERE/'two_denominator_transport.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: v for k, v in result.items() if k not in (
        'base_cusps', 'rational_cusps', 'physical_weight_controls')}))


if __name__ == '__main__':
    main()
