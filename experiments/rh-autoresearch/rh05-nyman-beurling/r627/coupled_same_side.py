"""Finite diagnostics for the coupled same-side Bernoulli return.

No root is constructed. Infinite reconstruction and smooth suppliers remain
conditional; finite controls and interval arithmetic are not Lean evidence.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNT = Counter()


def ck(p, label):
    assert p, label
    COUNT[label] += 1


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(name):
    return json.loads((ROOT / name).read_text())


def ball(r):
    r = F(r)
    return arb(r.numerator) / r.denominator


def st(x, digits=100):
    return x.str(digits, more=True)


def bernoulli(x):
    r = x % 1
    return r*r-r+F(1, 6)


def finite_controls():
    # Exact primitive, with right derivative {x}-1/2 at integer endpoints.
    # All crossings are retained, including multiple crossings in one row.
    for u in [F(-2), F(-7, 5), F(0), F(1, 7), F(3, 4), F(1), F(17, 9)]:
        for tau in [F(1, 101), F(1, 11), F(1, 3), F(5, 4), F(3)]:
            for n in range(1, 24):
                x, y = n*u, n*(u+tau)
                crossing = sum((y-k for k in range(x.numerator//x.denominator+1,
                                   y.numerator//y.denominator+1)), F(0))
                rhs = 2*n*tau*(x % 1-F(1, 2))+(n*tau)**2-2*crossing
                ck(bernoulli(y)-bernoulli(x) == rhs,
                   'exact_row_all_crossings_and_rational_endpoints')
                ck(abs(bernoulli(y)-bernoulli(x)) <= n*tau,
                   'periodic_B2_one_Lipschitz')
                ck(abs(bernoulli(y)-bernoulli(x)) <= F(1, 4),
                   'periodic_B2_range_width_one_quarter')
            for N in [1, 2, 5, 12, 23]:
                direct = sum(((bernoulli(n*(u+tau))-bernoulli(n*u))/n**2
                              for n in range(1, N+1)), F(0))/tau
                finite = 2*sum(((n*u % 1-F(1, 2))/n
                                for n in range(1, N+1)), F(0))+N*tau
                finite -= 2/tau*sum((sum((n*(u+tau)-k
                    for k in range((n*u).numerator//(n*u).denominator+1,
                                   (n*(u+tau)).numerator//(n*(u+tau)).denominator+1)), F(0))/n**2
                    for n in range(1, N+1)), F(0))
                ck(direct == finite, 'exact_same_cutoff_finite_secant')
                ck(abs(direct) <= sum((F(1, n) for n in range(1, N+1)), F(0)),
                   'full_finite_secant_harmonic_bound')
    # Polynomial controls test the full terminal-plus-two-integrals operator.
    for i in range(1, 13):
        a, b = F(i, 53), F(i+1, 47)
        d = b-a
        for k in range(7):
            # Gamma(s)=s^k; on this test interval its absolute value is <=1.
            I1 = lambda t: t**(k+2)/F(k+2)
            I2 = lambda t: t**(k+3)/F(k+3)
            R = lambda t: t**(k+3)-6*I2(t)+2*t*I1(t)
            rem = ((a*a+a*b+b*b)*b**k
                   +(-6*(I2(b)-I2(a))+2*b*(I1(b)-I1(a)))/d+2*I1(a))
            ck((R(b)-R(a))/d == a**3*(b**k-a**k)/d+rem,
               'complete_correlated_Volterra_secant')
            ck(abs(rem) <= F(8, 3)*(a*a+a*b+b*b) <= 8*b*b,
               'complete_remainder_gap_uniform_bound')


def actual_input():
    ctx.prec = 8192
    old = read('r626/fixed_fifth_level.json')
    source = read('r626/refined_source.json')
    ck(old['program_sha256'] == sha(ROOT/'r626/fixed_fifth_level.py'),
       'previous_level_producer_binding')
    ck(old['source_sha256'] == sha(ROOT/'r626/refined_source.json'),
       'previous_complete_source_binding')
    for name, digest in old['supplier_sha256'].items():
        ck(sha(ROOT/name) == digest, 'unchanged_physical_supplier_binding')
    ck(len(source['error_components']) == 14
       and all(arb(x) > 0 for x in source['error_components'].values()),
       'all_fourteen_nonzero_analytic_debits_retained')
    ck(source['physical_realization_verified'] is False,
       'infinite_supplier_not_certified_by_finite_program')
    native = read('r611/native_child.json')['centers'][-1]
    q, q0 = int(native['q']), int(native['qprev'])
    U0 = int(F(*map(int, native['r']))*q)
    U1 = (U0*q0+1)//q
    B, Q = 5*q+q0, 4*q+q0
    ck(U1*q-U0*q0 == 1 and B == Q+q, 'actual_unimodular_chart')
    Y = arb(read('r558/joint_supplier.json')['physical'][
        'fresh_Y_ball_absolute_precision_retained'])
    epsilon, C = 5/Y, arb.pi()**2/48
    delta0 = B*epsilon
    lam_min = B*(Y-2-arb(B).log())
    # Rational outward strip, not an arb midpoint chosen inside the old ball.
    wlo, whi = F('0.20352429617929554123'), F('0.20892158605324455077')
    ck(arb(old['necessary_terminal_root_strip'][0]) > ball(wlo)
       and arb(old['necessary_terminal_root_strip'][1]) < ball(whi),
       'outward_existing_native_root_strip')
    normal = lambda w: B*(5*w-1)/(q+q0*w)
    residual = lambda w: (5*w-1)/(1-4*w)
    A, R = normal(wlo), normal(whi)
    ck(F(2, 25) < A < R < F(1, 4), 'normalized_root_strip')
    ck(1-(2*arb.pi()).log()+arb.const_euler()+arb(4).log()-1 > 0,
       'explicit_h_increasing_to_one_quarter')
    ck(delta0 < arb(1)/4 and C < arb(1)/4 and lam_min > 1,
       'same_side_error_and_slope_domain')
    for w in [wlo, whi, F(5, 24), F(1001, 4901)]:
        t, v = normal(w), residual(w)
        ck(t == v/(1+F(Q, B)*v), 'distinct_normalized_and_residual_coordinates')
        ck(F(q, B)+1/t == 1+1/v, 'literal_reciprocal_phase_identity')
        physical = (U0+U1*w)/(q+q0*w)
        alpha = F(5*U0+U1, B)
        ck(B*B*(physical-alpha) == t, 'literal_physical_coordinate')
    cuspw = F(5, 24)
    D = 24*q+5*q0
    ck(wlo < cuspw < whi and residual(cuspw) == F(1, 4),
       'integer_reciprocal_cusp_inside_surviving_cylinder')
    ck(normal(cuspw) == F(B, D) and F(q, B)+1/normal(cuspw) == 5,
       'actual_integer_reciprocal_cusp')
    cusp = F(24*U0+5*U1, D)
    original = (1000*cusp+1)/(2001*cusp+2)
    ck(cusp.denominator == D and D == 4*B+Q,
       'full_physical_cusp_denominator')
    # All tail estimates use the original physical N, not a reciprocal cutoff.
    for delta in [F(1, n**3+1) for n in range(2, 52)]:
        N = (delta.denominator+2*delta.numerator-1)//(2*delta.numerator)
        ck(F(1, 2) <= N*delta < 1, 'literal_physical_N')
        for aa, bb in [(F(1, 10), F(1, 8)), (F(1, 9), F(1, 5))]:
            tau = F(B*B)*delta/(aa*bb)
            ck(F(1, 4*N)/tau == aa*bb/(4*B*B*N*delta),
               'complete_reciprocal_tail_physical_conversion')
            ck(F(1, 4*N)/tau <= bb*bb/(2*B*B),
               'literal_cutoff_tail_bound')
    rb = ball(R)
    lower = (lam_min-delta0-8*C*rb**2)/rb-1-rb**2/(2*arb(B)**2)
    coarse = 4*(lam_min-delta0-C/2)-2
    ck(lower > arb('8.00431490115612e4087') and lower > coarse,
       'stronger_same_side_loggap_bound')
    inherited = arb('3.42656959977568e4086')
    # The common-level identity is centered on the same F(alpha), never a new T0.
    mlo, mhi = map(arb, old['level_bounds'])
    ck(mhi < 0 and mlo < mhi, 'unchanged_negative_fixed_parent_level')
    # Safe envelope constant 49 uses a>2/25,b<1/4,delta0<1/4,C<1/4.
    common_error = F(1, 4)/F(2, 25)**2 + F(1, 4)/(2*F(2, 25))
    common_error += 2*F(1, 4)/F(2, 25)+4*F(1, 4)**2*F(1, 2)/F(2, 25)
    ck(common_error < 49, 'gap_uniform_common_level_error')
    return {
        'input_head': '8679a507ca74dbf2d28cd6e5a982679cb0060fe9',
        'program_sha256': sha(Path(__file__)),
        'source_sha256': sha(ROOT/'r626/refined_source.json'),
        'fixed_level_sha256': sha(ROOT/'r626/fixed_fifth_level.json'),
        'normalized_root_lower': st(ball(A)),
        'normalized_root_upper': st(rb),
        'lambda_lower': st(lam_min),
        'same_side_loggap_lower': st(lower.lower()),
        'coarse_loggap_lower': st(coarse.lower()),
        'improvement_factor_over_inherited': st(lower/inherited),
        'common_level_secant_error_bound': 49,
        'cusp_w': '5/24', 'cusp_residual_v': '1/4',
        'cusp_reciprocal_beta': 5,
        'cusp_physical_denominator_digits': len(str(D)),
        'original_H_at_cusp_denominator_digits': len(str(original.denominator)),
        'source_allowance_count': 14,
        'physical_realization_verified': False,
        'root_pair_constructed': False, 'original_pair_excluded': False,
        'literal_N_replaced': False, 'fixed_T0_changed': False,
        'Lean_acceptance_claimed': False, 'verified_metric_delta': 0,
    }


if __name__ == '__main__':
    finite_controls()
    result = actual_input()
    result['assertions'] = dict(COUNT)
    result['total_assertions'] = sum(COUNT.values())
    (HERE/'coupled_same_side.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))
