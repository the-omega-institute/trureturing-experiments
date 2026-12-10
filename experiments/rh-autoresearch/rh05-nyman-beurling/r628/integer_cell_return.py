"""Finite algebra and directed physical-data controls for integer-cell returns.

The infinite BBLS identity and physical reconstruction are explicit premises.
These checks neither construct original roots nor claim Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx
import sympy as s

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNT = Counter()


def ck(value, label):
    assert value, label
    COUNT[label] += 1


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(name):
    return json.loads((ROOT/name).read_text())


def ab(x):
    x = F(x)
    return arb(x.numerator)/x.denominator


def st(x):
    return x.str(100, more=True)


def exact_operator():
    # Complete reciprocal-tail transport, including BOTH lower integral tails.
    r, theta = s.symbols('r theta', positive=True)
    for j in range(9):
        # Phi(theta+1/t)=t^j; constant j=0 tests the centering cancellation.
        G = r**(-j-2)*(1-s.Rational(6, j+3)+s.Rational(2, j+2))
        Phi = r**(-j)
        J4 = r**(-j-3)/(j+3)
        J3 = r**(-j-2)/(j+2)
        ck(s.simplify(G-(Phi/r**2-6*r*J4+2*J3)) == 0,
           'complete_operator_reciprocal_transport')
        ck(s.simplify(s.diff(G, r, 2)-s.diff(Phi, r, 2)/r**2) == 0,
           'complete_operator_second_derivative_cancellation')
    # Exact correlated secant for the denominator-one return.
    for j in range(8):
        I1 = lambda t: t**(j+2)/F(j+2)
        I2 = lambda t: t**(j+3)/F(j+3)
        R = lambda t: t**(j+3)-6*I2(t)+2*t*I1(t)
        for x, y in [(F(1, 101), F(1, 99)), (F(1, 7), F(2, 7)),
                     (F(2, 5), F(1, 2)), (F(8, 9), F(1))]:
            d = y-x
            K = ((x*x+x*y+y*y)*y**j+2*I1(x)
                 +(-6*(I2(y)-I2(x))+2*y*(I1(y)-I1(x)))/d)
            ck((R(y)-R(x))/d == x**3*(y**j-x**j)/d+K,
               'correlated_cell_operator_secant')
            ck(abs(K) <= F(8, 3)*(x*x+x*y+y*y) <= 8*y*y,
               'cell_remainder_bound_uniform_in_gap')
    v = s.symbols('v', real=True)
    primitive = v*v*(1-v)**2/12
    ck(s.expand(s.diff(primitive, v, 2)-(v*v-v+s.Rational(1, 6))) == 0,
       'nonnegative_fourth_Bernoulli_primitive')
    for end in [0, 1]:
        ck(primitive.subs(v, end) == s.diff(primitive, v).subs(v, end) == 0,
           'primitive_and_derivative_continuous_at_integer')
    # Sharp L1 bound for the complete centered denominator-one remainder.
    weight = 2*v-6*v*v
    l1 = s.integrate(weight, (v, 0, s.Rational(1, 3)))
    l1 -= s.integrate(weight, (v, s.Rational(1, 3), 1))
    ck(l1 == s.Rational(29, 27) and 1+l1 == s.Rational(56, 27),
       'complete_cubic_remainder_constant')
    # The lobe maximum is an analytic maximization, not tiny-exponential sampling.
    H, u = s.symbols('H u', positive=True)
    f = u*(-s.log(u)-H+1)
    ck(s.simplify(s.diff(f, u).subs(u, s.exp(-H))) == 0,
       'exponential_lobe_stationary_point')
    ck(s.simplify(f.subs(u, s.exp(-H))-s.exp(-H)) == 0
       and s.diff(f, u, 2) == -1/u,
       'global_exponential_lobe_maximum')
    # The two tails use the literal physical N, including endpoint equality.
    for den in range(3, 54):
        Delta = F(1, den**3+1)
        N = (Delta.denominator+2*Delta.numerator-1)//(2*Delta.numerator)
        ck(F(1, 2) <= N*Delta < 1, 'literal_physical_cutoff')
        for x, y in [(F(1, 5), F(1, 4)), (F(2, 5), F(3, 5)),
                     (F(1, 7), F(1))]:
            a, b, B = F(1, 10), F(1, 5), 101
            tau = B*B*Delta/(a*b)
            tau_next = tau/(x*y)
            tail, tail_next = 1/(4*N*tau), 1/(4*N*tau_next)
            ck(tail_next == x*y*tail,
               'same_N_full_reciprocal_tail')
            ck(tail+x*x/y*tail_next == (1+x**3)*a*b/(4*B*B*N*Delta),
               'complete_two_source_tail_after_signed_return')


def physical_input():
    ctx.prec = 16384
    previous = read('r627/coupled_same_side.json')
    old = read('r626/fixed_fifth_level.json')
    source = read('r626/refined_source.json')
    ck(previous['program_sha256'] == sha(ROOT/'r627/coupled_same_side.py')
       and previous['fixed_level_sha256'] == sha(ROOT/'r626/fixed_fifth_level.json'),
       'previous_return_and_same_level_binding')
    ck(old['source_sha256'] == sha(ROOT/'r626/refined_source.json'),
       'complete_original_source_binding')
    for name, digest in old['supplier_sha256'].items():
        ck(sha(ROOT/name) == digest, 'unchanged_physical_supplier_hash')
    ck(len(source['error_components']) == 14
       and all(arb(x) > 0 for x in source['error_components'].values()),
       'all_fourteen_nonzero_debits_retained')
    native = read('r611/native_child.json')['centers'][-1]
    q, q0 = int(native['q']), int(native['qprev'])
    U0 = int(F(*map(int, native['r']))*q)
    U1 = (U0*q0+1)//q
    B, P = 5*q+q0, 5*U0+U1
    theta = F(q, B)
    hparent = (P*q-1)//B
    ck(U1*q-U0*q0 == 1 and P*q-B*hparent == 1,
       'same_unimodular_physical_chart')
    Y = arb(read('r558/joint_supplier.json')['physical'][
        'fresh_Y_ball_absolute_precision_retained'])
    lambda0 = B*(Y-2-arb(B).log())
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    C, delta0 = arb.pi()**2/48, 5*B/Y
    # This bounds every complete regular increment in a cusp collar by 2|s|.
    regular = c+arb(F(25, 2).numerator).log()-arb(2).log()-1+arb(1)/4
    regular += delta0+8*C/16
    ck(c > -arb(1)/3 and c < -arb(1)/4 and regular < 2,
       'complete_cusp_regular_Lipschitz_constant_two')
    kappa1 = arb(56)*C/27
    ck(c+arb(1)/4+kappa1/4 < 1
       and arb(2).log()+c-kappa1/4 > 0,
       'two_sided_cusp_log_envelope_signs')
    wlo, whi = F('0.20352429617929554123'), F('0.20892158605324455077')
    norm = lambda w: B*(5*w-1)/(q+q0*w)
    a, b = norm(wlo), norm(whi)
    beta_lo, beta_hi = theta+1/b, theta+1/a
    ck(F(9, 2) < beta_lo < 5 < 11 < beta_hi < 12,
       'actual_integer_cusps_five_through_eleven')
    # T is a lower bound only; compare logarithms to prove tau<1/2.
    T = arb(previous['same_side_loggap_lower'])
    ck(T > 2*arb(B).log()+ab(F(25, 2)**2).log()+arb(2).log(),
       'at_most_one_integer_crossing_from_original_gap_barrier')
    mlo, mhi = map(arb, old['level_bounds'])
    rows = []
    for k in range(5, 12):
        D = k*B-q
        tk, wk = F(B, D), F(k, 5*k-1)
        physical = F(k*P-hparent, D)
        ck(norm(wk) == tk and theta+1/tk == k and wlo < wk < whi,
           'actual_integer_cusp_and_original_cylinder')
        ck(physical == F(P, B)+tk/(B*B) and physical.denominator == D,
           'literal_full_physical_cusp_denominator')
        for rr in [F(-1, 3), F(1, 11), F(1, 3)]:
            t = 1/(F(k)-theta+rr)
            ck(F(D*D, B*B)*(t-tk) == -rr/(1+F(B, D)*rr),
               'physical_displacement_not_reciprocal_integer')
        r = k-ab(theta)
        # Complete integer tail bound from K''=Phi; no integral is dropped.
        zeta2, zeta4 = arb.pi()**2/6, arb.pi()**4/90
        Glow = zeta2/(6*r*r)-zeta4/(8*r**4)
        Ghigh = zeta2/(6*r*r)+zeta4/(32*r**4)
        ck(Glow > 0 and Ghigh > Glow,
           'complete_integer_operator_positive_interval')
        # Parent-level threshold values. All seven zero thresholds lie in the
        # inherited coarse interval: that enclosure supplies no signed exclusion.
        mstar = -Y/arb(B)**2*ab(tk)
        Q = 4*q+q0
        E2 = 2*(2+arb(Q).log()+5/Y)/arb(Q)**2+8/arb(Q)**3+2/arb(Q)**4
        ck(mlo < mstar-2*E2 and mstar+2*E2 < mhi,
           'coarse_fixed_level_cannot_resolve_integer_parent')
        log_level = (lambda0-2)/ab(tk)+3*arb(B).log()-3*ab(tk).log()
        ck(log_level > arb('8.56626934605039e4087'),
           'conditional_straddle_negative_level_log_lower')
        original = (1000*physical+1)/(2001*physical+2)
        rows.append({'k': k, 't_k': st(ab(tk)), 'w_k': str(wk),
                     'full_physical_denominator_digits': len(str(D)),
                     'original_H_denominator_digits': len(str(original.denominator)),
                     'coarse_level_zero_threshold': st(mstar),
                     'negative_parent_level_log_lower': st(log_level),
                     'complete_integer_operator_bounds': [st(Glow), st(Ghigh)]})
    return {'input_head': '700398bbdd5ea6cbbb801fd5186c0d3f0d4350d8',
            'program_sha256': sha(Path(__file__)),
            'previous_return_sha256': sha(ROOT/'r627/coupled_same_side.json'),
            'source_sha256': sha(ROOT/'r626/refined_source.json'),
            'fixed_level_sha256': sha(ROOT/'r626/fixed_fifth_level.json'),
            'reciprocal_endpoint_bounds': [st(ab(beta_lo)), st(ab(beta_hi))],
            'regular_cusp_Lipschitz_upper': st(regular),
            'integer_parent_data': rows, 'source_allowance_count': 14,
            'literal_N_replaced': False, 'fixed_T0_changed': False,
            'physical_realization_verified': False, 'root_pair_constructed': False,
            'original_pair_excluded': False, 'Lean_acceptance_claimed': False,
            'verified_metric_delta': 0}


if __name__ == '__main__':
    exact_operator()
    result = physical_input()
    result['assertions'] = dict(COUNT)
    result['total_assertions'] = sum(COUNT.values())
    (HERE/'integer_cell_return.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'assertions': result['assertions'],
                      'total_assertions': result['total_assertions'],
                      'parent_count': len(result['integer_parent_data'])}, indent=2))
