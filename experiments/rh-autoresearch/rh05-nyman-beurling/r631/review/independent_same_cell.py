"""Independent finite controls for the complete same-cell return.

Infinite analytic suppliers and original-root existence are not certified.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx
import sympy as s

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
COUNT = Counter()


def ck(v, name):
    assert v, name
    COUNT[name] += 1


def read(p):
    return json.loads((ROOT / p).read_text())


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def ball(q):
    q = Q(q)
    return arb(q.numerator) / q.denominator


def st(x):
    return x.str(120, more=True)


def exact_controls():
    c = s.Symbol('c', real=True)
    v, theta = s.symbols('v theta', positive=True)
    M, lam, ht, et, P0, gv, Pv, A1, A2, I1, I2 = s.symbols(
        'M lam ht et P0 gv Pv A1 A2 I1 I2')
    dd = 1+(7-theta)*v
    tt = v/dd
    # Reciprocity is an assumed exact analytic input, not numerically proved.
    inner_phi = P0+gv+Pv/v**3-6*A2+2*A1/v
    ZZ = M+lam*tt+ht+et-(tt**3*inner_phi-6*I2+2*tt*I1)
    KK = (dd**3*(M+lam*tt+ht+et)-v**3*(P0+gv)
          +6*v**3*A2-2*v*v*A1+6*dd**3*I2-2*v*dd**2*I1)
    ck(s.cancel(dd**3*ZZ-KK+Pv) == 0,
       'complete_cubic_Mobius_source_identity_all_four_integrals')
    ck(s.simplify(s.diff(dd**3*ZZ, Pv)) == -1,
       'literal_new_Phi_coefficient_is_minus_one')
    BB = s.Integer(101)
    for i in range(1, 9):
        a, b = s.Rational(i, 97), s.Rational(i + 1, 71)
        d = b - a
        tau = d / (a * b)
        for k in range(6):
            G = lambda t: t**k
            I1 = lambda t: t**(k + 2) / (k + 2)
            I2 = lambda t: t**(k + 3) / (k + 3)
            R = lambda t: t**3 * G(t) - 6 * I2(t) + 2 * t * I1(t)
            W = lambda t: -6 * I2(t) + 2 * t * I1(t)
            J = lambda t: W(t) / t
            h = lambda t: t * (c - s.log(t)) + t*t/(2*BB)
            e = lambda t: t*t/1000
            K = ((a*a + a*b + b*b)*G(b) + 2*I1(a)
                 + (-6*(I2(b)-I2(a)) + 2*b*(I1(b)-I1(a)))/d)
            ck(s.expand((R(b)-R(a))/d-a**3*(G(b)-G(a))/d-K) == 0,
               'complete_outer_operator_correlated_identity')
            lam = s.expand(-(h(b)-h(a)+e(b)-e(a)-R(b)+R(a))/d)
            M = s.expand(-lam*a-h(a)-e(a)+R(a))
            SS = (G(a)-G(b))/tau
            rhs = -b/a**2*(lam+(h(b)-h(a))/d+(e(b)-e(a))/d-K)
            ck(s.expand(SS-rhs) == 0, 'original_two_root_slope_elimination')
            E0 = b/a*(s.log(b/a)/d-1/(2*BB)
                 -(e(b)/b-e(a)/a)/d+(a+b)*G(b)+(J(b)-J(a))/d)
            ck(s.simplify(s.expand(SS-M/a**2-E0)) == 0,
               'same_actual_level_elimination')
    for i in range(1, 10):
        x, y = s.Rational(31+i, 101), s.Rational(45+i, 101)
        d = y-x
        tau1 = d/(x*y)
        for k in range(7):
            G = lambda t: t**k
            A1 = lambda t: t**(k+2)/(k+2)
            A2 = lambda t: t**(k+3)/(k+3)
            R = lambda t: t**3*G(t)-6*A2(t)+2*t*A1(t)
            g = lambda t: t*(s.log(t)-c)-t*t/2
            K = ((x*x+x*y+y*y)*G(y)+2*A1(x)
                 +(-6*(A2(y)-A2(x))+2*y*(A1(y)-A1(x)))/d)
            source_sec = (g(y)-g(x)+R(y)-R(x))/d
            S1 = (G(x)-G(y))/tau1
            ck(s.expand(source_sec-(g(y)-g(x))/d+x*x/y*S1-K) == 0,
               'complete_inner_reciprocal_return_sign_and_coefficient')
            ck(abs(K) <= 8*y*y, 'inner_full_operator_uniform_gap_bound')
    for theta in [Q(1, 6), Q(1, 5), Q(1, 7)]:
        for i in range(1, 31):
            x, y, r = Q(309+i, 1000), Q(420+i, 1000), Q(464, 1000)
            a, b = 1/(7+y-theta), 1/(7+x-theta)
            coeff = y*b/(x*x*a*a)
            ck(coeff >= 1+(7-theta)/r,
               'joint_endpoint_coefficient_retained_in_lower_bound')
            for n in [1, 7, 101]:
                Delta = Q(1, 2*n+1)
                N = (Delta.denominator+2*Delta.numerator-1)//(2*Delta.numerator)
                tau = Q(101**2)*Delta/(a*b)
                tau1 = tau/(x*y)
                e0, e1 = 1/(4*N*tau), 1/(4*N*tau1)
                ck(Q(1, 2) <= N*Delta < 1, 'literal_original_physical_cutoff')
                ck(e0+x*x/y*e1 == a*b*(1+x**3)/(4*101**2*N*Delta),
                   'both_original_N_tails_combined_without_replacement')


def actual_controls():
    ctx.prec = 60000
    old = read('r630/fixed_seventh_level.json')
    for p, digest in old['supplier_sha256'].items():
        ck(sha(ROOT/p) == digest, 'all_old_supplier_bindings')
    ck(old['source_sha256'] == sha(ROOT/'r630/refined_source.json'),
       'same_complete_original_source')
    src = read('r630/refined_source.json')
    ck(len(src['error_components']) == 14
       and all(arb(z)>0 for z in src['error_components'].values()),
       'all_fourteen_analytic_allowances_nonzero_and_retained')
    cc = read('r611/native_child.json')['centers'][-1]
    q, q0 = int(cc['q']), int(cc['qprev'])
    U0 = int(Q(*map(int, cc['r']))*q)
    U1 = (U0*q0+1)//q
    B, P = 5*q+q0, 5*U0+U1
    D7, P7 = 34*q+7*q0, 34*U0+7*U1
    D, pp = B+3*D7, P+3*P7
    inv = D-D7
    theta = Q(q, B)
    ck(U1*q-U0*q0 == 1 and P7*B-P*D7 == 1,
       'unimodular_original_and_new_charts')
    ck(D == 107*q+22*q0 and pp == 107*U0+22*U1,
       'actual_next_rational_parent')
    ck(inv == 73*q+15*q0 and pp*inv % D == 1,
       'physical_modular_inverse_not_residual_denominator')
    parent = Q(pp, D)
    ell, r = Q('0.30882193407287'), Q('0.46306108735837')
    ck(arb(old['reciprocal_beta_strip'][0]) > 7+ball(ell)
       and arb(old['reciprocal_beta_strip'][1]) < 7+ball(r),
       'outward_current_beta_strip')
    ck(2 < 1/r < 3 < 1/ell < 4, 'only_next_integer_parent_is_three')
    for v in [1/r, Q(11, 4), Q(3), Q(19, 6), 1/ell]:
        w = (7*v+1)/(34*v+5)
        xx = (U0+U1*w)/(q+q0*w)
        ck(xx == (P+P7*v)/(B+D7*v), 'physical_next_chart_exact')
        ck((5*w-1)/(7-34*w) == v, 'literal_residual_not_physical_inversion')
        sn = D*D*(xx-parent)
        ck(sn == (v-3)/(1+Q(D7,D)*(v-3)), 'new_normalized_displacement')
        if v != 3:
            ck(Q(inv, D)+1/sn == 1+1/(v-3),
               'new_reciprocal_phase_with_correct_modular_inverse')
    physical_H = (1000*parent+1)/(2001*parent+2)
    Y = arb(read('r558/joint_supplier.json')['physical'][
        'fresh_Y_ball_absolute_precision_retained'])
    C = arb.pi()**2/48
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    ELL, RR, TH = ball(ell), ball(r), ball(theta)
    R = 1/(7+ELL-TH)
    delta0 = 5*arb(B)/Y
    lam0 = arb(B)*(Y-2-arb(B).log())
    factor = 1+(7-TH)/RR
    inner_g_lower = ELL.log()+1-c-ELL
    ck(inner_g_lower > -1 and 8*C*RR**2 < 1,
       'inner_regular_and_complete_integral_errors_less_than_two')
    bound = factor*(lam0-delta0-8*C*R**2)-2*RR/ELL**2-1-RR**2*R**2/(2*arb(B)**2)
    ck(bound > arb('2.7e4088'), 'improved_literal_physical_loggap_lower_bound')
    deltaD = 5*arb(D)/Y
    lamD = arb(D)*(Y-2-arb(D).log())
    ck(deltaD < arb(1)/4 and c+arb(4).log()-1>0,
       'new_parent_two_sided_cusp_domain')
    # Ratio-free actual-parent window, not an original-root construction.
    U = arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-c-1
    K = -2*arb(D).log()+c+arb(2).log()+deltaD+1
    log_level = U+(2*arb(D)).log()-(U+K).log()
    ck(bound > 2*arb(D).log()+arb(4).log(),
       'inherited_loggap_forces_parent_rho_less_than_one_quarter')
    ck(U+K>1 and log_level > arb('3.8e4088'),
       'same_actual_parent_negative_level_log_window')
    inp, sm = read('r519/input.json'), read('r519/smooth.json')
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    scale = arb(10)**int(sm['smooth_floor_places'])
    ck(sm['smooth_floor_places'] == 4037,
       'same_original_smooth_floor_precision')
    smooth = (arb(2*int(sm['smooth_floor'])+1)/(2*scale)
              +arb(0, (1/(2*scale)).upper()))
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(z).upper() for z in sm['Green_error_components']), arb(0)).upper())
    analytic = sum((arb(z).upper() for z in src['error_components'].values()), arb(0))
    serialized_source = arb(src['complete_source'])
    reconstructed_source = arb(src['finite_grid'])+arb(0, analytic.upper())
    source = serialized_source.union(reconstructed_source)
    ck(source.contains(serialized_source) and source.contains(reconstructed_source),
       'full_serialized_carrier_and_all_allowances_retained')
    dx = ball(parent-yc)
    distance = abs(dx)
    transport = distance*(arb(31)/2-distance.log())
    old_coordinate = arb(sm['original_window_coordinate'])+Y*dx
    ck(-1 < old_coordinate < 1, 'same_original_parent_physical_window')
    parent_level = smooth-source+Y*dx+arb(0, green)+arb(0, transport.upper())
    ck(parent_level.contains(0), 'same_fixed_T0_parent_sign_unresolved')
    return {'scope':'conditional complete same-cell return; finite controls only',
            'program_sha256':sha(Path(__file__)),
            'supplier_sha256':{p:sha(ROOT/p) for p in [
                'r630/fixed_seventh_level.json','r630/refined_source.json',
                'r519/input.json','r519/smooth.json','r558/joint_supplier.json',
                'r611/native_child.json']},
            'next_v_strip':[st(1/RR),st(1/ELL)],
            'next_parent_w':'22/107',
            'physical_denominator_digits':len(str(D)),
            'original_H_denominator_digits':len(str(physical_H.denominator)),
            'coefficient_lower':st(factor),
            'loggap_lower':st(bound.lower()),
            'new_parent_straddle_loggap_lower':st(U.lower()),
            'negative_parent_log_level_lower':st(log_level.lower()),
            'same_fixed_T0_parent_level':st(parent_level),
            'same_fixed_T0_parent_level_bounds':[st(parent_level.lower()),st(parent_level.upper())],
            'parent_level_contains_zero':True,
            'parent_transport_allowance':st(transport),
            'complete_original_Green_allowance':st(green),
            'original_N_unchanged':True,
            'all_fourteen_allowances_retained':True,
            'original_pair_excluded':False,
            'infinite_physical_realization_verified':False,
            'Lean_acceptance_claimed':False}


if __name__ == '__main__':
    exact_controls()
    result = actual_controls()
    result['assertions'] = dict(COUNT)
    result['total_assertions'] = sum(COUNT.values())
    (HERE/'independent_same_cell.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))
