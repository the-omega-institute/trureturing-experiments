"""Finite support for the complete ninth reciprocal return.

Infinite physical realization and original-pair exclusion remain unproved.
Exact algebra and directed finite arithmetic do not constitute Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx
import sympy as sy

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'


def ck(value, name):
    assert value, name
    COUNTS[name] += 1


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT / p).read_text())
def ab(q):
    q = Q(q)
    return arb(q.numerator) / q.denominator
def st(v): return v.str(160, more=True)


def symbolic():
    J, H = sy.symbols('J H', positive=True)
    T = 2+1/J
    U = 1+1/T
    S = 11+1/U
    R = 2+1/S
    V = 1+1/R
    W = 1+1/V
    v = 2+1/W
    A = (181+470*H)*J+(62+161*H)
    ns = [470*J+161, 181*J+62, 108*J+37, 73*J+25,
          35*J+12, 3*J+1, 2*J+1, J, sy.Integer(1)]
    t = ns[0]/A
    P, p0, ph = sy.symbols('P p0 ph')
    gs = sy.symbols('g0:8')
    ints = [sy.symbols(f'J{i}_1 J{i}_2') for i in range(9)]
    value = ph
    for j in reversed(range(8)):
        r = ns[j+1]/ns[j]
        J1, J2 = ints[j+1]
        value = p0+gs[j]+r**3*value-6*J2+2*r*J1
    I1, I2 = ints[0]
    Z = P-t**3*value+6*I2-2*t*I1
    expanded = A**3*P+6*A**3*I2-2*ns[0]*A**2*I1
    for j in range(8):
        J1, J2 = ints[j+1]
        expanded += -ns[j]**3*(p0+gs[j])+6*ns[j]**3*J2-2*ns[j+1]*ns[j]**2*J1
    identity = A**3*Z-expanded+ph
    atoms = [P, p0, ph, *gs, *(x for pair in ints for x in pair)]
    for atom in atoms:
        ck(sy.cancel(sy.diff(identity, atom)) == 0, 'complete_return_each_coefficient')
    ck(identity.subs(dict.fromkeys(atoms, 0)) == 0, 'complete_return_constant')
    ck(sy.cancel(t-v/(1+H*v)) == 0, 'literal_original_t')
    ck(sy.cancel(J*T*U*S*R*V*W*(1+H*v)-A) == 0, 'complete_cubic_multiplier')
    ck(sy.cancel(sy.diff(t, J)+1/A**2) == 0, 'negative_physical_orientation')
    for integral in [x for pair in ints for x in pair]:
        ck(sy.cancel(sy.diff(expanded, integral)) != 0, 'eighteen_nonzero_integral_coefficients')
    ck(sy.diff(expanded, p0) == -sum(n**3 for n in ns[:-1]), 'eight_raw_offsets_retained')

    K, g, J1, J2 = [sy.Function(n) for n in ('K7', 'g', 'J1', 'J2')]
    raw = J**3*(K(T)-p0-g(1/J))+6*J**3*J2(1/J)-2*J**2*J1(1/J)
    derivative = sy.diff(raw, J)
    kp, gp, pv = sy.symbols('kp gp pv')
    replace = {sub: {K: kp, g: gp, J1: pv/J, J2: pv/J**2}[sub.expr.expr.func]
               for sub in derivative.atoms(sy.Subs)}
    expected = (3*J**2*K(T)-J*kp-3*J**2*(p0+g(1/J))+J*gp
                +18*J**2*J2(1/J)-4*J*J1(1/J)-4*pv/J)
    ck(sy.cancel(derivative.xreplace(replace)-expected) == 0, 'actual_supplier_no_Phi_derivative')
    ck(sy.cancel(J*((62+161*H)*T+(57+148*H))-A) == 0,
       'negative_variable_lambda_coefficient')

    l, u = sy.symbols('l u', positive=True)
    af = lambda x: (181+470*H)*x+(62+161*H)
    vf = lambda x: (470*x+161)/(181*x+62)
    Vf = lambda x: (108*x+37)/(73*x+25)
    Sf = lambda x: (35*x+12)/(3*x+1)
    Tf = lambda x: 2+1/x
    Uf = lambda x: 1+1/Tf(x)
    Rf = lambda x: 2+1/Sf(x)
    Wf = lambda x: 1+1/Vf(x)
    tf = lambda x: (470*x+161)/af(x)
    xi = lambda x: Tf(x)*Sf(x)*vf(x)*Vf(x)
    f8 = (xi(l)/xi(u))**3*af(u)**2/af(l)
    pairs = [(1/vf(l), 1/vf(u)), (vf(u)-2, vf(l)-2),
             (Wf(l)-1, Wf(u)-1), (Vf(u)-1, Vf(l)-1),
             (Rf(l)-2, Rf(u)-2), (Sf(u)-11, Sf(l)-11),
             (Uf(l)-1, Uf(u)-1), (1/u, 1/l)]
    joint = tf(l)/tf(u)**2
    for lo, hi in pairs:
        joint *= hi/lo**2
    ck(sy.factor(joint-f8) == 0, 'exact_correlated_joint_factor')
    for fun, denom in [(Sf, lambda x: 3*x+1), (vf, lambda x: 181*x+62),
                       (Vf, lambda x: 73*x+25), (Tf, lambda x: x)]:
        ck(sy.cancel(fun(l)-fun(u)-(u-l)/(denom(l)*denom(u))) == 0,
           'all_four_xi_factors_strictly_decrease')
    epsilon = sy.Symbol('epsilon', positive=True)
    ck(sy.cancel(sy.limit(f8.subs(u, l+epsilon), epsilon, 0)-af(l)) == 0,
       'diagonal_limit_for_sharp_geometric_infimum')

    eps = sy.symbols('epsilon0:9')
    cs = sy.symbols('c0:8')
    transport = sum((-1)**i*sy.prod(cs[:i])*(eps[i]+cs[i]*eps[i+1]) for i in range(8))
    ck(sy.expand(transport-eps[0]+sy.prod(cs)*eps[8]) == 0,
       'seven_intermediate_errors_cancel_negative_endpoint')
    p, f, Ac, M, a, b, E0 = sy.symbols('p f Ac M a b E0')
    qs, gg, ee = sy.symbols('q2:9'), sy.symbols('g1:9'), sy.symbols('e1:9')
    def couple(first):
        z = first+p*(gg[0]+ee[0])
        for i, qx in enumerate(qs, 2):
            z = qx*(z+(-1)**(i+1)*(gg[i-1]+ee[i-1]))
        return z
    first, second = couple(f*Ac), couple(p*(-M/a**2-E0))
    ck(sy.cancel((first-second).subs(f, p*b/a**2).subs(M, -b*Ac-a*a*E0)) == 0,
       'both_original_root_equations_same_fixed_level')
    ck(sy.diff(first, Ac) == f*sy.prod(qs), 'negative_returned_secant_leading_sign')


def main():
    symbolic()
    ctx.prec = 60000
    paths = ('r519/input.json', 'r519/smooth.json', 'r558/joint_supplier.json',
             'r611/native_child.json', 'r645/refined_source.json', 'r645/fixed_parent_level.json')
    inp, sm, phy, native, src, band = [read(p) for p in paths]
    ck(sha(ROOT/paths[0]) == FIXED == src['input_sha256'], 'literal_original_input')
    ck(sha(ROOT/paths[4]) == band['source_sha256'], 'source_bound_to_actual_band')
    ck(len(src['error_components']) == 20, 'all_twenty_analytic_allowances')
    for val in src['error_components'].values():
        ck(arb(val) > 0, 'every_allowance_positive')
    ck((src['K_bits'], src['B_bits'], src['h'], src['strip_half_width']) ==
       (488, 504, '1/360', '3*pi/8'), 'actual_refined_source_cutoffs')
    ck(src['old_coarse_complete_source_unioned_into_fine'] is False and
       src['full_infinite_source_tail_retained'] is True, 'only_new_source_union_full_infinite_tail')
    ck(sm['smooth_floor_places'] == 4037, 'unchanged_smooth_floor')
    ck(src['reverse_conversion_explicit_radius'] == read('r643/refined_source.json')['reverse_conversion_explicit_radius'],
       'inherited_reverse_conversion_allowance')
    cc = native['centers'][-1]
    q, q0 = int(cc['q']), int(cc['qprev'])
    U0 = int(Q(*map(int, cc['r']))*q)
    U1 = (U0*q0+1)//q
    B = 5*q+q0
    H = Q(34*q+7*q0, B)
    D6, P6 = 5317*q+1093*q0, 5317*U0+1093*U1
    D7, P7 = 5784*q+1189*q0, 5784*U0+1189*U1
    D8, P8 = 2*D7+D6, 2*P7+P6
    ck(U1*q-U0*q0 == 1 and P8*D7-P7*D8 == -1, 'full_negative_physical_chart')
    ck(6 < H < 7, 'actual_fixed_H_domain')
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    scale = arb(10)**4037
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in sm['Green_error_components']), arb(0)).upper())
    analytic = sum((arb(v).upper() for v in src['error_components'].values()), arb(0))
    source = (arb(src['finite_grid'])+arb(0, analytic.upper())).union(arb(src['complete_source']))
    def level(x):
        d = ab(x-yc)
        transport = abs(d)*(arb(31)/2-abs(d).log())
        ck(-1 < arb(sm['original_window_coordinate'])+Y*d < 1, 'original_fixed_T0_window')
        return smooth-source+Y*d+arb(0, green)+arb(0, transport.upper())
    alpha = Q(5*U0+U1, B)
    fa = level(alpha)
    Q0 = 4*q+q0
    E2 = 2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo = (-fa.upper()-2*E2)*arb(B)**2/Y
    thi = (-fa.lower()+2*E2)*arb(B)**2/Y
    tof = lambda t: (148-(57+148*ab(H))*t)/((62+161*ab(H))*t-161)
    Tl, Tu = tof(tlo), tof(thi)
    jl, ju = 1/(Tu-2), 1/(Tl-2)
    inverse = lambda t: (161-(62+161*ab(H))*t)/((181+470*ab(H))*t-470)
    ck(jl.overlaps(inverse(thi)) and ju.overlaps(inverse(tlo)), 'direct_inverse_of_original_t')
    ck(Tl.overlaps(arb(band['actual_T_band'][0])) and Tu.overlaps(arb(band['actual_T_band'][1])),
       'actual_band_rebuilt_from_complete_source_union')
    L, U = Q('2.09815704928085'), Q('2.11083912407961')
    ck(ab(L) < jl < ju < ab(U) and 2 < L < U < 3, 'outward_ninth_cell')
    A = lambda x: (181+470*H)*x+(62+161*H)
    tf = lambda x: (470*x+161)/A(x)
    vf = lambda x: (470*x+161)/(181*x+62)
    Vf = lambda x: (108*x+37)/(73*x+25)
    Sf = lambda x: (35*x+12)/(3*x+1)
    Tf = lambda x: 2+1/x
    Uf = lambda x: 1+1/Tf(x)
    Rf = lambda x: 2+1/Sf(x)
    Wf = lambda x: 1+1/Vf(x)
    pairs = lambda l, u: [(1/vf(l), 1/vf(u)), (vf(u)-2, vf(l)-2),
        (Wf(l)-1, Wf(u)-1), (Vf(u)-1, Vf(l)-1),
        (Rf(l)-2, Rf(u)-2), (Sf(u)-11, Sf(l)-11),
        (Uf(l)-1, Uf(u)-1), (1/u, 1/l)]
    pairs_bound = pairs(L, U)
    factors = [hi/lo**2 for lo, hi in pairs_bound]
    pmax, q2, q3, q4, q5, q6, q7, q8 = factors
    Astar, tmax = A(L), tf(L)
    C = arb.pi()**2/48
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    lam0 = arb(B)*(Y-2-arb(B).log())
    delta = 5*arb(B)/Y
    ck(c-ab(tmax).log()-1+ab(tmax)/B > 0, 'original_hsec_nonnegative')
    lower_bounds = [-1, None, 0, None, -2, None, -1, None]
    upper_bounds = [None, 1, None, 1, None, 1, None, 1]
    for (lo, hi), low, high in zip(pairs_bound, lower_bounds, upper_bounds):
        ck(0 < lo < hi, 'ordered_positive_reciprocal_pair')
        if low is not None:
            ck(ab(lo).log()+1-c-ab(hi) > low, 'oriented_g_secant_lower')
        if high is not None:
            ck(ab(hi).log()+1-c-ab(lo) < high, 'oriented_g_secant_upper')
        ck(8*C*ab(hi)**2 < 1, 'every_complete_centered_remainder_below_one')
    debit6 = ab(q6)*(ab(q5)*(ab(q4)*(ab(q3)*(2*ab(q2)*(ab(pmax)+1)+1)+2)+3)+2)
    debit7 = ab(q7)*(debit6+2)
    debit = ab(q8)*(debit7+2)
    tail = 1/(2*arb(B)**2*ab(Astar)**2)
    bound = ab(Astar)*(lam0-delta-8*C*ab(tmax)**2)-debit-1-tail
    inherited = arb(band['inherited_gap_log_lower'])
    ck(bound > inherited, 'strictly_stronger_necessary_gap')
    ck((arb(3).log()+abs(c)+arb(1)/4)/2 < 2, 'full_g_bound_third_to_half')
    ck(arb(3).log()+1+abs(c)+arb(1)/2 < 3, 'full_gprime_bound_third_to_half')
    derivative_debit = 9+3*8388608+63+9+2
    ck(derivative_debit == 25165907 < 33554432, 'complete_actual_K8_derivative_debit')
    ck(ab(Astar)*lam0 > 33554432, 'actual_K8_strictly_decreases_between_same_roots')
    # The joint two-root secant is stronger than the supplier-only secant.
    ck(33554432-debit-ab(Astar)*(delta+8*C*ab(tmax)**2) > 0,
       'two_root_bound_beats_supplier_only_after_leading_cancellation')
    phys = lambda x: (P8*x+P7)/(D8*x+D7)
    xi = lambda x: Tf(x)*Sf(x)*vf(x)*Vf(x)
    for i in range(1, 18):
        lo = L+(U-L)*Q(i, 20)
        for j in range(i+1, 20):
            hi = L+(U-L)*Q(j, 20)
            a, b = tf(hi), tf(lo)
            pp = pairs(lo, hi)
            qs = [v/u**2 for u, v in pp]
            f8 = b/a**2
            for x in qs: f8 *= x
            fact = (xi(lo)/xi(hi))**3*A(hi)**2/A(lo)
            ck(f8 == fact and f8 > A(hi) > Astar, 'correlated_factor_strict_geometric_bound')
            ck(all(x < m for x, m in zip(qs, factors)), 'all_eight_finite_factor_bounds')
            gap = phys(lo)-phys(hi)
            ck(gap > 0 and B*B*gap == b-a, 'same_original_negative_physical_gap')
            ck(hi-lo == gap*(D8*lo+D7)*(D8*hi+D7), 'full_denominator_gap')
            prod = Q(1)
            cp = Q(1)
            lp = Q(1)
            for u, v in pp:
                prod *= u*v
                cp *= u*u/v
                lp *= u**3
            ck(hi-lo == (b-a)/(a*b*prod), 'all_eight_reciprocal_gap_factors')
            N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1, 2) <= N*gap < 1, 'literal_original_N')
            tail0 = a*b/(4*B*B*N*gap)
            tail8 = tail0*prod
            ck(tail8 == 1/(4*N*(hi-lo)) and ab(tail8) < tail, 'complete_original_N_endpoint_tail')
            ck(tail0+cp*tail8 == a*b*(1+lp)/(4*B*B*N*gap),
               'endpoint_debit_after_seven_signed_cancellations')
    parentJ = Q(21, 10)
    ck(L < parentJ < U, 'next_parent_is_interior')
    for d in range(1, 10):
        ck(not any(L < Q(n, d) < U for n in range(2*d, 3*d+1)), 'least_parent_denominator')
    parent = phys(parentJ)
    DD, p = 21*D8+10*D7, 21*P8+10*P7
    native_w = Q(84781, 412425)
    ck(parent == Q(p, DD) and DD == 412425*q+84781*q0,
       'next_parent_native_X_84781_over_412425')
    ck(parent == (U0+U1*native_w)/(q+q0*native_w), 'next_parent_original_unimodular_numerator')
    inv = 19*D8+9*D7
    ck(p*inv % DD == 1, 'literal_next_parent_modular_inverse')
    for xx in (L, (L+parentJ)/2, (parentJ+U)/2, U):
        eps = xx-parentJ
        scaled = DD*DD*(phys(xx)-parent)
        ck(scaled == -100*eps/(1+Q(10*D8, DD)*eps), 'both_parent_displacement_branches')
        ck(Q(inv, DD)+1/scaled == Q(9, 10)-1/(100*eps), 'complete_next_parent_reciprocal_phase')
    value = level(parent)
    dp = 5*arb(DD)/Y
    Up = arb(DD)*(Y-2-5/Y-arb(DD).log())+2*arb(DD).log()-c-1
    Kp = -2*arb(DD).log()+c+arb(2).log()+dp+1
    window = Up+(2*arb(DD)).log()-(Up+Kp).log()
    ck(dp < arb(1)/4 and Up+Kp > 1, 'complete_next_parent_straddle_domain')
    radius = value.rad().upper()
    center = value.mid()
    improvement = (radius-abs(center))/2
    largest = max((arb(v).upper(), key) for key, v in src['error_components'].items())
    # A symmetric independent-radius diagnostic, not an infinite-source theorem.
    one_radius_obstruction = bool(value.contains(0) and improvement > largest[0])
    left_debit = arb(src['error_components']['second_odd_left'])
    ck(largest[1] == 'second_odd_left' and left_debit > improvement,
       'largest_single_debit_is_not_obstructed_in_radius_model')
    for key, debit_value in src['error_components'].items():
        if key != 'second_odd_left':
            ck(arb(debit_value) < improvement, 'all_other_single_analytic_components_obstructed')
    ck(arb(src['finite_grid']).rad() < improvement, 'finite_radius_alone_is_obstructed')
    next_indices = list(range(-121343, -120624, 2))
    ck(len(next_indices) == 360 and next_indices[0] == -121343 and next_indices[-1] == -120625,
       'next_bank_is_exactly_360_omitted_odd_nodes')
    ck(all(j % 2 for j in next_indices) and Q(-120623+121343, 360) == 2,
       'next_bank_preserves_odd_lattice_and_two_log_units')
    new_left_upper = (-arb(2)).exp()*left_debit
    # L(t) has nonnegative t,t²,t³ coefficients, hence L(e^-2 t)<=e^-2 L(t).
    ck(new_left_upper < left_debit-improvement,
       'next_complete_tail_clears_best_case_single_component_threshold')
    out = {
        'scope': 'conditional complete eighteen-integral return; original-pair exclusion unproved',
        'program_sha256': sha(Path(__file__)), 'input_sha256': FIXED,
        'supplier_sha256': {p: sha(ROOT/p) for p in paths},
        'safe_J_band': [str(L), str(U)], 'actual_J_band': [st(jl.lower()), st(ju.upper())],
        'sharp_joint_lambda_coefficient': st(ab(Astar)), 'finite_joint_debit': st(debit),
        'necessary_gap_log_lower': st(bound.lower()), 'gain_over_inherited': st(bound/inherited),
        'literal_N_tail_upper': st(tail.upper()), 'K8_derivative_error_bound': 33554432,
        'complete_K8_derivative_debit': derivative_debit,
        'next_actual_parent_J': str(parentJ), 'next_actual_parent_native_w': str(native_w),
        'next_parent_modular_inverse_native': str(inv),
        'parent_physical_denominator_digits': len(str(DD)),
        'parent_original_H_denominator_digits': len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
        'same_T0_parent_level_bounds': [st(value.lower()), st(value.upper())],
        'parent_level_contains_zero': value.contains(0), 'parent_straddle_log_window_lower': st(window.lower()),
        'actual_finite_radius': st(arb(src['finite_grid']).rad()),
        'largest_analytic_component': [largest[1], st(largest[0])],
        'single_radius_separation_threshold': st(improvement),
        'single_component_signed_refinement_obstructed': one_radius_obstruction,
        'next_omitted_odd_bank': [-121343, -120625, 2, 360],
        'next_complete_left_tail_universal_upper': st(new_left_upper),
        'next_best_case_left_tail_threshold': st(left_debit-improvement),
        'error_components_sha256': hashlib.sha256(json.dumps(src['error_components'], sort_keys=True).encode()).hexdigest(),
        'all_twenty_allowances_retained': True, 'fixed_T0_changed': False, 'literal_N_changed': False,
        'integral_terms': 18, 'raw_offsets': 8, 'original_pair_excluded': False,
        'physical_realization_verified': False, 'Lean_acceptance_claimed': False, 'verified_metric_delta': 0,
        'assertions': dict(COUNTS), 'total_assertions': sum(COUNTS.values())}
    (HERE/'eighteen_integral_return.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k: out[k] for k in ('actual_J_band', 'sharp_joint_lambda_coefficient',
        'finite_joint_debit', 'necessary_gap_log_lower', 'gain_over_inherited',
        'same_T0_parent_level_bounds', 'parent_level_contains_zero',
        'single_component_signed_refinement_obstructed', 'total_assertions')}, indent=2))


if __name__ == '__main__':
    main()
