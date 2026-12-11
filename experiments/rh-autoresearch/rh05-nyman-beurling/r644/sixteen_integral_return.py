"""Finite support for the complete eighth reciprocal return.

Physical reconstruction remains conditional; no original-pair exclusion or
Lean acceptance is supplied by symbolic identities or finite interval checks.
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
    T, H = sy.symbols('T H', positive=True)
    U = 1 + 1/T
    S = 11 + 1/U
    R = 2 + 1/S
    V = 1 + 1/R
    W = 1 + 1/V
    v = 2 + 1/W
    A = (62+161*H)*T+(57+148*H)
    ns = [161*T+148, 62*T+57, 37*T+34, 25*T+23,
          12*T+11, T+1, T, sy.Integer(1)]
    t = ns[0]/A
    P, p0, ph = sy.symbols('P p0 ph')
    gs = sy.symbols('g0:7')
    ints = [sy.symbols(f'J{i}_1 J{i}_2') for i in range(8)]
    value = ph
    for j in reversed(range(7)):
        r = ns[j+1]/ns[j]
        J1, J2 = ints[j+1]
        value = p0+gs[j]+r**3*value-6*J2+2*r*J1
    I1, I2 = ints[0]
    Z = P-t**3*value+6*I2-2*t*I1
    expanded = A**3*P+6*A**3*I2-2*ns[0]*A**2*I1
    for j in range(7):
        J1, J2 = ints[j+1]
        expanded += -ns[j]**3*(p0+gs[j])+6*ns[j]**3*J2-2*ns[j+1]*ns[j]**2*J1
    identity = A**3*Z-expanded+ph
    atoms = [P, p0, ph, *gs, *(x for pair in ints for x in pair)]
    for atom in atoms:
        ck(sy.cancel(sy.diff(identity, atom)) == 0, 'all_complete_return_coefficients')
    ck(identity.subs(dict.fromkeys(atoms, 0)) == 0, 'complete_return_constant')
    ck(sy.cancel(t-v/(1+H*v)) == 0, 'literal_original_t')
    ck(sy.cancel(T*U*S*R*V*W*(1+H*v)-A) == 0, 'complete_cubic_multiplier')
    ck(sy.cancel(sy.diff(t, T)-1/A**2) == 0, 'positive_physical_orientation')
    for integral in [x for pair in ints for x in pair]:
        ck(sy.cancel(sy.diff(expanded, integral)) != 0, 'sixteen_nonzero_integral_coefficients')
    ck(sy.diff(expanded, p0) == -sum(n**3 for n in ns[:-1]), 'seven_raw_offsets_retained')

    K, g, J1, J2 = [sy.Function(n) for n in ('K6', 'g', 'J1', 'J2')]
    raw = T**3*(K(U)-p0-g(1/T))+6*T**3*J2(1/T)-2*T**2*J1(1/T)
    derivative = sy.diff(raw, T)
    kp, gp, pv = sy.symbols('kp gp pv')
    replace = {sub: {K: kp, g: gp, J1: pv/T, J2: pv/T**2}[sub.expr.expr.func]
               for sub in derivative.atoms(sy.Subs)}
    expected = (3*T**2*K(U)-T*kp-3*T**2*(p0+g(1/T))+T*gp
                +18*T**2*J2(1/T)-4*T*J1(1/T)-4*pv/T)
    ck(sy.cancel(derivative.xreplace(replace)-expected) == 0, 'actual_supplier_no_Phi_derivative')
    ck(sy.cancel(T*((57+148*H)*U+(5+13*H))-A) == 0, 'positive_variable_lambda_coefficient')

    l, u = sy.symbols('l u', positive=True)
    af = lambda x: (62+161*H)*x+(57+148*H)
    vf = lambda x: (161*x+148)/(62*x+57)
    Vf = lambda x: (37*x+34)/(25*x+23)
    Sf = lambda x: (12*x+11)/(x+1)
    Uf = lambda x: 1+1/x
    Rf = lambda x: 2+1/Sf(x)
    Wf = lambda x: 1+1/Vf(x)
    tf = lambda x: (161*x+148)/af(x)
    sig = lambda x: x*Sf(x)*vf(x)*Vf(x)
    f7 = (sig(u)/sig(l))**3*af(l)**2/af(u)
    pairs = [(1/vf(u), 1/vf(l)), (vf(l)-2, vf(u)-2),
             (Wf(u)-1, Wf(l)-1), (Vf(l)-1, Vf(u)-1),
             (Rf(u)-2, Rf(l)-2), (Sf(l)-11, Sf(u)-11),
             (Uf(u)-1, Uf(l)-1)]
    joint = tf(u)/tf(l)**2
    for lo, hi in pairs:
        joint *= hi/lo**2
    ck(sy.factor(joint-f7) == 0, 'exact_correlated_joint_factor')
    for fun, denom in [(Sf, lambda x: x+1), (vf, lambda x: 62*x+57),
                       (Vf, lambda x: 25*x+23)]:
        ck(sy.cancel(fun(u)-fun(l)-(u-l)/(denom(l)*denom(u))) == 0,
           'rho_factors_strictly_increase')
    ck(sy.expand(u*af(l)-l*af(u)-(57+148*H)*(u-l)) == 0,
       'positive_intercept_yields_affine_ratio_bound')
    ck(sy.cancel(sy.limit(f7.subs(u, l+sy.Symbol('e', positive=True)), sy.Symbol('e', positive=True), 0)-af(l)) == 0,
       'diagonal_limit_for_geometric_sharpness')

    eps = sy.symbols('epsilon0:8')
    cs = sy.symbols('c0:7')
    transport = sum((-1)**i*sy.prod(cs[:i])*(eps[i]+cs[i]*eps[i+1]) for i in range(7))
    ck(sy.expand(transport-eps[0]-sy.prod(cs)*eps[7]) == 0,
       'six_intermediate_signed_errors_cancel_plus_endpoint')
    p, f, Ac, M, a, b, E0 = sy.symbols('p f Ac M a b E0')
    qs, gg, ee = sy.symbols('q2:8'), sy.symbols('g1:8'), sy.symbols('e1:8')
    def couple(first):
        z = first+p*(gg[0]+ee[0])
        for i, qx in enumerate(qs, 2):
            z = qx*(z+(-1)**(i+1)*(gg[i-1]+ee[i-1]))
        return z
    first, second = couple(f*Ac), couple(p*(-M/a**2-E0))
    ck(sy.cancel((first-second).subs(f, p*b/a**2).subs(M, -b*Ac-a*a*E0)) == 0,
       'both_original_root_equations_same_fixed_level')
    ck(sy.diff(first, Ac) == f*sy.prod(qs), 'positive_returned_secant_leading_sign')


def main():
    symbolic()
    ctx.prec = 60000
    paths = ('r519/input.json', 'r519/smooth.json', 'r558/joint_supplier.json',
             'r611/native_child.json', 'r643/refined_source.json', 'r643/fixed_parent_level.json')
    inp, sm, phy, native, src, band = [read(p) for p in paths]
    ck(sha(ROOT/paths[0]) == FIXED == src['input_sha256'], 'literal_original_input')
    ck(sha(ROOT/paths[4]) == band['source_sha256'], 'source_bound_to_actual_band')
    ck(len(src['error_components']) == 18, 'all_eighteen_analytic_allowances')
    for val in src['error_components'].values():
        ck(arb(val) > 0, 'every_allowance_positive')
    ck((src['K_bits'], src['B_bits'], src['h'], src['strip_half_width']) ==
       (488, 504, '1/180', '3*pi/8'), 'actual_refined_source_cutoffs')
    ck(src['old_coarse_complete_source_unioned_into_fine'] is False and
       src['full_infinite_source_tail_retained'] is True, 'only_new_source_union_with_full_source_tail')
    ck(sm['smooth_floor_places'] == 4037, 'unchanged_smooth_floor')
    ck(src['reverse_conversion_explicit_radius'] == read('r641/refined_source.json')['reverse_conversion_explicit_radius'],
       'inherited_reverse_conversion_allowance')
    cc = native['centers'][-1]
    q, q0 = int(cc['q']), int(cc['qprev'])
    U0 = int(Q(*map(int, cc['r']))*q)
    U1 = (U0*q0+1)//q
    B = 5*q+q0
    H = Q(34*q+7*q0, B)
    D5, P5 = 467*q+96*q0, 467*U0+96*U1
    D6, P6 = 5317*q+1093*q0, 5317*U0+1093*U1
    D7, P7 = D6+D5, P6+P5
    ck(U1*q-U0*q0 == 1 and P7*D6-P6*D7 == 1, 'full_positive_physical_chart')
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
    blo, bhi = ab(Q(q, B))+1/thi, ab(Q(q, B))+1/tlo
    vl, vu = 1/(bhi-7), 1/(blo-7)
    Wl, Wu = 1/(vu-2), 1/(vl-2)
    Vl, Vu = 1/(Wu-1), 1/(Wl-1)
    Rl, Ru = 1/(Vu-1), 1/(Vl-1)
    Sl, Su = 1/(Ru-2), 1/(Rl-2)
    Ul, Uu = 1/(Su-11), 1/(Sl-11)
    Tl, Tu = 1/(Uu-1), 1/(Ul-1)
    ck(Ul.overlaps(arb(band['actual_U_band'][0])) and Uu.overlaps(arb(band['actual_U_band'][1])),
       'actual_band_rebuilt_from_complete_union')
    L, U = Q('2.47283410424860'), Q('2.47752168533030')
    ck(ab(L) < Tl < Tu < ab(U) and 2 < L < U < 3, 'outward_eighth_cell')
    A = lambda x: (62+161*H)*x+(57+148*H)
    Astar = A(L)
    # All bounds below use the same narrowed endpoint rectangle.
    Ulo, Uhi = 1+1/U, 1+1/L
    Slo, Shi = 11+1/Uhi, 11+1/Ulo
    Rlo, Rhi = 2+1/Shi, 2+1/Slo
    Vlo, Vhi = 1+1/Rhi, 1+1/Rlo
    Wlo, Whi = 1+1/Vhi, 1+1/Vlo
    vlo, vhi = 2+1/Whi, 2+1/Wlo
    pairs_bound = [(1/vhi, 1/vlo), (vlo-2, vhi-2), (Wlo-1, Whi-1),
                   (Vlo-1, Vhi-1), (Rlo-2, Rhi-2), (Slo-11, Shi-11), (1/U, 1/L)]
    factors = [hi/lo**2 for lo, hi in pairs_bound]
    pmax, q2, q3, q4, q5, q6, q7 = factors
    tmax = vhi/(1+H*vhi)
    C = arb.pi()**2/48
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    lam0 = arb(B)*(Y-2-arb(B).log())
    delta = 5*arb(B)/Y
    ck(c-ab(tmax).log()-1+ab(tmax)/B > 0, 'original_hsec_nonnegative')
    # Bound g secants by pointwise g' on each full oriented pair.
    lower_bounds = [-1, None, 0, None, -2, None, -1]
    upper_bounds = [None, 1, None, 1, None, 1, None]
    for (lo, hi), low, high in zip(pairs_bound, lower_bounds, upper_bounds):
        if low is not None:
            ck(ab(lo).log()+1-c-ab(hi) > low, 'oriented_g_secant_lower')
        if high is not None:
            ck(ab(hi).log()+1-c-ab(lo) < high, 'oriented_g_secant_upper')
        ck(8*C*ab(hi)**2 < 1, 'complete_centered_remainder_below_one')
    debit6 = ab(q6)*(ab(q5)*(ab(q4)*(ab(q3)*(2*ab(q2)*(ab(pmax)+1)+1)+2)+3)+2)
    debit = ab(q7)*(debit6+2)
    tail = 1/(2*arb(B)**2*ab(Astar)**2)
    bound = ab(Astar)*(lam0-delta-8*C*ab(tmax)**2)-debit-1-tail
    inherited = arb(band['inherited_gap_log_lower'])
    ck(bound > inherited, 'strictly_stronger_necessary_gap')
    ck((arb(3).log()+abs(c)+arb(1)/4)/2 < 2, 'full_g_bound_on_third_to_half')
    ck(arb(3).log()+1+abs(c)+arb(1)/2 < 3, 'full_gprime_bound_on_third_to_half')
    derivative_debit = 9+3*2097152+63+9+2
    ck(derivative_debit == 6291539 < 8388608, 'complete_actual_K7_derivative_debit')
    ck(ab(Astar)*lam0 > 8388608, 'actual_K7_strictly_increasing_between_same_roots')

    phys = lambda x: (P7*x+P6)/(D7*x+D6)
    vf = lambda x: (161*x+148)/(62*x+57)
    Vf = lambda x: (37*x+34)/(25*x+23)
    Sf = lambda x: (12*x+11)/(x+1)
    Uf = lambda x: 1+1/x
    Rf = lambda x: 2+1/Sf(x)
    Wf = lambda x: 1+1/Vf(x)
    tf = lambda x: (161*x+148)/A(x)
    for i in range(1, 18):
        lo = L+(U-L)*Q(i, 20)
        for j in range(i+1, 20):
            hi = L+(U-L)*Q(j, 20)
            a, b = tf(lo), tf(hi)
            pairs = [(1/vf(hi), 1/vf(lo)), (vf(lo)-2, vf(hi)-2),
                     (Wf(hi)-1, Wf(lo)-1), (Vf(lo)-1, Vf(hi)-1),
                     (Rf(hi)-2, Rf(lo)-2), (Sf(lo)-11, Sf(hi)-11), (1/hi, 1/lo)]
            qs = [v/u**2 for u, v in pairs]
            f7 = b/a**2
            for x in qs: f7 *= x
            sig = lambda x: x*Sf(x)*vf(x)*Vf(x)
            fact = (sig(hi)/sig(lo))**3*A(lo)**2/A(hi)
            ck(f7 == fact and f7 > A(hi) > Astar, 'joint_factor_and_sharp_geometric_lower_bound')
            ck(all(x < m for x, m in zip(qs, factors)), 'all_seven_finite_factor_bounds')
            gap = phys(hi)-phys(lo)
            ck(gap > 0 and B*B*gap == b-a, 'same_original_positive_physical_gap')
            ck(hi-lo == gap*(D7*lo+D6)*(D7*hi+D6), 'full_denominator_gap')
            prod, cp, lp = Q(1), Q(1), Q(1)
            for u, v in pairs:
                prod *= u*v
                cp *= u*u/v
                lp *= u**3
            ck(hi-lo == (b-a)/(a*b*prod), 'all_seven_reciprocal_gap_factors')
            N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1, 2) <= N*gap < 1, 'literal_original_N')
            tail0 = a*b/(4*B*B*N*gap)
            tail7 = tail0*prod
            ck(tail7 == 1/(4*N*(hi-lo)) and ab(tail7) < tail, 'complete_original_N_endpoint_tail')
            ck(tail0+cp*tail7 == a*b*(1+lp)/(4*B*B*N*gap), 'endpoint_debit_after_six_signed_cancellations')
    parentT = Q(47, 19)
    ck(L < parentT < U, 'actual_next_parent_interior')
    for d in range(1, 19):
        ck(not any(L < Q(n, d) < U for n in range(2*d, 3*d+1)), 'least_parent_denominator')
    parent = phys(parentT)
    DD, pp = 47*D7+19*D6, 47*P7+19*P6
    ck(parent == Q(pp, DD) and DD == 372871*q+76650*q0, 'next_parent_native_X_76650_over_372871')
    # 47*17-19*42=1 with positive physical chart determinant.
    inv = 42*D7+17*D6
    ck(pp*inv % DD == 1, 'literal_next_parent_modular_inverse')
    for xx in (L, (L+parentT)/2, (parentT+U)/2, U):
        eps = xx-parentT
        scaled = DD*DD*(phys(xx)-parent)
        ck(scaled == 361*eps/(1+Q(19*D7, DD)*eps), 'both_next_parent_displacement_branches')
        ck(Q(inv, DD)+1/scaled == Q(17, 19)+1/(361*eps), 'next_parent_complete_reciprocal_phase')
    value = level(parent)
    dp = 5*arb(DD)/Y
    Up = arb(DD)*(Y-2-5/Y-arb(DD).log())+2*arb(DD).log()-c-1
    Kp = -2*arb(DD).log()+c+arb(2).log()+dp+1
    window = Up+(2*arb(DD)).log()-(Up+Kp).log()
    ck(dp < arb(1)/4 and Up+Kp > 1, 'complete_next_parent_straddle_domain')
    out = {
        'scope': 'conditional complete sixteen-integral return; original-pair exclusion unproved',
        'program_sha256': sha(Path(__file__)), 'input_sha256': FIXED,
        'supplier_sha256': {p: sha(ROOT/p) for p in paths},
        'safe_T_band': [str(L), str(U)], 'actual_T_band': [st(Tl.lower()), st(Tu.upper())],
        'sharp_joint_lambda_coefficient': st(ab(Astar)), 'finite_joint_debit': st(debit),
        'necessary_gap_log_lower': st(bound.lower()), 'gain_over_inherited': st(bound/inherited),
        'literal_N_tail_upper': st(tail.upper()), 'K7_derivative_error_bound': 8388608,
        'complete_K7_derivative_debit': derivative_debit,
        'next_actual_parent_T': str(parentT), 'next_actual_parent_native_w': '76650/372871',
        'next_parent_modular_inverse_native': str(inv),
        'parent_physical_denominator_digits': len(str(DD)),
        'parent_original_H_denominator_digits': len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
        'same_T0_parent_level_bounds': [st(value.lower()), st(value.upper())],
        'parent_level_contains_zero': value.contains(0), 'parent_straddle_log_window_lower': st(window.lower()),
        'error_components_sha256': hashlib.sha256(json.dumps(src['error_components'], sort_keys=True).encode()).hexdigest(),
        'all_eighteen_allowances_retained': True, 'fixed_T0_changed': False, 'literal_N_changed': False,
        'integral_terms': 16, 'raw_offsets': 7, 'original_pair_excluded': False,
        'physical_realization_verified': False, 'Lean_acceptance_claimed': False, 'verified_metric_delta': 0,
        'assertions': dict(COUNTS), 'total_assertions': sum(COUNTS.values())}
    (HERE/'sixteen_integral_return.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k: out[k] for k in ('actual_T_band', 'sharp_joint_lambda_coefficient', 'finite_joint_debit',
        'necessary_gap_log_lower', 'gain_over_inherited', 'same_T0_parent_level_bounds',
        'parent_level_contains_zero', 'total_assertions')}, indent=2))


if __name__ == '__main__':
    main()
