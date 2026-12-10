"""Complete reciprocal return with the actual between-root smooth supplier.

Requires Python 3.12, python-flint and SymPy. Finite supporting arithmetic
does not prove the inherited infinite physical/source assumptions.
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
COUNT = Counter()
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'

def ck(value, key):
    assert value, key
    COUNT[key] += 1

def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def read(name): return json.loads((ROOT/name).read_text())
def ab(value):
    value = Q(value)
    return arb(value.numerator)/value.denominator
def st(value): return value.str(120, more=True)

def symbolic():
    W, H = sy.symbols('W H', positive=True)
    v = 2+1/W
    d = 1+H*v
    t = v/d
    M, lam, h, e, p0, gv, gr = sy.symbols('M lam h e p0 gv gr')
    I1, I2, A1, A2, B1, B2, source = sy.symbols('I1 I2 A1 A2 B1 B2 source')
    # Raw integrals; the centered three-term operator annihilates constants.
    phi_v = p0+gr+source/W**3-6*B2+2*B1/W
    K = d**3*(M+lam*t+h+e)-v**3*(p0+gv)+6*v**3*A2-2*v**2*A1+6*d**3*I2-2*v*d**2*I1
    K2 = W**3*(K-p0-gr)+6*W**3*B2-2*W**2*B1
    ck(sy.cancel(W**3*(K-phi_v)-K2+source) == 0, 'complete_six_integral_identity')
    for integral in (I1, I2, A1, A2, B1, B2):
        ck(sy.diff(K2, integral) != 0, 'every_six_integral_coefficient_nonzero')
    ck(sy.cancel((W*d)**3-((1+2*H)*W+H)**3) == 0, 'positive_complete_cubic_multiplier')
    ck(sy.diff(sy.expand(W**3*(K-phi_v)), source) == -1, 'literal_next_source_coefficient_minus_one')
    # Both independent original-root eliminations consume the same secants.
    S, S1, S2, f, p, q, g1, g2, k1, k2, A, E0, aa = sy.symbols('S S1 S2 f p q g1 g2 k1 k2 A E0 aa')
    first = f*A+p*(g1+k1)
    second = q*(first-g2-k2)
    ck(sy.expand(second-q*(f*A+p*(g1+k1)-g2-k2)) == 0, 'original_lambda_two_return_sign')
    common = q*(p*(-M/aa**2+g1+k1-E0)-g2-k2)
    ck(sy.diff(common, M) == -q*p/aa**2, 'same_original_level_coefficient')
    er0, er1, er2, alpha, beta = sy.symbols('er0 er1 er2 alpha beta')
    ck(sy.expand((alpha*er1-er0)+alpha*(beta*er2-er1)) == alpha*beta*er2-er0, 'intermediate_finite_secant_error_cancels')
    # Differentiate the actual full K, never Phi itself.
    z = sy.symbols('z', positive=True)
    dz = 1+H*z
    tz = z/dz
    J = sy.Function('J')(tz)
    F1, F2, T1, T2 = [sy.Function(n) for n in ('A1', 'A2', 'I1', 'I2')]
    g = sy.Function('g')
    raw = dz**3*J-z**3*(p0+g(1/z))+6*z**3*F2(1/z)-2*z**2*F1(1/z)+6*dz**3*T2(tz)-2*z*dz**2*T1(tz)
    pv, pu, jp, gp = sy.symbols('pv pu jp gp')
    deriv = sy.diff(raw, z).doit()
    for item in list(deriv.atoms(sy.Subs)):
        inner = item.expr
        name = inner.expr.func.__name__ if isinstance(inner, sy.Derivative) else ''
        val = {'J': jp, 'g': gp, 'A2': pv/z**2, 'A1': pv/z,
               'I2': tz**2*pu, 'I1': tz*pu}.get(name)
        if val is not None:
            deriv = deriv.xreplace({item: val})
    want = 3*H*dz**2*J+dz*jp-3*z**2*(p0+g(1/z))+z*gp+18*z**2*F2(1/z)-4*z*F1(1/z)-4*pv/z+18*H*dz**2*T2(tz)-2*dz*(1+3*H*z)*T1(tz)+4*z**2*pu/dz
    ck(sy.simplify(deriv-want) == 0, 'actual_full_derivative_no_Phi_derivative')

def main():
    symbolic()
    ctx.prec = 60000
    inp, sm, native, phy, src, band = [read(p) for p in (
        'r519/input.json', 'r519/smooth.json', 'r611/native_child.json',
        'r558/joint_supplier.json', 'r632/refined_source.json', 'r632/fixed_parent_level.json')]
    ck(sha(ROOT/'r519/input.json') == src['input_sha256'] == FIXED, 'same_original_input')
    ck(band['source_sha256'] == sha(ROOT/'r632/refined_source.json'), 'actual_complete_source_binding')
    ck(src['program_sha256'] == band['program_sha256'] == sha(ROOT/'r632/fixed_parent_acquisition.py'), 'actual_source_and_band_producer')
    ck(len(src['error_components']) == 15 and all(arb(v)>0 for v in src['error_components'].values()), 'all_fifteen_nonzero_allowances')
    ck((src['K_bits'], src['B_bits'], src['left'], src['h'], src['strip_half_width']) == (480, 496, 29454, '1/90', '3*pi/8'), 'unchanged_source_parameters')
    ck(sm['smooth_floor_places'] == 4037 and src['reverse_conversion_explicit_radius'] == read('r630/refined_source.json')['reverse_conversion_explicit_radius'], 'smooth_floor_and_reverse_conversion')
    c0 = native['centers'][-1]
    q, q0 = int(c0['q']), int(c0['qprev'])
    U = int(Q(*map(int, c0['r']))*q)
    V = (U*q0+1)//q
    B, P, D7, P7 = 5*q+q0, 5*U+V, 34*q+7*q0, 34*U+7*V
    H = Q(D7, B)
    ck(V*q-U*q0 == 1 and H == 7-Q(q, B), 'same_unimodular_source_chart')
    lo, hi = Q('2.53123440146176'), Q('2.66544165118641')
    ck(arb(band['next_v_strip'][0]) > ab(lo) and arb(band['next_v_strip'][1]) < ab(hi), 'outward_actual_v_band')
    ck(6 < H < 7 and 2 < lo < hi < 3, 'full_actual_supplier_domain')
    wl, wh = 1/(hi-2), 1/(lo-2)
    ck(1 < wl < wh < 2, 'no_interior_integer_parent')
    R = hi/(1+H*hi)
    A = (1+H*hi)/(hi-2)
    pmax = hi*hi/lo
    qmax = (hi-2)/(lo-2)**2
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    C = arb.pi()**2/48
    cc = 1-(2*arb.pi()).log()+arb.const_euler()
    delta = 5*arb(B)/Y
    lam0 = arb(B)*(Y-2-arb(B).log())
    ck(C < arb(1)/4 and delta < arb(1)/4 and lam0 > delta, 'literal_smooth_and_operator_constants')
    ck(ab(lo/(1+H*lo)) > arb(1)/11 and ab(R) < arb(1)/6, 'whole_original_between_root_interval')
    ck(cc+arb(6).log()-1 > 0 and cc+arb(11).log()-1+arb(1)/6 < 4, 'h_positive_derivative_bounded_by_four')
    ck(arb(3).log()+abs(cc)+arb(1)/2 < 2 and -arb(3).log()+1-cc-arb(1)/3 > -3 and -cc < 3, 'complete_compact_g_and_derivative_bounds')
    # Compact g and g' controls used by all complete remainder terms.
    for l, r in ((1/hi, 1/lo), (lo-2, hi-2), (wl, wh), (1/wh, 1/wl)):
        ck(l > 0 and r < 2, 'positive_reciprocity_arguments')
    ck(ab(1/hi).log()+1-cc-ab(1/hi) > -1, 'first_gsec_lower')
    ck(ab(hi-2).log()+1-cc-ab(hi-2) < 1, 'second_gsec_upper')
    ck(8*C*ab(1/lo)**2 < 1 and 8*C*ab(hi-2)**2 < 1, 'both_complete_new_operator_bounds')
    bound = ab(A)*(lam0-delta-8*C*ab(R)**2)-2*ab(qmax)*(ab(pmax)+1)-1-1/(2*arb(B)**2*ab(A)**2)
    derivative_bound = ab(A)*lam0-2049-1/(2*arb(B)**2*ab(A)**2)
    ck(bound > arb('2.79436322439777e4088'), 'strict_gain_over_previous_gap_bound')
    # Compare after cancelling the shared uncertain lambda, not two huge balls.
    ck(2048-2*ab(qmax)*(ab(pmax)+1)-ab(A)*(delta+8*C*ab(R)**2)>0, 'secant_consumer_sharper_than_derivative_consumer')
    # P=M+lambda*t+h+e is increasing and P(a)=R(a), P(b)=R(b).
    # Therefore |P|<1/216; all raw integral derivatives below are bounded.
    k_budget = Q(3*7*22**2,216)+22*Q(17,4)+27*Q(7,3)+9+1+Q(1,3)+Q(2,3)+Q(14*22**2,216)+Q(22*64,108)+12
    ck(k_budget < 512, 'complete_first_actual_supplier_512')
    # K'>0 and K(vL),K(vR)=Phi(vL),Phi(vR), hence |K|<1/3.
    k2_budget = 4+2*512+28+6+2+Q(2,3)+Q(4,3)
    ck(k2_budget < 2048 and lam0*ab(1+H*lo)>512, 'complete_second_actual_supplier_2048')
    D2, P2 = 2*D7+B, 2*P7+P
    ck(D2 == 73*q+15*q0 and P2 == 73*U+15*V and P2*D7-P7*D2 == -1, 'next_physical_chart_negative_determinant')
    for i in range(1,25):
        vl = lo+(hi-lo)*Q(i,26)
        for j in range(i+1,26):
            vr = lo+(hi-lo)*Q(j,26)
            r, s = vl-2, vr-2
            x, u = 1/vr, 1/vl
            a, b = vl/(1+H*vl), vr/(1+H*vr)
            p, qq = u/x**2, s/r**2
            f1 = p*b/a**2
            f2 = qq*f1
            diag = (1+H*vl)/(vl-2)
            ck(f2/diag == (s/r)*(vr/vl)**3*(1+H*vl)/(1+H*vr), 'exact_joint_ratio')
            ck(f2 > diag > A and p < pmax and qq < qmax, 'joint_coefficient_and_error_bounds')
            wminus, wplus = 1/s, 1/r
            physical = lambda w: Q(P2*w+P7, D2*w+D7)
            yy, zz = physical(wplus), physical(wminus)
            gap = zz-yy
            ck(gap > 0 and wplus-wminus == (b-a)/(a*b*x*u*r*s), 'reversed_same_original_pair_gap')
            ck(B*B*gap == b-a and wplus-wminus == gap*(D2*wminus+D7)*(D2*wplus+D7), 'complete_physical_gap_and_denominators')
            n = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2) <= n*gap < 1, 'literal_original_N_not_replaced')
            tail = 1/(4*n*(wplus-wminus))
            ck(tail == a*b*x*u*r*s/(4*B*B*n*gap) and tail <= 1/(2*B*B*A*A), 'complete_original_N_second_return_tail')
            e0 = a*b/(4*B*B*n*gap)
            e1, e2 = x*u*e0, r*s*x*u*e0
            ck(e0+(x*x/u)*e1+(x*x/u)*(r*r/s)*e2 == a*b*(1+x**3+x**3*r**3)/(4*B*B*n*gap), 'three_correlated_tails_retained')
            ck(e0+(x*x/u)*(r*r/s)*e2 == a*b*(1+x**3*r**3)/(4*B*B*n*gap), 'exact_composed_tail_after_intermediate_cancellation')
    # An actual noninteger rational parent remains inside the new phase cell.
    wp = Q(5,3)
    parent = Q(P2*wp+P7, D2*wp+D7)
    D, pp = 467*q+96*q0, 467*U+96*V
    ck(wl < wp < wh and parent == Q(pp,D), 'interior_rational_parent_X_96_over_467')
    ck(pp*(2*D2+D7)%D == 1, 'literal_next_rational_parent_inverse')
    for ww in (wl, Q(5,3), wh):
        xp = Q(P2*ww+P7,D2*ww+D7)
        ss = D*D*(xp-parent)
        ck(ss == -9*(ww-wp)/(1+Q(3*D2,D)*(ww-wp)), 'literal_noninteger_parent_distance')
        if ww != wp:
            ck(Q(2*D2+D7,D)+1/ss == Q(1,3)-1/(9*(ww-wp)), 'literal_noninteger_parent_reciprocal_phase')
    yc = Q(int(inp['y_num']),int(inp['y_den']))
    dd = ab(parent-yc)
    scale = arb(10)**sm['smooth_floor_places']
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    analytic = sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
    source_ball = (arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    transport = abs(dd)*(arb(31)/2-abs(dd).log())
    level = smooth-source_ball+Y*dd+arb(0,green)+arb(0,transport.upper())
    coord = arb(sm['original_window_coordinate'])+Y*dd
    ck(-1 < coord < 1, 'same_T0_parent_inside_original_window')
    dparent = 5*arb(D)/Y
    Uparent = arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-cc-1
    Kparent = -2*arb(D).log()+cc+arb(2).log()+dparent+1
    window = Uparent+(2*arb(D)).log()-(Uparent+Kparent).log()
    ck(dparent < arb(1)/4 and Uparent+Kparent > 1 and bound > 2*arb(D).log()+arb(4).log(), 'same_original_parent_straddle_domain')
    ck(level.contains(0), 'actual_noninteger_parent_level_remains_unresolved')
    out = {'scope':'conditional complete reciprocal descent and actual between-root variable suppliers; original pair exclusion unproved',
        'program_sha256':sha(Path(__file__)), 'input_sha256':FIXED,
        'supplier_sha256':{p:sha(ROOT/p) for p in ('r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json','r632/refined_source.json','r632/fixed_parent_level.json')},
        'safe_v_band':[str(lo),str(hi)], 'new_reciprocal_W_band':[st(ab(wl)),st(ab(wh))],
        'sharp_joint_leading_coefficient':st(ab(A)), 'complete_gap_log_lower':st(bound.lower()),
        'actual_supplier_gap_log_lower':st(derivative_bound.lower()), 'gain_over_r631':st(bound/arb('2.79436322439777e4088')),
        'K_derivative_error_bound':512,'K2_derivative_error_bound':2048,
        'K_error_budget':str(k_budget),'K2_error_budget':str(k2_budget),
        'actual_parent_native_w':'96/467','actual_parent_new_W':'5/3',
        'parent_physical_denominator_digits':len(str(D)), 'parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
        'parent_same_T0_level_bounds':[st(level.lower()),st(level.upper())], 'parent_level_contains_zero':bool(level.contains(0)),
        'parent_negative_level_log_inverse_lower':st(window.lower()),
        'literal_N_changed':False,'fixed_T0_changed':False,'all_fifteen_allowances_retained':True,
        'inherited_integrals':4,'new_integrals':2,'interior_integer_parent_exists':False,
        'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,'verified_metric_delta':0,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'coupled_return.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('new_reciprocal_W_band','sharp_joint_leading_coefficient','complete_gap_log_lower','gain_over_r631','parent_same_T0_level_bounds','parent_level_contains_zero','total_assertions')},indent=2))

if __name__ == '__main__': main()
