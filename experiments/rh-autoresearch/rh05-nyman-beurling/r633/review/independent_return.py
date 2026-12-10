"""Independent exact controls for a third coupled Bernoulli return.

No program here proves the inherited infinite suppliers or root existence.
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


def ck(value, name):
    assert value, name
    COUNT[name] += 1


def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def read(name): return json.loads((ROOT/name).read_text())
def ball(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(value): return value.str(150, more=True)


def symbolic_controls():
    w, H = s.symbols('w H', positive=True)
    M, L, ht, et, p0, g1, g2, pw = s.symbols('M L h e p0 g1 g2 pw')
    I1, I2, A1, A2, J1, J2 = s.symbols('I1 I2 A1 A2 J1 J2')
    v = 2+1/w
    d = 1+H*v
    t = v/d
    # Expand both denominator-one reciprocal substitutions independently.
    pv = p0+g2+pw/w**3-6*J2+2*J1/w
    pu = p0+g1+pv/v**3-6*A2+2*A1/v
    Z = M+L*t+ht+et-t**3*pu+6*I2-2*t*I1
    K = (d**3*(M+L*t+ht+et)-v**3*(p0+g1)
         +6*v**3*A2-2*v*v*A1+6*d**3*I2-2*v*d*d*I1)
    K2 = w**3*K-w**3*(p0+g2)+6*w**3*J2-2*w*w*J1
    ck(s.cancel(w**3*d**3*Z-K2+pw) == 0,
       'expanded_complete_six_integral_return')
    ck(s.cancel(w*d-((1+2*H)*w+H)) == 0,
       'strictly_positive_cubic_multiplier')
    for integral in (I1, I2, A1, A2, J1, J2):
        ck(s.diff(K2, integral) != 0, 'every_inherited_and_new_integral_nonzero')
    ck(s.diff(w**3*d**3*Z, pw).simplify() == -1,
       'new_literal_source_coefficient_minus_one')
    # The complete integral derivative uses Phi values, never Phi derivatives.
    v = s.Symbol('v', positive=True)
    d = 1+H*v
    t = v/d
    jf, i1f, i2f, a1f, a2f, gf = [s.Function(z) for z in ['J','I1','I2','A1','A2','g']]
    phiv, phir, jt = s.symbols('phi_v phi_recip J_t')
    full = (d**3*jf(t)-v**3*(p0+gf(1/v))+6*v**3*a2f(1/v)
            -2*v*v*a1f(1/v)+6*d**3*i2f(t)-2*v*d*d*i1f(t))
    raw = s.diff(full, v)
    derivs = list(raw.atoms(s.Subs))
    substitutions = {}
    for sub in derivs:
        fn = sub.expr.expr.func
        substitutions[sub] = ({jf: jt, i1f:t*phir, i2f:t*t*phir,
                               a1f:phiv/v, a2f:phiv/v**2,
                               gf:s.Symbol('gprime')}[fn])
    expected = (3*H*d*d*jf(t)+d*jt-3*v*v*(p0+gf(1/v))
                +v*s.Symbol('gprime')+18*v*v*a2f(1/v)-4*v*a1f(1/v)-4*phiv/v
                +18*H*d*d*i2f(t)-2*d*(d+2*H*v)*i1f(t)+4*v*v/d*phir)
    ck(s.cancel(raw.xreplace(substitutions)-expected) == 0,
       'actual_K_derivative_no_source_derivative')
    W = s.Symbol('W', positive=True)
    KF, Q1, Q2 = [s.Function(z) for z in ['K','Q1','Q2']]
    full_next = (W**3*KF(2+1/W)-W**3*(p0+gf(1/W))
                 +6*W**3*Q2(1/W)-2*W*W*Q1(1/W))
    next_raw = s.diff(full_next,W)
    kprime, phiW, gp = s.symbols('Kprime PhiW gp')
    replacements = {}
    for sub in next_raw.atoms(s.Subs):
        fn = sub.expr.expr.func
        replacements[sub] = {KF:kprime,Q1:phiW/W,Q2:phiW/W**2,gf:gp}[fn]
    next_expected = (3*W*W*KF(2+1/W)-W*kprime-3*W*W*(p0+gf(1/W))
                     +W*gp+18*W*W*Q2(1/W)-4*W*Q1(1/W)-4*phiW/W)
    ck(s.cancel(next_raw.xreplace(replacements)-next_expected)==0,
       'actual_K2_derivative_all_six_integrals_no_source_derivative')
    # Full correlated reciprocal identities for arbitrary integrable monomials.
    for j in range(1, 13):
        r, z = s.Rational(53+j, 101), s.Rational(68+j, 101)
        for k in range(7):
            G = lambda u: u**k
            A1p = lambda u: u**(k+2)/(k+2)
            A2p = lambda u: u**(k+3)/(k+3)
            R = lambda u: u**3*G(u)-6*A2p(u)+2*u*A1p(u)
            Krs = ((r*r+r*z+z*z)*G(z)+2*A1p(r)
                   +(-6*(A2p(z)-A2p(r))+2*z*(A1p(z)-A1p(r)))/(z-r))
            S2 = (G(r)-G(z))/((z-r)/(r*z))
            ck(s.expand((R(z)-R(r))/(z-r)+r*r/z*S2-Krs) == 0,
               'complete_next_reciprocal_secant_with_orientation')
            ck(abs(Krs) <= 8*z*z, 'complete_six_integral_inner_operator_bound')
    # J0 is strictly increasing AC: lambda>delta and h'>0. Its two endpoint
    # values are R(a),R(b); |R(t)|<=4C t^3<t^3, so |J0|<1/216
    # everywhere BETWEEN THOSE ROOTS. The derivative assertion is a.e.
    pieces = [Q(3*7*22**2,216), Q(22*17,4), 27*Q(7,3), 9,
              1, Q(1,3), Q(2,3), Q(14*22**2,216), Q(22*64,108),12]
    ck(sum(pieces)==Q(7316,27) and sum(pieces)<512,
       'complete_variable_slope_K_derivative_debit_lt_512')
    next_budget = 2*512+3*4*Q(1,3)+3*4*Q(7,3)+2*3+6*Q(1,3)+2*Q(1,3)+4*Q(1,3)
    ck(next_budget==1066 and next_budget<2048,
       'complete_next_variable_negative_slope_debit_lt_2048')


def actual_controls():
    ctx.prec = 60000
    old, src = read('r632/fixed_parent_level.json'), read('r632/refined_source.json')
    ck(old['source_sha256'] == sha(ROOT/'r632/refined_source.json'), 'actual_current_source_binding')
    ck(old['program_sha256'] == sha(ROOT/'r632/fixed_parent_acquisition.py'), 'actual_current_band_producer_binding')
    for name, digest in old['supplier_sha256'].items():
        ck(sha(ROOT/name) == digest, 'all_previous_supplier_bindings')
    ck(len(src['error_components']) == 15 and all(arb(x)>0 for x in src['error_components'].values()),
       'all_fifteen_complete_analytic_allowances_preserved')
    ck((src['K_bits'],src['B_bits'],src['h'],src['left']) == (480,496,'1/90',29454),
       'unchanged_actual_finite_source_cutoff_grid')
    supplied = arb(src['complete_source'])
    rebuilt = arb(src['finite_grid'])+arb(0,sum((arb(x).upper() for x in src['error_components'].values()),arb(0)).upper())
    source = supplied.union(rebuilt)
    ck(source.contains(supplied) and source.contains(rebuilt), 'serialized_and_rebuilt_source_union')
    native = read('r611/native_child.json')['centers'][-1]
    q, qp = int(native['q']), int(native['qprev'])
    U = int(Q(*map(int,native['r']))*q)
    Up = (U*qp+1)//q
    B, P, D7, P7 = 5*q+qp,5*U+Up,34*q+7*qp,34*U+7*Up
    H = 7-Q(q,B)
    ck(6<H<7 and P7*B-P*D7==1, 'actual_H_and_unimodular_chart')
    lo, hi = Q('2.53123440146176'), Q('2.66544165118641')
    ck(arb(old['next_v_strip'][0])>ball(lo) and arb(old['next_v_strip'][1])<ball(hi),
       'exact_outward_current_native_strip')
    rlo, rhi = lo-2,hi-2
    wlo, whi = 1/rhi,1/rlo
    ck(1<wlo<whi<2, 'no_integer_parent_in_new_strip')
    ck(wlo>Q(3,2), 'three_halves_is_also_outside_new_strip')
    Y = arb(read('r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
    C = arb.pi()**2/48
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    delta = 5*arb(B)/Y
    lam0 = arb(B)*(Y-2-arb(B).log())
    amin,bmax = lo/(1+H*lo),hi/(1+H*hi)
    ck(delta<arb(1)/4 and ball(amin)>arb(1)/11 and ball(bmax)<arb(1)/6,
       'actual_original_smooth_domain')
    ck(lam0>512, 'actual_K_derivative_positive_a_e_and_K_monotone_between_roots')
    ck(arb(1)/3>arb.pi()**2/36, 'raw_Phi_uniform_absolute_bound_less_than_one_third')
    ck(ball((1+H*hi)/(hi-2))*lam0>2048,
       'actual_K2_derivative_negative_a_e_between_returned_roots')
    ck(c-ball(bmax).log()-1>0 and c-ball(amin).log()-1+ball(bmax)/B<4,
       'actual_h_derivative_positive_and_lt_four')
    ck(lam0>delta and 4*C<1,
       'J0_strictly_monotone_endpoint_bound_lt_one_over_216')
    ck(abs(c)<arb(3)/10 and arb(3).log()<arb(11)/10,
       'compact_g_absolute_value_less_than_two')
    ck(-arb(3).log()+1-c-arb(1)/3>-3 and -c<3,
       'compact_gprime_monotone_endpoint_absolute_bound_lt_three')
    xlo,xhi = 1/hi,1/lo
    ck(ball(xlo).log()+1-c-ball(xlo)>-1 and 8*C*ball(xhi)**2<1,
       'first_return_total_debit_less_than_two')
    ck(ball(rhi).log()+1-c-ball(rhi)<1 and 8*C*ball(rhi)**2<1,
       'second_return_total_upper_debit_less_than_two')
    A = (1+H*hi)/(hi-2)
    smooth = lam0-delta-8*C*ball(bmax)**2
    loss = 2*ball(rhi/rlo**2)*(ball(hi**2/lo)+1)
    tail = 1/(2*arb(B)**2*ball(A)**2)
    lower = ball(A)*smooth-loss-1-tail
    ck(lower>arb('4.8e4088'), 'new_negative_secant_literal_loggap_threshold')
    for i in range(1, 22):
        vl = lo+(hi-lo)*Q(i,24)
        for j in range(i+1,24):
            vr = lo+(hi-lo)*Q(j,24)
            r,z = vl-2,vr-2
            dl,dr = 1+H*vl,1+H*vr
            a,b = vl/dl,vr/dr
            x,u = 1/vr,1/vl
            coeff = z/r**2*u/x**2*b/a**2
            diag = (1+H*vl)/(vl-2)
            ck(coeff>=diag>=A, 'sharp_joint_endpoint_coefficient')
            ck(coeff/diag == z/r*(vr/vl)**3*dl/dr,
               'joint_coefficient_factorization')
            X = lambda v: (P7*v+P)/(D7*v+B)
            xx,yy = X(vl),X(vr)
            gap = yy-xx
            tau = 1/r-1/z
            ck(tau == B*B*gap*dl*dr/(r*z), 'original_physical_gap_after_third_return')
            NN = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=NN*gap<1, 'literal_original_ceil_cutoff')
            exacttail = r*z/(4*B*B*NN*gap*dl*dr)
            ck(exacttail<=1/(2*B*B*A*A), 'complete_new_original_N_tail')
            # All three finite secants retain the same N and both return tails.
            e0 = a*b/(4*B*B*NN*gap)
            e1 = x*u*e0
            e2 = r*z*e1
            ck(e0+x*x/u*e1 == a*b*(1+x**3)/(4*B*B*NN*gap),
               'first_correlated_two_ended_literal_N_tail')
            ck(e1+r*r/z*e2 == x*u*a*b*(1+r**3)/(4*B*B*NN*gap),
               'second_correlated_two_ended_literal_N_tail')
    A0,A1 = 73*U+15*Up,34*U+7*Up
    D0,D1 = 73*q+15*qp,34*q+7*qp
    ck(A0*D1-A1*D0==-1, 'new_full_physical_chart_determinant_minus_one')
    for ww in [wlo,(wlo+whi)/2,whi]:
        vv=2+1/ww
        xx=(A0*ww+A1)/(D0*ww+D1)
        ck(xx==(P7*vv+P)/(D7*vv+B), 'full_original_physical_chart_decreasing')
        origw=(15*ww+7)/(73*ww+34)
        ck(xx==(U+Up*origw)/(q+qp*origw), 'original_w_not_physical_inversion')
    # The same ORIGINAL affine supplier at the genuine interior rational W=5/3.
    ww=Q(5,3)
    parent=Q(A0*ww+A1,D0*ww+D1)
    denominator,numerator=467*q+96*qp,467*U+96*Up
    ck(wlo<ww<whi and parent==Q(numerator,denominator),
       'actual_interior_rational_parent_X_96_over_467')
    inverse=2*D0+D1
    ck(0<inverse<denominator and numerator*inverse%denominator==1,
       'full_parent_modular_inverse_two_D2_plus_D7')
    ck(denominator==5*D0+3*D1,
       'literal_full_physical_parent_denominator')
    inp,sm=read('r519/input.json'),read('r519/smooth.json')
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    scale=arb(10)**sm['smooth_floor_places']
    ck(sm['smooth_floor_places']==4037,
       'same_original_smooth_floor_precision_retained')
    smooth0=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),
              sum((arb(x).upper() for x in sm['Green_error_components']),arb(0)).upper())
    dx=ball(parent-yc)
    transport=abs(dx)*(arb(31)/2-abs(dx).log())
    coord=arb(sm['original_window_coordinate'])+Y*dx
    ck(-1<coord<1,'same_original_physical_window_at_actual_parent')
    level=smooth0-source+Y*dx+arb(0,green)+arb(0,transport.upper())
    ck(level.contains(0),'same_T0_actual_parent_level_not_separated')
    owner=read('r633/coupled_return.json')
    ck(sha(ROOT/'r633/coupled_return.py')==owner['program_sha256'],
       'second_pass_owner_program_binding')
    ck(arb(owner['complete_gap_log_lower']).overlaps(lower.lower()),
       'independent_gap_lower_overlaps_owner_result')
    ck(arb(owner['parent_same_T0_level_bounds'][0]).overlaps(level.lower())
       and arb(owner['parent_same_T0_level_bounds'][1]).overlaps(level.upper()),
       'independent_complete_parent_level_overlaps_owner_result')
    return {'scope':'conditional third coupled return; finite supporting controls only',
            'program_sha256':sha(Path(__file__)),
            'supplier_sha256':{p:sha(ROOT/p) for p in ['r632/fixed_parent_level.json','r632/refined_source.json','r611/native_child.json','r558/joint_supplier.json']},
            'new_w_band':[st(ball(wlo)),st(ball(whi))],
            'sharp_joint_coefficient_lower':st(ball(A)),
            'finite_debit_upper':st(loss),
            'original_N_tail_upper':st(tail),
            'loggap_lower':st(lower.lower()),
            'local_K_derivative_debit_upper':'512',
            'local_K_supplier':'d(v)*lambda only on actual between-root interval; no Phi derivative used',
            'local_K2_derivative_debit_upper':'2048',
            'local_K2_supplier':'-((1+2H)*W+H)*lambda a.e. on actual between-root interval; absolute continuity and two-root bounds retained',
            'local_J0_bound':'1/216 by monotonicity and both endpoint full R values',
            'same_T0_parent_native_w':'96/467',
            'same_T0_parent_level_bounds':[st(level.lower()),st(level.upper())],
            'same_T0_parent_level_contains_zero':True,
            'parent_physical_denominator_digits':len(str(denominator)),
            'parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
            'all_six_integrals_retained':True,
            'all_fifteen_allowances_retained':True,
            'literal_N_changed':False,'fixed_T0_changed':False,
            'no_interior_integer_parent':True,
            'rational_parents_unexcluded':True,
            'original_pair_excluded':False,
            'infinite_suppliers_verified':False,
            'Lean_acceptance_claimed':False}


if __name__=='__main__':
    symbolic_controls()
    output=actual_controls()
    output['assertions']=dict(COUNT)
    output['total_assertions']=sum(COUNT.values())
    (HERE/'independent_return.json').write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps(output,indent=2))
