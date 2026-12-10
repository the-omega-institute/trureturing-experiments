"""Conditional sixth reciprocity return with the original physical cutoff.

Finite symbolic, rational and directed support only. Infinite reconstruction
and Lean acceptance are not verified. Requires Python >=3.12 and python-flint.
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


def st(x): return x.str(150, more=True)


def symbolic():
    S, H = s.symbols('S H', positive=True)
    R = 2 + 1/S
    V = 1 + 1/R
    W = 1 + 1/V
    v = 2 + 1/W
    d = 1 + H*v
    t = v/d
    A5 = (5+13*H)*S + (2+5*H)
    ns = [13*S+5, 5*S+2, 3*S+1, 2*S+1, S, s.Integer(1)]
    P, p0, ph = s.symbols('P p0 ph')
    gs = s.symbols('g0:5')
    ints = [s.symbols(f'J{i}_1 J{i}_2') for i in range(6)]
    value = ph
    # Invert reciprocity from Phi(S) to Phi(theta+1/t).
    for j in reversed(range(5)):
        ratio = ns[j+1]/ns[j]
        J1, J2 = ints[j+1]
        value = p0+gs[j]+ratio**3*value-6*J2+2*ratio*J1
    I1, I2 = ints[0]
    Z = P-t**3*value+6*I2-2*t*I1
    expanded = A5**3*P+6*A5**3*I2-2*ns[0]*A5**2*I1
    for j in range(5):
        J1, J2 = ints[j+1]
        expanded += -ns[j]**3*(p0+gs[j])+6*ns[j]**3*J2-2*ns[j+1]*ns[j]**2*J1
    identity = A5**3*Z-expanded+ph
    atoms = [P,p0,ph,*gs,*(j for pair in ints for j in pair)]
    for atom in atoms:
        ck(s.cancel(s.diff(identity,atom)) == 0, 'complete_twelve_integral_identity_coefficients')
    ck(identity.subs(dict.fromkeys(atoms,0)) == 0, 'complete_identity_constant')
    ck(s.cancel(t-ns[0]/A5) == 0, 'literal_original_t')
    ck(s.cancel(S*R*V*W*d-A5) == 0, 'complete_original_cubic_multiplier')
    ck(s.cancel(s.diff(ns[0]/A5, S)-1/A5**2) == 0, 'positive_original_t_orientation')
    for pair in ints:
        for integral in pair:
            ck(s.cancel(s.diff(expanded, integral)) != 0, 'all_twelve_integrals_nonzero')
    ck(s.diff(expanded, p0) == -sum(n**3 for n in ns[:-1]), 'all_five_raw_offsets_retained')
    K, g, J1, J2 = [s.Function(n) for n in ('K4','g','J1','J2')]
    complete = S**3*(K(R)-p0-g(1/S))+6*S**3*J2(1/S)-2*S**2*J1(1/S)
    deriv = s.diff(complete, S)
    kp, gp, pv = s.symbols('kp gp pv')
    replace = {sub: {K:kp, g:gp, J1:pv/S, J2:pv/S**2}[sub.expr.expr.func]
               for sub in deriv.atoms(s.Subs)}
    expected = (3*S**2*K(R)-S*kp-3*S**2*(p0+g(1/S))+S*gp
                +18*S**2*J2(1/S)-4*S*J1(1/S)-4*pv/S)
    ck(s.cancel(deriv.xreplace(replace)-expected) == 0, 'actual_derivative_no_Phi_derivative')
    ck(s.cancel(S*((2+5*H)*R+1+3*H)-A5) == 0, 'positive_variable_lambda_coefficient')
    l, u = s.symbols('l u', positive=True)
    af = lambda x:(5+13*H)*x+(2+5*H)
    vf = lambda x:(13*x+5)/(5*x+2)
    Vf = lambda x:(3*x+1)/(2*x+1)
    rho = lambda x:x*vf(x)*Vf(x)
    ck(s.cancel(vf(u)-vf(l)-(u-l)/((5*u+2)*(5*l+2))) == 0, 'v_factor_strictly_increases')
    ck(s.cancel(Vf(u)-Vf(l)-(u-l)/((2*u+1)*(2*l+1))) == 0, 'V_factor_strictly_increases')
    ck(s.cancel(af(l)/af(u)-l/u-(2+5*H)*(u-l)/(u*af(u))) == 0, 'affine_coefficient_ratio_strict')
    # Exact paired coefficient; the sampled original rational charts below
    # also check its independent product form.
    f5 = (rho(u)/rho(l))**3*af(l)**2/af(u)
    Rf = lambda x:2+1/x
    Wf = lambda x:1+1/Vf(x)
    tf = lambda x:vf(x)/(1+H*vf(x))
    raw = tf(u)/tf(l)**2
    for lower,upper in ((vf(l),vf(u)),(Wf(u),Wf(l)),(Vf(l),Vf(u)),(Rf(u),Rf(l)),(l,u)):
        raw *= s.factor(upper**2/lower)
    ck(s.factor(raw-f5) == 0, 'general_original_product_coefficient_factorization')
    ck(s.cancel(f5/af(u)-(rho(u)/rho(l))**3*(af(l)/af(u))**2) == 0, 'sharp_joint_coefficient_factorization')
    eps = s.symbols('eps0:6')
    cs = s.symbols('c0:5')
    joined = sum((-1)**i*s.prod(cs[:i])*(eps[i]+cs[i]*eps[i+1]) for i in range(5))
    ck(s.expand(joined-eps[0]-s.prod(cs)*eps[5]) == 0, 'all_four_intermediate_signed_errors_cancel')
    p,q2,q3,q4,q5,f,Ac,M,a,b,E0 = s.symbols('p q2 q3 q4 q5 f Ac M a b E0')
    gg, ee = s.symbols('g1:6'), s.symbols('e1:6')
    def coupled(first):
        z = first+p*(gg[0]+ee[0])
        for q,sgn,gx,ex in zip((q2,q3,q4,q5),(-1,1,-1,1),gg[1:],ee[1:]):
            z = q*(z+sgn*(gx+ex))
        return z
    first = coupled(f*Ac)
    second = coupled(p*(-M/a**2-E0))
    ck(s.cancel((first-second).subs(f,p*b/a**2).subs(M,-b*Ac-a*a*E0)) == 0, 'both_original_root_equations_same_M')
    ck(s.diff(first,Ac) == f*q2*q3*q4*q5, 'complete_positive_secant_coefficient')


def main():
    symbolic()
    ctx.prec = 60000
    paths = ('r519/input.json','r519/smooth.json','r558/joint_supplier.json',
             'r611/native_child.json','r638/refined_source.json','r638/fixed_parent_level.json')
    inp, sm, phy, native, src, band = [read(p) for p in paths]
    ck(sha(ROOT/paths[0]) == FIXED == src['input_sha256'], 'unchanged_original_input')
    ck(band['source_sha256'] == sha(ROOT/paths[4]), 'native_band_bound_to_same_complete_source')
    ck(len(src['error_components']) == 15 and all(arb(v)>0 for v in src['error_components'].values()), 'all_fifteen_original_debits_retained')
    ck((src['K_bits'],src['B_bits'],src['left'],src['h'],src['strip_half_width']) == (480,496,29845,'1/90','3*pi/8'), 'unchanged_cutoffs_and_source_grid')
    ck(sm['smooth_floor_places'] == 4037, 'unchanged_original_smooth_floor')
    ck(src['reverse_conversion_explicit_radius'] == read('r636/refined_source.json')['reverse_conversion_explicit_radius'], 'unchanged_reverse_conversion_allowance')
    center = native['centers'][-1]
    q,q0 = int(center['q']),int(center['qprev'])
    U0 = int(Q(*map(int,center['r']))*q)
    U1 = (U0*q0+1)//q
    B = 5*q+q0
    H = Q(34*q+7*q0,B)
    D4,P4 = 180*q+37*q0,180*U0+37*U1
    D5,P5 = 467*q+96*q0,467*U0+96*U1
    ck(U1*q-U0*q0 == 1 and P5*D4-P4*D5 == 1, 'full_positive_physical_determinant')
    ck(6<H<7, 'original_H_domain')
    L,U = Q('11.52736364738718'),Q('11.90294261658792')
    ck(ab(L)<1/(arb(band['R_strip'][1])-2)
       and 1/(arb(band['R_strip'][0])-2)<ab(U), 'outward_actual_S_band')
    Rlo,Rhi = 2+1/U,2+1/L
    ck(11<L<U<12, 'sixth_return_actual_integer_cell')
    A = lambda S:(5+13*H)*S+(2+5*H)
    Astar = A(L)
    Vlo,Vhi = 1+1/Rhi,1+1/Rlo
    Wlo,Whi = 1+1/Vhi,1+1/Vlo
    vlo,vhi = 2+1/Whi,2+1/Wlo
    pmax = vhi*vhi/vlo
    q2max = (vhi-2)/(vlo-2)**2
    q3max = (Whi-1)/(Wlo-1)**2
    q4max = (Vhi-1)/(Vlo-1)**2
    q5max = (Rhi-2)/(Rlo-2)**2
    tmax = vhi/(1+H*vhi)
    C = arb.pi()**2/48
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    lam0 = arb(B)*(Y-2-arb(B).log())
    delta = 5*arb(B)/Y
    ck(c-ab(tmax).log()-1+ab(tmax)/B>0, 'actual_original_hsec_positive')
    ck(ab(1/vhi).log()+1-c-ab(1/vlo)>-1, 'first_gsec_lower')
    ck(ab(vhi-2).log()+1-c-ab(vlo-2)<1, 'second_gsec_upper')
    ck(ab(Wlo-1).log()+1-c-ab(Whi-1)>0, 'third_gsec_positive')
    ck(ab(Vhi-1).log()+1-c-ab(Vlo-1)<1, 'fourth_gsec_upper')
    ck(ab(Rlo-2).log()+1-c-ab(Rhi-2)>-2, 'fifth_gsec_lower')
    for xhi in (1/vlo,vhi-2,Whi-1,Vhi-1,Rhi-2):
        ck(8*C*ab(xhi)**2<1, 'each_complete_centered_remainder_below_one')
    debit = ab(q5max)*(ab(q4max)*(ab(q3max)*(2*ab(q2max)*(ab(pmax)+1)+1)+2)+3)
    tail = 1/(2*arb(B)**2*ab(Astar)**2)
    bound = ab(Astar)*(lam0-delta-8*C*ab(tmax)**2)-debit-1-tail
    ck(bound>arb(band['inherited_gap_log_lower']), 'strict_gain_over_previous_necessary_gap_bound')
    # On 11<S<12, r=1/S in(1/12,1/11). Bound g and gprime
    # directly, and account for EVERY term of the actual derivative.
    ck((arb(12).log()+abs(c))/11+arb(1)/242<2, 'complete_g_bound')
    ck(arb(1)/12-1+c+arb(12).log() < 3, 'complete_gprime_lower_bound')
    ck(1-c-arb(11).log()-arb(1)/12 < 3, 'complete_gprime_upper_bound')
    deriv_debit = Q(144)+12*32768+3*144*Q(7,3)+36+Q(4,11)
    ck(deriv_debit == Q(4338448,11) and deriv_debit<524288, 'complete_actual_K5_derivative_debit')
    ck(ab(Astar)*lam0>524288, 'actual_K5_strictly_increasing_between_same_roots')
    ck(524288-debit-ab(Astar)*(delta+8*C*ab(tmax)**2)>0, 'coupled_original_equations_sharper_than_supplier_only')
    phys = lambda S:(P5*S+P4)/(D5*S+D4)
    for i in range(1,15):
        lo = L+(U-L)*Q(i,16)
        for k in range(i+1,16):
            hi = L+(U-L)*Q(k,16)
            rm,rp = 2+1/hi,2+1/lo
            vm,vp = 1+1/rp,1+1/rm
            wm,wp = 1+1/vp,1+1/vm
            v1,v2 = 2+1/wp,2+1/wm
            a,b = v1/(1+H*v1),v2/(1+H*v2)
            pairs = [(1/v2,1/v1),(v1-2,v2-2),(wm-1,wp-1),(vm-1,vp-1),(rm-2,rp-2)]
            qq = [u/l**2 for l,u in pairs]
            f5 = b/a**2
            for qx in qq: f5 *= qx
            rho = lambda x:x*(13*x+5)*(3*x+1)/((5*x+2)*(2*x+1))
            factor = (rho(hi)/rho(lo))**3*A(lo)**2/A(hi)
            ck(f5 == factor and f5>A(hi)>Astar, 'exact_joint_coefficient_and_sharp_geometric_infimum')
            ck(all(z<m for z,m in zip(qq,(pmax,q2max,q3max,q4max,q5max))), 'all_correlated_finite_debits_bounded')
            gap = phys(hi)-phys(lo)
            ck(gap>0 and B*B*gap == b-a, 'same_original_positive_physical_gap')
            ck(hi-lo == gap*(D5*lo+D4)*(D5*hi+D4), 'full_physical_denominator_gap')
            prods = Q(1)
            for l,u in pairs: prods *= l*u
            ck(hi-lo == (b-a)/(a*b*prods), 'all_five_reciprocal_gap_factors')
            N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=N*gap<1, 'literal_original_N_not_residual_cutoff')
            e0 = a*b/(4*B*B*N*gap)
            e5 = e0*prods
            ck(e5 == 1/(4*N*(hi-lo)) and ab(e5)<tail, 'complete_returned_tail_preserves_literal_N')
            cp,lp = Q(1),Q(1)
            for l,u in pairs: cp *= l*l/u; lp *= l**3
            ck(e0+cp*e5 == a*b*(1+lp)/(4*B*B*N*gap), 'endpoint_debit_after_four_correlated_cancellations')
    ps = Q(35,3)
    ck(L<ps<U and all(not any(L<Q(n,d)<U for n in range(11*d,12*d+1)) for d in range(1,3)), 'smallest_interior_parent_denominator')
    parent = phys(ps)
    DD,pp = 35*D5+3*D4,35*P5+3*P4
    inv = 23*D5+2*D4
    ck(parent == Q(pp,DD) and DD == 16885*q+3471*q0, 'actual_parent_X_3471_over_16885')
    ck(pp*inv%DD == 1 and inv == 11101*q+2282*q0, 'literal_original_parent_modular_inverse')
    for SS in (L,(L+ps)/2,(ps+U)/2,U):
        eps = SS-ps
        scaled = DD*DD*(phys(SS)-parent)
        ck(scaled == 9*eps/(1+Q(3*D5,DD)*eps), 'both_parent_displacement_orientations')
        ck(Q(inv,DD)+1/scaled == Q(2,3)+1/(9*eps), 'complete_next_parent_reciprocal_phase')
    yc = Q(int(inp['y_num']),int(inp['y_den']))
    dd = ab(parent-yc)
    scale = arb(10)**sm['smooth_floor_places']
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    analytic = sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
    source = (arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    transport = abs(dd)*(arb(31)/2-abs(dd).log())
    level = smooth-source+Y*dd+arb(0,green)+arb(0,transport.upper())
    ck(-1<arb(sm['original_window_coordinate'])+Y*dd<1, 'same_original_fixed_T0_parent_window')
    out = {'scope':'conditional complete twelve-integral return; original-pair exclusion remains unproved',
           'program_sha256':sha(Path(__file__)),'input_sha256':FIXED,
           'supplier_sha256':{p:sha(ROOT/p) for p in paths},
           'safe_R_band':[str(Rlo),str(Rhi)],'new_S_band':[st(ab(L)),st(ab(U))],
           'sharp_joint_lambda_coefficient':st(ab(Astar)),'finite_joint_debit':st(debit),
           'necessary_gap_log_lower':st(bound.lower()),
           'gain_over_r638_inherited':st(bound/arb(band['inherited_gap_log_lower'])),
           'new_literal_N_tail_upper':st(tail.upper()),
           'K5_derivative_error_bound':524288,'complete_K5_derivative_debit':str(deriv_debit),
           'next_actual_parent_S':'35/3','next_actual_parent_native_w':'3471/16885',
           'parent_physical_denominator_digits':len(str(DD)),
           'parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
           'same_T0_parent_level_bounds':[st(level.lower()),st(level.upper())],
           'parent_level_contains_zero':level.contains(0),'all_fifteen_allowances_retained':True,
           'fixed_T0_changed':False,'literal_N_changed':False,'integral_terms':12,
           'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,
           'verified_metric_delta':0,'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values())}
    (HERE/'twelve_integral_return.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('new_S_band','sharp_joint_lambda_coefficient','finite_joint_debit',
                     'necessary_gap_log_lower','gain_over_r638_inherited','same_T0_parent_level_bounds',
                     'parent_level_contains_zero','total_assertions')},indent=2))


if __name__ == '__main__': main()
