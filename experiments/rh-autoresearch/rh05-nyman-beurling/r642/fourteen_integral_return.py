"""Complete seventh reciprocal return: conditional finite supporting checks.

No infinite physical realization, original-root exclusion or Lean acceptance.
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
def read(p): return json.loads((ROOT/p).read_text())
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(x): return x.str(150, more=True)


def symbolic():
    U, H = s.symbols('U H', positive=True)
    S = 11+1/U
    R = 2+1/S
    V = 1+1/R
    W = 1+1/V
    v = 2+1/W
    A = (57+148*H)*U+(5+13*H)
    ns = [148*U+13, 57*U+5, 34*U+3, 23*U+2, 11*U+1, U, s.Integer(1)]
    t = ns[0]/A
    P, p0, ph = s.symbols('P p0 ph')
    gs = s.symbols('g0:6')
    ints = [s.symbols(f'J{i}_1 J{i}_2') for i in range(7)]
    value = ph
    for j in reversed(range(6)):
        ratio = ns[j+1]/ns[j]
        J1, J2 = ints[j+1]
        value = p0+gs[j]+ratio**3*value-6*J2+2*ratio*J1
    I1,I2 = ints[0]
    Z = P-t**3*value+6*I2-2*t*I1
    expanded = A**3*P+6*A**3*I2-2*ns[0]*A**2*I1
    for j in range(6):
        J1,J2 = ints[j+1]
        expanded += -ns[j]**3*(p0+gs[j])+6*ns[j]**3*J2-2*ns[j+1]*ns[j]**2*J1
    identity = A**3*Z-expanded+ph
    atoms = [P,p0,ph,*gs,*(j for pair in ints for j in pair)]
    for atom in atoms:
        ck(s.cancel(s.diff(identity,atom)) == 0, 'complete_fourteen_integral_coefficient')
    ck(identity.subs(dict.fromkeys(atoms,0)) == 0, 'complete_identity_constant')
    ck(s.cancel(t-v/(1+H*v)) == 0, 'literal_original_t')
    ck(s.cancel(U*S*R*V*W*(1+H*v)-A) == 0, 'complete_cubic_multiplier')
    ck(s.cancel(s.diff(t,U)+1/A**2) == 0, 'negative_physical_orientation')
    for integral in [j for pair in ints for j in pair]:
        ck(s.cancel(s.diff(expanded,integral)) != 0, 'all_fourteen_integrals_nonzero')
    ck(s.diff(expanded,p0) == -sum(n**3 for n in ns[:-1]), 'all_six_raw_offsets_retained')
    K,g,J1,J2 = [s.Function(n) for n in ('K5','g','J1','J2')]
    complete = U**3*(K(S)-p0-g(1/U))+6*U**3*J2(1/U)-2*U**2*J1(1/U)
    deriv = s.diff(complete,U)
    kp,gp,pv = s.symbols('kp gp pv')
    replace = {sub:{K:kp,g:gp,J1:pv/U,J2:pv/U**2}[sub.expr.expr.func]
               for sub in deriv.atoms(s.Subs)}
    expected = (3*U**2*K(S)-U*kp-3*U**2*(p0+g(1/U))+U*gp
                +18*U**2*J2(1/U)-4*U*J1(1/U)-4*pv/U)
    ck(s.cancel(deriv.xreplace(replace)-expected) == 0, 'raw_supplier_derivative_without_Phi_derivative')
    ck(s.cancel(U*((5+13*H)*S+(2+5*H))-A) == 0, 'negative_variable_lambda_coefficient')
    l,u = s.symbols('l u',positive=True)
    af = lambda x:(57+148*H)*x+(5+13*H)
    vf = lambda x:(148*x+13)/(57*x+5)
    Vf = lambda x:(34*x+3)/(23*x+2)
    Sf = lambda x:11+1/x
    rho = lambda x:Sf(x)*vf(x)*Vf(x)
    f6 = (rho(l)/rho(u))**3*af(u)**2/af(l)
    Rf = lambda x:2+1/Sf(x)
    Wf = lambda x:1+1/Vf(x)
    tf = lambda x:vf(x)/(1+H*vf(x))
    raw = tf(l)/tf(u)**2
    for lower,upper in ((vf(u),vf(l)),(Wf(l),Wf(u)),(Vf(u),Vf(l)),
                        (Rf(l),Rf(u)),(Sf(u),Sf(l)),(l,u)):
        raw *= upper**2/lower
    ck(s.factor(raw-f6) == 0, 'complete_original_joint_coefficient_factorization')
    ck(s.cancel(vf(l)-vf(u)-(u-l)/((57*l+5)*(57*u+5))) == 0, 'v_factor_strictly_decreases')
    ck(s.cancel(Vf(l)-Vf(u)-(u-l)/((23*l+2)*(23*u+2))) == 0, 'V_factor_strictly_decreases')
    eps = s.symbols('epsilon0:7')
    cs = s.symbols('c0:6')
    joined = sum((-1)**i*s.prod(cs[:i])*(eps[i]+cs[i]*eps[i+1]) for i in range(6))
    ck(s.expand(joined-eps[0]+s.prod(cs)*eps[6]) == 0, 'five_signed_intermediate_errors_cancel_with_minus_endpoint')
    p,f,Ac,M,a,b,E0 = s.symbols('p f Ac M a b E0')
    qs = s.symbols('q2:7')
    gg,ee = s.symbols('g1:7'),s.symbols('e1:7')
    def coupled(first):
        z = first+p*(gg[0]+ee[0])
        for qx,sgn,gx,ex in zip(qs,(-1,1,-1,1,-1),gg[1:],ee[1:]):
            z = qx*(z+sgn*(gx+ex))
        return z
    first,second = coupled(f*Ac),coupled(p*(-M/a**2-E0))
    ck(s.cancel((first-second).subs(f,p*b/a**2).subs(M,-b*Ac-a*a*E0)) == 0,
       'both_original_root_equations_same_fixed_M')
    ck(s.diff(first,Ac) == f*s.prod(qs), 'negative_Phi_secant_positive_magnitude_coefficient')


def main():
    symbolic()
    ctx.prec = 60000
    paths = ('r519/input.json','r519/smooth.json','r558/joint_supplier.json',
             'r611/native_child.json','r641/refined_source.json','r641/fixed_parent_level.json')
    inp,sm,phy,native,src,band = [read(p) for p in paths]
    ck(sha(ROOT/paths[0]) == FIXED == src['input_sha256'], 'unchanged_original_input')
    ck(band['source_sha256'] == sha(ROOT/paths[4]), 'native_band_bound_to_same_complete_source')
    ck(len(src['error_components']) == 16 and all(arb(v)>0 for v in src['error_components'].values()),
       'all_sixteen_positive_analytic_debits')
    ck((src['K_bits'],src['B_bits'],src['left'],src['right'],src['h'],src['strip_half_width'])
       == (488,504,30156,588,'1/90','3*pi/8'), 'unchanged_acquired_grid')
    ck(sm['smooth_floor_places'] == 4037, 'unchanged_smooth_floor')
    ck(src['reverse_conversion_explicit_radius'] == read('r640/refined_source.json')['reverse_conversion_explicit_radius'],
       'unchanged_reverse_conversion_radius')
    center = native['centers'][-1]
    q,q0 = int(center['q']),int(center['qprev'])
    U0 = int(Q(*map(int,center['r']))*q)
    U1 = (U0*q0+1)//q
    B = 5*q+q0
    H = Q(34*q+7*q0,B)
    D4,P4 = 180*q+37*q0,180*U0+37*U1
    D5,P5 = 467*q+96*q0,467*U0+96*U1
    D6,P6 = 11*D5+D4,11*P5+P4
    ck(U1*q-U0*q0 == 1 and P6*D5-P5*D6 == -1, 'negative_full_physical_determinant')
    ck(6<H<7, 'original_H_domain')
    yc = Q(int(inp['y_num']),int(inp['y_den']))
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    scale = arb(10)**4037
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    analytic = sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
    source = (arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    def level(x):
        d = ab(x-yc)
        transport = abs(d)*(arb(31)/2-abs(d).log())
        ck(-1<arb(sm['original_window_coordinate'])+Y*d<1, 'same_fixed_T0_original_window')
        return smooth-source+Y*d+arb(0,green)+arb(0,transport.upper())
    alpha = Q(5*U0+U1,B)
    fa = level(alpha)
    Q0 = 4*q+q0
    E2 = 2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo = (-fa.upper()-2*E2)*arb(B)**2/Y
    thi = (-fa.lower()+2*E2)*arb(B)**2/Y
    blo,bhi = ab(Q(q,B))+1/thi,ab(Q(q,B))+1/tlo
    vlo0,vhi0 = 1/(bhi-7),1/(blo-7)
    Wlo0,Whi0 = 1/(vhi0-2),1/(vlo0-2)
    Vlo0,Vhi0 = 1/(Whi0-1),1/(Wlo0-1)
    Rlo0,Rhi0 = 1/(Vhi0-1),1/(Vlo0-1)
    Slo0,Shi0 = 1/(Rhi0-2),1/(Rlo0-2)
    Ulo0,Uhi0 = 1/(Shi0-11),1/(Slo0-11)
    ck(Slo0.overlaps(arb(band['S_strip'][0])) and Shi0.overlaps(arb(band['S_strip'][1])),
       'native_band_reconsumed_from_complete_source_union_and_Green_max')
    L,U = Q('1.39393389153313'),Q('1.41422746034249')
    ck(ab(L)<Ulo0<Uhi0<ab(U), 'outward_actual_U_band')
    ck(1<L<U<Q(3,2), 'seventh_actual_integer_cell')
    A = lambda x:(57+148*H)*x+(5+13*H)
    Astar = A(L)
    Slo,Shi = 11+1/U,11+1/L
    Rlo,Rhi = 2+1/Shi,2+1/Slo
    Vlo,Vhi = 1+1/Rhi,1+1/Rlo
    Wlo,Whi = 1+1/Vhi,1+1/Vlo
    vlo,vhi = 2+1/Whi,2+1/Wlo
    pmax = vhi*vhi/vlo
    q2max = (vhi-2)/(vlo-2)**2
    q3max = (Whi-1)/(Wlo-1)**2
    q4max = (Vhi-1)/(Vlo-1)**2
    q5max = (Rhi-2)/(Rlo-2)**2
    q6max = (Shi-11)/(Slo-11)**2
    tmax = vhi/(1+H*vhi)
    C = arb.pi()**2/48
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    lam0 = arb(B)*(Y-2-arb(B).log())
    delta = 5*arb(B)/Y
    ck(c-ab(tmax).log()-1+ab(tmax)/B>0, 'original_hsec_positive')
    ck(ab(1/vhi).log()+1-c-ab(1/vlo)>-1, 'g1_lower')
    ck(ab(vhi-2).log()+1-c-ab(vlo-2)<1, 'g2_upper')
    ck(ab(Wlo-1).log()+1-c-ab(Whi-1)>0, 'g3_lower')
    ck(ab(Vhi-1).log()+1-c-ab(Vlo-1)<1, 'g4_upper')
    ck(ab(Rlo-2).log()+1-c-ab(Rhi-2)>-2, 'g5_lower')
    ck(ab(Shi-11).log()+1-c-ab(Slo-11)<1, 'g6_upper')
    for xhi in (1/vlo,vhi-2,Whi-1,Vhi-1,Rhi-2,Shi-11):
        ck(8*C*ab(xhi)**2<1, 'each_complete_centered_remainder_below_one')
    debit5 = ab(q5max)*(ab(q4max)*(ab(q3max)*(2*ab(q2max)*(ab(pmax)+1)+1)+2)+3)
    debit = ab(q6max)*(debit5+2)
    tail = 1/(2*arb(B)**2*ab(Astar)**2)
    bound = ab(Astar)*(lam0-delta-8*C*ab(tmax)**2)-debit-1-tail
    ck(bound>arb(band['inherited_gap_log_lower']), 'strict_gain_over_inherited_necessary_gap')
    ck(arb(2).log()+abs(c)+arb(1)/2<2, 'complete_g_bound_for_half_to_one')
    ck(arb(2).log()+abs(c)+1<3, 'complete_gprime_bound_for_half_to_one')
    deriv_debit = Q(4)+2*524288+28+6+4
    ck(deriv_debit == 1048618 and deriv_debit<2097152, 'complete_actual_K6_derivative_debit')
    ck(ab(Astar)*lam0>2097152, 'actual_K6_strictly_decreasing_between_same_roots')
    phys = lambda x:(P6*x+P5)/(D6*x+D5)
    vf = lambda x:(148*x+13)/(57*x+5)
    Vf = lambda x:(34*x+3)/(23*x+2)
    Rf = lambda x:(23*x+2)/(11*x+1)
    Wf = lambda x:(57*x+5)/(34*x+3)
    Sf = lambda x:11+1/x
    tf = lambda x:(148*x+13)/A(x)
    for i in range(1,15):
        lo = L+(U-L)*Q(i,16)
        for k in range(i+1,16):
            hi = L+(U-L)*Q(k,16)
            a,b = tf(hi),tf(lo)
            pairs = [(1/vf(lo),1/vf(hi)),(vf(hi)-2,vf(lo)-2),
                     (Wf(lo)-1,Wf(hi)-1),(Vf(hi)-1,Vf(lo)-1),
                     (Rf(lo)-2,Rf(hi)-2),(Sf(hi)-11,Sf(lo)-11)]
            qq = [u/l**2 for l,u in pairs]
            f6 = b/a**2
            for qx in qq: f6 *= qx
            rho = lambda x:Sf(x)*vf(x)*Vf(x)
            factor = (rho(lo)/rho(hi))**3*A(hi)**2/A(lo)
            ck(f6 == factor and f6>A(hi)>Astar, 'exact_joint_coefficient_and_sharp_infimum')
            ck(all(z<m for z,m in zip(qq,(pmax,q2max,q3max,q4max,q5max,q6max))),
               'all_six_correlated_finite_debits_bounded')
            gap = phys(lo)-phys(hi)
            ck(gap>0 and B*B*gap == b-a, 'same_original_reversed_physical_gap')
            ck(hi-lo == gap*(D6*lo+D5)*(D6*hi+D5), 'full_negative_chart_denominator_gap')
            prods = Q(1)
            for l,u in pairs: prods *= l*u
            ck(hi-lo == (b-a)/(a*b*prods), 'all_six_reciprocal_gap_factors')
            N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=N*gap<1, 'literal_original_N')
            e0 = a*b/(4*B*B*N*gap)
            e6 = e0*prods
            ck(e6 == 1/(4*N*(hi-lo)) and ab(e6)<tail, 'complete_tail_original_N')
            cp,lp = Q(1),Q(1)
            for l,u in pairs: cp *= l*l/u; lp *= l**3
            ck(e0+cp*e6 == a*b*(1+lp)/(4*B*B*N*gap), 'endpoint_debit_after_five_signed_cancellations')
    ps = Q(7,5)
    ck(L<ps<U and all(not any(L<Q(n,d)<U for n in range(d,2*d+1)) for d in range(1,5)),
       'smallest_interior_parent_denominator')
    parent = phys(ps)
    DD,pp = 7*D6+5*D5,7*P6+5*P5
    inv = 3*D6+2*D5
    ck(parent == Q(pp,DD) and DD == 39554*q+8131*q0, 'actual_parent_X_8131_over_39554')
    ck(pp*inv%DD == 1 and inv == 16885*q+3471*q0, 'literal_parent_modular_inverse')
    for xx in (L,(L+ps)/2,(ps+U)/2,U):
        eps = xx-ps
        scaled = DD*DD*(phys(xx)-parent)
        ck(scaled == -25*eps/(1+Q(5*D6,DD)*eps), 'both_parent_displacement_orientations')
        ck(Q(inv,DD)+1/scaled == Q(2,5)-1/(25*eps), 'complete_parent_reciprocal_phase')
    value = level(parent)
    # In the independent-radius model, no refinement confined to the other
    # components can separate zero while the coarse strip debit is retained.
    disc = arb(src['error_components']['discretization'])
    other_radius = arb(value.rad())-disc.lower()
    floor_margin = disc.lower()-abs(value.mid())-other_radius.upper()
    ck(other_radius>0 and floor_margin>0, 'coarse_discretization_scalar_floor_at_next_parent')
    dp = 5*arb(DD)/Y
    Up = arb(DD)*(Y-2-5/Y-arb(DD).log())+2*arb(DD).log()-c-1
    Kp = -2*arb(DD).log()+c+arb(2).log()+dp+1
    window = Up+(2*arb(DD)).log()-(Up+Kp).log()
    ck(dp<arb(1)/4 and Up+Kp>1, 'next_parent_straddle_domain')
    out = {'scope':'conditional complete fourteen-integral return; original-pair exclusion unproved',
           'program_sha256':sha(Path(__file__)),'input_sha256':FIXED,
           'supplier_sha256':{p:sha(ROOT/p) for p in paths},
           'safe_U_band':[str(L),str(U)],'actual_U_band':[st(Ulo0.lower()),st(Uhi0.upper())],
           'sharp_joint_lambda_coefficient':st(ab(Astar)),'finite_joint_debit':st(debit),
           'necessary_gap_log_lower':st(bound.lower()),
           'gain_over_r641_inherited':st(bound/arb(band['inherited_gap_log_lower'])),
           'new_literal_N_tail_upper':st(tail.upper()),
           'K6_derivative_error_bound':2097152,'complete_K6_derivative_debit':str(deriv_debit),
           'next_actual_parent_U':'7/5','next_actual_parent_native_w':'8131/39554',
           'parent_physical_denominator_digits':len(str(DD)),
           'parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
           'same_T0_parent_level_bounds':[st(value.lower()),st(value.upper())],
           'parent_straddle_log_window_lower':st(window.lower()),'parent_level_contains_zero':value.contains(0),
           'coarse_discretization_scalar_floor_margin':st(floor_margin.lower()),
           'error_components_sha256':hashlib.sha256(json.dumps(src['error_components'],sort_keys=True).encode()).hexdigest(),
           'all_sixteen_allowances_retained':True,'fixed_T0_changed':False,'literal_N_changed':False,
           'integral_terms':14,'original_pair_excluded':False,'physical_realization_verified':False,
           'Lean_acceptance_claimed':False,'verified_metric_delta':0,
           'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values())}
    (HERE/'fourteen_integral_return.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('actual_U_band','sharp_joint_lambda_coefficient','finite_joint_debit',
                     'necessary_gap_log_lower','gain_over_r641_inherited','same_T0_parent_level_bounds',
                     'parent_level_contains_zero','total_assertions')},indent=2))


if __name__ == '__main__': main()
