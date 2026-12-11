"""Exact and directed finite support for a conditional tenth reciprocal return.

The infinite physical reconstruction and original-pair exclusion are unproved.
This program supplies no Lean acceptance or numerical theorem about infinity.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from importlib.util import module_from_spec, spec_from_file_location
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


def ck(v, label):
    assert v, label
    COUNT[label] += 1


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT / p).read_text())
def ab(q):
    q = Q(q)
    return arb(q.numerator) / q.denominator
def st(v): return v.str(170, more=True)


def symbolic():
    Z, H = sy.symbols('Z H', positive=True)
    J = 2 + 1/Z
    T = 2 + 1/J
    U = 1 + 1/T
    S = 11 + 1/U
    R = 2 + 1/S
    V = 1 + 1/R
    W = 1 + 1/V
    v = 2 + 1/W
    A = (424+1101*H)*Z+(181+470*H)
    ns = [1101*Z+470,424*Z+181,253*Z+108,171*Z+73,82*Z+35,
          7*Z+3,5*Z+2,2*Z+1,Z,sy.Integer(1)]
    t = ns[0]/A
    P, p0, ph = sy.symbols('P p0 ph')
    gs = sy.symbols('g0:9')
    ints = [sy.symbols(f'I{i}_1 I{i}_2') for i in range(10)]
    value = ph
    for k in reversed(range(9)):
        r = ns[k+1]/ns[k]
        j1,j2 = ints[k+1]
        value = p0+gs[k]+r**3*value-6*j2+2*r*j1
    i1,i2 = ints[0]
    raw = P-t**3*value+6*i2-2*t*i1
    full = A**3*P+6*A**3*i2-2*ns[0]*A**2*i1
    for k in range(9):
        j1,j2 = ints[k+1]
        full += -ns[k]**3*(p0+gs[k])+6*ns[k]**3*j2-2*ns[k+1]*ns[k]**2*j1
    residual = A**3*raw-full+ph
    atoms = [P,p0,ph,*gs,*(x for pair in ints for x in pair)]
    for atom in atoms:
        ck(sy.cancel(sy.diff(residual,atom))==0,'every_complete_return_coefficient')
    ck(residual.subs(dict.fromkeys(atoms,0))==0,'complete_return_constant')
    for x in [x for pair in ints for x in pair]:
        ck(sy.cancel(sy.diff(full,x))!=0,'twenty_nonzero_integral_coefficients')
    ck(sy.diff(full,p0)==-sum(n**3 for n in ns[:-1]),'all_nine_raw_offsets')
    ck(sy.cancel(t-v/(1+H*v))==0,'literal_original_t')
    ck(sy.cancel(Z*J*T*U*S*R*V*W*(1+H*v)-A)==0,'complete_cubic_multiplier')
    ck(sy.cancel(sy.diff(t,Z)-1/A**2)==0,'positive_physical_orientation')
    K,g,J1,J2 = [sy.Function(s) for s in ('K8','g','J1','J2')]
    rec = Z**3*(K(J)-p0-g(1/Z))+6*Z**3*J2(1/Z)-2*Z**2*J1(1/Z)
    deriv = sy.diff(rec,Z)
    kp,gp,pv = sy.symbols('kp gp pv')
    replacement = {s:{K:kp,g:gp,J1:pv/Z,J2:pv/Z**2}[s.expr.expr.func]
                   for s in deriv.atoms(sy.Subs)}
    expected = (3*Z**2*K(J)-Z*kp-3*Z**2*(p0+g(1/Z))+Z*gp
                +18*Z**2*J2(1/Z)-4*Z*J1(1/Z)-4*pv/Z)
    ck(sy.cancel(deriv.xreplace(replacement)-expected)==0,'actual_derivative_without_Phi_derivative')
    ck(sy.cancel(Z*((181+470*H)*J+(62+161*H))-A)==0,'actual_positive_variable_lambda_coefficient')
    l,u = sy.symbols('l u',positive=True)
    af = lambda x:(424+1101*H)*x+(181+470*H)
    tf = lambda x:(1101*x+470)/af(x)
    jf = lambda x:2+1/x
    Tf = lambda x:2+1/jf(x)
    Uf = lambda x:1+1/Tf(x)
    Sf = lambda x:11+1/Uf(x)
    Rf = lambda x:2+1/Sf(x)
    Vf = lambda x:1+1/Rf(x)
    Wf = lambda x:1+1/Vf(x)
    vf = lambda x:2+1/Wf(x)
    pairs = [(1/vf(u),1/vf(l)),(vf(l)-2,vf(u)-2),
             (Wf(u)-1,Wf(l)-1),(Vf(l)-1,Vf(u)-1),
             (Rf(u)-2,Rf(l)-2),(Sf(l)-11,Sf(u)-11),
             (Uf(u)-1,Uf(l)-1),(Tf(l)-2,Tf(u)-2),(1/u,1/l)]
    eta = lambda x:x*Tf(x)*Sf(x)*vf(x)*Vf(x)
    factor = (eta(u)/eta(l))**3*af(l)**2/af(u)
    joint = tf(u)/tf(l)**2
    for lo,hi in pairs: joint *= hi/lo**2
    ck(sy.factor(joint-factor)==0,'exact_correlated_positive_joint_factor')
    for fun,den in [(Tf,lambda x:2*x+1),(Sf,lambda x:7*x+3),
                    (vf,lambda x:424*x+181),(Vf,lambda x:171*x+73)]:
        ck(sy.cancel(fun(u)-fun(l)-(u-l)/(den(l)*den(u)))==0,'all_four_eta_factors_increase')
    eps = sy.symbols('eps',positive=True)
    ck(sy.cancel(sy.limit(factor.subs(u,l+eps),eps,0)-af(l))==0,'sharp_geometric_diagonal_infimum')
    ee = sy.symbols('epsilon0:10')
    cs = sy.symbols('c0:9')
    transport = sum((-1)**i*sy.prod(cs[:i])*(ee[i]+cs[i]*ee[i+1]) for i in range(9))
    ck(sy.expand(transport-ee[0]-sy.prod(cs)*ee[9])==0,'eight_internal_errors_cancel_positive_endpoint')
    p,f,Ac,M,a,b,E0 = sy.symbols('p f Ac M a b E0')
    qs,gg,er = sy.symbols('q2:10'),sy.symbols('g1:10'),sy.symbols('e1:10')
    def couple(first):
        z = first+p*(gg[0]+er[0])
        for i,qx in enumerate(qs,2): z = qx*(z+(-1)**(i+1)*(gg[i-1]+er[i-1]))
        return z
    first,second = couple(f*Ac),couple(p*(-M/a**2-E0))
    ck(sy.cancel((first-second).subs(f,p*b/a**2).subs(M,-b*Ac-a*a*E0))==0,
       'both_original_fixed_level_equations')
    ck(sy.diff(first,Ac)==f*sy.prod(qs),'positive_returned_secant_leading_sign')


def main():
    symbolic()
    ctx.prec = 60000
    paths = ('r519/input.json','r519/smooth.json','r558/joint_supplier.json',
             'r611/native_child.json','r648/refined_source.json','r648/fixed_parent_level.json',
             'r646/eighteen_integral_return.json')
    inp,sm,phy,native,src,band,previous = [read(p) for p in paths]
    ck(sha(ROOT/paths[0])==FIXED==src['input_sha256'],'literal_original_input')
    ck(sha(ROOT/paths[4])==band['source_sha256'],'source_bound_to_same_root_band')
    ck(len(src['error_components'])==20,'all_twenty_analytic_allowances')
    for v in src['error_components'].values(): ck(arb(v)>0,'every_debit_positive')
    ck((src['K_bits'],src['B_bits'],src['h'],src['strip_half_width'])==
       (488,504,'1/360','3*pi/8'),'actual_source_cutoffs_and_spacing')
    ck(src['old_coarse_complete_source_unioned_into_fine'] is False and
       src['full_infinite_source_tail_retained'] is True,'actual_new_source_full_infinite_tail')
    ck(sm['smooth_floor_places']==4037,'unchanged_original_smooth_floor')
    ck(previous['K8_derivative_error_bound']==33554432,'inherited_actual_supplier')
    cc = native['centers'][-1]
    q,q0 = int(cc['q']),int(cc['qprev'])
    U0 = int(Q(*map(int,cc['r']))*q)
    U1 = (U0*q0+1)//q
    B = 5*q+q0
    H = Q(34*q+7*q0,B)
    D8,P8 = 16885*q+3471*q0,16885*U0+3471*U1
    D9,P9 = 39554*q+8131*q0,39554*U0+8131*U1
    ck(U1*q-U0*q0==1 and P9*D8-P8*D9==1,'literal_positive_physical_chart')
    ck(6<H<7,'actual_fixed_H')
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
        ck(-1<arb(sm['original_window_coordinate'])+Y*d<1,'original_physical_window')
        transport = abs(d)*(arb(31)/2-abs(d).log())
        return smooth-source+Y*d+arb(0,green)+arb(0,transport.upper())
    alpha = Q(5*U0+U1,B)
    fa = level(alpha)
    Q0 = 4*q+q0
    E2 = 2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo = (-fa.upper()-2*E2)*arb(B)**2/Y
    thi = (-fa.lower()+2*E2)*arb(B)**2/Y
    inverse = lambda t:(470-(181+470*ab(H))*t)/((424+1101*ab(H))*t-1101)
    zl,zu = inverse(tlo),inverse(thi)
    jl,ju = map(arb,band['actual_J_band'])
    ck(zl.overlaps(1/(ju-2)) and zu.overlaps(1/(jl-2)),'same_root_band_direct_original_t_inverse')
    L,U = Q('9.20651218397258'),Q('9.96428140438066')
    ck(ab(L)<zl<zu<ab(U) and 9<L<U<10,'outward_tenth_cell')
    A = lambda x:(424+1101*H)*x+(181+470*H)
    tf = lambda x:(1101*x+470)/A(x)
    jf = lambda x:2+1/x
    Tf = lambda x:2+1/jf(x)
    Uf = lambda x:1+1/Tf(x)
    Sf = lambda x:11+1/Uf(x)
    Rf = lambda x:2+1/Sf(x)
    Vf = lambda x:1+1/Rf(x)
    Wf = lambda x:1+1/Vf(x)
    vf = lambda x:2+1/Wf(x)
    pairs = lambda l,u:[(1/vf(u),1/vf(l)),(vf(l)-2,vf(u)-2),
        (Wf(u)-1,Wf(l)-1),(Vf(l)-1,Vf(u)-1),(Rf(u)-2,Rf(l)-2),
        (Sf(l)-11,Sf(u)-11),(Uf(u)-1,Uf(l)-1),(Tf(l)-2,Tf(u)-2),(1/u,1/l)]
    pb = pairs(L,U)
    factors = [hi/lo**2 for lo,hi in pb]
    pmax,q2,q3,q4,q5,q6,q7,q8,q9 = factors
    Astar,tmax = A(L),tf(U)
    C = arb.pi()**2/48
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    lam0 = arb(B)*(Y-2-arb(B).log())
    delta = 5*arb(B)/Y
    ck(c-ab(tmax).log()-1+ab(tmax)/B>0,'original_hsec_nonnegative')
    low = [-1,None,0,None,-2,None,-1,None,-2]
    high = [None,1,None,1,None,1,None,1,None]
    for (lo,hi),ll,hh in zip(pb,low,high):
        ck(0<lo<hi,'ordered_actual_reciprocal_pair')
        ck(3*lo>hi,'centered_integral_kernel_has_fixed_sign')
        if ll is not None: ck(ab(lo).log()+1-c-ab(hi)>ll,'oriented_gsec_lower')
        if hh is not None: ck(ab(hi).log()+1-c-ab(lo)<hh,'oriented_gsec_upper')
        ck(8*C*ab(hi)**2<1,'every_complete_centered_remainder_below_one')
    debit6 = ab(q6)*(ab(q5)*(ab(q4)*(ab(q3)*(2*ab(q2)*(ab(pmax)+1)+1)+2)+3)+2)
    debit7 = ab(q7)*(debit6+2)
    debit8 = ab(q8)*(debit7+2)
    debit = ab(q9)*(debit8+3)
    tail = 1/(2*arb(B)**2*ab(Astar)**2)
    bound = ab(Astar)*(lam0-delta-8*C*ab(tmax)**2)-debit-1-tail
    inherited = arb(band['inherited_gap_log_lower'])
    ck(bound>inherited,'strictly_stronger_necessary_gap')
    ck((arb(10).log()+abs(c)+arb(1)/18)/9<1,'complete_g_bound_on_one_tenth_to_one_ninth')
    ck(arb(10).log()-1+c+arb(1)/9<3 and -arb(9).log()+1-c-arb(1)/10<3,
       'complete_gprime_bound_on_one_tenth_to_one_ninth')
    deriv = 100+10*33554432+400+30+1
    ck(deriv==335544851<536870912,'complete_actual_K9_derivative_debit')
    ck(ab(Astar)*lam0>536870912,'actual_K9_strictly_increases_between_same_roots')
    ck(536870912-debit-ab(Astar)*(delta+8*C*ab(tmax)**2)>0,
       'joint_bound_beats_supplier_only_after_leading_cancellation')
    phys = lambda x:(P9*x+P8)/(D9*x+D8)
    eta = lambda x:x*Tf(x)*Sf(x)*vf(x)*Vf(x)
    for i in range(1,18):
        lo = L+(U-L)*Q(i,20)
        for j in range(i+1,20):
            hi = L+(U-L)*Q(j,20)
            a,b = tf(lo),tf(hi)
            pp = pairs(lo,hi)
            qs = [v/u**2 for u,v in pp]
            ff = b/a**2
            for x in qs: ff *= x
            fact = (eta(hi)/eta(lo))**3*A(lo)**2/A(hi)
            ck(ff==fact and ff>A(hi)**2/A(lo)>A(hi)>Astar,'correlated_factor_strict_bound')
            ck(eta(hi)/eta(lo)>hi/lo>A(hi)/A(lo),'eta_ratio_beats_affine_denominator_ratio')
            ck(all(x<m for x,m in zip(qs,factors)),'all_nine_finite_factor_bounds')
            gap = phys(hi)-phys(lo)
            ck(gap>0 and B*B*gap==b-a,'same_original_positive_physical_gap')
            ck(hi-lo==gap*(D9*lo+D8)*(D9*hi+D8),'full_denominator_gap')
            prod,cp,lp = Q(1),Q(1),Q(1)
            for u,v in pp: prod*=u*v; cp*=u*u/v; lp*=u**3
            ck(hi-lo==(b-a)/(a*b*prod),'all_nine_reciprocal_gap_factors')
            N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=N*gap<1,'literal_original_N')
            tail0 = a*b/(4*B*B*N*gap)
            tail9 = tail0*prod
            ck(tail9==1/(4*N*(hi-lo)) and ab(tail9)<tail,'complete_original_N_endpoint_tail')
            ck(tail0+cp*tail9==a*b*(1+lp)/(4*B*B*N*gap),'endpoint_debit_after_eight_signed_cancellations')
    parentZ = Q(19,2)
    ck(L<parentZ<U,'next_parent_is_interior')
    ck(not any(L<n<U for n in range(9,11)),'least_parent_denominator_two')
    parent = phys(parentZ)
    DD,p = 19*D9+2*D8,19*P9+2*P8
    w = Q(161431,785296)
    ck(parent==Q(p,DD) and DD==785296*q+161431*q0,'next_parent_native_X_161431_over_785296')
    ck(parent==(U0+U1*w)/(q+q0*w),'next_parent_literal_unimodular_numerator')
    inv = D8+9*D9
    ck(p*inv%DD==1,'next_parent_literal_modular_inverse')
    for x in (L,(L+parentZ)/2,(parentZ+U)/2,U):
        eps = x-parentZ
        scaled = DD*DD*(phys(x)-parent)
        ck(scaled==4*eps/(1+Q(2*D9,DD)*eps),'both_parent_displacement_branches')
        ck(Q(inv,DD)+1/scaled==Q(1,2)+1/(4*eps),'complete_next_parent_reciprocal_phase')
    value = level(parent)
    dp = 5*arb(DD)/Y
    Up = arb(DD)*(Y-2-5/Y-arb(DD).log())+2*arb(DD).log()-c-1
    Kp = -2*arb(DD).log()+c+arb(2).log()+dp+1
    window = Up+(2*arb(DD)).log()-(Up+Kp).log()
    ck(dp<arb(1)/4 and Up+Kp>1,'complete_next_parent_straddle_domain')
    threshold = (value.rad().upper()-abs(value.mid()))/2
    largest = max((arb(v).upper(),key) for key,v in src['error_components'].items())
    obstruction = bool(value.contains(0) and threshold>largest[0])
    if obstruction:
        for val in src['error_components'].values():
            ck(arb(val)<threshold,'each_single_analytic_component_obstructed_in_radius_model')
    ranked = sorted(((arb(v).upper(),key) for key,v in src['error_components'].items()),reverse=True)
    top3 = sum((v for v,_ in ranked[:3]),arb(0))
    top4 = sum((v for v,_ in ranked[:4]),arb(0))
    ck(top3<threshold<top4,'at_least_four_scalar_debits_needed_in_fixed_radius_model')
    # Proposed actual acquisitions, not acquired values or an assertion of sign.
    spec = spec_from_file_location('r649_discrepancy',ROOT/'r563/denominator_discrepancy.py')
    disc = module_from_spec(spec)
    spec.loader.exec_module(disc)
    phase = Q(int(inp['A']),int(inp['S']))
    aphys = ab(Q(int(inp['a_num']),int(inp['a_den'])))
    stages = [('omitted_r632_cutoff_increment',472,480,-29159),
              ('omitted_r593_cutoff_increment',416,424,-25533),
              ('omitted_r608_cutoff_increment',456,464,-28099),
              ('omitted_r602_cutoff_increment',432,440,-26553)]
    proposal = []
    for key,ob,nb,last in stages:
        budget = disc.budget(phase,2**nb)
        C2,C3,n0 = ab(budget['C2']),ab(budget['C3']),arb(2**ob+1)
        mean = arb(2**nb-2**ob)/(12*arb(phase.denominator)**2)
        def ht(j):
            T = (arb(j)/90).exp()
            ck(n0*T>3,'proposed_historical_tail_monotonicity_domain')
            return (C2+mean+abs(aphys)*C3/(3*n0))*(-n0*T).exp()*(T*T+2*T/n0+2/n0**2)/4
        ck(ht(last).overlaps(arb(src['error_components'][key])),
           'current_quarter_weight_historical_tail_reconstructed')
        end = last
        while not ht(end)<arb('1e-292'): end+=1
        ck(ht(end)<arb('1e-292')<ht(end-1),'minimal_proposed_residual_endpoint')
        proposal.append({'debit':key,'old_bits':ob,'new_bits':nb,'first_j':last+1,
                         'last_j':end,'nodes':end-last,'source_spacing':'1/90',
                         'actual_weight':'1/360','complete_residual_upper':st(ht(end).upper())})
    out = {
        'scope':'conditional complete twenty-integral return; original-pair exclusion unproved',
        'program_sha256':sha(Path(__file__)),'input_sha256':FIXED,
        'supplier_sha256':{p:sha(ROOT/p) for p in paths},
        'safe_Z_band':[str(L),str(U)],'actual_Z_band':[st(zl.lower()),st(zu.upper())],
        'sharp_joint_lambda_coefficient':st(ab(Astar)),'finite_joint_debit':st(debit),
        'necessary_gap_log_lower':st(bound.lower()),'gain_over_inherited':st(bound/inherited),
        'literal_N_tail_upper':st(tail.upper()),'K9_derivative_error_bound':536870912,
        'complete_K9_derivative_debit':deriv,'next_actual_parent_Z':str(parentZ),
        'next_actual_parent_native_w':str(w),'next_parent_modular_inverse_native':str(inv),
        'parent_physical_denominator_digits':len(str(DD)),
        'parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
        'same_T0_parent_level_bounds':[st(value.lower()),st(value.upper())],
        'parent_level_contains_zero':value.contains(0),'parent_straddle_log_window_lower':st(window.lower()),
        'actual_finite_radius':st(arb(src['finite_grid']).rad()),
        'complete_analytic_radius':st(analytic),'largest_analytic_component':[largest[1],st(largest[0])],
        'single_radius_separation_threshold':st(threshold),
        'single_component_signed_refinement_obstructed':obstruction,
        'single_component_obstruction_margin':st(threshold-largest[0]),
        'largest_three_debits':st(top3),'largest_four_debits':st(top4),
        'three_component_obstruction_margin':st(threshold-top3),
        'next_four_historical_banks':proposal,
        'proposal_dependency_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),
        'error_components_sha256':hashlib.sha256(json.dumps(src['error_components'],sort_keys=True).encode()).hexdigest(),
        'all_twenty_allowances_retained':True,'fixed_T0_changed':False,'literal_N_changed':False,
        'integral_terms':20,'raw_offsets':9,'original_pair_excluded':False,
        'physical_realization_verified':False,'Lean_acceptance_claimed':False,'verified_metric_delta':0,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'twenty_integral_return.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('actual_Z_band','sharp_joint_lambda_coefficient',
        'finite_joint_debit','necessary_gap_log_lower','gain_over_inherited',
        'same_T0_parent_level_bounds','parent_level_contains_zero',
        'single_component_signed_refinement_obstructed','single_component_obstruction_margin',
        'total_assertions')},indent=2))


if __name__=='__main__': main()
