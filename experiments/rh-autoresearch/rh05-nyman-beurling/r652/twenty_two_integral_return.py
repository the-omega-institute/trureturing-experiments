"""Exact and directed support for the conditional eleventh physical return.

The literal infinite physical reconstruction and reciprocity remain premises.
No original-pair exclusion, uniform all-depth claim or Lean acceptance follows.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from importlib.util import module_from_spec, spec_from_file_location
import hashlib
import json
import sys
import sympy as sy
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNT = Counter()
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'

def ck(v, name):
    assert v, name
    COUNT[name] += 1

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator

def st(v): return v.str(180, more=True)

def coords(x):
    Z = 9+1/x
    J = 2+1/Z
    T = 2+1/J
    U = 1+1/T
    S = 11+1/U
    R = 2+1/S
    V = 1+1/R
    W = 1+1/V
    v = 2+1/W
    return Z,J,T,U,S,R,V,W,v

def numerators(x):
    return [10379*x+1101,3997*x+424,2385*x+253,1612*x+171,
            773*x+82,66*x+7,47*x+5,19*x+2,9*x+1,x,sy.Integer(1)]

def pairs(l,u):
    zl,jl,tl,ul,sl,rl,vl,wl,vll = coords(l)
    zu,ju,tu,uu,su,ru,vu,wu,vuu = coords(u)
    return [(1/vll,1/vuu),(vuu-2,vll-2),(wl-1,wu-1),(vu-1,vl-1),
            (rl-2,ru-2),(su-11,sl-11),(ul-1,uu-1),(tu-2,tl-2),
            (jl-2,ju-2),(zu-9,zl-9)]

def eta(x):
    Z,J,T,U,S,R,V,W,v = coords(x)
    return Z*T*S*v*V

def symbolic():
    x,H = sy.symbols('x H', positive=True)
    Z,J,T,U,S,R,V,W,v = coords(x)
    A = (3997+10379*H)*x+424+1101*H
    ns = numerators(x)
    t = ns[0]/A
    ck(sy.cancel(t-v/(1+H*v))==0,'original_t_coordinate')
    ck(sy.cancel(sy.diff(t,x)+1/A**2)==0,'negative_physical_orientation')
    ck(sy.cancel(x*Z*J*T*U*S*R*V*W*(1+H*v)-A)==0,'complete_cubic_multiplier')
    P,p0,ph = sy.symbols('P p0 ph')
    gs = sy.symbols('g0:10')
    ints = [sy.symbols(f'I{i}_1 I{i}_2') for i in range(11)]
    val = ph
    for k in reversed(range(10)):
        r = ns[k+1]/ns[k]
        j1,j2 = ints[k+1]
        val = p0+gs[k]+r**3*val-6*j2+2*r*j1
    i1,i2 = ints[0]
    raw = P-t**3*val+6*i2-2*t*i1
    full = A**3*P+6*A**3*i2-2*ns[0]*A**2*i1
    for k in range(10):
        j1,j2 = ints[k+1]
        full += -ns[k]**3*(p0+gs[k])+6*ns[k]**3*j2-2*ns[k+1]*ns[k]**2*j1
    residual = A**3*raw-full+ph
    atoms = [P,p0,ph,*gs,*(z for pp in ints for z in pp)]
    for atom in atoms:
        ck(sy.cancel(sy.diff(residual,atom))==0,'complete_return_coefficient')
    ck(residual.subs(dict.fromkeys(atoms,0))==0,'complete_return_constant')
    for z in [z for pp in ints for z in pp]:
        ck(sy.cancel(sy.diff(full,z))!=0,'twenty_two_nonzero_integral_coefficients')
    ck(sy.diff(full,p0)==-sum(n**3 for n in ns[:-1]),'ten_raw_reciprocity_offsets')
    K,g,J1,J2 = [sy.Function(s) for s in ('K9','g','J1','J2')]
    ret = x**3*(K(Z)-p0-g(1/x))+6*x**3*J2(1/x)-2*x**2*J1(1/x)
    deriv = sy.diff(ret,x)
    kp,gp,pv = sy.symbols('kp gp pv')
    replacements = {s:{K:kp,g:gp,J1:pv/x,J2:pv/x**2}[s.expr.expr.func]
                    for s in deriv.atoms(sy.Subs)}
    expected = (3*x**2*K(Z)-x*kp-3*x**2*(p0+g(1/x))+x*gp
                +18*x**2*J2(1/x)-4*x*J1(1/x)-4*pv/x)
    ck(sy.cancel(deriv.xreplace(replacements)-expected)==0,'actual_derivative_no_Phi_derivative')
    A9 = lambda z:(424+1101*H)*z+181+470*H
    ck(sy.cancel(x*A9(Z)-A)==0,'actual_negative_variable_lambda_coefficient')
    l,u = sy.symbols('l u',positive=True)
    af = lambda z:(3997+10379*H)*z+424+1101*H
    tf = lambda z:(10379*z+1101)/af(z)
    factor = (eta(l)/eta(u))**3*af(u)**2/af(l)
    joint = tf(l)/tf(u)**2
    for d,e in pairs(l,u): joint *= e/d**2
    ck(sy.factor(joint-factor)==0,'correlated_even_leading_factor')
    for f in [lambda z:coords(z)[i] for i in (0,2,4,6,8)]:
        ck(sy.factor(sy.diff(f(x),x))<0,'five_eta_factors_strictly_decrease')
    ee = sy.symbols('epsilon0:11')
    cs = sy.symbols('c0:10')
    transport = sum((-1)**i*sy.prod(cs[:i])*(ee[i]+cs[i]*ee[i+1]) for i in range(10))
    ck(sy.expand(transport-ee[0]+sy.prod(cs)*ee[10])==0,'nine_internal_errors_cancel_negative_endpoint')
    p,f,Ac,M,a,b,E0 = sy.symbols('p f Ac M a b E0')
    qs,gg,er = sy.symbols('q2:11'),sy.symbols('g1:11'),sy.symbols('e1:11')
    def couple(first):
        z = first+p*(gg[0]+er[0])
        for i,qx in enumerate(qs,2): z = qx*(z+(-1)**(i+1)*(gg[i-1]+er[i-1]))
        return z
    first,second = couple(f*Ac),couple(p*(-M/a**2-E0))
    ck(sy.cancel((first-second).subs(f,p*b/a**2).subs(M,-b*Ac-a*a*E0))==0,
       'both_original_fixed_T0_equations')
    ck(sy.diff(first,Ac)==f*sy.prod(qs),'minus_Phi_secant_positive_leading_coefficient')
    ck(sy.cancel(factor.subs(u,l)-af(l))==0,'sharp_geometric_diagonal_infimum')

def main():
    symbolic()
    ctx.prec = 60000
    paths = ('r519/input.json','r519/smooth.json','r558/joint_supplier.json',
             'r611/native_child.json','r651/refined_source.json','r651/fixed_parent_level.json',
             'r649/twenty_integral_return.json')
    inp,sm,phy,native,src,band,previous = [read(p) for p in paths]
    ck(sha(ROOT/paths[0])==FIXED==src['input_sha256'],'literal_original_input')
    ck(sha(ROOT/paths[4])==band['source_sha256'],'same_root_serialized_source')
    ck(len(src['error_components'])==20,'all_twenty_analytic_allowances')
    for vv in src['error_components'].values(): ck(arb(vv)>0,'every_analytic_allowance_positive')
    ck((src['K_bits'],src['B_bits'],src['h'],src['strip_half_width'])==
       (488,504,'1/360','3*pi/8'),'all_original_source_cutoffs')
    ck(src['full_infinite_source_tail_retained'] is True and
       src['old_coarse_complete_source_unioned_into_fine'] is False,'complete_tail_not_coarse_union')
    ck(previous['K9_derivative_error_bound']==536870912,'actual_previous_supplier_bound')
    cc = native['centers'][-1]
    q,q0 = int(cc['q']),int(cc['qprev'])
    U0 = int(Q(*map(int,cc['r']))*q)
    U1 = (U0*q0+1)//q
    B = 5*q+q0
    H = Q(34*q+7*q0,B)
    D9,P9 = 39554*q+8131*q0,39554*U0+8131*U1
    D10,P10 = 372871*q+76650*q0,372871*U0+76650*U1
    ck(U1*q-U0*q0==1 and P10*D9-P9*D10==-1,'negative_full_physical_chart')
    ck(6<H<7,'actual_fixed_H')
    yc = Q(int(inp['y_num']),int(inp['y_den']))
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places']==4037,'actual_smooth_floor')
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
    inverse = lambda t:(1101-(424+1101*ab(H))*t)/((3997+10379*ab(H))*t-10379)
    vl,vu = inverse(thi),inverse(tlo)
    zl,zu = map(arb,band['actual_Z_band'])
    ck(vl.overlaps(1/(zu-9)) and vu.overlaps(1/(zl-9)),'same_roots_reversed_original_t_inverse')
    L,U = Q('1.56771829805993'),Q('1.97947262224160')
    ck(ab(L)<vl<vu<ab(U) and Q(3,2)<L<U<2,'outward_eleventh_cell')
    A = lambda x:(3997+10379*H)*x+424+1101*H
    tf = lambda x:(10379*x+1101)/A(x)
    phys = lambda x:(P10*x+P9)/(D10*x+D9)
    pb = pairs(L,U)
    factors = [e/d**2 for d,e in pb]
    pp,q2,q3,q4,q5,q6,q7,q8,q9,q10 = factors
    Astar,tmax = A(L),tf(L)
    ck(B*A(L)==D10*L+D9 and B*A(U)==D10*U+D9,'full_denominator_identity')
    C = arb.pi()**2/48
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    lam0 = arb(B)*(Y-2-arb(B).log())
    delta = 5*arb(B)/Y
    ck(c-ab(tmax).log()-1+ab(tmax)/B>0,'hsec_nonnegative_without_convexity')
    lower = [-1,None,0,None,-2,None,-1,None,-2,None]
    upper = [None,1,None,1,None,1,None,1,None,1]
    for (d,e),ll,hh in zip(pb,lower,upper):
        ck(0<d<e and 3*d>e,'ordered_pair_with_signed_kernel')
        if ll is not None: ck(ab(d).log()+1-c-ab(e)>ll,'complete_oriented_gsec_lower')
        if hh is not None: ck(ab(e).log()+1-c-ab(d)<hh,'complete_oriented_gsec_upper')
        ck(8*C*ab(e)**2<1,'every_complete_E_less_than_one')
    debit6 = ab(q6)*(ab(q5)*(ab(q4)*(ab(q3)*(2*ab(q2)*(ab(pp)+1)+1)+2)+3)+2)
    debit = ab(q10)*(ab(q9)*(ab(q8)*(ab(q7)*(debit6+2)+2)+3)+2)
    tail = 1/(2*arb(B)**2*ab(Astar)**2)
    bound = ab(Astar)*(lam0-delta-8*C*ab(tmax)**2)-debit-1-tail
    inherited = arb(band['inherited_gap_log_lower'])
    ck(bound>inherited,'strict_necessary_physical_gap_gain')
    # g'(r)=log r+1-c-r; r in [1/2,2/3].
    ck((arb(2).log()+abs(c)+arb(1)/3)*arb(2)/3<1,'g_on_half_to_two_thirds')
    ck(-arb(2).log()+1-c-arb(2)/3>-1 and
       (arb(2)/3).log()+1-c-arb(1)/2<1,'gprime_on_half_to_two_thirds')
    deriv = 2*536870912+4+16+2+3
    ck(deriv==1073741849<2147483648,'complete_actual_derivative_debit')
    ck(ab(Astar)*lam0>2147483648,'actual_K10_decreases_between_same_roots')
    ck(2147483648-debit-ab(Astar)*(delta+8*C*ab(tmax)**2)>0,
       'joint_bound_beats_supplier_after_common_leading_cancellation')
    for i in range(1,18):
        lo = L+(U-L)*Q(i,20)
        for j in range(i+1,20):
            hi = L+(U-L)*Q(j,20)
            a,b = tf(hi),tf(lo)
            pps = pairs(lo,hi)
            ff = b/a**2
            for d,e in pps: ff *= e/d**2
            exact = (eta(lo)/eta(hi))**3*A(hi)**2/A(lo)
            ck(ff==exact and ff>A(hi)**2/A(lo)>A(hi)>Astar,'correlated_even_strict_lower_factor')
            ck(eta(lo)>eta(hi)>0,'actual_five_factor_decreasing_eta')
            ck(all(e/d**2<m for (d,e),m in zip(pps,factors)),'ten_finite_rectangle_factor_bounds')
            gap = phys(lo)-phys(hi)
            ck(gap>0 and B*B*gap==b-a,'same_original_negative_physical_gap')
            ck(hi-lo==gap*(D10*lo+D9)*(D10*hi+D9),'both_full_physical_denominators')
            prod,cp,lp = Q(1),Q(1),Q(1)
            for d,e in pps: prod*=d*e; cp*=d*d/e; lp*=d**3
            ck(hi-lo==(b-a)/(a*b*prod),'all_ten_reciprocal_gap_factors')
            N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=N*gap<1,'literal_original_physical_N')
            tail0 = a*b/(4*B*B*N*gap)
            tail10 = tail0*prod
            ck(tail10==1/(4*N*(hi-lo)) and ab(tail10)<tail,'complete_original_N_tail')
            ck(tail0+cp*tail10==a*b*(1+lp)/(4*B*B*N*gap),'complete_endpoint_tail_after_nine_cancellations')
    parentV = Q(5,3)
    ck(L<parentV<U,'next_parent_is_interior')
    ck(not any(L<Q(n,d)<U for d in (1,2) for n in range(0,5)),
       'next_parent_least_denominator_three')
    parent = phys(parentV)
    DD,p = 5*D10+3*D9,5*P10+3*P9
    w = Q(407643,1983017)
    ck(parent==Q(p,DD) and DD==1983017*q+407643*q0,'next_parent_native_coordinate')
    ck(parent==(U0+U1*w)/(q+q0*w),'literal_parent_original_X')
    inv = 2*D10+D9
    ck(p*inv%DD==1,'actual_next_parent_modular_inverse')
    for x in (L,(L+parentV)/2,(parentV+U)/2,U):
        eps = x-parentV
        scaled = DD*DD*(phys(x)-parent)
        ck(scaled==-9*eps/(1+Q(3*D10,DD)*eps),'both_negative_parent_displacement_branches')
        ck(Q(inv,DD)+1/scaled==Q(1,3)-1/(9*eps),'literal_next_parent_reciprocal_phase')
    value = level(parent)
    dp = 5*arb(DD)/Y
    Up = arb(DD)*(Y-2-5/Y-arb(DD).log())+2*arb(DD).log()-c-1
    Kp = -2*arb(DD).log()+c+arb(2).log()+dp+1
    window = Up+(2*arb(DD)).log()-(Up+Kp).log()
    ck(dp<arb(1)/4 and Up+Kp>1,'full_next_parent_straddle_domain')
    threshold = (value.rad().upper()-abs(value.mid()))/2
    ranked = sorted(((arb(v).upper(),k) for k,v in src['error_components'].items()),reverse=True)
    ck(value.contains(0),'next_physical_parent_unresolved')
    obstructed = sum(1 for v,k in ranked if v<threshold)
    ck(ranked[0][0]<threshold<ranked[0][0]+ranked[1][0],
       'all_single_analytic_refinements_obstructed_but_two_can_pass_best_case_threshold')
    proposal_paths = ('r563/denominator_discrepancy.py','r640/refined_source.json','r641/refined_source.json')
    spec = spec_from_file_location('r652_discrepancy',ROOT/proposal_paths[0])
    disc = module_from_spec(spec)
    spec.loader.exec_module(disc)
    phase = Q(int(inp['A']),int(inp['S']))
    aq = Q(int(inp['a_num']),int(inp['a_den']))
    ck(phase==yc%1 and aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),
       'proposal_actual_source_phase_and_full_moving_coefficient')
    stages = [('omitted_new_cutoff_increment',408,416,
               read(proposal_paths[1])['stages']['omitted_new_cutoff_increment']['last_j']),
              ('omitted_r641_cutoff_increment',480,488,read(proposal_paths[2])['last_j'])]
    proposal = []
    for key,ob,nb,last in stages:
        budget = disc.budget(phase,2**nb)
        C2,C3,n0 = ab(budget['C2']),ab(budget['C3']),arb(2**ob+1)
        mean = arb(2**nb-2**ob)/(12*arb(phase.denominator)**2)
        def ht(j):
            T = (arb(j)/90).exp()
            ck(n0*T>3,'proposed_complete_historical_tail_monotonicity')
            return (C2+mean+abs(ab(aq))*C3/(3*n0))*(-n0*T).exp()*(T*T+2*T/n0+2/n0**2)/4
        ck(ht(last).overlaps(arb(src['error_components'][key])),
           'literal_inherited_quarter_weight_endpoint_reconstructed')
        end = last
        while not ht(end)<arb('1e-294'): end+=1
        ck(ht(end)<arb('1e-294')<ht(end-1),'minimal_next_bank_complete_residual_endpoint')
        proposal.append({'debit':key,'old_bits':ob,'new_bits':nb,'first_j':last+1,
            'last_j':end,'nodes':end-last,'coordinate_spacing':'1/90','actual_weight':'1/360',
            'complete_residual_upper':st(ht(end).upper())})
    out = {'scope':'conditional complete eleventh return; original pair not excluded',
        'program_sha256':sha(Path(__file__)),'input_sha256':FIXED,
        'supplier_sha256':{p:sha(ROOT/p) for p in paths},
        'safe_V11_band':[str(L),str(U)],'actual_V11_band':[st(vl.lower()),st(vu.upper())],
        'sharp_joint_lambda_coefficient':st(ab(Astar)),'finite_joint_debit':st(debit),
        'necessary_gap_log_lower':st(bound.lower()),'gain_over_inherited':st(bound/inherited),
        'literal_N_tail_upper':st(tail.upper()),'K10_derivative_error_bound':2147483648,
        'complete_K10_derivative_debit':deriv,'next_parent_V11':str(parentV),
        'next_parent_native_w':str(w),'parent_modular_inverse':str(inv),
        'parent_physical_denominator_digits':len(str(DD)),
        'parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
        'parent_level_bounds':[st(value.lower()),st(value.upper())],
        'parent_level_contains_zero':value.contains(0),'parent_straddle_log_window_lower':st(window.lower()),
        'actual_finite_radius':st(arb(src['finite_grid']).rad()),'complete_analytic_radius':st(analytic),
        'single_radius_separation_threshold':st(threshold),
        'components_insufficient_singly_in_independent_radius_model':obstructed,
        'single_analytic_refinement_obstruction_margin':st(threshold-ranked[0][0]),
        'next_two_historical_banks':proposal,
        'proposal_dependency_sha256':{p:sha(ROOT/p) for p in proposal_paths},
        'largest_analytic_components':[[k,st(v)] for v,k in ranked[:6]],
        'error_components_sha256':hashlib.sha256(json.dumps(src['error_components'],sort_keys=True).encode()).hexdigest(),
        'all_twenty_allowances_retained':True,'fixed_T0_changed':False,'literal_N_changed':False,
        'integral_terms':22,'raw_offsets':10,'physical_orientation':-1,
        'original_pair_excluded':False,'physical_realization_verified':False,
        'Lean_acceptance_claimed':False,'verified_metric_delta':0,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'twenty_two_integral_return.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('actual_V11_band','sharp_joint_lambda_coefficient',
        'finite_joint_debit','necessary_gap_log_lower','gain_over_inherited',
        'parent_level_bounds','parent_level_contains_zero','single_radius_separation_threshold',
        'next_two_historical_banks','largest_analytic_components','total_assertions')},indent=2))

if __name__=='__main__': main()
