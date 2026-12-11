"""Complete conditional twelfth physical return, with unchanged r655 source.

Exact finite algebra and directed scalar evidence; infinite reconstruction,
reciprocity and original AC realization remain premises, without Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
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
def ab(x):
    x = Q(x)
    return arb(x.numerator)/x.denominator
def st(x): return x.str(180, more=True)

def coords(s):
    v = 1+1/s
    Z = 9+1/v
    J = 2+1/Z
    T = 2+1/J
    U = 1+1/T
    S = 11+1/U
    R = 2+1/S
    V = 1+1/R
    W = 1+1/V
    v0 = 2+1/W
    return v,Z,J,T,U,S,R,V,W,v0

def numerators(s):
    return [11480*s+10379,4421*s+3997,2638*s+2385,1783*s+1612,
            855*s+773,73*s+66,52*s+47,21*s+19,10*s+9,s+1,s,sy.Integer(1)]

def pairs(l,u):
    vl,zl,jl,tl,ul,sl,rl,Vl,wl,v0l = coords(l)
    vu,zu,ju,tu,uu,su,ru,Vu,wu,v0u = coords(u)
    return [(1/v0u,1/v0l),(v0l-2,v0u-2),(wu-1,wl-1),(Vl-1,Vu-1),
            (ru-2,rl-2),(sl-11,su-11),(uu-1,ul-1),(tl-2,tu-2),
            (ju-2,jl-2),(zl-9,zu-9),(vu-1,vl-1)]

def eta(s):
    v,Z,J,T,U,S,R,V,W,v0 = coords(s)
    return s*Z*T*S*V*v0

def symbolic():
    x,H = sy.symbols('x H', positive=True)
    v,Z,J,T,U,S,R,V,W,v0 = coords(x)
    A = (4421+11480*H)*x+3997+10379*H
    ns = numerators(x)
    t = ns[0]/A
    ck(sy.cancel(t-v0/(1+H*v0))==0,'original_t_coordinate')
    ck(sy.cancel(sy.diff(t,x)-1/A**2)==0,'positive_physical_orientation')
    ck(sy.cancel(x*v*Z*J*T*U*S*R*V*W*(1+H*v0)-A)==0,'complete_cubic_multiplier')
    P,p0,ph = sy.symbols('P p0 ph')
    gs = sy.symbols('g0:11')
    ints = [sy.symbols(f'I{i}_1 I{i}_2') for i in range(12)]
    val = ph
    for k in reversed(range(11)):
        r = ns[k+1]/ns[k]
        j1,j2 = ints[k+1]
        val = p0+gs[k]+r**3*val-6*j2+2*r*j1
    i1,i2 = ints[0]
    raw = P-t**3*val+6*i2-2*t*i1
    full = A**3*P+6*A**3*i2-2*ns[0]*A**2*i1
    for k in range(11):
        j1,j2 = ints[k+1]
        full += -ns[k]**3*(p0+gs[k])+6*ns[k]**3*j2-2*ns[k+1]*ns[k]**2*j1
    residual = A**3*raw-full+ph
    atoms = [P,p0,ph,*gs,*(z for pp in ints for z in pp)]
    for atom in atoms:
        ck(sy.cancel(sy.diff(residual,atom))==0,'complete_return_coefficient')
    ck(residual.subs(dict.fromkeys(atoms,0))==0,'complete_return_constant')
    for z in [z for pp in ints for z in pp]:
        ck(sy.cancel(sy.diff(full,z))!=0,'twenty_four_nonzero_integral_coefficients')
    ck(sy.diff(full,p0)==-sum(n**3 for n in ns[:-1]),'eleven_raw_offsets')
    K,g,J1,J2 = [sy.Function(s) for s in ('K10','g','J1','J2')]
    ret = x**3*(K(v)-p0-g(1/x))+6*x**3*J2(1/x)-2*x**2*J1(1/x)
    deriv = sy.diff(ret,x)
    kp,gp,pv = sy.symbols('kp gp pv')
    replacements = {z:{K:kp,g:gp,J1:pv/x,J2:pv/x**2}[z.expr.expr.func]
                    for z in deriv.atoms(sy.Subs)}
    expected = (3*x**2*K(v)-x*kp-3*x**2*(p0+g(1/x))+x*gp
                +18*x**2*J2(1/x)-4*x*J1(1/x)-4*pv/x)
    ck(sy.cancel(deriv.xreplace(replacements)-expected)==0,'actual_derivative_without_Phi_derivative')
    A10 = lambda z:(3997+10379*H)*z+424+1101*H
    ck(sy.cancel(x*A10(v)-A)==0,'actual_positive_variable_lambda_coefficient')
    l,u = sy.symbols('l u',positive=True)
    af = lambda z:(4421+11480*H)*z+3997+10379*H
    tf = lambda z:(11480*z+10379)/af(z)
    factor = (eta(u)/eta(l))**3*af(l)**2/af(u)
    joint = tf(u)/tf(l)**2
    for d,e in pairs(l,u): joint *= e/d**2
    ck(sy.factor(joint-factor)==0,'correlated_odd_leading_factor')
    for i in (1,3,5,7,9):
        ck(sy.factor(sy.diff(coords(x)[i],x))>0,'five_other_eta_factors_strictly_increase')
    ck(sy.cancel(factor.subs(u,l)-af(l))==0,'sharp_geometric_diagonal_infimum')
    ee = sy.symbols('epsilon0:12')
    cs = sy.symbols('c0:11')
    transport = sum((-1)**i*sy.prod(cs[:i])*(ee[i]+cs[i]*ee[i+1]) for i in range(11))
    ck(sy.expand(transport-ee[0]-sy.prod(cs)*ee[11])==0,'ten_internal_errors_cancel_positive_transport_endpoint')
    p,f,Ac,M,a,b,E0 = sy.symbols('p f Ac M a b E0')
    qs,gg,er = sy.symbols('q2:12'),sy.symbols('g1:12'),sy.symbols('e1:12')
    def couple(first):
        z = first+p*(gg[0]+er[0])
        for i,qx in enumerate(qs,2): z = qx*(z+(-1)**(i+1)*(gg[i-1]+er[i-1]))
        return z
    first,second = couple(f*Ac),couple(p*(-M/a**2-E0))
    ck(sy.cancel((first-second).subs(f,p*b/a**2).subs(M,-b*Ac-a*a*E0))==0,
       'both_original_fixed_T0_equations')
    ck(sy.diff(first,Ac)==f*sy.prod(qs),'positive_Phi_secant_leading_coefficient')

def main():
    symbolic()
    ctx.prec = 60000
    paths = ('r519/input.json','r519/smooth.json','r558/joint_supplier.json',
             'r611/native_child.json','r655/refined_source.json','r655/fixed_parent_level.json',
             'r652/twenty_two_integral_return.json')
    inp,sm,phy,native,src,band,prev = [read(p) for p in paths]
    ck(sha(ROOT/paths[0])==FIXED==src['input_sha256'],'same_literal_original_input')
    ck(sha(ROOT/paths[4])==band['source_sha256'],'same_root_source_bound')
    ck(prev['K10_derivative_error_bound']==2147483648,'actual_inherited_supplier_bound')
    ck(len(src['error_components'])==20,'all_twenty_analytic_allowances')
    for v in src['error_components'].values(): ck(arb(v)>0,'all_analytic_debits_positive')
    ck(src['error_components']==read('r654/refined_source.json')['error_components'],
       'all_twenty_strings_byte_unchanged')
    ck((src['K_bits'],src['B_bits'],src['h'],src['strip_half_width'])==
       (488,504,'1/360','3*pi/8'),'all_original_cutoffs_retained')
    ck(src['full_infinite_source_tail_retained'] and
       not src['old_coarse_complete_source_unioned_into_fine'],'complete_tail_not_coarse_union')
    cc = native['centers'][-1]
    q,q0 = int(cc['q']),int(cc['qprev'])
    U0 = int(Q(*map(int,cc['r']))*q)
    U1 = (U0*q0+1)//q
    B = 5*q+q0
    H = Q(34*q+7*q0,B)
    D9,P9 = 39554*q+8131*q0,39554*U0+8131*U1
    D10,P10 = 372871*q+76650*q0,372871*U0+76650*U1
    D11,P11 = D10+D9,P10+P9
    ck(U1*q-U0*q0==1 and P11*D10-P10*D11==1,'positive_full_physical_chart')
    ck(6<H<7,'fixed_actual_H')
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
    inverse = lambda t:(10379-(3997+10379*ab(H))*t)/((4421+11480*ab(H))*t-11480)
    sl,su = inverse(tlo),inverse(thi)
    vl,vu = map(arb,band['actual_V11_band'])
    ck(sl.overlaps(1/(vu-1)) and su.overlaps(1/(vl-1)),'same_original_roots_from_complete_t_inverse')
    L,U = Q('1.30021645567910'),Q('1.36383406229735')
    ck(ab(L)<sl<su<ab(U) and 1<L<U<Q(3,2),'outward_twelfth_same_root_rectangle')
    A = lambda x:(4421+11480*H)*x+3997+10379*H
    tf = lambda x:(11480*x+10379)/A(x)
    phys = lambda x:(P11*x+P10)/(D11*x+D10)
    pb = pairs(L,U)
    factors = [e/d**2 for d,e in pb]
    pp,q2,q3,q4,q5,q6,q7,q8,q9,q10,q11 = factors
    Astar,tmax = A(L),tf(U)
    ck(B*A(L)==D11*L+D10 and B*A(U)==D11*U+D10,'both_full_physical_denominator_identities')
    C = arb.pi()**2/48
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    lam0 = arb(B)*(Y-2-arb(B).log())
    delta = 5*arb(B)/Y
    ck(c-ab(tmax).log()-1+ab(tmax)/B>0,'hsec_nonnegative_from_hprime')
    lower = [-1,None,0,None,-2,None,-1,None,-2,None,0]
    upper = [None,1,None,1,None,1,None,1,None,1,None]
    for (d,e),ll,hh in zip(pb,lower,upper):
        ck(0<d<e and 3*d>e,'ordered_pair_signed_kernel_domain')
        if ll is not None: ck(ab(d).log()+1-c-ab(e)>ll,'complete_oriented_gsec_lower')
        if hh is not None: ck(ab(e).log()+1-c-ab(d)<hh,'complete_oriented_gsec_upper')
        ck(8*C*ab(e)**2<1,'every_complete_E_less_than_one')
    debit6 = ab(q6)*(ab(q5)*(ab(q4)*(ab(q3)*(2*ab(q2)*(ab(pp)+1)+1)+2)+3)+2)
    debit10 = ab(q10)*(ab(q9)*(ab(q8)*(ab(q7)*(debit6+2)+2)+3)+2)
    debit = ab(q11)*(debit10+1)
    tail = 1/(2*arb(B)**2*ab(Astar)**2)
    bound = ab(Astar)*(lam0-delta-8*C*ab(tmax)**2)-debit-1-tail
    inherited = arb(band['inherited_gap_log_lower'])
    ck(bound>inherited,'strict_necessary_physical_gap_gain')
    rlo = arb(2)/3
    ck(rlo*(rlo.log()-c)-rlo**2/2>-1 and -c-arb(1)/2<0,
       'g_monotone_endpoint_bounds_on_two_thirds_to_one')
    ck(rlo.log()+1-c-rlo>0 and -c<1,'gprime_positive_and_less_than_one')
    deriv = Q(9,4)+Q(3,2)*2147483648+9+Q(3,2)+4
    ck(deriv<Q(3221225490)<4294967296,'complete_actual_derivative_debit')
    ck(ab(Astar)*lam0>4294967296,'actual_K11_increases_between_same_roots')
    ck(4294967296-debit-ab(Astar)*(delta+8*C*ab(tmax)**2)>0,
       'joint_bound_beats_supplier_after_common_lambda_cancellation')
    for i in range(1,13):
        lo = L+(U-L)*Q(i,15)
        for j in range(i+1,15):
            hi = L+(U-L)*Q(j,15)
            a,b = tf(lo),tf(hi)
            pps = pairs(lo,hi)
            ff = b/a**2
            for d,e in pps: ff *= e/d**2
            exact = (eta(hi)/eta(lo))**3*A(lo)**2/A(hi)
            ck(ff==exact and ff>A(hi)**2/A(lo)>A(hi)>Astar,'correlated_odd_strict_lower_factor')
            ck(eta(hi)/eta(lo)>hi/lo>A(hi)/A(lo)>1,'actual_six_factor_ratio')
            ck(all(e/d**2<m for (d,e),m in zip(pps,factors)),'eleven_rectangle_factor_bounds')
            gap = phys(hi)-phys(lo)
            ck(gap>0 and B*B*gap==b-a,'same_original_positive_physical_gap')
            ck(hi-lo==gap*(D11*lo+D10)*(D11*hi+D10),'both_full_physical_gap_denominators')
            prod,cp,lp = Q(1),Q(1),Q(1)
            for d,e in pps: prod*=d*e; cp*=d*d/e; lp*=d**3
            ck(hi-lo==(b-a)/(a*b*prod),'all_eleven_reciprocal_gap_factors')
            N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=N*gap<1,'literal_original_physical_N')
            tail0 = a*b/(4*B*B*N*gap)
            tail11 = tail0*prod
            ck(tail11==1/(4*N*(hi-lo)) and ab(tail11)<tail,'complete_original_N_tail')
            ck(tail0+cp*tail11==a*b*(1+lp)/(4*B*B*N*gap),'complete_endpoint_tail_after_ten_cancellations')
    ps = Q(4,3)
    ck(L<ps<U and not any(L<Q(n,d)<U for d in (1,2) for n in range(0,4)),
       'least_parent_denominator_three')
    DD,p = 4*D11+3*D10,4*P11+3*P10
    parent = phys(ps)
    w = Q(569074,2768313)
    ck(parent==Q(p,DD) and DD==2768313*q+569074*q0,'next_parent_full_native_coordinate')
    ck(parent==(U0+U1*w)/(q+q0*w),'literal_parent_original_X')
    inv = D11+D10
    ck(p*inv%DD==1,'actual_next_parent_modular_inverse')
    for x in (L,(L+ps)/2,(ps+U)/2,U):
        eps = x-ps
        scaled = DD*DD*(phys(x)-parent)
        ck(scaled==9*eps/(1+Q(3*D11,DD)*eps),'both_positive_parent_displacement_branches')
        ck(Q(inv,DD)+1/scaled==Q(1,3)+1/(9*eps),'literal_next_parent_reciprocal_phase')
    value = level(parent)
    dp = 5*arb(DD)/Y
    Up = arb(DD)*(Y-2-5/Y-arb(DD).log())+2*arb(DD).log()-c-1
    Kp = -2*arb(DD).log()+c+arb(2).log()+dp+1
    window = Up+(2*arb(DD)).log()-(Up+Kp).log()
    ck(dp<arb(1)/4 and Up+Kp>1,'complete_parent_straddle_domain')
    threshold = (value.rad().upper()-abs(value.mid()))/2
    ranked = sorted(((arb(v).upper(),k) for k,v in src['error_components'].items()),reverse=True)
    out = {'scope':'conditional complete twelfth return; original pair not excluded',
        'program_sha256':sha(Path(__file__)),'input_sha256':FIXED,
        'dependency_sha256':{p:sha(ROOT/p) for p in paths},
        'safe_V12_band':[str(L),str(U)],'actual_V12_band':[st(sl.lower()),st(su.upper())],
        'sharp_joint_lambda_coefficient':st(ab(Astar)),'finite_joint_debit':st(debit),
        'necessary_gap_log_lower':st(bound.lower()),'gain_over_inherited':st(bound/inherited),
        'literal_N_tail_upper':st(tail.upper()),'K11_derivative_error_bound':4294967296,
        'complete_K11_derivative_debit':str(deriv),
        'next_parent_V12':str(ps),'next_parent_native_w':str(w),'parent_modular_inverse':str(inv),
        'parent_physical_denominator_digits':len(str(DD)),
        'parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
        'parent_level_bounds':[st(value.lower()),st(value.upper())],
        'parent_level_contains_zero':value.contains(0),'parent_straddle_log_window_lower':st(window.lower()),
        'actual_finite_radius':st(arb(src['finite_grid']).rad()),'complete_analytic_radius':st(analytic),
        'single_radius_separation_threshold':st(threshold),
        'largest_analytic_components':[[k,st(v)] for v,k in ranked],
        'error_components_sha256':hashlib.sha256(json.dumps(src['error_components'],sort_keys=True).encode()).hexdigest(),
        'all_twenty_allowances_retained':True,'fixed_T0_changed':False,'literal_N_changed':False,
        'integral_terms':24,'raw_offsets':11,'physical_orientation':1,
        'original_pair_excluded':False,'physical_realization_verified':False,
        'Lean_acceptance_claimed':False,'verified_metric_delta':0,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'twenty_four_integral_return.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('actual_V12_band','sharp_joint_lambda_coefficient',
        'finite_joint_debit','necessary_gap_log_lower','gain_over_inherited','parent_level_bounds',
        'parent_level_contains_zero','single_radius_separation_threshold','total_assertions')},indent=2))

if __name__=='__main__': main()
