"""Independent exact/directed support for the conditional twelfth return.

Only pre-r656 inputs are read. Infinite physical reconstruction, reciprocity
and actual absolute-continuity supplier premises remain unverified here.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
import sympy as sy
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
COUNT=Counter()
def ck(v,key):
    assert v,key
    COUNT[key]+=1
def read(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(x):
    x=Q(x)
    return arb(x.numerator)/x.denominator
def st(x):return x.str(180,more=True)
def chain(s):
    v=1+1/s
    Z=9+1/v;J=2+1/Z;T=2+1/J;U=1+1/T
    S=11+1/U;R=2+1/S;V=1+1/R;W=1+1/V;v0=2+1/W
    return v,Z,J,T,U,S,R,V,W,v0
def ns(s):
    return [11480*s+10379,4421*s+3997,2638*s+2385,1783*s+1612,
            855*s+773,73*s+66,52*s+47,21*s+19,10*s+9,s+1,s,1]
def pairs(l,u):
    a,b=ns(l),ns(u)
    return [(min(a[i+1]/a[i],b[i+1]/b[i]),max(a[i+1]/a[i],b[i+1]/b[i]))
            for i in range(11)]
def eta(s):
    v,Z,J,T,U,S,R,V,W,v0=chain(s)
    return s*Z*T*S*V*v0

def symbolic():
    x,H=sy.symbols('x H',positive=True)
    A=(4421+11480*H)*x+3997+10379*H
    t=ns(x)[0]/A
    v,Z,J,T,U,S,R,V,W,v0=chain(x)
    ck(sy.cancel(t-v0/(1+H*v0))==0,'original_t')
    ck(sy.cancel(sy.diff(t,x)-1/A**2)==0,'positive_orientation')
    ck(sy.cancel(x*((3997+10379*H)*v+424+1101*H)-A)==0,'full_new_supplier_leading_coefficient')
    ck(sy.cancel(x*v*Z*J*T*U*S*R*V*W*(1+H*v0)-A)==0,'complete_cubic_multiplier')
    # Each original coordinate ratio is a distinct raw reciprocity stage.
    expected=[1/v0,v0-2,W-1,V-1,R-2,S-11,U-1,T-2,J-2,Z-9,v-1]
    for j,r in enumerate(expected):ck(sy.cancel(r-ns(x)[j+1]/ns(x)[j])==0,'eleven_literal_raw_arguments')
    # Expand the affine formal source in symbols, checking every coefficient.
    P,p0,ph=sy.symbols('P p0 ph')
    gs=sy.symbols('g0:11');ints=[sy.symbols(f'I{i} J{i}') for i in range(12)]
    val=ph
    for j in reversed(range(11)):
        r=ns(x)[j+1]/ns(x)[j];j1,j2=ints[j+1]
        val=p0+gs[j]+r**3*val-6*j2+2*r*j1
    i1,i2=ints[0]
    raw=A**3*(P-t**3*val+6*i2-2*t*i1)
    target=A**3*P+6*A**3*i2-2*ns(x)[0]*A**2*i1
    for j in range(11):
        j1,j2=ints[j+1]
        target+=-ns(x)[j]**3*(p0+gs[j])+6*ns(x)[j]**3*j2-2*ns(x)[j+1]*ns(x)[j]**2*j1
    all_atoms=[P,p0,ph,*gs,*(a for p in ints for a in p)]
    for a in all_atoms:ck(sy.cancel(sy.diff(raw-target+ph,a))==0,'full_return_all_formal_coefficients')
    for a in [a for p in ints for a in p]:ck(sy.cancel(sy.diff(target,a))!=0,'twenty_four_nonzero_integral_coefficients')
    ck(sy.diff(target,p0)==-sum(n**3 for n in ns(x)[:-1]),'eleven_raw_offsets_retained')
    old,g,J1,J2=[sy.Function(n) for n in ('K10','g','J1','J2')]
    ret=x**3*(old(v)-p0-g(1/x))+6*x**3*J2(1/x)-2*x**2*J1(1/x)
    der=sy.diff(ret,x);kp,gp,pv=sy.symbols('kp gp pv')
    replacements={z:{old:kp,g:gp,J1:pv/x,J2:pv/x**2}[z.expr.expr.func] for z in der.atoms(sy.Subs)}
    expected=3*x*x*old(v)-x*kp-3*x*x*(p0+g(1/x))+x*gp+18*x*x*J2(1/x)-4*x*J1(1/x)-4*pv/x
    ck(sy.cancel(der.xreplace(replacements)-expected)==0,'complete_supplier_derivative_no_Phi_derivative')
    l,u=sy.symbols('l u',positive=True)
    af=lambda z:(4421+11480*H)*z+3997+10379*H
    tf=lambda z:(11480*z+10379)/af(z)
    nl,nu=ns(l),ns(u)
    # Derivatives of these consecutive ratios alternate -,+,-,... .
    joint=tf(u)/tf(l)**2
    for j in range(11):
        deriv=sy.factor(sy.diff(ns(x)[j+1]/ns(x)[j],x))
        positive=bool(deriv>0)
        ck(positive==(j%2==1),'alternating_raw_pair_directions')
        d,e=(nl[j+1]/nl[j],nu[j+1]/nu[j]) if positive else (nu[j+1]/nu[j],nl[j+1]/nl[j])
        joint*=e/d**2
    factor=(eta(u)/eta(l))**3*af(l)**2/af(u)
    ck(sy.factor(joint-factor)==0,'sharp_joint_factor_identity')
    ck(sy.cancel(factor.subs(u,l)-af(l))==0,'sharp_geometric_diagonal_limit')
    for fun in (lambda z:z,*[lambda z,i=i:chain(z)[i] for i in (1,3,5,7,9)]):
        ck(sy.factor(sy.diff(fun(x),x))>0,'six_eta_factors_increase')
    es=sy.symbols('e0:12');cs=sy.symbols('c0:11')
    tr=sum((-1)**j*sy.prod(cs[:j])*(es[j]+cs[j]*es[j+1]) for j in range(11))
    ck(sy.expand(tr-es[0]-sy.prod(cs)*es[11])==0,'ten_internal_errors_cancel_odd_endpoint_parity')
    pp,ff,Ac,M,a,b,E0=sy.symbols('pp ff Ac M a b E0')
    qs=sy.symbols('q2:12');gg=sy.symbols('g1:12');ee=sy.symbols('e1:12')
    def rec(first):
        z=first+pp*(gg[0]+ee[0])
        for i,qx in enumerate(qs,2):z=qx*(z+(-1)**(i+1)*(gg[i-1]+ee[i-1]))
        return z
    r1,r2=rec(ff*Ac),rec(pp*(-M/a**2-E0))
    ck(sy.cancel((r1-r2).subs(ff,pp*b/a**2).subs(M,-b*Ac-a*a*E0))==0,'both_original_same_fixed_level_equations')
    ck(sy.diff(r1,Ac)==ff*sy.prod(qs),'positive_normalized_returned_secant')

def main():
    symbolic();ctx.prec=60000
    paths=['r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json',
           'r655/refined_source.json','r655/fixed_parent_level.json','r652/twenty_two_integral_return.json']
    inp,sm,phy,native,src,band,prior=[read(p) for p in paths]
    ck(sha(ROOT/paths[0])==src['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','original_input_hash')
    ck(sha(ROOT/paths[4])==band['source_sha256'],'literal_r655_source')
    ck(prior['K10_derivative_error_bound']==2**31,'old_actual_derivative_bound')
    ck(len(src['error_components'])==20,'all_twenty_allowances')
    ck(src['full_infinite_source_tail_retained'] and not src['old_coarse_complete_source_unioned_into_fine'],'complete_infinite_source_not_coarse_union')
    ck((src['K_bits'],src['B_bits'],src['h'],src['strip_half_width'])==(488,504,'1/360','3*pi/8'),'original_cutoffs')
    for z in src['error_components'].values():ck(arb(z)>0,'every_analytic_allowance_positive')
    cc=native['centers'][-1];q,q0=int(cc['q']),int(cc['qprev'])
    U0=int(Q(*map(int,cc['r']))*q);U1=(U0*q0+1)//q
    B=5*q+q0;H=Q(34*q+7*q0,B)
    D9=39554*q+8131*q0;P9=39554*U0+8131*U1
    D10=372871*q+76650*q0;P10=372871*U0+76650*U1
    D11=D9+D10;P11=P9+P10
    ck(U1*q-U0*q0==1 and P11*D10-P10*D11==1,'positive_full_physical_determinant')
    phys=lambda s:(P11*s+P10)/(D11*s+D10)
    A=lambda s:(4421+11480*H)*s+3997+10379*H
    tf=lambda s:(11480*s+10379)/A(s)
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    ck(sm['smooth_floor_places']==4037,'original_smooth_floor')
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(z).upper() for z in sm['Green_error_components']),arb(0)).upper())
    analytic=sum((arb(z).upper() for z in src['error_components'].values()),arb(0))
    source=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    def level(x):
        dx=ab(x-yc)
        ck(-1<arb(sm['original_window_coordinate'])+Y*dx<1,'original_window')
        return smooth-source+Y*dx+arb(0,green)+arb(0,(abs(dx)*(arb(31)/2-abs(dx).log())).upper())
    alpha=Q(5*U0+U1,B);fa=level(alpha);Q0=4*q+q0
    E2=2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo=(-fa.upper()-2*E2)*arb(B)**2/Y;thi=(-fa.lower()+2*E2)*arb(B)**2/Y
    inverse=lambda t:(10379-ab(3997+10379*H)*t)/(ab(4421+11480*H)*t-11480)
    sl,su=inverse(tlo),inverse(thi)
    vl,vu=map(arb,band['actual_V11_band'])
    ck(sl.overlaps(1/(vu-1)) and su.overlaps(1/(vl-1)),'direct_original_t_inverse_same_roots')
    L,U=Q('1.30021645567910'),Q('1.36383406229735')
    ck(ab(L)<sl<su<ab(U) and 1<L<U<Q(3,2),'outward_same_root_band')
    Astar,tmax=A(L),tf(U)
    ck(B*A(L)==D11*L+D10 and B*A(U)==D11*U+D10,'full_denominators_equal_variable_supplier')
    lam0=arb(B)*(Y-2-arb(B).log());delta=5*arb(B)/Y;C=arb.pi()**2/48
    c=1-(2*arb.pi()).log()+arb.const_euler()
    ck(c-ab(tmax).log()-1+ab(tmax)/B>0,'hsec_positive_without_convexity')
    pb=pairs(L,U);fs=[e/d**2 for d,e in pb]
    low=[-1,None,0,None,-2,None,-1,None,-2,None,0]
    high=[None,1,None,1,None,1,None,1,None,1,None]
    for (d,e),ll,hh in zip(pb,low,high):
        ck(0<d<e and 3*d>e,'ordered_complete_signed_kernel')
        if ll is not None:ck(ab(d).log()+1-c-ab(e)>ll,'odd_signed_g_lower')
        if hh is not None:ck(ab(e).log()+1-c-ab(d)<hh,'even_signed_g_upper')
        ck(8*C*ab(e)**2<1,'all_complete_centered_remainders_less_one')
    # Direct normalized recurrence with one-sided bounds g_i+E_i.
    debit=2*ab(fs[0])
    for i,f in enumerate(fs[1:],2):
        add=(1-low[i-1]) if i%2 else (high[i-1]+1)
        debit=ab(f)*(debit+add)
    tail=1/(2*arb(B)**2*ab(Astar)**2)
    necessary=ab(Astar)*(lam0-delta-8*C*ab(tmax)**2)-debit-1-tail
    ck(necessary>arb(band['inherited_gap_log_lower']),'strict_necessary_gap_improvement')
    # Supplier: 1<s<3/2, |g(1/s)|<1, |g'(1/s)|<1.
    ck((arb(2)/3).log()+1-c-arb(2)/3>0,'gprime_positive_two_thirds_to_one')
    ck((arb(2)/3)*((arb(2)/3).log()-c)-arb(2)/9>-1 and -c-arb(1)/2<1,'g_bound_two_thirds_to_one')
    ck((arb(2)/3).log()+1-c-1>-1 and 1-c-arb(2)/3<1,'gprime_bound_two_thirds_to_one')
    derivative=Q(9,4)+Q(3,2)*2**31+9+Q(3,2)+4
    ck(derivative<Q(2**32),'complete_derivative_error_bound')
    ck(ab(Astar)*lam0>2**32,'supplier_strict_increase_same_roots')
    for i in range(1,13):
        for j in range(i+1,15):
            l=L+(U-L)*Q(i,16);u=L+(U-L)*Q(j,16)
            a,b=tf(l),tf(u);pa=pairs(l,u)
            joint=b/a**2
            for d,e in pa:joint*=e/d**2
            factor=(eta(u)/eta(l))**3*A(l)**2/A(u)
            ck(joint==factor,'exact_independent_joint_factor')
            ck(eta(u)/eta(l)>u/l>A(u)/A(l)>1,'sharp_factor_proof_ratios')
            ck(factor>A(u)**2/A(l)>A(u)>Astar,'sharp_joint_lower_bound')
            ck(all(e/d**2<f for (d,e),f in zip(pa,fs)),'rectangle_factor_maxima')
            gap=phys(u)-phys(l)
            ck(gap>0 and b-a==B*B*gap,'same_physical_positive_gap')
            ck(u-l==gap*(D11*l+D10)*(D11*u+D10),'both_full_denominators')
            prod=Q(1);cp=Q(1);dp=Q(1)
            for d,e in pa:prod*=d*e;cp*=d*d/e;dp*=d**3
            ck(u-l==(b-a)/(a*b*prod),'eleven_reciprocal_gap_factors')
            N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=N*gap<1,'literal_physical_cutoff_N')
            tail0=a*b/(4*B*B*N*gap);tail11=tail0*prod
            ck(tail11==1/(4*N*(u-l)) and ab(tail11)<tail,'literal_N_final_tail')
            ck(tail0+cp*tail11==a*b*(1+dp)/(4*B*B*N*gap),'complete_endpoint_debit_after_ten_cancellations')
    pstar=Q(4,3);parent=phys(pstar);D=4*D11+3*D10;p=4*P11+3*P10
    ck(L<pstar<U,'parent_in_same_root_band')
    ck(not any(L<Q(n,d)<U for d in (1,2) for n in range(5)),'smallest_parent_denominator_three')
    w=Q(569074,2768313)
    ck(parent==Q(p,D)==(U0+U1*w)/(q+q0*w) and D==2768313*q+569074*q0,'literal_new_parent')
    # 4*1-3*1=1, with positive physical determinant.
    inv=D11+D10
    ck(p*inv%D==1,'parent_modular_inverse')
    for x in (L,(L+pstar)/2,(pstar+U)/2,U):
        eps=x-pstar;disp=D*D*(phys(x)-parent)
        ck(disp==9*eps/(1+Q(3*D11,D)*eps),'both_positive_displacement_branches')
        ck(Q(inv,D)+1/disp==Q(1,3)+1/(9*eps),'both_exact_parent_reciprocal_phases')
    value=level(parent)
    dp=5*arb(D)/Y
    up=arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-c-1
    kp=-2*arb(D).log()+c+arb(2).log()+dp+1
    window=up+(2*arb(D)).log()-(up+kp).log()
    threshold=(value.rad().upper()-abs(value.mid()))/2
    ranked=sorted(((arb(v).upper(),k) for k,v in src['error_components'].items()),reverse=True)
    out={'scope':'independent conditional twelfth return, no original-pair exclusion',
         'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in paths},
         'owner_r656_artifacts_read':False,'safe_s_band':[str(L),str(U)],
         'actual_s_band':[st(sl.lower()),st(su.upper())],
         'sharp_joint_lambda_coefficient':st(ab(Astar)), 'finite_joint_debit':st(debit),
         'necessary_gap_log_lower':st(necessary.lower()),'literal_N_tail_upper':st(tail.upper()),
         'complete_derivative_error_debit':str(derivative),'K11_derivative_error_bound':2**32,
         'parent_s':str(pstar),'parent_native_w':str(w),'parent_modular_inverse':str(inv),
         'parent_physical_denominator_digits':len(str(D)),
         'parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
         'parent_level_bounds':[st(value.lower()),st(value.upper())],
         'parent_level_contains_zero':value.contains(0),'parent_straddle_log_window_lower':st(window.lower()),
         'single_radius_separation_threshold':st(threshold),
         'largest_analytic_components':[[k,st(v)] for v,k in ranked],
         'all_twenty_allowances_retained':True,'error_components_sha256':hashlib.sha256(json.dumps(src['error_components'],sort_keys=True).encode()).hexdigest(),
         'actual_finite_radius':st(arb(src['finite_grid']).rad()),'complete_analytic_radius':st(analytic),
         'integral_terms':24,'raw_offsets':11,'physical_orientation':1,
         'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,
         'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'independent_twelfth.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('actual_s_band','sharp_joint_lambda_coefficient','finite_joint_debit','necessary_gap_log_lower','literal_N_tail_upper','parent_level_bounds','parent_level_contains_zero','single_radius_separation_threshold','total_assertions')},indent=2))
if __name__=='__main__':main()
