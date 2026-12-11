"""Independent exact/directed finite support for the conditional eleventh return.

Infinite physical source reconstruction, reciprocity and actual AC suppliers
remain premises. No owner r652 artifact or Lean build is used.
"""
from collections import Counter
from fractions import Fraction as Q
from math import prod
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
import sympy as s
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
COUNT=Counter()
def ck(v,k):
    assert v,k
    COUNT[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((ROOT/p).read_text())
def ab(x):
    x=Q(x);return arb(x.numerator)/x.denominator
def st(x):return x.str(180,more=True)
def coordinates(x,H):
    Z=9+1/x;J=2+1/Z;T=2+1/J;U=1+1/T;S=11+1/U
    R=2+1/S;V=1+1/R;W=1+1/V;v=2+1/W
    A=(3997+10379*H)*x+424+1101*H
    t=(10379*x+1101)/A
    return t,A,(Z,J,T,U,S,R,V,W,v)
def pairs(l,u,H):
    tL,_,(ZL,JL,TL,UL,SL,RL,VL,WL,vL)=coordinates(l,H)
    tU,_,(ZU,JU,TU,UU,SU,RU,VU,WU,vU)=coordinates(u,H)
    return [(1/vL,1/vU),(vU-2,vL-2),(WL-1,WU-1),
      (VU-1,VL-1),(RL-2,RU-2),(SU-11,SL-11),
      (UL-1,UU-1),(TU-2,TL-2),(JL-2,JU-2),(ZU-9,ZL-9)]
def old_eta(x,H):
    _,_,(Z,J,T,U,S,R,V,W,v)=coordinates(x,H)
    return Z*T*S*v*V

def symbolic():
    x,H=s.symbols('x H',positive=True)
    t,A,chain=coordinates(x,H)
    Z,J,T,U,S,R,V,W,v=chain
    ck(s.cancel(t-v/(1+H*v))==0,'direct_original_t')
    ck(s.cancel(s.diff(t,x)+1/A**2)==0,'negative_physical_orientation')
    beta=7+1/v
    w=(76650*x+8131)/(372871*x+39554)
    ck(s.cancel(beta/(5*beta-1)-w)==0,'full_native_w')
    ns=[10379*x+1101,3997*x+424,2385*x+253,1612*x+171,
        773*x+82,66*x+7,47*x+5,19*x+2,9*x+1,x,s.Integer(1)]
    P,P0,pv=s.symbols('P P0 pv');gs=s.symbols('g0:10');ints=s.symbols('I0:22')
    value=pv
    for i in reversed(range(10)):
        r=ns[i+1]/ns[i]
        value=P0+gs[i]+r**3*value-6*ints[3+2*i]+2*r*ints[2+2*i]
    physical=P-t**3*value+6*ints[1]-2*t*ints[0]
    K=A**3*P+6*A**3*ints[1]-2*ns[0]*A**2*ints[0]
    for i in range(10):
        K-=ns[i]**3*(P0+gs[i])
        K+=6*ns[i]**3*ints[3+2*i]-2*ns[i+1]*ns[i]**2*ints[2+2*i]
    err=A**3*physical-K+pv
    for atom in (P,P0,pv,*gs,*ints):ck(s.cancel(s.diff(err,atom))==0,'complete_raw_coefficient')
    for atom in ints:ck(s.diff(K,atom)!=0,'twentytwo_nonzero_integrals')
    for atom in gs:ck(s.diff(K,atom)!=0,'ten_nonzero_raw_offsets')
    ck(s.diff(K,P0)==-sum(n**3 for n in ns[:-1]),'ten_complete_Phi0_offsets')
    KK,g,J1,J2=[s.Function(k) for k in ('K9','g','J1','J2')]
    rec=x**3*(KK(Z)-P0-g(1/x))+6*x**3*J2(1/x)-2*x**2*J1(1/x)
    der=s.diff(rec,x);kp,gp=s.symbols('kp gp')
    subst={a:{KK:kp,g:gp,J1:pv/x,J2:pv/x**2}[a.expr.expr.func] for a in der.atoms(s.Subs)}
    expected=3*x**2*KK(Z)-x*kp-3*x**2*(P0+g(1/x))+x*gp+18*x**2*J2(1/x)-4*x*J1(1/x)-4*pv/x
    ck(s.cancel(der.xreplace(subst)-expected)==0,'actual_supplier_derivative_no_Phi_derivative')
    ck(s.cancel(x*((424+1101*H)*Z+181+470*H)-A)==0,'negative_actual_lambda_coefficient')
    ee,cs=s.symbols('e0:11'),s.symbols('c0:10')
    signed=sum((-1)**i*s.prod(cs[:i])*(ee[i]+cs[i]*ee[i+1]) for i in range(10))
    ck(s.expand(signed-ee[0]+s.prod(cs)*ee[10])==0,'nine_internal_signed_errors_cancel_negative_endpoint')
    aa,bb,M,Ac,E0=s.symbols('a b M Ac E0');pf,*qs=s.symbols('p q2 q3 q4 q5 q6 q7 q8 q9 q10');GG=s.symbols('G1:11')
    def returned(first):
        z=first+pf*GG[0]
        for q,gi in zip(qs,GG[1:]):z=-q*(z-gi)
        return s.expand(z)
    first=returned(pf*bb/aa**2*Ac);second=returned(pf*(-M/aa**2-E0))
    ck(s.cancel(first.subs(Ac,(-M-aa*aa*E0)/bb)-second)==0,'both_original_root_equations')
    ck(s.diff(first,Ac)==-pf*s.prod(qs)*bb/aa**2,'negative_secant_leading_sign')
    l,u=s.symbols('l u',positive=True)
    tl,Al,_=coordinates(l,H);tu,Au,_=coordinates(u,H)
    joint=s.prod(e/d**2 for d,e in pairs(l,u,H))*tl/tu**2
    factored=(old_eta(l,H)/old_eta(u,H))**3*Au**2/Al
    ck(s.cancel(joint-factored)==0,'correlated_full_negative_orientation_factor')
    for fun in (lambda z:coordinates(z,H)[2][0],lambda z:coordinates(z,H)[2][2],
                lambda z:coordinates(z,H)[2][4],lambda z:coordinates(z,H)[2][6],
                lambda z:coordinates(z,H)[2][8]):
        num,den=s.fraction(s.cancel(s.diff(fun(x),x)))
        ck(num==-1 and all(v>=0 for v in s.Poly(den,x).all_coeffs()) and s.Poly(den,x).LC()>0,'five_old_eta_factors_strictly_decrease')
    h=s.symbols('h',positive=True)
    ck(s.cancel(s.limit(factored.subs(u,l+h),h,0)-Al)==0,'sharp_geometric_infimum_diagonal_limit')

def main():
    symbolic();ctx.prec=60000
    paths=['r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json',
           'r651/refined_source.json','r651/fixed_parent_level.json','r649/twenty_integral_return.json']
    inp,sm,sup,native,src,band,old=map(read,paths)
    ck(sha(ROOT/paths[0])==src['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_input_hash')
    ck(sha(ROOT/paths[4])==band['source_sha256']=='ecd14ce29484ac109cf3b2dc25e6cb0e26f6e574bdc1b2f412b6b3c80415acfe','literal_current_source_hash')
    for p,h in band['supplier_sha256'].items():ck(sha(ROOT/p)==h,'actual_supplier_hash')
    ck(len(src['error_components'])==20,'all_twenty_allowances')
    for e in src['error_components'].values():ck(arb(e)>0,'every_analytic_allowance_positive')
    ck((src['K_bits'],src['B_bits'],src['h'],src['strip_half_width'])==(488,504,'1/360','3*pi/8'),'literal_source_contract')
    ck(src['full_infinite_source_tail_retained'] and not src['old_coarse_complete_source_unioned_into_fine'],'complete_infinite_tail_and_no_coarse_reunion')
    cc=native['centers'][-1];q,q0=int(cc['q']),int(cc['qprev']);U0=int(Q(*map(int,cc['r']))*q);U1=(U0*q0+1)//q
    B=5*q+q0;H=Q(34*q+7*q0,B)
    d8,p8=16885*q+3471*q0,16885*U0+3471*U1
    d9,p9=39554*q+8131*q0,39554*U0+8131*U1
    d10,p10=9*d9+d8,9*p9+p8
    ck(U1*q-U0*q0==1 and p10*d9-p9*d10==-1,'literal_negative_unimodular_chart')
    t=lambda x:coordinates(x,H)[0];A=lambda x:coordinates(x,H)[1]
    physical=lambda x:(p10*x+p9)/(d10*x+d9)
    Y=arb(sup['physical']['fresh_Y_ball_absolute_precision_retained']);C=arb.pi()**2/48;c=1-(2*arb.pi()).log()+arb.const_euler()
    analytic=sum((arb(x).upper() for x in src['error_components'].values()),arb(0))
    source=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    scale=arb(10)**4037;ck(sm['smooth_floor_places']==4037,'original_smooth_floor')
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(x).upper() for x in sm['Green_error_components']),arb(0)).upper())
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    def level(x):
        dx=ab(x-yc);ck(-1<arb(sm['original_window_coordinate'])+Y*dx<1,'same_physical_window')
        trans=abs(dx)*(arb(31)/2-abs(dx).log())
        return smooth-source+Y*dx+arb(0,green)+arb(0,trans.upper()),trans
    fa,_=level(Q(5*U0+U1,B));qb=4*q+q0
    E2=2*(2+arb(qb).log()+5/Y)/arb(qb)**2+8/arb(qb)**3+2/arb(qb)**4
    tlo=(-fa.upper()-2*E2)*arb(B)**2/Y;thi=(-fa.lower()+2*E2)*arb(B)**2/Y
    invt=lambda tt:(1101-ab(424+1101*H)*tt)/(ab(3997+10379*H)*tt-10379)
    vl,vu=invt(thi),invt(tlo)
    zl,zu=map(arb,band['actual_Z_band'])
    ck(vl.overlaps(1/(zu-9)) and vu.overlaps(1/(zl-9)),'direct_t_inverse_and_reversed_prior_band')
    L,U=Q('1.56771829805993'),Q('1.97947262224160')
    ck(Q(3,2)<L and U<2 and ab(L)<vl<vu<ab(U),'outward_eleventh_root_rectangle')
    maximum=[e/d**2 for d,e in pairs(L,U,H)]
    pm,q2,q3,q4,q5,q6,q7,q8,q9,q10=maximum
    D6=q6*(q5*(q4*(q3*(2*q2*(pm+1)+1)+2)+3)+2)
    D7=q7*(D6+2);D8=q8*(D7+2);D9=q9*(D8+3);D10=q10*(D9+2)
    signs=[(-1,None),(None,1),(0,None),(None,1),(-2,None),(None,1),(-1,None),(None,1),(-2,None),(None,1)]
    for (d,e),(ll,hh) in zip(pairs(L,U,H),signs):
        ck(0<d<e<1 and 3*d>e,'complete_ordered_fixed_sign_kernel_pairs')
        if ll is not None:ck(ab(d).log()+1-c-ab(e)>ll,'oriented_gsec_lower')
        if hh is not None:ck(ab(e).log()+1-c-ab(d)<hh,'oriented_gsec_upper')
        ck(8*C*ab(e)**2<1,'complete_centered_remainder_below_one')
    Ast=A(L);tmax=t(L);lam0=arb(B)*(Y-2-arb(B).log());delta=5*arb(B)/Y
    ck(c-ab(tmax).log()-1+ab(tmax)/B>0,'positive_original_hsec')
    tail=1/(2*arb(B)**2*ab(Ast)**2)
    lower=ab(Ast)*(lam0-delta-8*C*ab(tmax)**2)-ab(D10)-1-tail
    inherited=arb(band['inherited_gap_log_lower']);ck(lower>inherited,'strictly_stronger_original_gap_barrier')
    ck((arb(2).log()+abs(c)+arb(1)/3)*arb(2)/3<1,'complete_raw_g_bound')
    for ep in [Q(1,2),Q(2,3)]:
        gp=ab(ep).log()+1-c-ab(ep);ck(-1<gp<1,'complete_raw_gprime_bound')
    ck(old['K9_derivative_error_bound']==536870912,'previous_actual_derivative_bound')
    deriv=4+2*536870912+16+2+3
    ck(deriv==1073741849 and deriv<2147483648,'complete_actual_supplier_derivative_debit')
    ck(ab(Ast)*lam0>2147483648,'actual_K10_decreases_between_same_roots')
    ck(2147483648-ab(D10)-ab(Ast)*(delta+8*C*ab(tmax)**2)>0,'joint_secant_beats_supplier_only_after_lambda_cancellation')
    for i in range(1,12):
      for j in range(i+1,15):
        l,u=L+(U-L)*Q(i,16),L+(U-L)*Q(j,16);a,b=t(u),t(l);ps=pairs(l,u,H)
        fac=prod(e/d**2 for d,e in ps)*b/a**2
        exact=(old_eta(l,H)/old_eta(u,H))**3*A(u)**2/A(l)
        ck(fac==exact and fac>A(u)**2/A(l)>A(u)>Ast,'exact_sharp_correlated_factor')
        ck(all(e/d**2<m for (d,e),m in zip(ps,maximum)),'ten_uniform_reciprocal_factor_bounds')
        gap=physical(l)-physical(u)
        ck(gap>0 and B*B*gap==b-a,'same_original_negative_physical_orientation')
        ck(u-l==gap*(d10*l+d9)*(d10*u+d9),'both_full_physical_denominators')
        ck(B*A(l)==d10*l+d9,'literal_full_denominator')
        dp=prod(d*e for d,e in ps)
        ck(u-l==(b-a)/(a*b*dp),'ten_reciprocal_gap_factors')
        N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
        ck(Q(1,2)<=N*gap<1,'literal_physical_N')
        tau0=a*b/(4*B*B*N*gap);tau10=dp*tau0
        ck(tau10==1/(4*N*(u-l)) and ab(tau10)<tail,'literal_N_complete_endpoint_tail')
        cp=prod(d*d/e for d,e in ps)
        ck(tau0+cp*tau10==tau0*(1+prod(d**3 for d,e in ps)),'two_endpoint_debit_after_nine_cancellations')
    prior=None
    for n in (10,100,1000,10000):
        l,u=L+(U-L)/(n+1),L+(U-L)/n
        fac=(old_eta(l,H)/old_eta(u,H))**3*A(u)**2/A(l)
        ck(fac>Ast and (prior is None or fac-Ast<prior),'sharp_geometric_diagonal_sequence');prior=fac-Ast
    parent=None
    for den in range(1,100):
        num=L.numerator*den//L.denominator+1
        if Q(num,den)<U:parent=Q(num,den);break
    ck(parent==Q(5,3),'smallest_denominator_interior_parent')
    nn,dd=parent.numerator,parent.denominator;pp=nn*p10+dd*p9;DD=nn*d10+dd*d9
    w=(76650*parent+8131)/(372871*parent+39554)
    ck(w==Q(407643,1983017),'actual_parent_original_w')
    ck(DD==1983017*q+407643*q0 and pp==1983017*U0+407643*U1,'full_parent_physical_fraction')
    inv=2*d10+d9
    ck(pp*inv%DD==1 and 0<inv<DD and pow(pp,-1,DD)==inv,'parent_literal_modular_inverse')
    for off in (Q(-1,100),Q(1,100),Q(-1,1000),Q(1,1000)):
        sd=DD*DD*(physical(parent+off)-Q(pp,DD))
        ck(sd==-9*off/(1+Q(3*d10,DD)*off),'both_negative_parent_displacement_orientations')
        ck(Q(inv,DD)+1/sd==Q(1,3)-1/(9*off),'full_parent_reciprocal_phase')
    pl,transport=level(Q(pp,DD))
    dp=5*arb(DD)/Y
    Up=arb(DD)*(Y-2-5/Y-arb(DD).log())+2*arb(DD).log()-c-1
    Kp=-2*arb(DD).log()+c+arb(2).log()+dp+1
    window=Up+(2*arb(DD)).log()-(Up+Kp).log()
    ck(dp<arb(1)/4 and Up+Kp>1,'original_parent_straddle_domain')
    ordered=sorted(((arb(v).upper(),k) for k,v in src['error_components'].items()),key=lambda x:float(x[0]),reverse=True)
    threshold=min(-pl.lower(),pl.upper())/2
    out={'scope':'independent finite support for conditional twenty-two-integral return','program_sha256':sha(Path(__file__)),
        'owner_r652_artifacts_read':False,'supplier_sha256':{p:sha(ROOT/p) for p in paths},
        'safe_V11_band':[str(L),str(U)],'actual_V11_band':[st(vl.lower()),st(vu.upper())],
        'sharp_joint_lambda_coefficient':st(ab(Ast)),'finite_joint_debit':st(ab(D10)),
        'necessary_gap_log_lower':st(lower.lower()),'gain_over_inherited':st(lower/inherited),
        'derivative_error_budget':deriv,'derivative_error_bound':2147483648,'literal_N_tail_upper':st(tail.upper()),
        'next_parent_V11':str(parent),'next_parent_native_w':str(w),'next_parent_modular_inverse':str(inv),
        'next_parent_physical_denominator_digits':len(str(DD)),
        'next_parent_original_H_denominator_digits':len(str(((1000*Q(pp,DD)+1)/(2001*Q(pp,DD)+2)).denominator)),
        'same_T0_parent_level_bounds':[st(pl.lower()),st(pl.upper())],'same_T0_parent_level_contains_zero':pl.contains(0),
        'parent_straddle_log_window_lower':st(window.lower()),'transport_allowance':st(transport),'complete_Green_allowance':st(green),
        'independent_radius_separation_threshold':st(threshold),
        'analytic_components_ordered':[[k,st(v)] for v,k in ordered],
        'all_twenty_allowances_retained':True,'literal_N_changed':False,'fixed_T0_changed':False,
        'physical_realization_verified':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False,
        'integral_terms':22,'raw_offsets':10,'intermediate_signed_errors_cancelled':9,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'independent_eleventh.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('actual_V11_band','sharp_joint_lambda_coefficient','finite_joint_debit','necessary_gap_log_lower','gain_over_inherited','same_T0_parent_level_bounds','same_T0_parent_level_contains_zero','total_assertions')},indent=2),flush=True)
if __name__=='__main__':main()
