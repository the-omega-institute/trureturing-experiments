"""Independent pre-R662 exact/directed check of conditional return thirteen.

Physical infinite representation, reciprocity and absolutely continuous actual
suppliers are premises; the computation supplies no Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
import sympy as sy
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
C=Counter()
def ck(test,key):
    assert test,key
    C[key]+=1
def read(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(x):
    x=Q(x)
    return arb(x.numerator)/x.denominator
def st(x):return x.str(180,more=True)
def ns(v):
    return [21859*v+11480,8418*v+4421,5023*v+2638,3395*v+1783,
            1628*v+855,139*v+73,99*v+52,40*v+21,19*v+10,2*v+1,v+1,v,sy.Integer(1)]
def chain(v):
    s=1+1/v
    v11=1+1/s;Z=9+1/v11;J=2+1/Z;T=2+1/J;U=1+1/T
    S=11+1/U;R=2+1/S;V=1+1/R;W=1+1/V;v0=2+1/W
    return s,v11,Z,J,T,U,S,R,V,W,v0
def old_eta(v):
    s,v11,Z,J,T,U,S,R,V,W,v0=chain(v)
    return s*Z*T*S*V*v0
def rawpairs(l,u):
    nl,nu=ns(l),ns(u)
    # ratio derivatives start positive and alternate
    return [(nl[i+1]/nl[i],nu[i+1]/nu[i]) if i%2==0 else
            (nu[i+1]/nu[i],nl[i+1]/nl[i]) for i in range(12)]

def symbolic():
    v,H=sy.symbols('v H',positive=True)
    A=(8418+21859*H)*v+4421+11480*H
    n=ns(v);t=n[0]/A
    s,v11,Z,J,T,U,S,R,V,W,v0=chain(v)
    ck(sy.cancel(t-v0/(1+H*v0))==0,'literal_original_t_coordinate')
    ck(sy.cancel(sy.diff(t,v)+1/A**2)==0,'negative_original_physical_orientation')
    A11=lambda z:(4421+11480*H)*z+3997+10379*H
    ck(sy.cancel(v*A11(s)-A)==0,'complete_negative_variable_leading_supplier')
    ck(sy.cancel(v*s*v11*Z*J*T*U*S*R*V*W*(1+H*v0)-A)==0,'complete_cubic_multiplier')
    expected=[1/v0,v0-2,W-1,V-1,R-2,S-11,U-1,T-2,J-2,Z-9,v11-1,s-1]
    for i,r in enumerate(expected):
        ck(sy.cancel(r-n[i+1]/n[i])==0,'twelve_literal_reciprocity_arguments')
        der=sy.factor(sy.diff(r,v))
        ck(bool(der>0)==(i%2==0),'alternating_literal_ratio_orientation')
    P,p0,ph=sy.symbols('P p0 ph')
    gs=sy.symbols('g0:12');ints=[sy.symbols(f'I{i} J{i}') for i in range(13)]
    val=ph
    for i in reversed(range(12)):
        r=n[i+1]/n[i];j1,j2=ints[i+1]
        val=p0+gs[i]+r**3*val-6*j2+2*r*j1
    i1,i2=ints[0]
    raw=A**3*(P-t**3*val+6*i2-2*t*i1)
    target=A**3*P+6*A**3*i2-2*n[0]*A**2*i1
    for i in range(12):
        j1,j2=ints[i+1]
        target+=-n[i]**3*(p0+gs[i])+6*n[i]**3*j2-2*n[i+1]*n[i]**2*j1
    atoms=[P,p0,ph,*gs,*(z for pair in ints for z in pair)]
    for atom in atoms:ck(sy.cancel(sy.diff(raw-target+ph,atom))==0,'complete_return_all_formal_coefficients')
    for atom in [z for pair in ints for z in pair]:
        ck(sy.cancel(sy.diff(target,atom))!=0,'twenty_six_nonzero_Volterra_coefficients')
    ck(sy.diff(target,p0)==-sum(x**3 for x in n[:-1]),'twelve_raw_Phi0_offsets_survive')
    K,g,J1,J2=[sy.Function(z) for z in ('K11','g','J1','J2')]
    ret=v**3*(K(s)-p0-g(1/v))+6*v**3*J2(1/v)-2*v**2*J1(1/v)
    der=sy.diff(ret,v);kp,gp,pv=sy.symbols('kp gp pv')
    repl={z:{K:kp,g:gp,J1:pv/v,J2:pv/v**2}[z.expr.expr.func] for z in der.atoms(sy.Subs)}
    expected=3*v*v*K(s)-v*kp-3*v*v*(p0+g(1/v))+v*gp+18*v*v*J2(1/v)-4*v*J1(1/v)-4*pv/v
    ck(sy.cancel(der.xreplace(repl)-expected)==0,'actual_complete_derivative_without_Phi_derivative')
    l,u=sy.symbols('l u',positive=True)
    af=lambda z:(8418+21859*H)*z+4421+11480*H
    tf=lambda z:ns(z)[0]/af(z)
    nl,nu=ns(l),ns(u)
    joint=tf(l)/tf(u)**2
    for i in range(12):
        d,e=(nl[i+1]/nl[i],nu[i+1]/nu[i]) if i%2==0 else (nu[i+1]/nu[i],nl[i+1]/nl[i])
        joint*=e/d**2
    factor=(old_eta(l)/old_eta(u))**3*af(u)**2/af(l)
    ck(sy.factor(joint-factor)==0,'sharp_even_return_joint_factor_identity')
    ck(sy.cancel(factor.subs(u,l)-af(l))==0,'sharp_geometric_infimum_diagonal_limit')
    for ix in (0,2,4,6,8,10):
        ck(sy.factor(sy.diff(chain(v)[ix],v))<0,'all_six_old_eta_factors_decrease')
    es=sy.symbols('e0:13');cs=sy.symbols('c0:12')
    tr=sum((-1)**i*sy.prod(cs[:i])*(es[i]+cs[i]*es[i+1]) for i in range(12))
    ck(sy.expand(tr-es[0]+sy.prod(cs)*es[12])==0,'eleven_internal_errors_cancel_even_negative_endpoint')
    p,f,Ac,M,a,b,E0=sy.symbols('p f Ac M a b E0')
    qs=sy.symbols('q2:13');gg=sy.symbols('g1:13');ee=sy.symbols('e1:13')
    def rec(first):
        z=first+p*(gg[0]+ee[0])
        for i,qx in enumerate(qs,2):z=qx*(z+(-1)**(i+1)*(gg[i-1]+ee[i-1]))
        return z
    first,second=rec(f*Ac),rec(p*(-M/a**2-E0))
    ck(sy.cancel((first-second).subs(f,p*b/a**2).subs(M,-b*Ac-a*a*E0))==0,'both_original_correlated_root_equations')
    ck(sy.diff(-first,Ac)==-f*sy.prod(qs),'negative_actual_Phi_secant_leading_coefficient')

def main():
    symbolic();ctx.prec=60000
    paths=['r519/input.json','r519/smooth.json','r558/joint_supplier.json',
           'r611/native_child.json','r661/refined_source.json','r661/fixed_parent_level.json',
           'r656/twenty_four_integral_return.json','r661/review/independent_source.json']
    inp,sm,phy,native,src,priorlevel,prev,priorreview=[read(p) for p in paths]
    ck(sha(ROOT/paths[0])==src['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_original_input')
    ck(sha(ROOT/paths[4])==priorlevel['source_sha256'],'same_literal_complete_source')
    ck(prev['K11_derivative_error_bound']==2**32,'actual_previous_same_root_derivative_supplier')
    ck(len(src['error_components'])==20,'all_twenty_analytic_allowances')
    ck(src['full_infinite_source_tail_retained'] and not src['old_coarse_complete_source_unioned_into_fine'],'full_source_tail_without_coarse_union')
    for k,v in src['error_components'].items():
        ck(v==priorreview['source']['error_components'][k] and arb(v)>0,'every_positive_analytic_string_preserved')
    ck(src['reverse_conversion_explicit_radius']==priorreview['source']['reverse_conversion_explicit_radius'],'reverse_conversion_radius_preserved')
    ck((src['K_bits'],src['B_bits'],src['h'],src['strip_half_width'])==(496,512,'1/360','3*pi/8'),'complete_current_cutoffs')
    cc=native['centers'][-1];q,q0=int(cc['q']),int(cc['qprev'])
    U0=int(Q(*map(int,cc['r']))*q);U1=(U0*q0+1)//q
    B=5*q+q0;H=Q(34*q+7*q0,B)
    D10=372871*q+76650*q0;P10=372871*U0+76650*U1
    D11=412425*q+84781*q0;P11=412425*U0+84781*U1
    D12,P12=D10+D11,P10+P11
    ck(U1*q-U0*q0==1 and P12*D11-P11*D12==-1,'actual_negative_unimodular_chart')
    phys=lambda v:(P12*v+P11)/(D12*v+D11)
    A=lambda v:(8418+21859*H)*v+4421+11480*H
    tf=lambda v:(21859*v+11480)/A(v)
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    ck(sm['smooth_floor_places']==4037,'original_absolute_smooth_floor')
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    analytic=sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
    finite=arb(src['finite_grid'])
    source=(finite+arb(0,analytic.upper())).union(arb(src['complete_source']))
    def level(x):
        dx=ab(x-yc)
        ck(-1<arb(sm['original_window_coordinate'])+Y*dx<1,'actual_original_transport_window')
        return smooth-source+Y*dx+arb(0,green)+arb(0,(abs(dx)*(arb(31)/2-abs(dx).log())).upper())
    alpha=Q(5*U0+U1,B);fa=level(alpha);Q0=4*q+q0
    E2=2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo=(-fa.upper()-2*E2)*arb(B)**2/Y;thi=(-fa.lower()+2*E2)*arb(B)**2/Y
    inverse=lambda t:(11480-ab(4421+11480*H)*t)/(ab(8418+21859*H)*t-21859)
    vl,vu=inverse(thi),inverse(tlo)
    oldL,oldU=map(arb,priorreview['consumer']['actual_V12_band'])
    ck(vl.overlaps(1/(oldU-1)) and vu.overlaps(1/(oldL-1)),'same_original_root_band_direct_inverse')
    L,U=Q('3.00086865190790'),Q('3.03133114099307')
    ck(ab(L)<vl<vu<ab(U) and 3<L<U<4,'strict_outward_same_original_root_band')
    astar,tmax=A(L),tf(L)
    for v in (L,U):ck(B*A(v)==D12*v+D11,'both_full_physical_denominators')
    lam0=arb(B)*(Y-2-arb(B).log());delta=5*arb(B)/Y;Cpi=arb.pi()**2/48
    c=1-(2*arb.pi()).log()+arb.const_euler()
    ck(c-ab(tmax).log()-1+ab(tmax)/B>0,'actual_original_hsec_positive')
    pb=rawpairs(L,U);fs=[e/d**2 for d,e in pb]
    low=[-1,None,0,None,-2,None,-1,None,-2,None,0,None]
    high=[None,1,None,1,None,1,None,1,None,1,None,0]
    for (d,e),lo,hi in zip(pb,low,high):
        ck(0<d<e and 3*d>e,'complete_ordered_signed_kernel')
        if lo is not None:ck(ab(d).log()+1-c-ab(e)>lo,'odd_signed_g_lower')
        if hi is not None:ck(ab(e).log()+1-c-ab(d)<hi,'even_signed_g_upper')
        ck(8*Cpi*ab(e)**2<1,'complete_centered_remainder_below_one')
    debit=2*ab(fs[0])
    for i,f in enumerate(fs[1:],2):
        cost=1-low[i-1] if i%2 else high[i-1]+1
        debit=ab(f)*(debit+cost)
    tail=1/(2*arb(B)**2*ab(astar)**2)
    necessary=ab(astar)*(lam0-delta-8*Cpi*ab(tmax)**2)-debit-1-tail
    ck(necessary>arb(priorlevel['necessary_gap_log_lower']),'strict_complete_gap_barrier_improvement')
    # Same-root band is inside 3<v<25/8; use |g|,|g'|<1.
    ck((arb(1)/3).log()+1-c-arb(1)/4<0,'g_strictly_decreasing_quarter_to_third')
    ck((arb(1)/3)*((arb(1)/3).log()-c)-arb(1)/18>-1,'g_endpoint_lower_third')
    ck((arb(1)/4)*((arb(1)/4).log()-c)-arb(1)/32<1,'g_endpoint_upper_quarter')
    ck((arb(1)/4).log()+1-c-arb(1)/3>-1 and (arb(1)/3).log()+1-c-arb(1)/4<1,'whole_gprime_abs_lt_one')
    vmax=Q(25,8)
    ck(U<vmax,'supplier_domain_within_previous_same_root_band')
    derivative=vmax*2**32+5*vmax*vmax+vmax+Q(4,3)
    ck(derivative<2**34,'complete_actual_derivative_debit')
    ck(ab(astar)*lam0>2**34,'strict_same_root_K12_decrease')
    for i in range(1,13):
        for j in range(i+1,15):
            l=L+(U-L)*Q(i,16);u=L+(U-L)*Q(j,16)
            a,b=tf(u),tf(l);ps=rawpairs(l,u)
            joint=b/a**2
            for d,e in ps:joint*=e/d**2
            factor=(old_eta(l)/old_eta(u))**3*A(u)**2/A(l)
            ck(joint==factor,'exact_complete_joint_factor')
            ck(old_eta(l)>old_eta(u)>0,'strict_decreasing_six_factor_product')
            ck(factor>A(u)**2/A(l)>A(u)>astar,'sharp_factor_lower_bound')
            ck(all(e/d**2<f for (d,e),f in zip(ps,fs)),'complete_rectangle_q_bounds')
            gap=phys(l)-phys(u)
            ck(gap>0 and b-a==B*B*gap,'negative_orientation_same_physical_gap')
            ck(u-l==gap*(D12*l+D11)*(D12*u+D11),'literal_two_full_denominators')
            prod=Q(1);cp=Q(1);dp=Q(1)
            for d,e in ps:prod*=d*e;cp*=d*d/e;dp*=d**3
            ck(u-l==(b-a)/(a*b*prod),'twelve_reciprocal_gap_factors')
            N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=N*gap<1,'literal_original_physical_N')
            t0=a*b/(4*B*B*N*gap);t12=t0*prod
            ck(t12==1/(4*N*(u-l)) and ab(t12)<tail,'literal_N_final_complete_tail')
            ck(t0+cp*t12==a*b*(1+dp)/(4*B*B*N*gap),'all_internal_errors_cancel_before_endpoint_norms')
    parent_v=Q(97,32);parent=phys(parent_v);D=97*D12+32*D11;p=97*P12+32*P11
    w=Q(18371799,89371312)
    ck(L<parent_v<U,'parent_in_same_original_root_band')
    for d in range(1,32):ck(U<3+Q(1,d),'smallest_parent_denominator_thirty_two')
    ck(parent==Q(p,D)==(U0+U1*w)/(q+q0*w),'literal_original_parent_coordinate')
    ck(D==89371312*q+18371799*q0,'complete_parent_denominator')
    inv=D-(3*D12+D11)
    ck(0<inv<D and p*inv%D==1,'complete_parent_modular_inverse')
    for v in (L,(L+parent_v)/2,(parent_v+U)/2,U):
        eps=v-parent_v;disp=D*D*(phys(v)-parent)
        ck(disp==-1024*eps/(1+Q(32*D12,D)*eps),'negative_both_sided_physical_displacement')
        ck(Q(inv,D)+1/disp==Q(31,32)-1/(1024*eps),'complete_both_sided_parent_reciprocal_phase')
    val=level(parent)
    dp=5*arb(D)/Y
    up=arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-c-1
    kp=-2*arb(D).log()+c+arb(2).log()+dp+1
    window=up+(2*arb(D)).log()-(up+kp).log()
    threshold=(val.rad().upper()-abs(val.mid()))/2
    out={
      'scope':'independent conditional thirteenth return; no original-pair exclusion',
      'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in paths},
      'owner_r662_artifacts_read':False,'safe_v_band':[str(L),str(U)],
      'actual_v_band':[st(vl.lower()),st(vu.upper())],
      'sharp_joint_lambda_coefficient':st(ab(astar)),
      'finite_joint_debit':st(debit),'necessary_gap_log_lower':st(necessary.lower()),
      'gain_over_inherited':st(necessary/arb(priorlevel['necessary_gap_log_lower'])),
      'literal_N_tail_upper':st(tail.upper()),
      'complete_derivative_error_debit':str(derivative),'K12_derivative_error_bound':2**34,
      'derivative_orientation':-1,'integral_terms':26,'raw_offsets':12,'physical_orientation':-1,
      'parent_v':str(parent_v),'parent_native_w':str(w),'parent_modular_inverse':str(inv),
      'parent_physical_denominator_digits':len(str(D)),
      'parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
      'parent_level_bounds':[st(val.lower()),st(val.upper())],'parent_level_contains_zero':val.contains(0),
      'parent_straddle_log_window_lower':st(window.lower()),'single_radius_separation_threshold':st(threshold),
      'actual_finite_radius':st(finite.rad()),'complete_analytic_radius':st(analytic),
      'error_components':src['error_components'],
      'error_components_sha256':hashlib.sha256(json.dumps(src['error_components'],sort_keys=True).encode()).hexdigest(),
      'reverse_conversion_explicit_radius':src['reverse_conversion_explicit_radius'],
      'all_twenty_allowances_retained':True,'physical_realization_verified':False,
      'original_pair_excluded':False,'Lean_acceptance_claimed':False,
      'assertions':dict(C),'total_assertions':sum(C.values())}
    (HERE/'independent_thirteenth.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('actual_v_band','sharp_joint_lambda_coefficient','finite_joint_debit','necessary_gap_log_lower','gain_over_inherited','literal_N_tail_upper','complete_derivative_error_debit','parent_native_w','parent_level_bounds','parent_level_contains_zero','single_radius_separation_threshold','total_assertions')},indent=2))
if __name__=='__main__':main()
