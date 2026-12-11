"""Independent conditional return fourteen of the literal original root pair.

Only exact finite algebra/directed numerical consequences are checked. Literal
infinite realization, reciprocity, quadrature and original AC suppliers remain
premises; no root-pair exclusion, Lean acceptance or new milestone is claimed.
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
NCOEF=[(77057,21859),(29675,8418),(17707,5023),(11968,3395),
       (5739,1628),(490,139),(349,99),(141,40),(67,19),(7,2),(4,1),(3,1),(1,0),(0,1)]
def ck(test,key):
    assert test,key
    C[key]+=1
def read(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(x):
    x=Q(x);return arb(x.numerator)/x.denominator
def st(x):return x.str(180,more=True)
def ns(v):return [a*v+b for a,b in NCOEF]
def rs(v):
    n=ns(v);return [n[i+1]/n[i] for i in range(13)]
def xi(v):
    r=rs(v);return sy.prod(r[::2])
def pairs(l,u):
    a,b=rs(l),rs(u)
    return [(b[i],a[i]) if i%2==0 else (a[i],b[i]) for i in range(13)]
def symbolic():
    u,H=sy.symbols('u H',positive=True);s=3+1/u
    A=(29675+77057*H)*u+8418+21859*H
    t=ns(u)[0]/A
    aold=(8418+21859*H)*s+4421+11480*H
    ck(sy.cancel(u*aold-A)==0,'actual_leading_positive_supplier')
    ck(sy.cancel(sy.diff(t,u)-1/A**2)==0,'positive_original_physical_orientation')
    for i in range(13):
        x,y=NCOEF[i];z,w=NCOEF[i+1]
        ck(z*y-w*x==(-1)**(i+1),'thirteen_alternating_ratio_orientations')
    P,p0,ph=sy.symbols('P Phi0 Phi_u');gs=sy.symbols('g0:13')
    ints=[sy.symbols(f'J{i}1 J{i}2') for i in range(14)]
    n=ns(u);val=ph
    for i in reversed(range(13)):
        r=n[i+1]/n[i];j1,j2=ints[i+1]
        val=p0+gs[i]+r**3*val-6*j2+2*r*j1
    i1,i2=ints[0]
    raw=A**3*(P-t**3*val+6*i2-2*t*i1)
    explicit=A**3*P+6*A**3*i2-2*n[0]*A**2*i1
    for i in range(13):
        j1,j2=ints[i+1]
        explicit+=-n[i]**3*(p0+gs[i])+6*n[i]**3*j2-2*n[i+1]*n[i]**2*j1
    atoms=[P,p0,ph,*gs,*(z for pair in ints for z in pair)]
    for atom in atoms:ck(sy.cancel(sy.diff(raw-explicit+ph,atom))==0,'all_complete_return_coefficients')
    for atom in [z for pair in ints for z in pair]:
        ck(sy.cancel(sy.diff(explicit,atom))!=0,'twenty_eight_nonzero_integral_coefficients')
    ck(sy.diff(explicit,p0)==-sum(z**3 for z in n[:-1]),'thirteen_raw_offsets_retained')
    K,g,J1,J2=[sy.Function(z) for z in ('K12','g','J1','J2')]
    ret=u**3*(K(s)-p0-g(1/u))+6*u**3*J2(1/u)-2*u**2*J1(1/u)
    der=sy.diff(ret,u);kp,gp,pv=sy.symbols('kp gp pv')
    repl={z:{K:kp,g:gp,J1:pv/u,J2:pv/u**2}[z.expr.expr.func] for z in der.atoms(sy.Subs)}
    expected=3*u*u*K(s)-u*kp-3*u*u*(p0+g(1/u))+u*gp+18*u*u*J2(1/u)-4*u*J1(1/u)-4*pv/u
    ck(sy.cancel(der.xreplace(repl)-expected)==0,'complete_derivative_no_Phi_derivative')
    l,v=sy.symbols('l v',positive=True)
    af=lambda x:(29675+77057*H)*x+8418+21859*H
    tf=lambda x:ns(x)[0]/af(x)
    joint=tf(v)/tf(l)**2
    for d,e in pairs(l,v):joint*=e/d**2
    factor=(xi(l)/xi(v))**3*af(l)**2/af(v)
    ck(sy.factor(joint-factor)==0,'sharp_odd_joint_factor_identity')
    ck(sy.cancel(factor.subs(v,l)-af(l))==0,'sharp_diagonal_infimum')
    for i in range(0,13,2):
        ck(sy.factor(sy.diff(rs(u)[i],u))<0,'seven_xi_factors_decrease')
    ck(rs(u)[12]==1/u,'last_xi_factor_reciprocal_u')
    es=sy.symbols('eps0:14');cs=sy.symbols('c0:13')
    telesc=sum((-1)**i*sy.prod(cs[:i])*(es[i]+cs[i]*es[i+1]) for i in range(13))
    ck(sy.expand(telesc-es[0]-sy.prod(cs)*es[13])==0,'twelve_internal_errors_cancel_odd_final_parity')
    d,e=sy.symbols('d e',positive=True)
    exact=2*d*d+d*e+e*e+(sy.Rational(29,27)*e**3+2*d**3-e*d*d)/(e-d)
    ck(sy.factor(exact-sy.Rational(56,27)*e**3/(e-d))==0,'wide_pair_complete_absolute_kernel_split')
    p,f,Ac,M,a,b,E0=sy.symbols('p f Ac M a b E0')
    qs=sy.symbols('q2:14');gg=sy.symbols('g1:14');ee=sy.symbols('E1:14')
    def rec(start):
        z=start+p*(gg[0]+ee[0])
        for i,qv in enumerate(qs,2):z=qv*(z+(-1)**(i+1)*(gg[i-1]+ee[i-1]))
        return z
    first,second=rec(f*Ac),rec(p*(-M/a**2-E0))
    ck(sy.cancel((first-second).subs(f,p*b/a**2).subs(M,-b*Ac-a*a*E0))==0,'both_original_correlated_fixed_T0_equations')
    ck(sy.diff(first,Ac)==f*sy.prod(qs),'actual_S13_positive_lambda_coefficient')

def main():
    symbolic();ctx.prec=60000
    paths=['r519/input.json','r519/smooth.json','r558/joint_supplier.json',
           'r611/native_child.json','r663/refined_source.json','r663/fixed_parent_level.json',
           'r663/comparison_and_next.json','r662/twenty_six_integral_return.json']
    inp,sm,phy,native,src,levelold,old,prev=[read(p) for p in paths]
    ck(sha(ROOT/paths[0])==src['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_original_input')
    ck(sha(ROOT/paths[4])==levelold['new_complete_source_sha256'],'same_complete_R663_source')
    ck(prev['K12_derivative_error_bound']==2**34,'inherited_actual_negative_K12_supplier')
    ck(len(src['error_components'])==20,'all_twenty_allowances')
    for v in src['error_components'].values():ck(arb(v)>0,'each_analytic_allowance_positive')
    ck(src['full_infinite_source_tail_retained'] and not src['old_coarse_complete_source_unioned_into_fine'],'current_complete_source_no_obsolete_union')
    ck((src['K_bits'],src['B_bits'],src['h'],src['strip_half_width'])==(496,512,'1/360','3*pi/8'),'literal_K496_B512_grid')
    cc=native['centers'][-1];q,q0=int(cc['q']),int(cc['qprev'])
    U0=int(Q(*map(int,cc['r']))*q);U1=(U0*q0+1)//q
    B=5*q+q0;H=Q(34*q+7*q0,B)
    D12,P12=785296*q+161431*q0,785296*U0+161431*U1
    D13,P13=2768313*q+569074*q0,2768313*U0+569074*U1
    ck(U1*q-U0*q0==1 and P13*D12-P12*D13==1,'actual_positive_unimodular_chart')
    ck(6<H<7,'actual_H_domain')
    af=lambda v:(29675+77057*H)*v+8418+21859*H
    tf=lambda v:(77057*v+21859)/af(v)
    physical=lambda v:(P13*v+P12)/(D13*v+D12)
    yc=Q(int(inp['y_num']),int(inp['y_den']));Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places']==4037,'original_4037_place_smooth_floor')
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    analytic=sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
    finite=arb(src['finite_grid']);source=(finite+arb(0,analytic.upper())).union(arb(src['complete_source']))
    def level(x):
        dx=ab(x-yc)
        ck(-1<arb(sm['original_window_coordinate'])+Y*dx<1,'original_transport_window')
        return smooth-source+Y*dx+arb(0,green)+arb(0,(abs(dx)*(arb(31)/2-abs(dx).log())).upper())
    alpha=Q(5*U0+U1,B);fa=level(alpha);Q0=4*q+q0
    E2=2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo=(-fa.upper()-2*E2)*arb(B)**2/Y;thi=(-fa.lower()+2*E2)*arb(B)**2/Y
    inverse=lambda t:(21859-ab(8418+21859*H)*t)/(ab(29675+77057*H)*t-77057)
    ul,uu=inverse(tlo),inverse(thi)
    ovl,ovu=map(arb,levelold['actual_V13_band'])
    ck(ul.overlaps(1/(ovu-3)) and uu.overlaps(1/(ovl-3)),'same_original_root_band_direct_t_inverse')
    L,U=Q('35.9298603014879'),Q('221.046919550555')
    ck(ab(L)<ul<uu<ab(U),'outward_same_original_root_rectangle')
    astar=af(L);tmax=tf(U)
    for v in (L,U):ck(B*af(v)==D13*v+D12,'full_both_physical_denominators')
    lam0=arb(B)*(Y-2-arb(B).log());delta=5*arb(B)/Y;Cpi=arb.pi()**2/48
    c=1-(2*arb.pi()).log()+arb.const_euler()
    ck(c-ab(tmax).log()-1+ab(tmax)/B>0,'original_hsec_positive')
    ps=pairs(L,U);fs=[e/d**2 for d,e in ps]
    low=[-1,None,0,None,-2,None,-1,None,-2,None,0,None,-5]
    high=[None,1,None,1,None,1,None,1,None,1,None,0,None]
    for i,((d,e),lo,hi) in enumerate(zip(ps,low,high)):
        ck(0<d<e,'every_pair_positive_ordered')
        if i<12:ck(3*d>e,'first_twelve_signed_kernel_nonpositive')
        else:
            ck(3*d<e,'last_pair_really_crosses_kernel_sign')
            wide=Q(56,27)*e**3/(e-d)
            ck(wide<Q(28,9)*e**2<8*e**2,'wide_pair_full_absolute_kernel_below_old_constant')
        if lo is not None:ck(ab(d).log()+1-c-ab(e)>lo,'odd_oriented_g_lower')
        if hi is not None:ck(ab(e).log()+1-c-ab(d)<hi,'even_oriented_g_upper')
        ck(8*Cpi*ab(e)**2<1,'every_complete_E_bound_below_one')
    debit=2*ab(fs[0])
    for i,f in enumerate(fs[1:],2):
        cost=1-low[i-1] if i%2 else high[i-1]+1
        debit=ab(f)*(debit+cost)
    tail=1/(2*arb(B)**2*ab(astar)**2)
    necessary=ab(astar)*(lam0-delta-8*Cpi*ab(tmax)**2)-debit-1-tail
    ck(necessary>arb(prev['necessary_gap_log_lower']),'strict_gap_barrier_gain')
    rlo,rhi=arb(1)/222,arb(1)/35
    ck(rhi*(rhi.log()-c)-rhi*rhi/2>-1 and rlo*(rlo.log()-c)-rlo*rlo/2<1,'full_g_abs_below_one')
    ck(rlo.log()+1-c-rhi>-5 and rhi.log()+1-c-rlo<0,'full_gprime_in_minus_five_zero')
    deriv=222*2**34+5*222**2+5*222+Q(4,35)
    ck(deriv<2**42,'complete_actual_positive_K13_derivative_debit')
    ck(ab(astar)*lam0>2**42,'actual_K13_increasing_between_same_roots')
    ck(arb(2**42)-debit-ab(astar)*(delta+8*Cpi*ab(tmax)**2)>0,'joint_bound_beats_supplier_after_lambda_cancellation')
    for i in range(1,10):
        for j in range(i+1,12):
            l=L+(U-L)*Q(i,13);u=L+(U-L)*Q(j,13)
            a,b=tf(l),tf(u);p=pairs(l,u)
            joint=b/a**2
            for d,e in p:joint*=e/d**2
            fact=(xi(l)/xi(u))**3*af(l)**2/af(u)
            ck(joint==fact,'exact_correlated_complete_factor')
            ck(xi(l)/xi(u)>u/l,'seven_decreasing_factors_include_one_over_u')
            ck(af(u)/af(l)<u/l,'positive_affine_A_sublinear_ratio')
            ck(fact>(u/l)**3*af(l)**2/af(u)>af(l)>astar,'sharp_uniform_geometric_lower_bound')
            ck(all(e/d**2<fm for (d,e),fm in zip(p,fs)),'all_thirteen_rectangle_factor_bounds')
            gap=physical(u)-physical(l)
            ck(gap>0 and b-a==B*B*gap,'same_original_positive_physical_gap')
            ck(u-l==gap*(D13*l+D12)*(D13*u+D12),'two_full_denominators_original_gap')
            prod=Q(1);cp=Q(1);dp=Q(1)
            for d,e in p:prod*=d*e;cp*=d*d/e;dp*=d**3
            ck(u-l==(b-a)/(a*b*prod),'thirteen_reciprocal_gap_factors')
            N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=N*gap<1,'literal_original_physical_N')
            t0=a*b/(4*B*B*N*gap);t13=t0*prod
            ck(t13==1/(4*N*(u-l)) and ab(t13)<tail,'complete_original_N_final_tail')
            ck(t0+cp*t13==a*b*(1+dp)/(4*B*B*N*gap),'endpoint_debit_after_twelve_internal_cancellations')
    par=Q(36);D=36*D13+D12;p=36*P13+P12
    w=Q(569074*36+161431,2768313*36+785296);parent=physical(par)
    ck(L<36<37<U,'least_denominator_parent_is_integer_thirty_six')
    ck(parent==Q(p,D)==(U0+U1*w)/(q+q0*w),'same_literal_original_parent_X')
    inv=D-D13
    ck(0<inv<D and p*inv%D==1,'full_positive_parent_modular_inverse')
    for u in (L,(L+par)/2,(par+U)/2,U):
        eps=u-par;disp=D*D*(physical(u)-parent)
        ck(disp==eps/(1+Q(D13,D)*eps),'both_sides_full_parent_displacement')
        ck(Q(inv,D)+1/disp==1+1/eps,'both_sides_full_parent_reciprocal_phase')
    val=level(parent);dp=5*arb(D)/Y
    up=arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-c-1
    kp=-2*arb(D).log()+c+arb(2).log()+dp+1
    window=up+(2*arb(D)).log()-(up+kp).log()
    ck(dp<arb(1)/4 and up+kp>1,'original_parent_straddle_window_domain')
    out={'scope':'independent conditional complete fourteenth return; original pair not excluded',
      'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in paths},
      'owner_r664_artifacts_read':False,'safe_u_band':[str(L),str(U)],
      'actual_u_band':[st(ul.lower()),st(uu.upper())],
      'sharp_joint_lambda_coefficient':st(ab(astar)),'finite_joint_debit':st(debit),
      'necessary_gap_log_lower':st(necessary.lower()),'gain_over_inherited':st(necessary/arb(prev['necessary_gap_log_lower'])),
      'literal_N_tail_upper':st(tail.upper()),'complete_derivative_error_debit':str(deriv),
      'K13_derivative_error_bound':2**42,'derivative_orientation':1,
      'integral_terms':28,'raw_offsets':13,'physical_orientation':1,
      'parent_u':str(par),'parent_native_w':str(w),'parent_modular_inverse':str(inv),
      'parent_physical_denominator_digits':len(str(D)),
      'parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
      'parent_level_bounds':[st(val.lower()),st(val.upper())],'parent_level_contains_zero':val.contains(0),
      'parent_straddle_log_window_lower':st(window.lower()),
      'single_radius_separation_threshold':st((val.rad().upper()-abs(val.mid()))/2),
      'actual_finite_radius':st(finite.rad()),'complete_analytic_radius':st(analytic),
      'error_components':src['error_components'],'error_components_sha256':hashlib.sha256(json.dumps(src['error_components'],sort_keys=True).encode()).hexdigest(),
      'reverse_conversion_explicit_radius':src['reverse_conversion_explicit_radius'],
      'all_twenty_allowances_retained':True,'both_original_equations_retained':True,
      'fixed_T0_changed':False,'literal_N_changed':False,
      'physical_realization_verified':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False,
      'assertions':dict(C),'total_assertions':sum(C.values())}
    (HERE/'independent_fourteenth.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('program_sha256','actual_u_band','sharp_joint_lambda_coefficient','finite_joint_debit','necessary_gap_log_lower','gain_over_inherited','literal_N_tail_upper','complete_derivative_error_debit','parent_native_w','parent_level_bounds','parent_level_contains_zero','single_radius_separation_threshold','total_assertions')},indent=2))
if __name__=='__main__':main()
