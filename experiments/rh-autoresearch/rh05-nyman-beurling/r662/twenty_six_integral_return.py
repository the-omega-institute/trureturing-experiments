"""Conditional complete thirteenth return of the original two-root problem.

Exact algebra and directed finite evidence; infinite physical realization,
reciprocity, quadrature and original AC suppliers remain explicit premises.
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
NS = [(21859,11480),(8418,4421),(5023,2638),(3395,1783),
      (1628,855),(139,73),(99,52),(40,21),(19,10),(2,1),(1,1),(1,0),(0,1)]

def ck(v, name):
    assert v, name
    COUNT[name] += 1

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def ab(x):
    x = Q(x)
    return arb(x.numerator)/x.denominator
def st(x): return x.str(180, more=True)
def nums(x): return [a*x+b for a,b in NS]
def ratios(x):
    n = nums(x)
    return [n[i+1]/n[i] for i in range(12)]
def pairs(l,u):
    rl,ru = ratios(l),ratios(u)
    return [(rl[i],ru[i]) if i%2==0 else (ru[i],rl[i]) for i in range(12)]

def coords(v):
    s = 1+1/v
    oldv = 1+1/s
    Z = 9+1/oldv
    J = 2+1/Z
    T = 2+1/J
    U = 1+1/T
    S = 11+1/U
    R = 2+1/S
    V = 1+1/R
    W = 1+1/V
    v0 = 2+1/W
    return s,oldv,Z,J,T,U,S,R,V,W,v0

def xi(v):
    s,_,Z,_,T,_,S,_,V,_,v0 = coords(v)
    return s*Z*T*S*V*v0

def symbolic():
    v,H = sy.symbols('v H', positive=True)
    A = (8418+21859*H)*v+4421+11480*H
    n = nums(v)
    t = n[0]/A
    ck(sy.cancel(t-coords(v)[-1]/(1+H*coords(v)[-1]))==0,'original_t_coordinate')
    ck(sy.cancel(sy.diff(t,v)+1/A**2)==0,'negative_physical_orientation')
    for i in range(12):
        det = NS[i+1][0]*NS[i][1]-NS[i+1][1]*NS[i][0]
        ck(det==(-1)**i,'all_twelve_ratio_orientations')
    P,p0,ph = sy.symbols('P p0 ph')
    gs = sy.symbols('g0:12')
    ints = [sy.symbols(f'I{i}_1 I{i}_2') for i in range(13)]
    val = ph
    for j in reversed(range(12)):
        r=n[j+1]/n[j]; j1,j2=ints[j+1]
        val=p0+gs[j]+r**3*val-6*j2+2*r*j1
    i1,i2=ints[0]
    raw=P-t**3*val+6*i2-2*t*i1
    full=A**3*P+6*A**3*i2-2*n[0]*A**2*i1
    for j in range(12):
        j1,j2=ints[j+1]
        full += -n[j]**3*(p0+gs[j])+6*n[j]**3*j2-2*n[j+1]*n[j]**2*j1
    residual=A**3*raw-full+ph
    atoms=[P,p0,ph,*gs,*(z for pp in ints for z in pp)]
    for atom in atoms:
        ck(sy.cancel(sy.diff(residual,atom))==0,'complete_return_coefficient')
    ck(residual.subs(dict.fromkeys(atoms,0))==0,'complete_return_constant')
    for z in [z for pp in ints for z in pp]:
        ck(sy.cancel(sy.diff(full,z))!=0,'all_twenty_six_integral_coefficients_nonzero')
    ck(sy.diff(full,p0)==-sum(z**3 for z in n[:-1]),'all_twelve_raw_offsets')
    K,g,J1,J2=[sy.Function(z) for z in ('K11','g','J1','J2')]
    s=1+1/v
    ret=v**3*(K(s)-p0-g(1/v))+6*v**3*J2(1/v)-2*v**2*J1(1/v)
    derivative=sy.diff(ret,v)
    kp,gp,pv=sy.symbols('kp gp pv')
    subs={z:{K:kp,g:gp,J1:pv/v,J2:pv/v**2}[z.expr.expr.func]
          for z in derivative.atoms(sy.Subs)}
    expected=(3*v**2*K(s)-v*kp-3*v**2*(p0+g(1/v))+v*gp
              +18*v**2*J2(1/v)-4*v*J1(1/v)-4*pv/v)
    ck(sy.cancel(derivative.xreplace(subs)-expected)==0,'actual_derivative_no_Phi_derivative')
    A11=(4421+11480*H)*s+3997+10379*H
    ck(sy.cancel(v*A11-A)==0,'negative_variable_lambda_coefficient')
    l,u=sy.symbols('l u',positive=True)
    Af=lambda x:(8418+21859*H)*x+4421+11480*H
    tf=lambda x:(21859*x+11480)/Af(x)
    factor=(xi(l)/xi(u))**3*Af(u)**2/Af(l)
    joint=tf(l)/tf(u)**2
    for d,e in pairs(l,u): joint*=e/d**2
    ck(sy.factor(joint-factor)==0,'correlated_even_leading_factor')
    for i in (0,2,4,6,8,10):
        ck(sy.factor(sy.diff(coords(v)[i],v))<0,'all_six_xi_factors_decrease')
    ck(sy.cancel(factor.subs(u,l)-Af(l))==0,'sharp_geometric_diagonal_infimum')
    ee=sy.symbols('eps0:13'); cs=sy.symbols('c0:12')
    tr=sum((-1)**i*sy.prod(cs[:i])*(ee[i]+cs[i]*ee[i+1]) for i in range(12))
    ck(sy.expand(tr-ee[0]+sy.prod(cs)*ee[12])==0,'eleven_internal_errors_cancel_even_final_parity')
    p,f,Ac,M,a,b,E0=sy.symbols('p f Ac M a b E0')
    qs,gg,er=sy.symbols('q2:13'),sy.symbols('g1:13'),sy.symbols('e1:13')
    def couple(start):
        z=start+p*(gg[0]+er[0])
        for i,qx in enumerate(qs,2): z=qx*(z+(-1)**(i+1)*(gg[i-1]+er[i-1]))
        return z
    first,second=couple(f*Ac),couple(p*(-M/a**2-E0))
    ck(sy.cancel((first-second).subs(f,p*b/a**2).subs(M,-b*Ac-a*a*E0))==0,
       'both_original_equations_with_same_M')
    ck(sy.diff(first,Ac)==f*sy.prod(qs),'minus_S12_has_positive_leading_factor')

def main():
    symbolic()
    ctx.prec=60000
    paths=('r519/input.json','r519/smooth.json','r558/joint_supplier.json',
           'r611/native_child.json','r661/refined_source.json',
           'r661/comparison_and_next.json','r656/twenty_four_integral_return.json')
    inp,sm,phy,native,src,band,prev=[read(p) for p in paths]
    ck(sha(ROOT/paths[0])==FIXED==src['input_sha256'],'same_literal_original_input')
    ck(sha(ROOT/paths[4])==band['dependency_sha256']['r661/refined_source.json'],'same_complete_R661_source')
    ck(prev['K11_derivative_error_bound']==2**32,'actual_inherited_K11_supplier')
    ck(len(src['error_components'])==20,'all_twenty_analytic_allowances')
    for val in src['error_components'].values(): ck(arb(val)>0,'every_analytic_debit_positive')
    ck(src['error_components']==read('r660/refined_source.json')['error_components'],'all_twenty_strings_unchanged')
    ck((src['K_bits'],src['B_bits'],src['h'],src['strip_half_width'])==(496,512,'1/360','3*pi/8'),
       'complete_K496_B512_source_retained')
    ck(src['full_infinite_source_tail_retained'] and not src['old_coarse_complete_source_unioned_into_fine'],
       'complete_current_source_without_obsolete_union')
    cc=native['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev'])
    U0=int(Q(*map(int,cc['r']))*q); U1=(U0*q0+1)//q
    B=5*q+q0; H=Q(34*q+7*q0,B)
    D11,P11=412425*q+84781*q0,412425*U0+84781*U1
    D12,P12=785296*q+161431*q0,785296*U0+161431*U1
    ck(U1*q-U0*q0==1 and P12*D11-P11*D12==-1,'literal_negative_physical_chart')
    ck(6<H<7,'actual_H_domain')
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places']==4037,'original_absolute_precision_smooth_floor')
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),
              sum((arb(z).upper() for z in sm['Green_error_components']),arb(0)).upper())
    analytic=sum((arb(z).upper() for z in src['error_components'].values()),arb(0))
    source=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    def level(x):
        d=ab(x-yc)
        ck(-1<arb(sm['original_window_coordinate'])+Y*d<1,'actual_original_physical_window')
        transport=abs(d)*(arb(31)/2-abs(d).log())
        return smooth-source+Y*d+arb(0,green)+arb(0,transport.upper())
    alpha=Q(5*U0+U1,B); fa=level(alpha); Q0=4*q+q0
    E2=2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo=(-fa.upper()-2*E2)*arb(B)**2/Y
    thi=(-fa.lower()+2*E2)*arb(B)**2/Y
    invt=lambda t:(11480-(4421+11480*ab(H))*t)/((8418+21859*ab(H))*t-21859)
    vl,vu=invt(thi),invt(tlo)
    sl,su=map(arb,band['conditional_V12_band'])
    ck(vl.overlaps(1/(su-1)) and vu.overlaps(1/(sl-1)),'same_original_roots_full_t_inverse')
    L,U=Q('3.00086865190792'),Q('3.03133114099306')
    ck(ab(L)<vl<vu<ab(U) and 3<L<U<Q(25,8),'outward_same_root_V13_rectangle')
    A=lambda x:(8418+21859*H)*x+4421+11480*H
    tf=lambda x:(21859*x+11480)/A(x)
    phys=lambda x:(P12*x+P11)/(D12*x+D11)
    pb=pairs(L,U); factors=[e/d**2 for d,e in pb]
    Astar,tmax=A(L),tf(L)
    ck(B*A(L)==D12*L+D11 and B*A(U)==D12*U+D11,'both_full_physical_denominators')
    C=arb.pi()**2/48; c=1-(2*arb.pi()).log()+arb.const_euler()
    lam0=arb(B)*(Y-2-arb(B).log()); delta=5*arb(B)/Y
    ck(c-ab(tmax).log()-1+ab(tmax)/B>0,'hsec_positive_from_actual_hprime')
    lower=[-1,None,0,None,-2,None,-1,None,-2,None,0,None]
    upper=[None,1,None,1,None,1,None,1,None,1,None,0]
    for (d,e),ll,hh in zip(pb,lower,upper):
        ck(0<d<e and 3*d>e,'ordered_pair_complete_signed_kernel')
        if ll is not None: ck(ab(d).log()+1-c-ab(e)>ll,'oriented_gsec_lower')
        if hh is not None: ck(ab(e).log()+1-c-ab(d)<hh,'oriented_gsec_upper')
        ck(8*C*ab(e)**2<1,'every_complete_E_less_than_one')
    debit=2*ab(factors[0])
    for i,qx in enumerate(factors[1:],2):
        cost=1-lower[i-1] if i%2 else upper[i-1]+1
        debit=ab(qx)*(debit+cost)
    tail=1/(2*arb(B)**2*ab(Astar)**2)
    bound=ab(Astar)*(lam0-delta-8*C*ab(tmax)**2)-debit-1-tail
    inherited=arb(prev['necessary_gap_log_lower'])
    ck(bound>inherited,'strict_necessary_original_gap_gain')
    # Bound the complete derivative only between the same returned roots.
    rlo,rhi=arb(8)/25,arb(1)/3
    ck(rhi*(rhi.log()-c)-rhi**2/2>-1 and rlo*(rlo.log()-c)-rlo**2/2<0,
       'g_endpoint_bounds_on_supplier_domain')
    ck(rlo.log()+1-c-rhi>-1 and rhi.log()+1-c-rlo<0,
       'gprime_negative_and_bounded_on_supplier_domain')
    vmax=Q(25,8)
    deriv=5*vmax**2+vmax*2**32+vmax+Q(4,3)
    ck(deriv<2**34,'complete_actual_K12_derivative_debit')
    ck(ab(Astar)*lam0>2**34,'actual_K12_decreases_between_same_roots')
    ck(arb(2**34)-debit-ab(Astar)*(delta+8*C*ab(tmax)**2)>0,
       'joint_bound_beats_supplier_after_common_lambda_cancellation')
    for i in range(1,13):
        lo=L+(U-L)*Q(i,15)
        for j in range(i+1,15):
            hi=L+(U-L)*Q(j,15); a,b=tf(hi),tf(lo)
            pp=pairs(lo,hi); ff=b/a**2
            for d,e in pp: ff*=e/d**2
            exact=(xi(lo)/xi(hi))**3*A(hi)**2/A(lo)
            ck(ff==exact and ff>A(hi)**2/A(lo)>A(hi)>Astar,'sharp_correlated_even_factor')
            ck(xi(lo)>xi(hi)>0,'actual_six_decreasing_positive_factors')
            ck(all(e/d**2<mm for (d,e),mm in zip(pp,factors)),'all_twelve_rectangle_factor_bounds')
            gap=phys(lo)-phys(hi)
            ck(gap>0 and B*B*gap==b-a,'same_original_negative_physical_gap')
            ck(hi-lo==gap*(D12*lo+D11)*(D12*hi+D11),'full_physical_gap_denominators')
            prod,cp,dp=Q(1),Q(1),Q(1)
            for d,e in pp: prod*=d*e; cp*=d*d/e; dp*=d**3
            ck(hi-lo==(b-a)/(a*b*prod),'complete_twelve_reciprocal_gap_factors')
            N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=N*gap<1,'literal_original_physical_N')
            tail0=a*b/(4*B*B*N*gap); tail12=tail0*prod
            ck(tail12==1/(4*N*(hi-lo)) and ab(tail12)<tail,'complete_original_N_tail')
            ck(tail0+cp*tail12==a*b*(1+dp)/(4*B*B*N*gap),'all_endpoint_tail_after_eleven_cancellations')
    vp=Q(97,32)
    ck(L<vp<U and not any(L<Q(n,d)<U for d in range(1,32) for n in range(3*d,4*d+1)),
       'least_interior_parent_denominator_thirty_two')
    DD,p=97*D12+32*D11,97*P12+32*P11
    parent=phys(vp); w=Q(97*161431+32*84781,97*785296+32*412425)
    ck(parent==Q(p,DD) and parent==(U0+U1*w)/(q+q0*w),'literal_parent_original_X')
    pinv=DD-(3*D12+D11)
    ck(p*pinv%DD==1 and 0<pinv<DD,'actual_full_negative_chart_parent_inverse')
    for x in (L,(L+vp)/2,(vp+U)/2,U):
        eps=x-vp; scaled=DD*DD*(phys(x)-parent)
        ck(scaled==-1024*eps/(1+Q(32*D12,DD)*eps),'both_negative_parent_displacement_branches')
        ck(Q(pinv,DD)+1/scaled==Q(31,32)-1/(1024*eps),'complete_parent_reciprocal_phase')
    value=level(parent); dp=5*arb(DD)/Y
    Up=arb(DD)*(Y-2-5/Y-arb(DD).log())+2*arb(DD).log()-c-1
    Kp=-2*arb(DD).log()+c+arb(2).log()+dp+1
    window=Up+(2*arb(DD)).log()-(Up+Kp).log()
    ck(dp<arb(1)/4 and Up+Kp>1,'full_parent_straddle_domain')
    threshold=(value.rad().upper()-abs(value.mid()))/2
    ranked=sorted(((arb(z).upper(),k) for k,z in src['error_components'].items()),reverse=True)
    out={'scope':'conditional complete thirteenth return; original pair not excluded',
         'program_sha256':sha(Path(__file__)),'input_sha256':FIXED,
         'dependency_sha256':{p:sha(ROOT/p) for p in paths},
         'safe_V13_band':[str(L),str(U)],'actual_V13_band':[st(vl.lower()),st(vu.upper())],
         'sharp_joint_lambda_coefficient':st(ab(Astar)),'finite_joint_debit':st(debit),
         'necessary_gap_log_lower':st(bound.lower()),'gain_over_inherited':st(bound/inherited),
         'literal_N_tail_upper':st(tail.upper()),'K12_derivative_error_bound':2**34,
         'complete_K12_derivative_debit':str(deriv),'next_parent_V13':str(vp),
         'next_parent_native_w':str(w),'parent_modular_inverse':str(pinv),
         'parent_physical_denominator_digits':len(str(DD)),
         'parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
         'parent_level_bounds':[st(value.lower()),st(value.upper())],
         'parent_level_contains_zero':value.contains(0),'parent_straddle_log_window_lower':st(window.lower()),
         'actual_finite_radius':st(arb(src['finite_grid']).rad()),'complete_analytic_radius':st(analytic),
         'single_radius_separation_threshold':st(threshold),
         'largest_analytic_components':[[k,st(z)] for z,k in ranked],
         'error_components_sha256':hashlib.sha256(json.dumps(src['error_components'],sort_keys=True).encode()).hexdigest(),
         'all_twenty_allowances_retained':True,'fixed_T0_changed':False,'literal_N_changed':False,
         'integral_terms':26,'raw_offsets':12,'physical_orientation':-1,
         'original_pair_excluded':False,'physical_realization_verified':False,
         'Lean_acceptance_claimed':False,'verified_metric_delta':0,
         'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'twenty_six_integral_return.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('actual_V13_band','sharp_joint_lambda_coefficient',
        'finite_joint_debit','necessary_gap_log_lower','gain_over_inherited',
        'complete_K12_derivative_debit','next_parent_native_w','parent_level_bounds',
        'parent_level_contains_zero','single_radius_separation_threshold','total_assertions')},indent=2))

if __name__=='__main__': main()
