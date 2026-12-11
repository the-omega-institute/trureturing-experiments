"""Independent finite scalar evaluation and complete historical cutoff tail.

All-prefix and physical realization remain premises; no Lean acceptance.
Python >=3.12, python-flint. Source-specific coefficients and all errors retained.
"""
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
from importlib.util import spec_from_file_location,module_from_spec
from math import gcd
import hashlib,json,sys,time
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def rd(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(v):
    v=Q(v)
    return arb(v.numerator)/v.denominator
def st(v,digits=150):return v.str(digits,more=True)
def load(name,path):
    spec=spec_from_file_location(name,ROOT/path);m=module_from_spec(spec);spec.loader.exec_module(m);return m

def prefix_budget(A,S,B):
    """Exact CF-midpoint bound, independently assembled from convergents."""
    aa,ss=A,S; ds=[];qs=[1];p0,p=1,0;q0,q=0,1
    while aa:
        digit,rem=divmod(ss,aa)
        ds.append(digit)
        p0,p=p,digit*p+p0;q0,q=q,digit*q+q0;qs.append(q)
        ss,aa=aa,rem
    depth=next(i for i in range(1,len(qs)) if qs[i]>B)
    scale=2**160
    def upward(x):return Q((x.numerator*scale+x.denominator-1)//x.denominator,scale)
    C2=upward(Q(B,6*S*S));C3=Q(0)
    for i in range(depth):
        q,qn=qs[i],qs[i+1]
        multiplicity=min(ds[i]-(i==0),B//q)
        C2+=multiplicity*upward(Q(1,6*q)+Q(q*q//4,q*qn))
        C3+=multiplicity*upward(Q(1,8*q*q)+Q(q*q//4,2*q*qn))
    return C2,C3

def b2(v):return v*v-v+Q(1,6)
def b3(v):return v**3-Q(3,2)*v*v+v/2

def small_checks(scalar):
    ctx.prec=256
    for S in range(2,11):
        for A in range(1,S):
            if gcd(A,S)!=1:continue
            for K,Kp in [(1,3),(3,9),(8,24)]:
                for aa in [Q(-1),Q(0),Q(1,3)]:
                    r=Q(2,3)
                    got=scalar.scalar(A,S,Kp+1,aa,lambda n:r**n,Q)-scalar.scalar(A,S,K+1,aa,lambda n:r**n,Q)
                    want=sum(((n*b2(Q(n*A%S,S))-aa*b3(Q(n*A%S,S))/3)*r**n for n in range(K+1,Kp+1)),Q(0))
                    ck(got==want,'scalar_difference_matches_literal_range_with_both_endpoints')
    for S in range(3,23):
        for A in range(1,S):
            if gcd(A,S)!=1:continue
            B=S-1;c2,c3=prefix_budget(A,S,B);mu=Q(1,6*S*S)
            u=v=Q(0)
            for n in range(1,B+1):
                z=Q(n*A%S,S);u+=b2(z)-mu;v+=b3(z)
                ck(abs(u)<=c2 and abs(v)<=c3,'literal_centered_original_prefix')
            for start in [1,B//2]:
                r2=r3=Q(0)
                for end in range(start+1,B+1):
                    z=Q(end*A%S,S);r2+=b2(z);r3+=b3(z)
                    ck(abs(r2)<=2*c2+mu*(end-start) and abs(r3)<=2*c3,'range_bounds_from_two_original_prefixes_mean_kept')
    # Exact finite Abel endpoint and complete geometric ratio on small realizations.
    for S,A,K,Kp,aa in [(7,3,2,6,Q(-1)),(11,4,3,10,Q(1,2)),(13,8,1,11,Q(0))]:
        C2,C3=prefix_budget(A,S,Kp);mu=Q(1,6*S*S)
        D2=2*C2+mu*(Kp-K);D3=2*C3;n0=K+1
        for tt in [arb(4)/n0,arb(11)/n0]:
            values=[ab(n*b2(Q(n*A%S,S))-aa*b3(Q(n*A%S,S))/3)*(-n*tt).exp() for n in range(n0,Kp+1)]
            exact=sum(values,arb(0));cap=ab(D2*n0+abs(aa)*D3/3)*(-n0*tt).exp()
            ck(abs(exact)<cap,'complete_finite_Abel_bound_includes_terminal')
            for h in [arb(1)/7,arb(1)/3]:
                t1=tt*h.exp();q=(3*h-n0*t1*h.expm1()).exp()
                ck(0<q<1,'geometric_envelope_ratio_domain')
                g0=t1**3*(-n0*t1).exp()
                gsum=arb(0)
                for k in range(24):
                    t=t1*(k*h).exp();g=t**3*(-n0*t).exp();gsum+=g
                    ck(g<g0*q**k if k>=2 else g.overlaps(g0*q**k),'uniform_ratio_controls_every_later_node')
                tail_t=t1*(24*h).exp();tail=tail_t**3*(-n0*tail_t).exp()/(1-(3*h-n0*tail_t*h.expm1()).exp())
                ck(gsum+tail<g0/(1-q),'finite_plus_complete_final_tail_inside_geometric_bound')

def main():
    started=time.perf_counter();scalar=load('review_scalar','r501/review/scalar_flatten.py')
    small_checks(scalar)
    ctx.prec=4096
    inp=rd('r519/input.json');src=rd('r696/refined_source.json');stage=rd('r654/refined_source.json')['stages']['omitted_r632_cutoff_increment']
    key='omitted_r632_cutoff_increment';A,S=int(inp['A']),int(inp['S']);aa=Q(int(inp['a_num']),int(inp['a_den']))
    K,Kp,n0,J,heads=2**472,2**480,2**472+1,-29125,32
    ck((stage['old_bits'],stage['new_bits'],stage['last_j'],stage['remaining_indices'])==(472,480,J,'j>-29125'),'latest_actual_endpoint_from_acquired_source')
    ck(stage['complete_residual']==src['error_components'][key],'historical_cap_unchanged_through_current_source')
    C2,C3=prefix_budget(A,S,Kp)
    ck((str(C2),str(C3))==(stage['C2'],stage['C3']),'source_specific_exact_prefix_budgets_reproduced')
    mu=Q(1,6*S*S);coef=C2+mu*(Kp-K)/2+abs(aa)*C3/(3*n0)
    ck(mu*(Kp-K)/2>0,'nonzero_rational_mean_retained')
    h=arb(1)/90;w=arb(1)/360
    def integral_cap(j):
        t=(j*h).exp();ck(n0*t>3,'complete_integral_majorant_decreasing')
        return ab(coef)/4*(-n0*t).exp()*(t*t+2*t/n0+arb(2)/n0**2)
    def geometric_cap(j):
        t=((j+1)*h).exp();ratio=(3*h-n0*t*h.expm1()).exp()
        ck(0<ratio<1,'complete_infinite_geometric_ratio')
        return w*ab(coef)*n0*t**3*(-n0*t).exp()/(1-ratio),ratio
    ck(arb(src['error_components'][key]).contains(integral_cap(J)),'old_unsigned_complete_cap_reproduced')
    rows=[];total=arb(0)
    for j in range(J+1,J+heads+1):
        t=(j*h).exp()
        val=(scalar.scalar(A,S,Kp+1,ab(aa),lambda n:(-n*t).exp(),arb,lambda n:(-n*t).expm1())-scalar.scalar(A,S,K+1,ab(aa),lambda n:(-n*t).exp(),arb,lambda n:(-n*t).expm1()))*t**3/720
        ck(val.is_finite() and val.rad()<arb('1e-700'),'signed_native_node_has_directed_arithmetic_radius')
        text=st(val,400);ck(arb(text).contains(val),'directed_native_node_serialization')
        rows.append({'j':j,'weighted_value':text});total+=val
    E=J+heads;capI=integral_cap(E);capG,ratio=geometric_cap(E);radius=min(capI.upper(),capG.upper())
    ck(capG<capI,'discrete_complete_geometric_cap_sharpens_integral')
    tail=total+arb(0,radius)
    ck(abs(tail)<arb(src['error_components'][key]),'entire_signed_tail_inside_original_allowance')
    out={'scope':'conditional complete signed historical K472-to-K480 cutoff tail',
      'program_sha256':sha(Path(__file__)),'r719_producer_read':False,
      'dependency_sha256':{p:sha(ROOT/p) for p in ['r519/input.json','r654/refined_source.json','r696/refined_source.json','r501/review/scalar_flatten.py','r718/review/signed_tail_review.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']},
      'first_strict_omitted_j':J+1,'last_head_j':E,'heads':heads,'actual_coordinate_spacing':'1/90','actual_weight':'1/360',
      'old_K_bits':472,'new_K_bits':480,'global_K_bits':496,'global_B_bits':512,'C2':str(C2),'C3':str(C3),'mu':str(mu),'coefficient':str(coef),'first_n0T':st(n0*((J+1)*h).exp()),
      'old_complete_cap':src['error_components'][key],'rows':rows,'signed_head':st(total,400),'complete_integral_remainder':st(capI),'complete_geometric_remainder':st(capG),'complete_after_head_ratio':st(ratio),
      'complete_tail_bounds':[st(tail.lower()),st(tail.upper())],'complete_tail_sign':1 if tail>0 else -1 if tail<0 else 0}
    # Independent original physical-parent consumption; all other eighteen strings kept.
    ctx.prec=60000
    left=rd('r718/review/signed_tail_review.json');sm=rd('r519/smooth.json');phy=rd('r558/joint_supplier.json');cc=rd('r611/native_child.json')['centers'][-1]
    q,qp=int(cc['q']),int(cc['qprev']);U0=int(Q(*map(int,cc['r']))*q);U1=(U0*qp+1)//q
    D13,P13=2768313*q+569074*qp,2768313*U0+569074*U1
    D60,P60=166884076*q+34305871*qp,166884076*U0+34305871*U1
    point=Q(P60+P13,D60+D13);yc=Q(int(inp['y_num']),int(inp['y_den']))
    ck(U1*q-U0*qp==1 and P60*D13-P13*D60==-1,'physical_unimodular_negative_orientation')
    ck(point==(U0+U1*Q(34874945,169652389))/(q+qp*Q(34874945,169652389)),'unchanged_original_u1_parent')
    ck(yc%1==Q(A,S) and aa==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'same_source_and_both_full_physical_coefficient_denominators')
    delta=ab(point-yc);Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);ck(-1<arb(sm['original_window_coordinate'])+Y*delta<1,'same_original_physical_window')
    scale=arb(10)**4037;smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    transport=abs(delta)*(arb(31)/2-abs(delta).log());finite=arb(src['finite_grid']);errors=src['error_components'];ck(len(errors)==20,'all_twenty_original_error_occurrences')
    leftcenter=arb(left['polynomial_center']);leftrad=arb(left['complete_remainder']).upper()
    untargeted={k:v for k,v in errors.items() if k not in ('left',key)};ck(len(untargeted)==18,'every_untargeted_occurrence_retained')
    remainder=sum((arb(v).upper() for v in untargeted.values()),arb(0))+leftrad+radius
    newsource=finite+leftcenter+total+arb(0,remainder.upper())
    oldsource=finite+leftcenter+arb(0,(sum((arb(v).upper() for k,v in errors.items() if k!='left'),arb(0))+leftrad).upper())
    ck(oldsource.contains(newsource),'complete_source_nested_in_previous_signed_left_source')
    def level(z):return smooth-z+Y*delta+arb(0,green)+arb(0,transport.upper())
    oldval,value=level(oldsource),level(newsource);ck(oldval.contains(value),'complete_original_parent_interval_nested')
    ck(value.contains(0),'original_parent_still_unresolved')
    out.update({'parent_bounds':[st(value.lower()),st(value.upper())],'previous_parent_bounds':[st(oldval.lower()),st(oldval.upper())],'width_ratio':st((value.upper()-value.lower())/(oldval.upper()-oldval.lower())),
      'other_eighteen_exact_strings':untargeted,'physical_denominator_digits':len(str(point.denominator)),'H_reduced_denominator_digits':len(str(((1000*point+1)/(2001*point+2)).denominator)),
      'finite_serialized_radius_retained':src['serialized_finite_radius'],'reverse_conversion_explicit_radius_retained':src['reverse_conversion_explicit_radius'],
      'both_original_equations_retained':True,'literal_N_changed':False,'fixed_T0_changed':False,'shift61_used':False,'original_parent_unresolved':True,'Lean_acceptance_claimed':False,'physical_realization_verified':False,
      'checks':dict(C),'total_checks':sum(C.values()),'seconds':time.perf_counter()-started})
    (HERE/'cutoff_review.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['complete_tail_bounds','complete_tail_sign','signed_head','complete_geometric_remainder','parent_bounds','width_ratio','total_checks','seconds']},indent=2))
if __name__=='__main__':main()
