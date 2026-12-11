"""Independent scalar evaluation of complete K408-to-K416 strict tail and actual transport.

All-prefix Bernoulli bounds and the original infinite physical realization remain
explicit premises. This program proves no Lean/kernel or original-pair result.
The historical source is t^3/2 times the signed K<n<=L sum, sampled with w=1/360.
"""
from collections import Counter
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from math import gcd
from pathlib import Path
import hashlib,json,sys,time
from flint import arb,ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
CHECKS=Counter()
def ck(v,k):
    assert v,k
    CHECKS[k]+=1
def rd(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(x):
    x=F(x)
    return arb(x.numerator)/x.denominator
def st(x,n=180):return x.str(n,more=True)
def load(name,p):
    spec=spec_from_file_location(name,ROOT/p)
    m=module_from_spec(spec);spec.loader.exec_module(m);return m

def discrepancy(A,S,B):
    # From ordinary Euclidean convergent denominators, exact upward dyadic sums.
    qs=[1];digits=[];qminus=0;q=1;a=A;s=S
    while a:
        digit,rem=divmod(s,a)
        digits.append(digit)
        qminus,q=q,digit*q+qminus
        qs.append(q)
        s,a=a,rem
    stop=next(i for i,q in enumerate(qs) if i>0 and q>B)
    scale=1<<160
    def up(x):return F((x.numerator*scale+x.denominator-1)//x.denominator,scale)
    c2=up(F(B,6*S*S));c3=F(0)
    for i in range(stop):
        q,qn=qs[i:i+2]
        multiplicity=min(digits[i]-(i==0),B//q)
        c2+=multiplicity*up(F(1,6*q)+F(q*q//4,q*qn))
        c3+=multiplicity*up(F(1,8*q*q)+F(q*q//4,2*q*qn))
    return c2,c3

def B2(x):return x*x-x+F(1,6)
def B3(x):return x*x*x-F(3,2)*x*x+x/2

def finite_tests(scalar):
    ctx.prec=384
    for S in range(3,14):
        for A in range(1,S):
            if gcd(A,S)!=1:continue
            c2,c3=discrepancy(A,S,S-1)
            mu=F(1,6*S*S);p2=p3=F(0)
            for n in range(1,S):
                r=F(n*A%S,S);p2+=B2(r)-mu;p3+=B3(r)
                ck(abs(p2)<=c2 and abs(p3)<=c3,'literal_centered_prefix_tests')
            for K,L in [(1,S-1),(S//2,S-1)]:
                if K>=L:continue
                r=F(1,4);aa=F(-2,9)
                values=[B2(F(n*A%S,S)) for n in range(K+1,L+1)]
                P=[sum(values[:i+1],F(0)) for i in range(len(values))]
                g=[n*r**n for n in range(K+1,L+1)]
                left=sum((b*t for b,t in zip(values,g)),F(0))
                right=P[-1]*g[-1]+sum((P[i]*(g[i]-g[i+1]) for i in range(len(g)-1)),F(0))
                ck(left==right,'terminal_inclusive_Abel_exact')
                centered=[B2(F(n*A%S,S))-mu for n in range(1,L+1)]
                prefix=[F(0)]
                for value in centered:prefix.append(prefix[-1]+value)
                centered_left=sum((centered[n-1]*g[n-K-1] for n in range(K+1,L+1)),F(0))
                original_right=prefix[L]*g[-1]-prefix[K]*g[0]+sum((prefix[n]*(g[n-K-1]-g[n-K]) for n in range(K+1,L)),F(0))
                ck(centered_left==original_right,'both_original_prefix_Abel_endpoints_exact')
                ck(abs(centered_left)<=2*c2*g[0],'both_original_prefix_absolute_endpoint_costs')
                D2=2*c2+mu*(L-K);D3=2*c3
                ck(max(map(abs,P))<=D2,'nonzero_mean_in_original_interval_bound')
                direct=sum(((n*B2(F(n*A%S,S))-aa*B3(F(n*A%S,S))/3)*r**n for n in range(K+1,L+1)),F(0))
                euclidean=scalar.scalar(A,S,L+1,aa,lambda k:r**k,F)-scalar.scalar(A,S,K+1,aa,lambda k:r**k,F)
                ck(euclidean==direct,'scalar_endpoint_difference_literal_direct_sum')
                ck(abs(direct)<=(D2*(K+1)+abs(aa)*D3/3)*r**(K+1),'finite_Abel_majorant')
    h=arb(1)/90
    for z in [arb(4),arb(9),arb(100)]:
        rho=(3*h-z*h.expm1()).exp()
        ck(0<rho<1,'geometric_ratio_domain')
        total=arb(0)
        for k in range(256):
            term=(3*k*h-z*(k*h).exp()).exp();total+=term
            bound=(-z).exp()*rho**k
            ck(term.overlaps(bound) if k<2 else term<bound,'entire_geometric_envelope_fixture')
        nextz=z*(256*h).exp()
        complete=total+(768*h-nextz).exp()/(1-(3*h-nextz*h.expm1()).exp())
        ck(complete<(-z).exp()/(1-rho),'complete_infinite_fixture_cap')
        # Discrete samples right of acquired point z*exp(-h): integral starts there.
        acquired=z*(-h).exp()
        integral=(-acquired).exp()*(acquired*acquired+2*acquired+2)/(h*z**3)
        ck(complete<integral,'acquired_endpoint_integral_fixture')

def main():
    started=time.perf_counter();scalar=load('independent_scalar_r733','r501/review/scalar_flatten.py')
    finite_tests(scalar)
    ctx.prec=4096
    inp,src,stage,old=rd('r519/input.json'),rd('r696/refined_source.json'),next(z for z in rd('r694/acquired_nodes.json')['stages'] if z['component']=='omitted_new_cutoff_increment'),rd('r732/review/cutoff_review.json')
    key='omitted_new_cutoff_increment';K,L,J,H=2**408,2**416,-25015,32;n0=K+1;last=J+H
    ck((stage['old_bits'],stage['new_bits'],stage['j'],stage['remaining_indices'])==(408,416,J,'j>-25015'),'actual_historical_endpoint_R694')
    ck([r['j'] for r in stage['nodes']]==[-25016,-25015],'previous_two_nodes_already_acquired')
    for node in stage['nodes']:ck(F(node['coordinate'])==F(node['j'],90) and node['weight']=='1/360','literal_historical_mesh_and_weight')
    ck(stage['new_complete_tail']==src['error_components'][key]==old['other_nine_exact_strings'][key],'current_allowance_byte_exact')
    A,S=int(inp['A']),int(inp['S']);aa=F(int(inp['a_num']),int(inp['a_den']))
    C2,C3=discrepancy(A,S,L)
    ck((str(C2),str(C3))==(stage['C2'],stage['C3']),'independent_original_prefix_CF_budgets')
    mu=F(1,6*S*S);coefficient=C2+mu*(L-K)/2+abs(aa)*C3/(3*n0)
    ck(mu*(L-K)/2==F(stage['complete_rational_mean'])>0,'rational_discrete_mean_not_dropped')
    h,w=arb(1)/90,arb(1)/360
    def integral(index):
        t=(index*h).exp();ck(n0*t>3,'monotone_complete_envelope_domain')
        return w/h*ab(coefficient)*(-n0*t).exp()*(t*t+2*t/n0+arb(2)/n0**2)
    def geometric(index):
        first=((index+1)*h).exp();rho=(3*h-n0*first*h.expm1()).exp()
        ck(0<rho<1,'strict_next_sample_ratio')
        return w*ab(coefficient)*n0*first**3*(-n0*first).exp()/(1-rho),rho
    ck(arb(stage['new_complete_tail']).contains(integral(J)),'existing_complete_integral_cap_reproduced')
    rows=[];head=arb(0)
    for j in range(J+1,last+1):
        t=(j*h).exp()
        large=scalar.scalar(A,S,L+1,ab(aa),lambda n:(-n*t).exp(),arb,lambda n:(-n*t).expm1())
        small=scalar.scalar(A,S,K+1,ab(aa),lambda n:(-n*t).exp(),arb,lambda n:(-n*t).expm1())
        weighted=(large-small)*t**3/720
        ck(weighted.is_finite() and weighted.rad()<arb('1e-700'),'independent_scalar_directed_node')
        ck(abs(weighted)<w*ab(coefficient)*n0*t**3*(-n0*t).exp(),'node_covered_by_complete_Abel_envelope')
        encoded=st(weighted,400);ck(arb(encoded).contains(weighted),'outward_node_serialization')
        rows.append({'j':j,'weighted_value':encoded});head+=weighted
    capI=integral(last);capG,rho=geometric(last);radius=capG.upper()
    ck(capG<capI,'geometric_complete_cap_better_than_integral')
    tail=head+arb(0,radius)
    ck(abs(tail)<arb(src['error_components'][key]),'complete_signed_tail_nested')
    ck((len(rows),rows[0]['j'],rows[-1]['j'],last+1)==(32,-25014,-24983,-24982),'strict_head_and_infinite_remainder_indices')
    ctx.prec=60000
    keys=old['retained_ten_signed_keys']+['omitted_r596_cutoff_increment']
    centers_s=old['retained_ten_signed_centers']+[old['signed_head']]
    radii_s=old['retained_ten_signed_radii']+[old['complete_geometric_remainder']]
    errors=src['error_components'];untouched={k:v for k,v in errors.items() if k not in keys and k!=key}
    ck(len(keys)==11 and len(untouched)==8 and len(errors)==20,'all_twenty_occurrences_twelve_signed_eight_other')
    ck(set(keys)|set(untouched)|{key}==set(errors),'each_occurrence_present_once')
    for k,v in untouched.items():ck(v==old['other_nine_exact_strings'][k],'every_other_allowance_byte_identical')
    centers=[arb(v) for v in centers_s];radii=[arb(v).upper() for v in radii_s]
    finite=arb(src['finite_grid']);ck(finite.rad()>=arb(src['raw_finite_radius']).upper(),'complete_finite_radius_retained')
    ck(src['serialized_finite_radius']==old['finite_serialized_radius_retained'] and src['reverse_conversion_explicit_radius']==old['reverse_conversion_explicit_radius_retained'],'both_finite_conversion_allowances_retained')
    remaining=sum((arb(v).upper() for v in untouched.values()),arb(0))+sum(radii,arb(0))
    oldsource=finite+sum(centers,arb(0))+arb(0,(remaining+arb(errors[key]).upper()).upper())
    newsource=finite+sum(centers,arb(0))+head+arb(0,(remaining+radius).upper())
    ck(oldsource.contains(newsource),'whole_source_nested_in_R732')
    sm,phy,native=rd('r519/smooth.json'),rd('r558/joint_supplier.json'),rd('r611/native_child.json')['centers'][-1]
    q,q0=int(native['q']),int(native['qprev']);uf=F(*map(int,native['r']))*q
    ck(uf.denominator==1,'chart_integer_numerator');U0=int(uf);U1,rem=divmod(U0*q0+1,q)
    ck(rem==0 and U1*q-U0*q0==1,'original_unimodular_chart')
    D,E=166884076*q+34305871*q0,2768313*q+569074*q0
    P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(D>0 and E>0 and P*E-R*D==-1,'negative_chart_orientation')
    x=lambda v:(P*F(v)+R)/(D*F(v)+E)
    point=x(1);yc=F(int(inp['y_num']),int(inp['y_den']))
    ck(yc%1==F(A,S) and aa==-2*(1/(yc+F(1,1000))+1/(yc+F(2,2001))),'same_literal_phase_and_two_physical_denominators')
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);ck(Y.rad()<1,'absolute_Y_precision')
    ck(sm['smooth_floor_places']==4037,'full_4037_place_smooth_floor')
    scale=arb(10)**4037;smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    delta=ab(point-yc);terr=abs(delta)*(arb(31)/2-abs(delta).log())
    level=lambda source:smooth-source+Y*delta+arb(0,green)+arb(0,terr.upper())
    oldvalue,value=level(oldsource),level(newsource)
    for actual,saved in zip([oldvalue.lower(),oldvalue.upper()],old['parent_bounds']):ck(abs(actual-arb(saved))<arb('1e-450'),'previous_complete_R732_point_reconstructed')
    ck(oldvalue.contains(value) and value<0,'complete_negative_parent_nested')
    coordinate0=arb(sm['original_window_coordinate'])+Y*ab(point-yc)
    ck(-1<coordinate0<1,'reference_actual_window_membership')
    m,M=Y-1-5/Y,Y+1+5/Y
    ck(arb(1)/2-m<arb('1e-300').log(),'entire_unsigned_left_screen_cost')
    anchors=[]
    for v in [F(7,12),F(4,7),F(9,16),F(1,2)]:
        anchor=x(v);distance=anchor-point
        ck(distance==(1-v)/((D*v+E)*(D+E))>0,'exact_full_denominator_distance')
        d=ab(distance);omega=d*(arb(3)/2-d.log());low=value.lower()+m*d-omega;high=value.upper()+M*d+omega
        coordinate=arb(sm['original_window_coordinate'])+Y*ab(anchor-yc)
        ck(-1<coordinate<1 and d<arb(1)/2,'physical_window_and_complete_modulus_domain')
        for u in [F(1,10),F(3,5),F(5,8),F(3,4),F(1),F(2)]:ck(x(u)-anchor==-(u-v)/((D*u+E)*(D*v+E)),'exact_chart_root_side_identity')
        uhi=high+arb('1e-300');ck(bool(uhi<0)==bool(high<0),'complete_screen_cost_preserves_sign')
        ck(anchor.denominator==D*v.numerator+E*v.denominator,'full_reduced_physical_denominator')
        anchors.append({'v':str(v),'distance':st(d),'window_coordinate':st(coordinate),'bounds':[st(low.lower()),st(high.upper())],'uniform_left_upper':st(uhi.upper()),'negative':bool(uhi<0),'denominator_digits':[len(str(anchor.denominator)),len(str(((1000*anchor+1)/(2001*anchor+2)).denominator))]})
    ck(anchors[0]['negative'],'previous_seven_twelfths_screen_retained')
    deps=['r501/review/scalar_flatten.py','r519/input.json','r696/refined_source.json','r694/acquired_nodes.json','r732/review/cutoff_review.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
    result={'scope':'conditional complete K408-to-K416 strict tail and original four-sevenths transport','independent_derivation_sealed_before_r733_producer_read':True,'r733_producer_read':False,'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},'old_K_bits':408,'new_K_bits':416,'last_already_acquired_j':J,'first_strict_omitted_j':J+1,'last_head_j':last,'first_uncomputed_j':last+1,'heads':H,'C2':str(C2),'C3':str(C3),'mu':str(mu),'coefficient':str(coefficient),'actual_coordinate_spacing':'1/90','actual_weight':'1/360','rows':rows,'signed_head':st(head,400),'complete_integral_remainder':st(capI),'complete_geometric_remainder':st(capG),'complete_after_head_ratio':st(rho),'complete_tail_bounds':[st(tail.lower()),st(tail.upper())],'complete_tail_sign':1 if tail>0 else -1 if tail<0 else 0,'old_complete_cap':errors[key],'all_twenty_original_components':errors,'other_eight_exact_strings':untouched,'retained_eleven_signed_keys':keys,'retained_eleven_signed_centers':centers_s,'retained_eleven_signed_radii':radii_s,'complete_source_bounds':[st(newsource.lower(),400),st(newsource.upper(),400)],'parent_bounds':[st(value.lower()),st(value.upper())],'previous_parent_bounds':[st(oldvalue.lower()),st(oldvalue.upper())],'width_ratio':st((value.upper()-value.lower())/(oldvalue.upper()-oldvalue.lower())),'anchors':anchors,'selected_original_root_band':'0<l<h<4/7' if anchors[1]['negative'] else '0<l<h<7/12','finite_serialized_radius_retained':src['serialized_finite_radius'],'reverse_conversion_explicit_radius_retained':src['reverse_conversion_explicit_radius'],'smooth_floor_places':4037,'Green_max_used':st(green),'both_original_equations_retained':True,'literal_N':'ceil(1/(2Delta))','both_anchored_errors_retained':True,'retained_gap_barrier':old['retained_gap_barrier'],'shift61_used':False,'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,'checks':dict(CHECKS),'total_checks':sum(CHECKS.values()),'seconds':time.perf_counter()-started}
    dest=HERE/'cutoff_review.json';dest.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ['signed_head','complete_geometric_remainder','complete_tail_bounds','parent_bounds','anchors','width_ratio','total_checks','seconds']},indent=2))
    canonical=dict(result);canonical.pop('seconds',None)
    print('SEALED',sha(Path(__file__)),sha(dest),hashlib.sha256(json.dumps(canonical,sort_keys=True,separators=(',',':')).encode()).hexdigest())
if __name__=='__main__':main()
