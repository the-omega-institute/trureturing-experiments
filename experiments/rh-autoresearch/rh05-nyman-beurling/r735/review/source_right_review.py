"""Independent scalar support for the complete R657 RIGHT subcomponent.

Numerical evidence is conditional on the all-prefix, quadrature, Green,
physical-source, modulus and smooth-slope suppliers. No kernel proof.
"""
from collections import Counter
from fractions import Fraction as F
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
import hashlib,json,sys,time
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
CHECKS=Counter()
def ck(v,n):
    assert v,n
    CHECKS[n]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads((ROOT/p).read_text())
def ab(x):
    x=F(x);return arb(x.numerator)/x.denominator
def st(x,n=180):return x.str(n,more=True)
def load(n,p):
    s=spec_from_file_location(n,ROOT/p);m=module_from_spec(s);s.loader.exec_module(m);return m

def discrepancy(A,S,B):
    qminus,q=0,1;qs=[1];digits=[];a,s=A,S
    while a:
        digit,rem=divmod(s,a);digits.append(digit)
        qminus,q=q,digit*q+qminus;qs.append(q);s,a=a,rem
    stop=next(i for i,q in enumerate(qs) if i and q>B)
    scale=1<<160
    def up(x):return F((x.numerator*scale+x.denominator-1)//x.denominator,scale)
    c2=up(F(B,6*S*S));c3=F(0)
    for i in range(stop):
        q,qn=qs[i:i+2];mul=min(digits[i]-(i==0),B//q)
        c2+=mul*up(F(1,6*q)+F(q*q//4,q*qn))
        c3+=mul*up(F(1,8*q*q)+F(q*q//4,2*q*qn))
    return c2,c3

def finite_tests(scalar):
    ctx.prec=384
    for S in range(3,14):
        for A in range(1,S):
            from math import gcd
            if gcd(A,S)!=1:continue
            C2,C3=discrepancy(A,S,S-1);mu=F(1,6*S*S)
            p2,p3=F(0),F(0)
            for n in range(1,S):
                u=F(n*A%S,S);p2+=u*u-u+F(1,6)-mu;p3+=u**3-F(3,2)*u*u+u/2
                ck(abs(p2)<=C2 and abs(p3)<=C3,'small_all_prefix_fixture')
            for K,L in [(1,S-1),(S//2,S-1)]:
                if K>=L:continue
                aa=F(-2,9);r=F(1,4);direct=F(0);X=[F(0)]
                for n in range(1,L+1):
                    u=F(n*A%S,S);b2=u*u-u+F(1,6);b3=u**3-F(3,2)*u*u+u/2
                    X.append(X[-1]+b2-mu)
                    if n>K:direct+=(n*b2-aa*b3/3)*r**n
                formula=X[L]*L*r**L-X[K]*(K+1)*r**(K+1)+sum((X[n]*(n*r**n-(n+1)*r**(n+1)) for n in range(K+1,L)),F(0))
                expected=sum(((F((n*A)%S,S)**2-F((n*A)%S,S)+F(1,6)-mu)*n*r**n for n in range(K+1,L+1)),F(0))
                ck(formula==expected,'both_Abel_endpoints_exact_fixture')
                ck(abs(expected)<=2*C2*(K+1)*r**(K+1),'two_endpoint_bound_fixture')
                got=scalar.scalar(A,S,L+1,aa,lambda n:r**n,F)-scalar.scalar(A,S,K+1,aa,lambda n:r**n,F)
                ck(got==direct,'literal_finite_B2_B3_scalar_fixture')
                cap=(2*C2*(K+1)+mu*(L-K)*(K+1)+2*abs(aa)*C3/3)*r**(K+1)
                ck(abs(direct)<=cap,'finite_Abel_mean_retained_fixture')
    h=arb(1)/360
    for z in [arb(4),arb(9),arb(100)]:
        rho=(3*h-z*h.expm1()).exp();ck(0<rho<1,'geometric_ratio_fixture')
        total=arb(0)
        for k in range(2048):
            value=(3*k*h-z*(k*h).exp()).exp();total+=value;upper=(-z).exp()*rho**k
            ck(value.overlaps(upper) if k<2 else value<upper,'geometric_full_envelope_fixture')
        nz=z*(2048*h).exp();complete=total+(6144*h-nz).exp()/(1-(3*h-nz*h.expm1()).exp())
        ck(complete<(-z).exp()/(1-rho),'complete_geometric_fixture')
        prev=z*(-h).exp();I=(-prev).exp()*(prev*prev+2*prev+2)/(h*z**3)
        ck(complete<I,'preceding_acquired_integral_fixture')

def main():
    start=time.perf_counter();scalar=load('r735_independent_scalar','r501/review/scalar_flatten.py');finite_tests(scalar)
    ctx.prec=4096
    inp,src,composite,inherited=rd('r519/input.json'),rd('r696/refined_source.json'),rd('r657/refined_source.json'),rd('r733/signed_k408_tail.json')
    previous=rd('r734/signed_composite_right.json')
    ck(previous['last_head_j']==-120774 and previous['first_strict_remaining_j']==-120773 and previous['head_terms']==32,'fixed_R734_acquired_endpoint')
    ck([x['j'] for x in previous['nodes']]==list(range(-120805,-120773)), 'previous_32_acquired_nodes_complete')
    ck(sha(ROOT/'r519/input.json')=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','fixed_original_input')
    ck(sha(ROOT/'r657/refined_source.json')=='940d4aa177d0bcecc32f72e4c6697d54257e857a329b8470cf7ddd5e16e1b087','fixed_composite_supplier')
    ck(composite['first_j']==-123236 and composite['last_j']==-120806 and composite['new_signed_nodes']==2431,'literal_acquired_bank')
    ck([x['j'] for x in composite['nodes']]==list(range(-123236,-120805)),'literal_complete_acquired_indices')
    for x in composite['nodes']:
        ck(F(x['coordinate'])==F(x['j'],360) and x['weight']=='1/360','literal_original_acquisition_mesh_and_weight')
    ck(src['error_components']==inherited['all_twenty_original_components'],'unchanged_twenty_original_occurrences')
    ck(src['error_components']['source']==composite['error_components']['source']==composite['composite_source_debit'],'original_source_serialization_byte_exact')
    A,S=int(inp['A']),int(inp['S']);aa=F(int(inp['a_num']),int(inp['a_den']));yc=F(int(inp['y_num']),int(inp['y_den']))
    ck(yc%1==F(A,S) and aa==-2*(1/(yc+F(1,1000))+1/(yc+F(2,2001))),'literal_phase_and_full_denominators')
    K,L,J,H=2**488,2**496,-120774,64;n0=K+1
    C2,C3=discrepancy(A,S,L);budget=load('r735_independent_budget_check','r563/denominator_discrepancy.py').budget(F(A,S),L)
    ck((C2,C3)==(budget['C2'],budget['C3']),'exact_CF_budget_two_implementations')
    mu=F(1,6*S*S);D=C2+mu*(L-K)/2+abs(aa)*C3/(3*n0);ck(mu*(L-K)/2>0,'strictly_nonzero_discrete_mean')
    h=arb(1)/360;w=h
    def integral(index):
        t=(index*h).exp();ck(n0*t>3,'whole_following_halfline_monotonicity')
        return w/h*ab(D)*(-n0*t).exp()*(t*t+2*t/n0+arb(2)/n0**2)
    def geometric(index):
        first=((index+1)*h).exp();rho=(3*h-n0*first*h.expm1()).exp();ck(0<rho<1,'strict_next_sample_ratio')
        return w*ab(D)*n0*first**3*(-n0*first).exp()/(1-rho),rho
    oldcap=integral(J);ck(abs(arb(previous['integral_remainder'])-oldcap)<arb('1e-470'),'literal_previous_complete_integral_cap_reproduced')
    ck(not set(range(J+1,J+H+1)) & ({x['j'] for x in composite['nodes']}|{x['j'] for x in previous['nodes']}),'64_new_nodes_disjoint_from_all_acquired')
    head=arb(0);rows=[]
    for j in range(J+1,J+H+1):
        t=(j*h).exp()
        large=scalar.scalar(A,S,L+1,ab(aa),lambda n:(-n*t).exp(),arb,lambda n:(-n*t).expm1())
        small=scalar.scalar(A,S,K+1,ab(aa),lambda n:(-n*t).exp(),arb,lambda n:(-n*t).expm1())
        value=(large-small)*t**3/720
        ck(value.is_finite() and value.rad()<arb('1e-900'),'directed_independent_scalar_node')
        ck(abs(value)<w*ab(D)*n0*t**3*(-n0*t).exp(),'literal_node_inside_complete_envelope')
        txt=st(value,500);ck(arb(txt).contains(value),'outward_node_serialization')
        rows.append({'j':j,'coordinate':str(F(j,360)),'weight':'1/360','value':txt});head+=value
    I=integral(J+H);G,rho=geometric(J+H);ck(G>0 and I>0,'both_complete_caps_positive')
    Rcap=min(G.upper(),I.upper())
    newhead=head
    tail_new=head+arb(0,Rcap);ck(abs(tail_new)<oldcap,'complete_new_tail_nested_in_previous_right_allowance')
    head=arb(previous['signed_head'])+head
    tail=head+arb(0,Rcap)
    oldtail=arb(previous['signed_head'])+arb(0,arb(previous['selected_complete_remainder']).upper())
    ck(oldtail.contains(tail),'complete_combined_tail_nested_in_R734_enclosure')
    ck(abs(tail)<arb(composite['complete_right_increment_residual']).upper(),'complete_combined_tail_nested_in_original_cap')
    ck((rows[0]['j'],rows[-1]['j'],J+H+1)==(-120773,-120710,-120709),'strict_acquired_endpoint_and_remainder_indices')
    ctx.prec=60000
    component_keys=['full_infinite_source_tail','complete_left_increment_residual','complete_right_increment_residual','increment_strip_discretization']
    comp={k:arb(composite[k]) for k in component_keys};B=sum(comp.values(),arb(0));Aold=arb(composite['composite_source_debit']);hull=Aold.union(B)
    # A deliberately conservative cap for any endpoint serialization discrepancy.
    sigma=max(arb(0),hull.upper()-B.lower()).upper()
    ck((B+arb(0,sigma)).contains(hull),'explicit_serialization_hull_surcharge')
    rest3=sum((v.upper() for k,v in comp.items() if k!='complete_right_increment_residual'),arb(0))
    composite_radius=(rest3+Rcap+sigma).upper()
    composite_new=head+arb(0,composite_radius)
    ck(abs(composite_new)<Aold.upper(),'signed_composite_nested_in_previous_saved_radius')
    signed=dict(inherited['retained_eleven_signed_occurrences']);signed[inherited['component']]=[inherited['signed_head'],inherited['geometric_remainder']]
    errors=src['error_components'];other={k:v for k,v in errors.items() if k not in signed and k!='source'}
    ck(len(signed)==12 and len(other)==7 and len(errors)==20,'twenty_occurrences_twelve_signed_plus_composite_plus_seven')
    ck(set(signed)|set(other)|{'source'}==set(errors),'every_original_occurrence_exactly_once')
    ck(other=={k:v for k,v in inherited['eight_untargeted_components'].items() if k!='source'},'seven_original_allowance_strings_untouched')
    totalc=sum((arb(v[0]) for v in signed.values()),arb(0));totalr=sum((arb(v[1]).upper() for v in signed.values()),arb(0));othercap=sum((arb(v).upper() for v in other.values()),arb(0))
    finite=arb(src['finite_grid']);ck(finite.rad()>=arb(src['raw_finite_radius']).upper(),'inherited_entire_finite_radius_retained')
    oldsource=finite+totalc+arb(previous['signed_head'])+arb(0,(totalr+othercap+arb(previous['new_composite_radius']).upper()).upper())
    newsource=finite+totalc+head+arb(0,(totalr+othercap+composite_radius).upper())
    ck(oldsource.contains(newsource),'entire_source_refinement_nested')
    ck(src['serialized_finite_radius']==inherited['finite_radius_retained'] and src['reverse_conversion_explicit_radius']==inherited['reverse_conversion_explicit_radius_retained'],'finite_serialized_and_reverse_conversion_radii_retained')
    sm,phy,native=rd('r519/smooth.json'),rd('r558/joint_supplier.json'),rd('r611/native_child.json')['centers'][-1]
    q,q0=int(native['q']),int(native['qprev']);uf=F(*map(int,native['r']))*q;ck(uf.denominator==1,'native_integral_numerator')
    U0=int(uf);U1,rem=divmod(U0*q0+1,q);ck(rem==0 and U1*q-U0*q0==1,'original_unimodular_native_chart')
    Dc,E=166884076*q+34305871*q0,2768313*q+569074*q0;P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(Dc>0 and E>0 and P*E-R*Dc==-1,'full_chart_negative_orientation')
    x=lambda v:(P*F(v)+R)/(Dc*F(v)+E)
    reference=x(1);Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);ck(Y.rad()<1,'absolute_Y_precision')
    ck(sm['smooth_floor_places']==4037,'entire_smooth_floor')
    scale=arb(10)**4037;smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    d=ab(reference-yc);transport=abs(d)*(arb(31)/2-abs(d).log())
    level=lambda source:smooth-source+Y*d+arb(0,green)+arb(0,transport.upper())
    oldvalue,value=level(oldsource),level(newsource)
    for endpoint,saved in zip([oldvalue.lower(),oldvalue.upper()],previous['complete_parent_level_bounds']):ck(abs(endpoint-arb(saved))<arb('1e-470'),'prior_complete_reference_reproduced')
    ck(oldvalue.contains(value) and value<0,'same_complete_physical_reference_refined')
    c0=arb(sm['original_window_coordinate'])+Y*d;ck(-1<c0<1,'reference_same_original_W')
    m,M=Y-1-5/Y,Y+1+5/Y;ck(arb(1)/2-m<arb('1e-300').log(),'entire_left_screen_cost_below_1e_minus_300')
    anchors=[]
    for v in [F(9,16),F(5,9),F(11,20),F(1,2)]:
        anchor=x(v);distance=anchor-reference;ck(distance==(1-v)/((Dc*v+E)*(Dc+E))>0,'literal_full_denominator_displacement')
        t=ab(distance);ck(t<arb(1)/2,'complete_modulus_domain');omega=t*(arb(3)/2-t.log());lo=value.lower()+m*t-omega;hi=value.upper()+M*t+omega
        coord=arb(sm['original_window_coordinate'])+Y*ab(anchor-yc);ck(-1<coord<1,'anchor_same_original_W')
        for u in [F(1,10),F(3,5),F(1),F(2)]:ck(x(u)-anchor==-(u-v)/((Dc*u+E)*(Dc*v+E)),'negative_orientation_root_side_identity')
        ck(anchor.denominator==Dc*v.numerator+E*v.denominator,'literal_reduced_physical_denominator')
        anchors.append({'v':str(v),'distance':st(t),'window_coordinate':st(coord),'bounds':[st(lo.lower()),st(hi.upper())],'uniform_left_upper':st((hi+arb('1e-300')).upper()),'negative':bool(hi+arb('1e-300')<0),'denominator_digits':[len(str(anchor.denominator)),len(str(((1000*anchor+1)/(2001*anchor+2)).denominator))]})
    deps=['r501/review/scalar_flatten.py','r519/input.json','r657/refined_source.json','r696/refined_source.json','r733/signed_k408_tail.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json','r563/denominator_discrepancy.py','r734/signed_composite_right.json']
    result={'scope':'conditional complete RIGHT R657 subcomponent and original physical transport','independent_sealed_before_R735_producer_read':True,'R735_producer_read':False,'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},'old_K_bits':488,'new_K_bits':496,'last_previously_acquired_j':J,'first_new_j':J+1,'last_new_j':J+H,'first_uncomputed_j':J+H+1,'spacing':'1/360','weight':'1/360','C2':str(C2),'C3':str(C3),'mean':str(mu),'coefficient':str(D),'rows':rows,'signed_head':st(head,500),'fresh_signed_head':st(newhead,500),'previous_signed_head':previous['signed_head'],'geometric_remainder':st(G),'integral_remainder':st(I),'chosen_remainder':st(Rcap),'ratio':st(rho),'tail_bounds':[st(tail.lower()),st(tail.upper())],'tail_sign':1 if tail>0 else -1 if tail<0 else 0,'retained_three_composite_keys':[k for k in component_keys if k!='complete_right_increment_residual'],'retained_three_composite_strings':{k:composite[k] for k in component_keys if k!='complete_right_increment_residual'},'saved_composite_contains_component_sum':Aold.contains(B),'component_sum_contains_saved_composite':B.contains(Aold),'serialization_surcharge':st(sigma),'new_composite_radius':st(composite_radius),'retained_twelve_signed_occurrences':signed,'retained_seven_original_allowances':other,'parent_bounds':[st(value.lower()),st(value.upper())],'previous_parent_bounds':previous['complete_parent_level_bounds'],'width_ratio':st((value.upper()-value.lower())/(oldvalue.upper()-oldvalue.lower())),'anchors':anchors,'selected_original_root_band':'0<l<h<5/9' if anchors[1]['negative'] else '0<l<h<9/16','finite_serialized_radius_retained':src['serialized_finite_radius'],'reverse_conversion_explicit_radius_retained':src['reverse_conversion_explicit_radius'],'reference_and_anchor_W_checked':True,'actual_root_W_membership_still_required':True,'both_original_equations_retained':True,'literal_N':'ceil(1/(2Delta))','both_anchored_errors_retained':True,'retained_gap_barrier':inherited['retained_gap_barrier'],'shift61_used':False,'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,'checks':dict(CHECKS),'total_checks':sum(CHECKS.values()),'seconds':time.perf_counter()-start}
    dest=HERE/'source_right_review.json';dest.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ['C2','C3','signed_head','geometric_remainder','integral_remainder','ratio','tail_bounds','serialization_surcharge','new_composite_radius','parent_bounds','width_ratio','anchors','total_checks','seconds']},indent=2))
    print('SEALED',sha(Path(__file__)),sha(dest))
if __name__=='__main__':main()
