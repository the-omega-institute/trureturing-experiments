"""Complete LEFT384 interval source with all R742 complementary suppliers.

Directed finite supporting evidence for a conditional result; no Lean claim.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
C=Counter()
def ck(p,k):
    assert p,k
    C[k]+=1
def aa(q):
    q=Q(q);return arb(q.numerator)/q.denominator
def st(v,n=180):return v.str(n,more=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads((ROOT/p).read_text())
def load(name,p):
    s=spec_from_file_location(name,ROOT/p);m=module_from_spec(s);s.loader.exec_module(m);return m

def main():
    ctx.prec=4096
    inp,prior,old,comp,src=map(rd,['r519/input.json','r737/signed_composite_left.json',
       'r742/second_right_discrete.json','r657/refined_source.json','r696/refined_source.json'])
    for doc,p in [(prior,'r737/signed_composite_left.py'),(old,'r742/second_right_discrete.py')]:
        ck(sha(ROOT/p)==doc['program_sha256'],'prior_source_identity')
        for p,h in doc['dependency_sha256'].items():ck(sha(ROOT/p)==h,'direct_supplier_hash')
    ck(prior['last_head_j']==-123460 and prior['first_strict_remaining_j']==-123461 and
       prior['cumulative_head_terms']==224,'verified_LEFT224_endpoint')
    ck(old['LEFT224_head_retained']==prior['signed_head'] and
       old['LEFT224_remainder_retained']==prior['selected_complete_remainder'],'current_LEFT224_supplier_identity')
    earlier=rd('r736/signed_composite_left.json')
    prior_indices=[r['j'] for r in earlier['nodes']]+[r['j'] for r in prior['nodes']]
    ck(prior_indices==list(range(-123237,-123461,-1)),'complete_prior_LEFT224_indices')
    fresh=list(range(-123461,-123621,-1))
    ck(len(fresh)==160 and not set(fresh)&set(prior_indices),'exactly160_fresh_indices')
    ck([r['j'] for r in comp['nodes']]==list(range(-123236,-120805)),'original_composite_bank')
    ck(not set(fresh)&set(range(-123236,-120709)),'no_original_or_RIGHT96_overlap')
    A,S=int(inp['A']),int(inp['S']);yc=Q(int(inp['y_num']),int(inp['y_den']))
    aq=Q(int(inp['a_num']),int(inp['a_den']))
    ck(yc%1==Q(A,S) and aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'literal_phase_full_denominators')
    K,L=2**488,2**496
    disc=load('disc743','r563/denominator_discrepancy.py')
    budgets={n:disc.budget(Q(A,S),n) for n in [K,L]}
    ck({str(n):{k:str(v) for k,v in b.items()} for n,b in budgets.items()}==prior['prefix_budgets'],
       'same_universal_prefix_budget_values_not_universal_validation')
    mu=aa(Q(1,6*S*S));a=aa(aq)
    cK,cL=map(aa,[budgets[K]['C2'],budgets[L]['C2']])
    c3=aa(budgets[K]['C3']+budgets[L]['C3'])
    h=w=arb(1)/360
    def caps(t):
        direct=w*(mu*t/(2*h.expm1())+cL*t*t/(arb(1).exp()*(2*h).expm1())+
                  abs(a)*c3*t**3/(6*(3*h).expm1()))
        D=mu*(L*(L+1)-K*(K+1))/4+cL*L+abs(a)*c3/6
        cubic=w*D*t**3/(3*h).expm1()
        return direct,cubic
    pair=load('pair743','r630/recover_carrier.py');jet=load('jet743','r501/flattened_laplace.py')
    pe={n:pair.Paired(A,S,n+1,a) for n in [K,L]};je={n:jet.Evaluator(n+1,A,S) for n in [K,L]}
    head=arb(0);nodes=[]
    for j in fresh:
        t=(j*h).exp()
        v=(pe[L].value(t)-pe[K].value(t))*w*t**3/2
        u=(jet.extract(je[L].flattened(t),a)-jet.extract(je[K].flattened(t),a))*w*t**3/2
        ck(v.overlaps(u) and abs(v-u)<arb('1e-550'),'paired_seven_jet_node_agreement')
        ck(v.rad()<arb('1e-900'),'directed_node_precision')
        ck(abs(v)<w*(mu*t/2+cL*t*t/arb(1).exp()+abs(a)*c3*t**3/6),'node_direct_interval_envelope')
        txt=st(v,600);ck(arb(txt).contains(v),'outward_node_serialization')
        nodes.append({'j':j,'coordinate':str(Q(j,360)),'weight':'1/360','value':txt});head+=v
    direct,cubic=caps((fresh[-1]*h).exp());radius=min(direct.upper(),cubic.upper())
    ck(0<direct<cubic,'direct_complete_cap_better_than_global_finite_cubic')
    ck(arb(0,arb(prior['selected_complete_remainder']).upper()).contains(head+arb(0,radius)),
       'fresh160_plus_complete_strict_remainder_nests')
    freshhead=head;head+=arb(prior['signed_head'])
    (HERE/'acquired160.json').write_text(json.dumps({'program_sha256':sha(Path(__file__)),
      'input_sha256':sha(ROOT/'r519/input.json'),'nodes':nodes,'fresh_signed_head':st(freshhead,600),
      'endpoint':fresh[-1],'complete_strict_from':fresh[-1]-1,'complete_remainder':st(radius),
      'universal_prefix_validity_verified':False},indent=2)+'\n')
    ctx.prec=60000
    # Reconstruct the complete composite: only its LEFT head and radius change.
    righthead=arb(old['RIGHT96_head_retained']);rightrad=arb(old['RIGHT96_remainder_retained']).upper()
    ck(old['RIGHT96_head_retained']==prior['right96_head_retained'] and
       old['RIGHT96_remainder_retained']==prior['right96_remainder_retained'],'RIGHT96_unchanged')
    two=prior['two_untouched_composite_suppliers'];surplus=arb(prior['serialization_surcharge']).upper()
    newcomp=(sum((arb(v).upper() for v in two.values()),arb(0))+rightrad+radius+surplus).upper()
    oldcomp=(sum((arb(v).upper() for v in two.values()),arb(0))+rightrad+
             arb(prior['selected_complete_remainder']).upper()+surplus).upper()
    ck(abs(oldcomp-arb(old['complete_composite_radius_retained']))<arb('1e-470'),'old_complete_composite_reproduced')
    signed=old['retained_twelve_signed_occurrences'];three=old['three_untouched_components'];errors=src['error_components']
    ck(len(errors)==20 and errors==old['all_twenty_original_components'] and
       len(signed)==12 and len(three)==3 and set(signed)|set(three)|
       {'source','odd_left','second_odd_left','odd_right','second_odd_right'}==set(errors),'all20_disjoint_exhaustive')
    center=arb(src['finite_grid'])+sum((arb(v[0]) for v in signed.values()),arb(0))
    center+=righthead+arb(old['signed32_head_retained'])
    complement=sum((arb(v[1]).upper() for v in signed.values()),arb(0))
    complement+=sum((arb(v).upper() for v in three.values()),arb(0))
    retained=['odd_left_cubic_remainder_retained','second_odd_left_cubic_remainder_retained',
              'odd_right_discrete_remainder_retained','selected_complete_discrete_remainder']
    complement+=sum((arb(old[k]).upper() for k in retained),arb(0))
    oldsource=center+arb(prior['signed_head'])+arb(0,(complement+oldcomp).upper())
    newsource=center+head+arb(0,(complement+newcomp).upper())
    ck(oldsource.contains(newsource),'complete_source_interval_nests')
    sm,phy,native=map(rd,['r519/smooth.json','r558/joint_supplier.json','r611/native_child.json'])
    cc=native['centers'][-1];q,q0=int(cc['q']),int(cc['qprev'])
    U0=Q(*map(int,cc['r']))*q;ck(U0.denominator==1,'chart_integrality');U0=int(U0)
    U1,rem=divmod(U0*q0+1,q);D=166884076*q+34305871*q0;E=2768313*q+569074*q0
    P=166884076*U0+34305871*U1;R=2768313*U0+569074*U1
    ck(rem==0 and U1*q-U0*q0==1 and P*E-R*D==-1 and D>0 and E>0,'exact_original_chart_orientation')
    x=lambda v:(P*Q(v)+R)/(D*Q(v)+E)
    x0=x(1);Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    d=aa(x0-yc);sc=arb(sm['original_window_coordinate'])
    ck(Y.rad()<1 and -1<sc+Y*d<1 and 2/Y<arb(1)/2,'reference_in_original_W')
    ck(sm['smooth_floor_places']==4037,'full_smooth_floor')
    scale=10**4037
    smooth=aa(Q(2*int(sm['smooth_floor'])+1,2*scale))+arb(0,(arb(1)/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    tr=abs(d)*(arb(31)/2-abs(d).log())
    level=lambda z:smooth-z+Y*d+arb(0,green)+arb(0,tr.upper())
    oldval,val=level(oldsource),level(newsource)
    for got,saved in zip([oldval.lower(),oldval.upper()],old['complete_parent_level_bounds'],strict=True):
        ck(abs(got-arb(saved))<arb('1e-470'),'complete_R742_level_reproduced')
    ck(oldval.contains(val) and val<0,'complete_physical_interval_nests')
    m,M=Y-1-5/Y,Y+1+5/Y;eps=arb('1e-300')
    ck(arb(1)/2-m<eps.log(),'global_uniform_transport_cost')
    # Fix every complement and optimize only over the remaining LEFT tail.
    fixedcenter=(arb(src['finite_grid']).lower()+sum((arb(v[0]).lower() for v in signed.values()),arb(0))+
                 righthead.lower()+arb(old['signed32_head_retained']).lower()+head.lower())
    fixedrad=(complement+newcomp-radius).upper()
    B0=aa(Q(int(sm['smooth_floor'])+1,scale))-fixedcenter+(Y*d).upper()+green+tr.upper()+fixedrad
    rows=[]
    for v in map(Q,['251/500','503/1000','63/125','101/200','16/31','17/33','18/35','19/37','20/39']):
        r,delta=x(v),x(v)-x0
        ck(delta==(1-v)/((D*v+E)*(D+E))>0,'full_denominator_displacement')
        ds=aa(delta);coord=sc+Y*aa(r-yc)
        ck(0<ds<arb(1)/2 and -1<coord<1,'anchor_same_original_window')
        omega=ds*(arb(3)/2-ds.log())
        lo=val.lower()+m*ds-omega-eps;hi=val.upper()+M*ds+omega+eps
        floor=B0+(M*ds).upper()+omega.upper()-radius
        if v==Q(251,500):ck(lo>0,'requested_positive_uniform_anchor')
        if v==Q(17,33):ck(hi>0 and lo<0,'requested_negative_anchor_not_certified')
        Harg=(1000*r+1)/(2001*r+2)
        ck(r.denominator==D*v.numerator+E*v.denominator,'full_reduced_denominator')
        rows.append({'v':str(v),'uniform_right_lower':st(lo.lower()),'uniform_left_upper':st(hi.upper()),
         'fixed_LEFT_remainder_only_floor':st(floor.lower()),'window_coordinate':st(coord),
         'physical_displacement':st(ds),'denominator_digits':[len(str(r.denominator)),len(str(Harg.denominator))]})
    ck(src['serialized_finite_radius']==old['finite_radius_retained'] and
       src['reverse_conversion_explicit_radius']==old['reverse_conversion_explicit_radius_retained'],'all_finite_conversion_allowances')
    deps=['r519/input.json','r737/signed_composite_left.json','r737/signed_composite_left.py',
      'r736/signed_composite_left.json','r742/second_right_discrete.json','r742/second_right_discrete.py',
      'r657/refined_source.json','r696/refined_source.json','r563/denominator_discrepancy.py',
      'r630/recover_carrier.py','r501/flattened_laplace.py','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
    out={'scope':'conditional complete LEFT384 and full R742 physical consumer','program_sha256':sha(Path(__file__)),
     'dependency_sha256':{p:sha(ROOT/p) for p in deps},'K_bits':488,'L_bits':496,'new_nodes':160,
     'prior_endpoint':-123460,'last_head_j':fresh[-1],'first_strict_remaining_j':fresh[-1]-1,
     'cumulative_head_terms':384,'spacing':'1/360','weight':'1/360','nodes':nodes,'fresh_signed_head':st(freshhead,600),
     'signed_head':st(head,600),'selected_complete_remainder':st(radius),'direct_interval_cap':st(direct),
     'global_finite_cubic_cap':st(cubic),'new_composite_radius':st(newcomp),'retained_two_suppliers':two,
     'serialization_surcharge_retained':prior['serialization_surcharge'],'RIGHT96_head_retained':old['RIGHT96_head_retained'],
     'RIGHT96_remainder_retained':old['RIGHT96_remainder_retained'],'all_twenty_original_components':errors,
     'retained_twelve_signed_occurrences':signed,'three_untouched_components':three,
     'retained_four_other_remainders':{k:old[k] for k in retained},
     'complete_parent_level_bounds':[st(val.lower()),st(val.upper())],
     'complete_left_tail_bounds':[st((head-arb(radius)).lower()),st((head+arb(radius)).upper())],
     'point_width_ratio':st((val.upper()-val.lower())/(oldval.upper()-oldval.lower())),
     'requested_17_33_negative_certified':False,'anchor_rows':rows,'both_original_equations_retained':True,'same_window_required_for_both_roots':True,
     'literal_N':'ceil(1/(2Delta))','both_anchored_errors_retained':True,'retained_gap_barrier':old['retained_gap_barrier'],
     'universal_prefix_validity_verified':False,'physical_source_realization_verified':False,
     'Lean_acceptance_claimed':False,'original_pair_excluded':False,'shift61_used':False,'verified_milestone_delta':0,
     'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'left384.json').write_text(json.dumps(out,indent=2)+'\n')
    print('checks',out['total_checks'],'fresh',st(freshhead,30),'remainder',st(radius,30),'cubic',st(cubic,30))
    print('parent',*[arb(s).str(30) for s in out['complete_parent_level_bounds']])
    for row in rows:print(row['v'],arb(row['uniform_right_lower']).str(24),arb(row['uniform_left_upper']).str(24),
                         'floor',arb(row['fixed_LEFT_remainder_only_floor']).str(24))
if __name__=='__main__':main()
