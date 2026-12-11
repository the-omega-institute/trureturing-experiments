"""Independent full-K488 odd-left coset acquisition and conditional consumer.

Python >=3.12 and python-flint. No Lean or original-pair acceptance.
"""
from collections import Counter
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from math import gcd
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
C = Counter()
def ck(v, key):
    assert v, key
    C[key] += 1
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p): return json.loads((ROOT/p).read_text())
def ab(q):
    q=F(q)
    return arb(q.numerator)/q.denominator
def st(v,n=180): return v.str(n,more=True)
def load(name,p):
    spec=spec_from_file_location(name,ROOT/p)
    obj=module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj

def discrepancy(A,S,B):
    qm,q,qs,ds=0,1,[1],[]
    aa,ss=A,S
    while aa:
        d,r=divmod(ss,aa)
        ds.append(d)
        qm,q=q,d*q+qm
        qs.append(q)
        ss,aa=aa,r
    stop=next(j for j,q in enumerate(qs) if j and q>B)
    scale=1<<160
    def up(v): return F((v.numerator*scale+v.denominator-1)//v.denominator,scale)
    c2,c3=up(F(B,6*S*S)),F(0)
    for i in range(stop):
        q,qn=qs[i:i+2]
        mult=min(ds[i]-(i==0),B//q)
        c2+=mult*up(F(1,6*q)+F(q*q//4,q*qn))
        c3+=mult*up(F(1,8*q*q)+F(q*q//4,2*q*qn))
    return c2,c3

def fixtures(scalar):
    ctx.prec=512
    for S in range(3,13):
        for A in range(1,S):
            if gcd(A,S)!=1: continue
            K=S-1
            c2,c3=discrepancy(A,S,K)
            mu=F(1,6*S*S)
            data=[]; p2=p3=F(0)
            for n in range(1,K+1):
                u=F(n*A%S,S); b2=u*u-u+F(1,6); b3=u**3-F(3,2)*u*u+u/2
                p2+=b2-mu; p3+=b3
                data.append((n,b2,b3))
                ck(abs(p2)<=c2 and abs(p3)<=c3,'all_small_original_prefixes')
            for q in map(F,['1/4','3/4']):
                g={n:n*q**n for n in range(1,K+1)}
                coeff=g[K]+sum((abs(g[n]-g[n+1]) for n in range(1,K)),F(0))
                ck(coeff<=2*max(g.values()),'full_prefix_endpoint_and_unimodal_variation')
                ck(q**K+sum((q**n-q**(n+1) for n in range(1,K)),F(0))==q,'full_B3_endpoint_telescopes')
            aa=F(-2,9)
            for tf in map(F,['1/20','1/3','2','10']):
                t=ab(tf)
                literal=sum((ab(n*b2-aa*b3/3)*(-n*t).exp() for n,b2,b3 in data),arb(0))*t**3/2
                got=scalar.scalar(A,S,K+1,ab(aa),lambda n:(-n*t).exp(),arb,lambda n:(-n*t).expm1())*t**3/2
                ck(got.overlaps(literal),'scalar_matches_literal_full_prefix_sum')
                env=ab(mu)*t/2+ab(c2)*t*t/arb(1).exp()+ab(abs(aa)*c3)*t**3/6
                ck(abs(literal)<env,'literal_full_prefix_half_cubic_envelope')
                h,w=arb(1)/90,arb(1)/360
                I=w/h*(ab(mu)*t/2+ab(c2)*t*t/(2*arb(1).exp())+ab(abs(aa)*c3)*t**3/18)
                G=w*(ab(mu)*t/(2*h.expm1())+ab(c2)*t*t/(arb(1).exp()*(2*h).expm1())+ab(abs(aa)*c3)*t**3/(6*(3*h).expm1()))
                ck(0<G<I,'complete_geometric_cap_below_integral_at_coset_density')
                partial=arb(0)
                for ell in range(1,17):
                    z=t*(-ell*h).exp()
                    partial+=w*(ab(mu)*z/2+ab(c2)*z*z/arb(1).exp()+ab(abs(aa)*c3)*z**3/6)
                ck(partial<G,'strict_coset_partial_majorant_inside_complete_grid_cap')

def main():
    scalar=load('r738_independent_scalar','r501/review/scalar_flatten.py')
    fixtures(scalar)
    ctx.prec=4096
    inp,old,historical=rd('r519/input.json'),rd('r737/signed_composite_left.json'),rd('r658/refined_source.json')
    independent=rd('r737/review/source_left_review.json')
    source,prior,composite=rd('r696/refined_source.json'),rd('r735/signed_composite_right.json'),rd('r657/refined_source.json')
    ck(sha(ROOT/'r519/input.json')=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','fixed_rational_input')
    for rel,dig in old['dependency_sha256'].items(): ck(sha(ROOT/rel)==dig,'old_supplier_closure_unchanged')
    ck(historical['first_j']==-122862 and historical['j_step']==4 and historical['actual_integrand_K_bits']==488,'actual_historical_cutoff_and_endpoint')
    ck(historical['complete_remaining_coset_tail']==old['seven_untouched_components']['odd_left'],'old_full_K488_odd_left_debit_exact')
    old_indices={r['j'] for r in historical['nodes']}
    indices=list(range(-122866,-122991,-4))
    ck(len(indices)==32 and indices[-1]==-122990 and not set(indices)&old_indices,'exact32_strictly_new_same_occurrence_nodes')
    ck(all(j%4==2 for j in indices) and indices[0]==historical['first_j']-4,'historical_coset_without_holes')
    A,S=int(inp['A']),int(inp['S']); aa=F(int(inp['a_num']),int(inp['a_den'])); yc=F(int(inp['y_num']),int(inp['y_den']))
    ck(yc%1==F(A,S) and aa==-2*(1/(yc+F(1,1000))+1/(yc+F(2,2001))),'original_phase_full_moving_denominators')
    K=2**488; c2,c3=discrepancy(A,S,K); mu=F(1,6*S*S)
    budget=load('r738_independent_budget','r563/denominator_discrepancy.py').budget(F(A,S),K)
    ck((c2,c3)==(budget['C2'],budget['C3']),'independent_continued_fraction_budget_exact')
    h,w=arb(1)/90,arb(1)/360
    ck(F(1,90)==4*F(1,360) and F(1,360)/F(1,90)==F(1,4),'literal_coset_density')
    def caps(j):
        T=(arb(j)/360).exp()
        I=w/h*(ab(mu)*T/2+ab(c2)*T*T/(2*arb(1).exp())+ab(abs(aa)*c3)*T**3/18)
        G=w*(ab(mu)*T/(2*h.expm1())+ab(c2)*T*T/(arb(1).exp()*(2*h).expm1())+ab(abs(aa)*c3)*T**3/(6*(3*h).expm1()))
        ck(0<G<I,'complete_strict_geometric_cap_below_integral')
        return I,G
    oldI,_=caps(-122862)
    ck(arb(historical['complete_remaining_coset_tail']).contains(oldI),'complete_historical_odd_left_debit_reproduced')
    head,nodes=arb(0),[]
    for j in indices:
        t=(arb(j)/360).exp()
        v=scalar.scalar(A,S,K+1,ab(aa),lambda n:(-n*t).exp(),arb,lambda n:(-n*t).expm1())*w*t**3/2
        env=w*(ab(mu)*t/2+ab(c2)*t*t/arb(1).exp()+ab(abs(aa)*c3)*t**3/6)
        ck(v.is_finite() and v.rad()<arb('1e-900'),'independent_scalar_full_K488_weighted_node')
        ck(abs(v)<env,'literal_node_in_full_prefix_envelope')
        enc=st(v,600); ck(arb(enc).contains(v),'outward_node_encoding')
        nodes.append({'j':j,'coordinate':str(F(j,360)),'weight':'1/360','value':enc}); head+=v
    I,G=caps(-122990); radius=min(I.upper(),G.upper()); tail=head+arb(0,radius)
    ck(arb(0,oldI.upper()).contains(tail),'fresh32_plus_complete_strict_coset_remainder_nested')
    ctx.prec=60000
    signed,other=old['retained_twelve_signed_occurrences'],dict(old['seven_untouched_components'])
    ck(len(signed)==12 and len(other)==7 and len(old['all_twenty_original_components'])==20,'all_twenty_occurrences_partition')
    ck(old['all_twenty_original_components']==source['error_components'],'original_twenty_occurrence_inputs_exact')
    oldodd=other.pop('odd_left'); ck(len(other)==6,'six_other_whole_occurrences_retained')
    sumc=sum((arb(v[0]) for v in signed.values()),arb(0)); sumr=sum((arb(v[1]).upper() for v in signed.values()),arb(0))
    unchanged=sum((arb(v).upper() for v in other.values()),arb(0))
    lefthead=arb(independent['signed_head']); righthead=arb(prior['signed_head'])
    ck(lefthead.overlaps(arb(old['signed_head'])),'LEFT224_independent_result_retained')
    compnames=['full_infinite_source_tail','complete_left_increment_residual','complete_right_increment_residual','increment_strip_discretization']
    rebuilt=sum((arb(composite[k]) for k in compnames),arb(0))
    sigma=(max(arb(source['error_components']['source']).upper(),rebuilt.upper())-rebuilt.lower()).upper()
    ck(0<sigma<arb('2e-476'),'complete_serialization_surcharge')
    composite_radius=(arb(composite['full_infinite_source_tail']).upper()+arb(composite['increment_strip_discretization']).upper()+arb(prior['selected_complete_remainder']).upper()+arb(independent['selected_complete_remainder']).upper()+sigma).upper()
    ck(arb(old['new_composite_radius']).overlaps(composite_radius),'LEFT224_RIGHT96_complete_composite_radius_retained')
    finite=arb(source['finite_grid'])
    oldsource=finite+sumc+lefthead+righthead+arb(0,(sumr+unchanged+arb(oldodd).upper()+composite_radius).upper())
    newsource=finite+sumc+lefthead+righthead+head+arb(0,(sumr+unchanged+radius+composite_radius).upper())
    ck(oldsource.contains(newsource),'entire_source_interval_nested')
    ck(source['serialized_finite_radius']==old['finite_radius_retained'] and source['reverse_conversion_explicit_radius']==old['reverse_conversion_explicit_radius_retained'],'complete_finite_and_reverse_conversion_radii_retained')
    sm,physical,native=rd('r519/smooth.json'),rd('r558/joint_supplier.json'),rd('r611/native_child.json')['centers'][-1]
    q,q0=int(native['q']),int(native['qprev']); U0f=F(*map(int,native['r']))*q
    ck(U0f.denominator==1,'chart_integral_numerator'); U0=int(U0f); U1,rem=divmod(U0*q0+1,q)
    D,E=166884076*q+34305871*q0,2768313*q+569074*q0; P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(rem==0 and U1*q-U0*q0==1 and P*E-R*D==-1 and D>0 and E>0,'full_decreasing_unimodular_chart')
    x=lambda v:(P*F(v)+R)/(D*F(v)+E)
    x0=x(1); Y=arb(physical['physical']['fresh_Y_ball_absolute_precision_retained']); d=ab(x0-yc); sc=arb(sm['original_window_coordinate'])
    ck(Y.rad()<1 and sm['smooth_floor_places']==4037,'absolute_Y_and_full_smooth_floor')
    scale=arb(10)**4037; smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(e).upper() for e in sm['Green_error_components']),arb(0)).upper())
    transport=abs(d)*(arb(31)/2-abs(d).log())
    level=lambda s:smooth-s+Y*d+arb(0,green)+arb(0,transport.upper())
    oldval,value=level(oldsource),level(newsource)
    for ep,enc in zip([oldval.lower(),oldval.upper()],old['complete_parent_level_bounds']): ck(abs(ep-arb(enc))<arb('1e-470'),'R737_parent_level_reproduced')
    ck(oldval.contains(value) and value<0,'nested_negative_reference_level')
    ck(-1<sc+Y*d<1,'reference_in_original_W')
    m,M=Y-1-5/Y,Y+1+5/Y
    rows=[]
    for v in map(F,['6/11','13/24','7/13','8/15','1/2']):
        anchor,delta=x(v),x(v)-x0
        ck(delta==(1-v)/((D*v+E)*(D+E))>0,'full_denominator_displacement')
        ds=ab(delta); wc=sc+Y*ab(anchor-yc)
        ck(0<ds<arb(1)/2 and -1<wc<1,'actual_anchor_in_same_original_W')
        omega=ds*(arb(3)/2-ds.log()); lo=value.lower()+m*ds-omega; hi=value.upper()+M*ds+omega
        ck(arb(1)/2-m<arb('1e-300').log(),'entire_uniform_LEFT_cost')
        rows.append({'v':str(v),'displacement':st(ds),'window_coordinate':st(wc),'level_lower':st(lo.lower()),'level_upper':st(hi.upper()),'uniform_left_upper':st((hi+arb('1e-300')).upper()),'odd_left_only_favorable_certificate_lower':st((hi-2*radius).lower()),'denominator_digits':[len(str(anchor.denominator)),len(str(((1000*anchor+1)/(2001*anchor+2)).denominator))]})
    ck(arb(next(r for r in rows if r['v']=='13/24')['uniform_left_upper'])<0,'thirteen_twentyfourths_uniform_screen_negative')
    deps=['r519/input.json','r737/signed_composite_left.json','r737/review/source_left_review.json','r658/refined_source.json','r696/refined_source.json','r735/signed_composite_right.json','r657/refined_source.json','r563/denominator_discrepancy.py','r501/review/scalar_flatten.py','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
    out={'scope':'independent full-K488 odd_left32 acquisition with complete strict coset remainder and conditional physical consumer','program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},'actual_integrand_K_bits':488,'already_acquired_j':-122862,'first_head_j':indices[0],'last_head_j':indices[-1],'first_strict_remaining_j':-122994,'j_step':-4,'log_spacing':'1/90','weight':'1/360','nodes':nodes,'C2_K':str(c2),'C3_K':str(c3),'mu':str(mu),'signed_head':st(head,600),'integral_complete_remainder':st(I),'geometric_complete_remainder':st(G),'selected_complete_remainder':st(radius),'complete_odd_left_bounds':[st(tail.lower()),st(tail.upper())],'old_odd_left_debit':oldodd,'complete_parent_level_bounds':[st(value.lower()),st(value.upper())],'point_width_ratio':st((value.upper()-value.lower())/(oldval.upper()-oldval.lower())),'anchor_rows':rows,'LEFT224_RIGHT96_retained':True,'all_twenty_occurrences_retained':True,'actual_roots_in_W_required':True,'both_original_equations_retained':True,'literal_N':old['literal_N'],'retained_gap_barrier':old['retained_gap_barrier'],'physical_source_realization_verified':False,'Lean_acceptance_claimed':False,'original_pair_excluded':False,'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'odd_left_review.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['signed_head','integral_complete_remainder','geometric_complete_remainder','complete_odd_left_bounds','complete_parent_level_bounds','point_width_ratio','anchor_rows','total_checks']},indent=2))
if __name__=='__main__': main()
