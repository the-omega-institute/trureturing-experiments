"""Strict historical K488 odd-left acquisition with the complete physical consumer.

Directed finite support for conditional written mathematics; no Lean acceptance.
Requires Python >=3.12 and python-flint. No increment grid is substituted here.
"""
from collections import Counter
from fractions import Fraction as Q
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
ROOT = HERE.parent
C = Counter()
def ck(p, key):
    assert p, key
    C[key] += 1
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(v, digits=180): return v.str(digits, more=True)
def rd(p): return json.loads((ROOT/p).read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def load(name, p):
    spec = spec_from_file_location(name, ROOT/p)
    obj = module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj

def fixtures(pair):
    ctx.prec = 512
    for S in range(3, 13):
        for A in range(1, S):
            if gcd(A, S) != 1: continue
            mu, a = Q(1, 6*S*S), Q(-2, 7)
            for K in [1, S-1]:
                b, c, X, Z = {}, {}, {0:Q(0)}, {0:Q(0)}
                for n in range(1, K+1):
                    u = Q((n*A) % S, S)
                    b[n], c[n] = u*u-u+Q(1,6), u**3-Q(3,2)*u*u+u/2
                    X[n], Z[n] = X[n-1]+b[n]-mu, Z[n-1]+c[n]
                c2, c3 = max(map(abs, X.values())), max(map(abs, Z.values()))
                for q in [Q(1,4), Q(3,4), Q(19,20)]:
                    g = {n:n*q**n for n in range(1,K+1)}
                    lhs = sum(((b[n]-mu)*g[n] for n in g), Q(0))
                    rhs = X[K]*g[K]+sum((X[n]*(g[n]-g[n+1]) for n in range(1,K)),Q(0))
                    bv = g[K]+sum((abs(g[n]-g[n+1]) for n in range(1,K)),Q(0))
                    ck(lhs == rhs and abs(lhs) <= c2*bv, 'exact_original_full_prefix_Abel_with_terminal')
                    ck(bv == 2*max(g.values())-g[1], 'exact_full_prefix_unimodal_variation')
                ev = pair.Paired(A,S,K+1,ab(a))
                for tf in [Q(1,2*K), Q(2,K), Q(3)]:
                    t = ab(tf)
                    literal = t**3/2*sum(((n*ab(b[n])-ab(a*c[n])/3)*(-n*t).exp() for n in b),arb(0))
                    actual = t**3/2*ev.value(t)
                    ck(actual.overlaps(literal), 'paired_full_prefix_literal_B2_B3_fixture')
                    envelope = ab(mu)*t/2+ab(c2)*t*t/arb(1).exp()+ab(abs(a)*c3)*t**3/6
                    ck(abs(literal) < envelope, 'complete_full_prefix_envelope_fixture')
                    if K*tf <= 1:
                        cubic = t**3*ab(mu*K*(K+1)/4+c2*K+abs(a)*c3/6)
                        ck(abs(literal) < cubic, 'finite_cutoff_cubic_envelope_fixture')
                for sq,wq in [(Q(1,90),Q(1,360)),(Q(1,3),Q(2,7))]:
                    s,w,T = ab(sq),ab(wq),arb(1)/K
                    cap = w*(ab(mu)*T/(2*s.expm1())+ab(c2)*T*T/(arb(1).exp()*(2*s).expm1())+
                             ab(abs(a)*c3)*T**3/(6*(3*s).expm1()))
                    integral = w/s*(ab(mu)*T/2+ab(c2)*T*T/(2*arb(1).exp())+ab(abs(a)*c3)*T**3/18)
                    partial = sum((w*(ab(mu)*(T*(-k*s).exp())/2+ab(c2)*(T*(-k*s).exp())**2/arb(1).exp()+
                                     ab(abs(a)*c3)*(T*(-k*s).exp())**3/6) for k in range(1,17)),arb(0))
                    ck(0 < partial < cap < integral, 'strict_complete_coset_grid_density_fixture')

def main():
    ctx.prec = 4096
    inp, old, historical, src = map(rd, ['r519/input.json','r737/signed_composite_left.json',
                                         'r658/refined_source.json','r696/refined_source.json'])
    ck(sha(ROOT/'r519/input.json') == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','fixed_original_input')
    for p,digest in old['dependency_sha256'].items():
        ck(sha(ROOT/p)==digest,'R737_supplier_closure_unchanged')
    ck((historical['actual_integrand_K_bits'],historical['first_j'],historical['j_step']) == (488,-122862,4),
       'actual_historical_K488_coset_endpoint')
    ck([r['j'] for r in historical['nodes']] == list(range(-122862,-121345,4)), 'entire_historical_acquired_bank')
    indices = list(range(-122866,-122991,-4))
    ck(len(indices)==32 and indices[-1]==-122990 and all(j%4==2 for j in indices),'exact32_fresh_coset_indices')
    ck(not set(indices).intersection(r['j'] for r in historical['nodes']),'fresh_within_same_full_K488_occurrence')
    ck((old['cumulative_head_terms'],old['last_head_j'],old['first_strict_remaining_j']) == (224,-123460,-123461),
       'LEFT224_and_complete_remainder_retained')
    right = rd('r735/signed_composite_right.json')
    ck(old['right96_head_retained']==right['signed_head'] and old['right96_remainder_retained']==right['selected_complete_remainder'],
       'RIGHT96_and_complete_remainder_retained')
    A,S,K = int(inp['A']),int(inp['S']),2**488
    yc,aq = Q(int(inp['y_num']),int(inp['y_den'])),Q(int(inp['a_num']),int(inp['a_den']))
    ck(yc%1==Q(A,S) and aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'literal_phase_and_both_full_denominators')
    disc=load('r738_budget','r563/denominator_discrepancy.py')
    budget=disc.budget(Q(A,S),K)
    muq=Q(1,6*S*S)
    mu,c2,c3,a = ab(muq),ab(budget['C2']),ab(budget['C3']),ab(aq)
    s,w=arb(1)/90,arb(1)/360
    def caps(j):
        T=(arb(j)/360).exp()
        I=w/s*(mu*T/2+c2*T*T/(2*arb(1).exp())+abs(a)*c3*T**3/18)
        G=w*(mu*T/(2*s.expm1())+c2*T*T/(arb(1).exp()*(2*s).expm1())+abs(a)*c3*T**3/(6*(3*s).expm1()))
        ck(0<G<I,'whole_strict_coset_geometric_cap_below_integral')
        return I,G
    oldcap,_=caps(-122862)
    oldodd=arb(old['seven_untouched_components']['odd_left'])
    ck(oldodd.contains(oldcap) and historical['error_components']['odd_left']==old['seven_untouched_components']['odd_left'],
       'actual_current_odd_left_debit_reproduced')
    pair,jet=load('r738_pair','r630/recover_carrier.py'),load('r738_jet','r501/flattened_laplace.py')
    ev,je=pair.Paired(A,S,K+1,a),jet.Evaluator(K+1,A,S)
    head,nodes=arb(0),[]
    for j in indices:
        t=(arb(j)/360).exp()
        value=ev.value(t)*w*t**3/2
        control=jet.extract(je.flattened(t),a)*w*t**3/2
        ck(value.overlaps(control) and abs(value-control)<arb('1e-800'),'every_full_K488_node_paired_jet_agreement')
        ck(value.rad()<arb('1e-900'),'directed_node_precision')
        ck(abs(value)<w*(mu*t/2+c2*t*t/arb(1).exp()+abs(a)*c3*t**3/6),'literal_full_prefix_node_envelope')
        txt=st(value,600)
        ck(arb(txt).contains(value),'outward_node_encoding')
        nodes.append({'j':j,'coordinate':str(Q(j,360)),'weight':'1/360','value':txt})
        head += value
    integral,geometric=caps(indices[-1])
    radius=min(integral.upper(),geometric.upper())
    tail=head+arb(0,radius)
    ck(arb(0,oldodd.upper()).contains(tail),'signed32_and_complete_coset_remainder_nested')
    fixtures(pair)

    ctx.prec=60000
    errors,signed=src['error_components'],old['retained_twelve_signed_occurrences']
    ck(errors==old['all_twenty_original_components'] and len(errors)==20,'all_twenty_original_occurrences_retained')
    six={k:v for k,v in old['seven_untouched_components'].items() if k!='odd_left'}
    ck(len(signed)==12 and len(six)==6 and set(signed)|set(six)|{'source','odd_left'}==set(errors),
       'complete_twenty_partition')
    sumc=sum((arb(v[0]) for v in signed.values()),arb(0))
    sumr=sum((arb(v[1]).upper() for v in signed.values()),arb(0))
    other=sum((arb(v).upper() for v in six.values()),arb(0))
    composite_center=arb(old['signed_head'])+arb(old['right96_head_retained'])
    composite_radius=arb(old['new_composite_radius']).upper()
    center=arb(src['finite_grid'])+sumc+composite_center
    oldsrc=center+arb(0,(sumr+other+oldodd.upper()+composite_radius).upper())
    newsrc=center+head+arb(0,(sumr+other+radius+composite_radius).upper())
    ck(oldsrc.contains(newsrc),'entire_source_nested_with_six_and_composite_retained')
    sm,phy,native=map(rd,['r519/smooth.json','r558/joint_supplier.json','r611/native_child.json'])
    cc=native['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev'])
    U0q=Q(*map(int,cc['r']))*q
    ck(U0q.denominator==1,'original_chart_numerator_integral')
    U0=int(U0q)
    U1,rem=divmod(U0*q0+1,q)
    D60,E=166884076*q+34305871*q0,2768313*q+569074*q0
    P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(rem==0 and U1*q-U0*q0==1 and P*E-R*D60==-1 and D60>0 and E>0,'full_chart_orientation')
    x=lambda v:(P*Q(v)+R)/(D60*Q(v)+E)
    x0,Y=x(1),arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    d,sc=ab(x0-yc),arb(sm['original_window_coordinate'])
    ck(-1<sc+Y*d<1 and Y.rad()<1,'reference_in_original_W_absolute_precision')
    ck(sm['smooth_floor_places']==4037,'full_smooth_floor')
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    transport=abs(d)*(arb(31)/2-abs(d).log())
    level=lambda source:smooth-source+Y*d+arb(0,green)+arb(0,transport.upper())
    oldval,value=level(oldsrc),level(newsrc)
    for endpoint,encoded in zip([oldval.lower(),oldval.upper()],old['complete_parent_level_bounds'],strict=True):
        ck(abs(endpoint-arb(encoded))<arb('1e-470'),'entire_R737_level_reproduced')
    ck(oldval.contains(value) and value<0,'nested_negative_parent_level_physical_subtraction')
    m,M=Y-1-5/Y,Y+1+5/Y
    rows=[]
    for v in map(Q,['6/11','13/24','7/13','8/15','1/2']):
        r,delta=x(v),x(v)-x0
        ck(delta==(1-v)/((D60*v+E)*(D60+E))>0,'full_denominator_displacement')
        ds=ab(delta)
        ck(0<ds<arb(1)/2,'complete_modulus_domain')
        omega=ds*(arb(3)/2-ds.log())
        lower,upper=value.lower()+m*ds-omega,value.upper()+M*ds+omega
        coord=sc+Y*ab(r-yc)
        ck(-1<coord<1,'actual_anchor_same_original_W')
        ck(arb(1)/2-m<arb('1e-300').log(),'complete_uniform_left_cost')
        Harg=(1000*r+1)/(2001*r+2)
        ck(r.denominator==D60*v.numerator+E*v.denominator,'full_reduced_physical_denominator')
        rows.append({'v':str(v),'physical_displacement':st(ds),'window_coordinate':st(coord),
                     'level_lower':st(lower.lower()),'level_upper':st(upper.upper()),
                     'uniform_left_upper':st((upper+arb('1e-300')).upper()),
                     'sign':-1 if upper<0 else 0 if lower<0 else 1,
                     'denominator_digits':[len(str(r.denominator)),len(str(Harg.denominator))]})
    ck(src['serialized_finite_radius']==old['finite_radius_retained'] and
       src['reverse_conversion_explicit_radius']==old['reverse_conversion_explicit_radius_retained'],
       'entire_finite_and_reverse_conversion_radii_retained')
    dependencies=['r519/input.json','r737/signed_composite_left.json','r658/refined_source.json',
                  'r696/refined_source.json','r735/signed_composite_right.json','r563/denominator_discrepancy.py',
                  'r630/recover_carrier.py','r501/flattened_laplace.py','r519/smooth.json',
                  'r558/joint_supplier.json','r611/native_child.json']
    T=(arb(indices[-1])/360).exp()
    cubic_coefficient=muq*K*(K+1)/4+budget['C2']*K+abs(aq)*budget['C3']/6
    cubic=w*T**3*ab(cubic_coefficient)/(3*s).expm1()
    ck(0<K*T<1 and 0<cubic<radius,'finite_cutoff_cubic_next_cap')
    out={'scope':'conditional historical full-K488 odd_left strict32 acquisition',
         'program_sha256':sha(Path(__file__)), 'dependency_sha256':{p:sha(ROOT/p) for p in dependencies},
         'actual_integrand_K_bits':488,'old_endpoint_j':-122862,'first_head_j':indices[0],
         'last_head_j':indices[-1],'head_terms':32,'index_step':-4,'congruence':'2 mod4',
         'first_strict_remaining_j':-122994,'coordinate_scale':'1/360','effective_log_spacing':'1/90','weight':'1/360',
         'mu':str(muq),'C2_K':str(budget['C2']),'C3_K':str(budget['C3']),
         'nodes':nodes,'signed_head':st(head,600),'integral_remainder':st(integral),
         'geometric_remainder':st(geometric),'selected_complete_remainder':st(radius),
         'complete_odd_tail_bounds':[st(tail.lower()),st(tail.upper())],
         'prior_odd_left_debit':old['seven_untouched_components']['odd_left'],
         'LEFT224_head_retained':old['signed_head'],'LEFT224_remainder_retained':old['selected_complete_remainder'],
         'RIGHT96_head_retained':old['right96_head_retained'],'RIGHT96_remainder_retained':old['right96_remainder_retained'],
         'complete_composite_radius_retained':old['new_composite_radius'],
         'all_twenty_original_components':errors,'retained_twelve_signed_occurrences':signed,
         'six_untouched_components':six,'finite_radius_retained':src['serialized_finite_radius'],
         'reverse_conversion_explicit_radius_retained':src['reverse_conversion_explicit_radius'],
         'complete_parent_level_bounds':[st(value.lower()),st(value.upper())],
         'point_width_ratio':st((value.upper()-value.lower())/(oldval.upper()-oldval.lower())),
         'anchor_rows':rows,'both_original_equations_retained':True,'actual_roots_in_W_required':True,
         'literal_N':'ceil(1/(2Delta))','retained_gap_barrier':old['retained_gap_barrier'],
         'both_anchored_errors_retained':True,'physical_source_realization_verified':False,
         'Lean_acceptance_claimed':False,'verified_milestone_delta':0,'shift61_used':False,
         'original_pair_excluded':False,
         'unused_finite_cutoff_candidate':{'K_times_T':st(K*T),'complete_cubic_cap':st(cubic),
                 'coefficient':str(cubic_coefficient),'used_in_physical_consumer':False},
         'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'signed_odd_left.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['signed_head','integral_remainder','geometric_remainder',
          'complete_odd_tail_bounds','complete_parent_level_bounds','point_width_ratio',
          'anchor_rows','unused_finite_cutoff_candidate','total_checks']},indent=2))

if __name__=='__main__': main()
