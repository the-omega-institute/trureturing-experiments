"""Global finite-cutoff cubic cap and the complete original physical consumer.

Conditional interval diagnostics, with no new source nodes or Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
C = Counter()
def ck(p, label):
    assert p, label
    C[label] += 1
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(v, n=180): return v.str(n, more=True)
def rd(p): return json.loads((ROOT/p).read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()

def finite_controls():
    ctx.prec = 512
    for K in range(1, 19):
        for shape in range(4):
            X = [Q(0)]+[Q((-1)**(n+shape)*(n % 3+1), 3) if shape % 2 else Q((n+shape) % 5-2, 2)
                        for n in range(1, K+1)]
            Z = [Q(0)]+[Q((-1)**n, n % 4+1) for n in range(1, K+1)]
            c2, c3 = max(map(abs, X)), max(map(abs, Z))
            mu, a = Q(2, 17), Q(-7, 5)
            D = mu*K*(K+1)/4+c2*(K-Q(1,2))+abs(a)*c3/6
            for r in map(Q, ['1/10','1/2','3/4','99/100']):
                g = [Q(0)]+[n*r**n for n in range(1,K+1)]
                variation = g[K]+sum((abs(g[n]-g[n+1]) for n in range(1,K)), Q(0))
                lhs = sum(((X[n]-X[n-1])*g[n] for n in range(1,K+1)),Q(0))
                rhs = X[K]*g[K]+sum((X[n]*(g[n]-g[n+1]) for n in range(1,K)),Q(0))
                ck(lhs == rhs and abs(lhs) <= c2*variation, 'exact_Abel_terminal_original_prefix')
                ck(variation == 2*max(g[1:])-r <= (2*K-1)*r, 'exact_unimodal_variation_global_cutoff')
                total = sum(((n*(mu+X[n]-X[n-1])-a*(Z[n]-Z[n-1])/3)*r**n
                             for n in range(1,K+1)),Q(0))/2
                ck(abs(total) <= D*r, 'exact_global_cubic_coefficient_bound')
                ck(r**K+sum((r**n-r**(n+1) for n in range(1,K)),Q(0)) == r,
                   'exact_c_prefix_endpoint_and_K1')
            for tq in [Q(1,100*K),Q(1,K),Q(3),Q(20)]:
                t = ab(tq)
                value = t**3/2*sum(((n*ab(mu+X[n]-X[n-1])-ab(a*(Z[n]-Z[n-1]))/3)*(-n*t).exp()
                                   for n in range(1,K+1)),arb(0))
                ck(abs(value) < ab(D)*t**3*(-t).exp(), 'global_t_no_smallness_assumption')
            s, T, w = arb(1)/90,arb(3)/7,arb(1)/360
            partial = sum((w*ab(D)*(T*(-k*s).exp())**3 for k in range(1,38)),arb(0))
            cap = w*ab(D)*T**3/(3*s).expm1()
            rest = cap*(-111*s).exp()
            ck((partial+rest).overlaps(cap) and 0<partial<cap, 'entire_strict_geometric_grid')

def main():
    finite_controls()
    ctx.prec = 60000
    old, prev, inp, src, sm, phy, native = map(rd, ['r738/signed_odd_left.json',
        'r737/signed_composite_left.json','r519/input.json','r696/refined_source.json',
        'r519/smooth.json','r558/joint_supplier.json','r611/native_child.json'])
    for p,digest in old['dependency_sha256'].items():
        ck(sha(ROOT/p)==digest, 'all_R738_direct_suppliers_unchanged')
    ck(old['program_sha256']==sha(ROOT/'r738/signed_odd_left.py'), 'inherited_program_unchanged')
    ck((old['last_head_j'],old['first_strict_remaining_j'],old['head_terms'],old['index_step']) ==
       (-122990,-122994,32,-4), 'same_acquired_endpoint_no_new_nodes')
    ck([n['j'] for n in old['nodes']]==list(range(-122866,-122991,-4)), 'all_signed32_preserved')
    mu,c2,c3 = map(Q,[old['mu'],old['C2_K'],old['C3_K']])
    a=Q(int(inp['a_num']),int(inp['a_den']))
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    K=2**488
    ck(mu==Q(1,6*int(inp['S'])**2) and a==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),
       'literal_mean_and_both_physical_denominators')
    Dhalf=mu*K*(K+1)/4+c2*(K-Q(1,2))+abs(a)*c3/6
    s,w,T=arb(1)/90,arb(1)/360,(arb(-122990)/360).exp()
    cubic=w*ab(Dhalf)*T**3/(3*s).expm1()
    larger=w*ab(Dhalf+c2/2)*T**3/(3*s).expm1()
    ck(0<cubic<larger<arb(old['selected_complete_remainder']), 'global_cubic_improves_complete_tail')
    ck(arb(old['unused_finite_cutoff_candidate']['complete_cubic_cap']).contains(larger),
       'previous_larger_projection_reproduced')
    radius=cubic.upper()
    head=arb(old['signed_head'])
    oldtail=head+arb(0,arb(old['selected_complete_remainder']).upper())
    tail=head+arb(0,radius)
    ck(oldtail.contains(tail) and tail.contains(0), 'complete_signed_head_unsigned_remainder_nested')
    errors=old['all_twenty_original_components']
    signed,six=old['retained_twelve_signed_occurrences'],old['six_untouched_components']
    ck(errors==src['error_components'] and len(errors)==20, 'full_original_twenty_occurrences')
    ck(len(signed)==12 and len(six)==6 and set(signed)|set(six)|{'source','odd_left'}==set(errors),
       'complete_twenty_partition')
    ck(old['LEFT224_head_retained']==prev['signed_head'] and
       old['LEFT224_remainder_retained']==prev['selected_complete_remainder'], 'LEFT224_full_remainder_unchanged')
    ck(old['RIGHT96_head_retained']==prev['right96_head_retained'] and
       old['RIGHT96_remainder_retained']==prev['right96_remainder_retained'], 'RIGHT96_full_remainder_unchanged')
    center=arb(src['finite_grid'])+sum((arb(v[0]) for v in signed.values()),arb(0))
    center+=arb(old['LEFT224_head_retained'])+arb(old['RIGHT96_head_retained'])+head
    complementary=sum((arb(v[1]).upper() for v in signed.values()),arb(0))
    complementary+=sum((arb(v).upper() for v in six.values()),arb(0))
    complementary+=arb(old['complete_composite_radius_retained']).upper()
    source=lambda cap:center+arb(0,(complementary+cap).upper())
    oldsource,newsource=source(arb(old['selected_complete_remainder']).upper()),source(radius)
    ck(oldsource.contains(newsource), 'complete_physical_source_nested')
    cc=native['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev'])
    U0q=Q(*map(int,cc['r']))*q
    ck(U0q.denominator==1, 'original_chart_numerator')
    U0=int(U0q)
    U1,rem=divmod(U0*q0+1,q)
    D60,E=166884076*q+34305871*q0,2768313*q+569074*q0
    P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(rem==0 and U1*q-U0*q0==1 and P*E-R*D60==-1 and D60>0 and E>0, 'exact_negative_chart_orientation')
    x=lambda v:(P*Q(v)+R)/(D60*Q(v)+E)
    x0,Y=x(1),arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    d,sc=ab(x0-yc),arb(sm['original_window_coordinate'])
    ck(Y.rad()<1 and -1<sc+Y*d<1, 'reference_same_original_window')
    scale=arb(10)**4037
    ck(sm['smooth_floor_places']==4037, 'complete_smooth_floor_precision')
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),
              sum((arb(e).upper() for e in sm['Green_error_components']),arb(0)).upper())
    tr=abs(d)*(arb(31)/2-abs(d).log())
    level=lambda z:smooth-z+Y*d+arb(0,green)+arb(0,tr.upper())
    oldval,val=level(oldsource),level(newsource)
    for got,saved in zip([oldval.lower(),oldval.upper()],old['complete_parent_level_bounds'],strict=True):
        ck(abs(got-arb(saved))<arb('1e-470'), 'R738_parent_level_reproduced')
    ck(oldval.contains(val) and val<0, 'physical_subtraction_nested_parent')
    m,M=Y-1-5/Y,Y+1+5/Y
    ck(arb(1)/2-m<arb('1e-300').log(), 'whole_uniform_left_cost_below_1e_minus300')
    # Exact fixed-supplier endpoint formula; avoid subtracting from an already
    # rounded arb(0,radius) parent ball when bounding possible certificate gain.
    smooth_hi=ab(Q(int(sm['smooth_floor'])+1,10**4037))
    center_lo=(arb(src['finite_grid']).lower()+sum((arb(v[0]).lower() for v in signed.values()),arb(0))+
               arb(old['LEFT224_head_retained']).lower()+arb(old['RIGHT96_head_retained']).lower()+head.lower())
    endpoint_base=(smooth_hi-center_lo+(Y*d).upper()+green+tr.upper()+complementary.upper())
    rows=[]
    for v in map(Q,['13/24','7/13','8/15','1/2']):
        r,delta=x(v),x(v)-x0
        ck(delta==(1-v)/((D60*v+E)*(D60+E))>0, 'exact_full_denominator_displacement')
        ds=ab(delta)
        ck(0<ds<arb(1)/2 and -1<sc+Y*ab(r-yc)<1, 'same_window_and_modulus_domain')
        omega=ds*(arb(3)/2-ds.log())
        lo,hi=val.lower()+m*ds-omega,val.upper()+M*ds+omega
        uniform=hi+arb('1e-300')
        favorable=endpoint_base+(M*ds).upper()+omega.upper()-radius
        if v==Q(7,13): ck(uniform<0, 'seven_thirteenths_complete_uniform_negative')
        if v in [Q(8,15),Q(1,2)]: ck(lo<0<hi, 'next_anchor_not_certified')
        if v==Q(8,15): ck(favorable>arb('3.47e-298'), 'roundoff_safe_odd_left_only_stopping_at_eight_fifteenths')
        if v==Q(1,2): ck(favorable>arb('3.22e-296'), 'roundoff_safe_odd_left_only_stopping_at_one_half')
        Harg=(1000*r+1)/(2001*r+2)
        ck(r.denominator==D60*v.numerator+E*v.denominator, 'full_reduced_physical_denominator')
        rows.append({'v':str(v),'physical_displacement':st(ds),'window_coordinate':st(sc+Y*ab(r-yc)),
             'level_lower':st(lo.lower()),'level_upper':st(hi.upper()),'uniform_left_upper':st(uniform.upper()),
             'fixed_supplier_odd_left_only_floor':st(favorable.lower()),
             'denominator_digits':[len(str(r.denominator)),len(str(Harg.denominator))]})
    ck(src['serialized_finite_radius']==old['finite_radius_retained'] and
       src['reverse_conversion_explicit_radius']==old['reverse_conversion_explicit_radius_retained'],
       'full_finite_and_reverse_radii_retained')
    deps=['r738/signed_odd_left.json','r738/signed_odd_left.py','r737/signed_composite_left.json',
          'r519/input.json','r696/refined_source.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
    out={'scope':'conditional global finite-cutoff cubic supplier; no new nodes',
         'program_sha256':sha(Path(__file__)), 'dependency_sha256':{p:sha(ROOT/p) for p in deps},
         'source_normalization':'t^3/2','K':str(K),'Dhalf':str(Dhalf),
         'mu':str(mu),'C2_K':str(c2),'C3_K':str(c3),'a':str(a),
         'last_acquired_j':-122990,'first_strict_remaining_j':-122994,'index_step':-4,
         'weight':'1/360','effective_log_spacing':'1/90','new_node_count':0,
         'selected_complete_cubic_remainder':st(cubic),'larger_R738_candidate':st(larger),
         'old_complete_remainder':old['selected_complete_remainder'],'signed32_head_retained':old['signed_head'],
         'complete_odd_tail_bounds':[st(tail.lower()),st(tail.upper())],
         'all_twenty_original_components':errors,'retained_twelve_signed_occurrences':signed,
         'six_untouched_components':six,
         **{k:old[k] for k in ['LEFT224_head_retained','LEFT224_remainder_retained','RIGHT96_head_retained',
              'RIGHT96_remainder_retained','complete_composite_radius_retained','finite_radius_retained',
              'reverse_conversion_explicit_radius_retained','retained_gap_barrier']},
         'complete_parent_level_bounds':[st(val.lower()),st(val.upper())],
         'point_width_ratio':st((val.upper()-val.lower())/(oldval.upper()-oldval.lower())),
         'anchor_rows':rows,
         'same_window_required_for_both_roots':True,'both_original_equations_retained':True,
         'literal_N':'ceil(1/(2Delta))','both_anchored_errors_retained':True,
         'physical_source_realization_verified':False,'universal_prefix_validity_verified':False,
         'Lean_acceptance_claimed':False,'verified_milestone_delta':0,'original_pair_excluded':False,
         'shift61_used':False,'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'cubic_tail.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['selected_complete_cubic_remainder','complete_odd_tail_bounds',
          'complete_parent_level_bounds','point_width_ratio','anchor_rows','total_checks']},indent=2))

if __name__=='__main__': main()
