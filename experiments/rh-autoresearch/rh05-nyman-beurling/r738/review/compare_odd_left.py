"""Compare sealed scalar acquisition with paired/seven-jet acquisition.

The optional cubic-cap projections are next-supplier diagnostics, not a
replacement of the main physical consumer in the compared result files.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p): return json.loads((ROOT/p).read_text())
def ab(q):
    q=F(q);return arb(q.numerator)/q.denominator
def st(v,n=180):return v.str(n,more=True)

def main():
    ctx.prec=60000
    sealed_py='f774345bf80605a30061101df688e877465cb8f46f52ac51b132e95f2a35d1b8'
    sealed_json='8428671f1a74621b941ee898632811de3ff3f7f58ebbd6cf0aacc123e62cd500'
    ck(sha(HERE/'odd_left_review.py')==sealed_py,'independent_source_seal')
    ck(sha(HERE/'odd_left_review.json')==sealed_json,'independent_result_seal')
    p,r=rd('r738/signed_odd_left.json'),rd('r738/review/odd_left_review.json')
    old=rd('r737/signed_composite_left.json');inp=rd('r519/input.json');src=rd('r696/refined_source.json')
    ck(p['program_sha256']==sha(ROOT/'r738/signed_odd_left.py'),'producer_source_matches_result')
    ck(r['program_sha256']==sealed_py,'review_source_matches_result')
    for result in [p,r]:
        for rel,dig in result['dependency_sha256'].items():ck(sha(ROOT/rel)==dig,'fixed_dependency_closure')
    for key in ['actual_integrand_K_bits','first_head_j','last_head_j','first_strict_remaining_j','weight','mu','C2_K','C3_K','literal_N','retained_gap_barrier']:
        ck(p[key]==r[key],'literal_inputs_endpoints_budget_and_gap_match')
    ck(p['old_endpoint_j']==r['already_acquired_j']==-122862,'original_strict_endpoint')
    ck(p['effective_log_spacing']==r['log_spacing']=='1/90' and p['index_step']==r['j_step']==-4,'effective_coset_spacing_and_step')
    indices=list(range(-122866,-122991,-4));maxdiff=arb(0)
    ck([n['j'] for n in p['nodes']]==[n['j'] for n in r['nodes']]==indices,'same_complete32_indices')
    for a,b in zip(p['nodes'],r['nodes'],strict=True):
        ck(a['coordinate']==b['coordinate']==str(F(a['j'],360)) and a['weight']==b['weight']=='1/360','every_literal_coordinate_and_weight')
        av,bv=arb(a['value']),arb(b['value']);dif=abs(av-bv)
        ck(av.overlaps(bv) and dif<arb('1e-880'),'every_scalar_paired_seven_jet_node_agrees')
        maxdiff=max(maxdiff,dif.upper())
    pairs=[('signed_head','signed_head'),('integral_remainder','integral_complete_remainder'),('geometric_remainder','geometric_complete_remainder'),('selected_complete_remainder','selected_complete_remainder'),('point_width_ratio','point_width_ratio')]
    for a,b in pairs:
        ck(arb(p[a]).overlaps(arb(r[b])) and abs(arb(p[a])-arb(r[b]))<arb('1e-170')*max(abs(arb(p[a])),arb('1e-4000')),'head_caps_and_width_ratio_agree')
    for a,b in zip(p['complete_odd_tail_bounds'],r['complete_odd_left_bounds'],strict=True):
        ck(arb(a).overlaps(arb(b)) and abs(arb(a)-arb(b))<arb('1e-470'),'complete_signed_odd_left_tail_agrees')
    for a,b in zip(p['complete_parent_level_bounds'],r['complete_parent_level_bounds'],strict=True):
        ck(arb(a).overlaps(arb(b)) and abs(arb(a)-arb(b))<arb('1e-470'),'complete_physical_reference_level_agrees')
    ck(p['all_twenty_original_components']==old['all_twenty_original_components']==src['error_components'],'all_twenty_original_occurrence_strings')
    ck(p['retained_twelve_signed_occurrences']==old['retained_twelve_signed_occurrences'],'twelve_signed_occurrences_byte_identical')
    ck(p['six_untouched_components']=={k:v for k,v in old['seven_untouched_components'].items() if k!='odd_left'},'six_other_whole_occurrences_byte_identical')
    ck(set(p['retained_twelve_signed_occurrences'])|set(p['six_untouched_components'])|{'source','odd_left'}==set(src['error_components']),'full_twenty_partition_no_missing_supplier')
    for newkey,oldkey in [('LEFT224_head_retained','signed_head'),('LEFT224_remainder_retained','selected_complete_remainder'),('RIGHT96_head_retained','right96_head_retained'),('RIGHT96_remainder_retained','right96_remainder_retained'),('complete_composite_radius_retained','new_composite_radius'),('finite_radius_retained','finite_radius_retained'),('reverse_conversion_explicit_radius_retained','reverse_conversion_explicit_radius_retained')]:
        ck(p[newkey]==old[oldkey],'all_retained_composite_finite_and_reverse_conversion_inputs_exact')
    for key in ['both_original_equations_retained','actual_roots_in_W_required']:
        ck(p[key] is True and r[key] is True,'root_and_equation_premises_retained')
    for key in ['physical_source_realization_verified','Lean_acceptance_claimed','original_pair_excluded']:
        ck(p[key] is False and r[key] is False,'no_unearned_acceptance')
    ck(p['both_anchored_errors_retained'] and p['shift61_used'] is False and p['verified_milestone_delta']==0,'anchored_errors_and_original_chart_preserved')
    for a,b in zip(p['anchor_rows'],r['anchor_rows'],strict=True):
        ck(a['v']==b['v'] and a['denominator_digits']==b['denominator_digits'],'all_anchor_coordinates_and_full_denominator_sizes_match')
        for x,y in [('physical_displacement','displacement'),('window_coordinate','window_coordinate'),('level_lower','level_lower'),('level_upper','level_upper'),('uniform_left_upper','uniform_left_upper')]:
            av,bv=arb(a[x]),arb(b[y]);ck(av.overlaps(bv),'every_anchor_interval_agrees')
            if x=='window_coordinate':ck(-1<av<1 and -1<bv<1,'every_actual_anchor_in_same_W')
        if a['v']=='13/24':ck(arb(a['uniform_left_upper'])<0,'main_thirteen_twentyfourths_screen_negative')
    # Global finite-cutoff check. For any 0<q<1, g_n=n*q^n is unimodal.
    # Full-prefix BV=2*max(g)-g_1 <=(2K-1)*q <=2K-1; no K*t<=1 is required.
    for K in range(1,20):
        for q in map(F,['1/10','1/3','3/4','99/100']):
            g={n:n*q**n for n in range(1,K+1)}
            bv=g[K]+sum((abs(g[n]-g[n+1]) for n in range(1,K)),F(0))
            ck(bv==2*max(g.values())-g[1],'global_exact_unimodal_BV_with_terminal')
            ck(bv<=(2*K-1)*q<=2*K-1<=2*K,'global_cutoff_and_half_unit_BV_bounds')
            mu,c2,c3,aa=F(2,7),F(3,2),F(4,3),F(-5,4)
            X={0:F(0)};Z={0:F(0)};raw=F(0)
            for n in range(1,K+1):
                X[n]=((-1)**n)*c2;Z[n]=F((n%3)-1)*c3
                b=mu+X[n]-X[n-1];c=Z[n]-Z[n-1]
                raw+=(n*b-aa*c/3)*q**n
            rawcap=mu*K*(K+1)/2+c2*(2*K-1)+abs(aa)*c3/3
            ck(abs(raw)<=rawcap,'global_cubic_envelope_for_original_bounded_prefix_source')
    K=2**488;T=(arb(-122990)/360).exp();s,w=arb(1)/90,arb(1)/360
    mu,c2,c3=map(F,[r['mu'],r['C2_K'],r['C3_K']]);aa=F(int(inp['a_num']),int(inp['a_den']))
    D=mu*K*(K+1)/4+c2*K+abs(aa)*c3/6;Dsharp=D-c2/2
    cubic=w*ab(D)*T**3/(3*s).expm1();sharp=w*ab(Dsharp)*T**3/(3*s).expm1()
    ck(str(D)==p['unused_finite_cutoff_candidate']['coefficient'],'unused_D_coefficient_matches')
    ck(cubic.overlaps(arb(p['unused_finite_cutoff_candidate']['complete_cubic_cap'])),'unused_complete_cubic_cap_matches')
    ck(p['unused_finite_cutoff_candidate']['used_in_physical_consumer'] is False,'unused_candidate_does_not_modify_main_physical_intervals')
    ck(0<sharp<cubic<arb(r['selected_complete_remainder']) and 0<K*T<1,'candidate_sharper_than_current_cap')
    projections=[]
    for row in r['anchor_rows']:
        v=row['v'];current=arb(row['uniform_left_upper']);cap=arb(r['selected_complete_remainder']);upper=current-cap+cubic
        projections.append({'v':v,'frozen_center_next_cubic_uniform_upper':st(upper),'used_in_current_physical_consumer':False})
        if v=='7/13':ck(upper<0,'next_cubic_projection_could_certify_seven_thirteenths')
        if v=='8/15':ck(upper>0,'next_cubic_projection_does_not_certify_eight_fifteenths')
    out={'scope':'comparison of sealed independent scalar full-K488 odd_left32 result and producer; unused global cubic next-supplier diagnostics','program_sha256':sha(Path(__file__)),'producer_source_sha256':sha(ROOT/'r738/signed_odd_left.py'),'producer_result_sha256':sha(ROOT/'r738/signed_odd_left.json'),'sealed_review_source_sha256':sealed_py,'sealed_review_result_sha256':sealed_json,'maximum_directed_node_discrepancy':st(maxdiff),'unused_global_cubic_coefficient':str(D),'unused_global_half_unit_coefficient':str(Dsharp),'unused_complete_cubic_cap':st(cubic),'unused_complete_half_unit_cubic_cap':st(sharp),'K_times_T':st(K*T),'next_supplier_projections':projections,'main_consumer_cubic_cap_used':False,'main_uniform_screen':'13/24','Lean_acceptance_claimed':False,'original_pair_excluded':False,'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['maximum_directed_node_discrepancy','unused_complete_cubic_cap','unused_complete_half_unit_cubic_cap','next_supplier_projections','total_checks']},indent=2))
if __name__=='__main__':main()
