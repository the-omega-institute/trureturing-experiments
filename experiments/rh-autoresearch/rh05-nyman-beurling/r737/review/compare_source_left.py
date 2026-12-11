"""Compare independently produced LEFT224 enclosures and finite source inputs.

Python >=3.12 and python-flint. Does not acquire further source samples.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys
from flint import arb,ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
C = Counter()
def ck(p,key):
    assert p,key
    C[key] += 1
def rd(p): return json.loads((ROOT/p).read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def st(v): return v.str(180,more=True)
def ab(v):
    v=Q(v)
    return arb(v.numerator)/v.denominator

def main():
    ctx.prec=60000
    producer,review = rd('r737/signed_composite_left.json'),rd('r737/review/source_left_review.json')
    ck(sha(HERE/'source_left_review.py')=='98d6242a67bc1bed46db1970632ba28f0b262ea7b8eac254505a013d450de496','sealed_independent_program')
    ck(sha(HERE/'source_left_review.json')=='6fa21d715190ea577723adae7e54e08580f56fa7fa34ec56a544efb97f840859','sealed_independent_result')
    for d,p in [(producer,ROOT/'r737/signed_composite_left.py'),(review,HERE/'source_left_review.py')]:
        ck(d['program_sha256']==sha(p),'actual_program_identity')
        for rel,digest in d['dependency_sha256'].items():
            ck(sha(ROOT/rel)==digest,'fixed_supplier_input')
    maximum=arb(0)
    for p,r in zip(producer['nodes'],review['nodes'],strict=True):
        ck(p['j']==r['j'] and p['coordinate']==r['coordinate'] and p['weight']==r['weight']=='1/360','same_literal_new_node')
        diff=abs(arb(p['value'])-arb(r['value']))
        ck(arb(p['value']).overlaps(arb(r['value'])) and diff<arb('1e-790'),'paired_jet_scalar_node_agreement')
        maximum=max(maximum,diff.upper())
    ck([p['j'] for p in producer['nodes']]==list(range(-123301,-123461,-1)),'all160_fresh_nodes_once')
    ck(producer['first_strict_remaining_j']==review['first_strict_remaining_j']==-123461,'whole_strict_infinite_remainder')
    for a,b in [('signed_head','signed_head'),('integral_remainder','integral_complete_remainder'),
                ('exact_grid_remainder','discrete_envelope_complete_remainder'),
                ('direct_integral_remainder','direct_interval_integral_complete_remainder'),
                ('direct_exact_remainder','direct_interval_discrete_complete_remainder'),
                ('selected_complete_remainder','selected_complete_remainder'),
                ('new_composite_radius','new_composite_radius'),('point_width_ratio','point_width_ratio')]:
        ck(abs(arb(producer[a])-arb(review[b]))<arb('1e-470') if a!='point_width_ratio' else
           abs(arb(producer[a])-arb(review[b]))<arb('1e-170'),'all_complete_numeric_enclosures_agree')
    for a,b in [('complete_left_tail_bounds','complete_LEFT_tail_bounds'),('complete_parent_level_bounds','complete_parent_level_bounds')]:
        for v,w in zip(producer[a],review[b],strict=True):
            ck(abs(arb(v)-arb(w))<arb('1e-470'),'complete_endpoint_agreement')
    for n,key in [(2,'C2'),(3,'C3')]:
        for N,label in [(2**488,'K'),(2**496,'L')]:
            ck(producer['prefix_budgets'][str(N)][key]==review[f'C{n}_{label}'],'independent_exact_budget_agreement')
    producer_rows={p['v']:p for p in producer['anchor_rows']}
    for r in review['anchor_rows']:
        p=producer_rows[r['v']]
        ck(p['v']==r['v'] and p['denominator_digits']==r['denominator_digits'],'same_full_chart_anchor')
        for k in ['level_lower','level_upper','uniform_left_upper']:
            ck(abs(arb(p[k])-arb(r[k]))<arb('1e-470'),'same_full_physical_anchor_endpoint')
        ck(abs(arb(p['physical_displacement'])-arb(r['displacement']))<arb('1e-3090'),'same_full_denominator_displacement')
    rows={p['v']:p for p in producer['anchor_rows']}
    ck(arb(rows['6/11']['uniform_left_upper'])<arb('-1.25564622455417e-298'),'chosen_complete_uniform_screen_negative')
    ck(arb(rows['13/24']['level_lower'])<0<arb(rows['13/24']['level_upper']),'thirteen_twentyfourths_still_unresolved')
    rho=arb(producer['selected_complete_remainder'])
    half_favorable=arb(rows['1/2']['level_upper'])-2*rho
    ck(half_favorable>arb('3.95233398020686e-296'),'LEFT_only_perfect_resolution_cannot_certify_half')
    prior=rd('r735/signed_composite_right.json')
    ck(producer['right96_head_retained']==prior['signed_head'] and producer['right96_remainder_retained']==prior['selected_complete_remainder'],'RIGHT96_retained_bytewise')
    ck(producer['all_twenty_original_components']==prior['all_twenty_original_components'] and
       producer['retained_twelve_signed_occurrences']==prior['retained_twelve_signed_occurrences'] and
       producer['seven_untouched_components']==prior['seven_untouched_components'],'entire_twenty_partition_retained_bytewise')
    for field in ['actual_roots_in_W_required','both_original_equations_retained']:
        ck(producer[field] and review[field],'physical_scope_premises_retained')
    for field in ['original_pair_excluded','Lean_acceptance_claimed','physical_source_realization_verified','shift61_used']:
        ck(not producer[field] and not review[field],'no_claim_beyond_evidence')
    ck(producer['literal_N']==review['literal_N']=='ceil(1/(2Delta))' and
       producer['retained_gap_barrier']==review['retained_gap_barrier'],'original_N_and_gap_barrier_retained')
    favorable=arb(rows['13/24']['level_upper'])-2*rho
    ck(favorable>arb('2.75745738692535e-298'),'LEFT_only_perfect_resolution_cannot_certify_thirteen_twentyfourths')
    previous=rd('r736/signed_composite_left.json')
    ck(producer['prior_LEFT64_head_retained']==previous['signed_head'] and
       producer['cumulative_head_terms']==224 and producer['head_terms']==160,'entire_prior_LEFT64_retained')
    ck(abs(arb(producer['fresh_signed_head'])-arb(review['fresh_signed_head']))<arb('1e-790'),
       'fresh160_signed_heads_agree')
    inp=rd('r519/input.json')
    a=Q(int(inp['a_num']),int(inp['a_den']))
    mu,c2K,c3K=ab(producer['mu']),ab(review['C2_K']),ab(review['C3_K'])
    w,step=arb(1)/360,arb(1)/90
    historical=rd('r658/refined_source.json')
    ck((historical['first_j'],historical['j_step'])==(-122862,4),'actual_first_odd_K488_acquired_endpoint')
    T0=(-arb(122862)/360).exp()
    oldodd=arb(producer['seven_untouched_components']['odd_left'])
    original_odd_cap=(mu*T0/2+c2K*T0*T0/(2*arb(1).exp())+abs(ab(a))*c3K*T0**3/18)/4
    ck(oldodd.contains(original_odd_cap),'current_odd_left_supplier_is_literal_old_endpoint')
    futureT=(-arb(122990)/360).exp()
    futureR=w*(mu*futureT/(2*step.expm1())+c2K*futureT**2/(arb(1).exp()*(2*step).expm1())+
                abs(ab(a))*c3K*futureT**3/(6*(3*step).expm1()))
    projection=arb(rows['13/24']['level_upper'])-oldodd.upper()+futureR+arb('1e-300')
    ck(futureR<oldodd and projection<0,'cap_only_odd32_projection_with_frozen_current_center')
    out={'scope':'agreement of independent LEFT224 source enclosures; finite support only',
         'program_sha256':sha(Path(__file__)),
         'producer_program_sha256':sha(ROOT/'r737/signed_composite_left.py'),
         'producer_result_sha256':sha(ROOT/'r737/signed_composite_left.json'),
         'independent_program_sha256':sha(HERE/'source_left_review.py'),
         'independent_result_sha256':sha(HERE/'source_left_review.json'),
         'maximum_node_difference_upper':st(maximum),'LEFT_only_favorable_half_lower':st(half_favorable.lower()),
         'LEFT_only_favorable_13_over_24_lower':st(favorable.lower()),
         'prospective_odd32_cap_only':{'actual_integrand_K_bits':488,'old_endpoint':-122862,
               'new_indices':[-122866,-122990],'index_step':4,'congruence':'2 mod4',
               'coordinate_spacing':'1/360','effective_log_step':'1/90','weight':'1/360',
               'first_strict_remainder_j':-122994,'cap':st(futureR),
               'frozen_center_projection_at_13_over_24':st(projection),
               'future_signed_head_evaluated':False,'actual_future_anchor_sign_certified':False},
         'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))

if __name__=='__main__': main()
