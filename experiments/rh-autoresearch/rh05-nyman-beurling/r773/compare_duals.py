"""Compare independently sealed residual-dual certificates and native inputs."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(200000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
CHECKS=Counter()

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(ok,label):
    assert ok,label
    CHECKS[label]+=1

def main():
    producer=json.loads((HERE/'mass_band_dual.json').read_text())
    review=json.loads((HERE/'review/dual_review.json').read_text())
    ck(sha(HERE/'mass_band_dual.py')==producer['source_sha256'],'producer_source_bound')
    ck(sha(HERE/'review/dual_review.py')==review['program_sha256'],'review_source_bound')
    ck(review['independent_result_sealed'] and review['no_current_producer_source_or_result_read'],
       'independent_producer_exclusion_disclosed')
    for d in (producer,review):
        for p,h in d['dependency_sha256'].items():
            ck(sha(ROOT/p)==h,'all_exact_source_inputs_unchanged')
    huge=review['huge_original']
    ck(Q(huge['C'])==Q(producer['rows'][0]['C']),'same_original_capacity')
    for pr,rr in zip(producer['rows'],huge['rows'],strict=True):
        ck((pr['kind']=='maximum')==rr['maximum'],'same_original_extremum_or_complement')
        for k in ('j','k','alpha','beta','delta'):
            ck(Q(pr[k])==Q(rr[k]),'same_original_parent_and_correct_resource_difference')
        for pk,rk in (('dual_gain','original_dual_exact'),('actual_gain','original_gain_exact'),
                      ('old_capacity_bound','prior_capacity_bound_exact'),('additional_certificate','increment_over_prior_capacity_exact'),
                      ('dual_to_actual_ratio','coverage_of_existing_acquired_gain_exact')):
            ck(Q(pr[pk])==Q(rr[rk]),'both_exact_original_gain_values_and_coverage_agree')
        for side in ('left','right'):
            p,r=pr[side],rr[side]
            for pk,rk in (('lambda','lambda'),('nu','eta'),('T','target'),('mass_lower','l'),
                          ('mass_upper','u'),('signed_mass','M'),('support','mass_endpoint_term'),
                          ('negative_sum','negative_part_sum'),('dual','dual'),('primal_energy','primal'),
                          ('boundary_change','restored_boundary_change')):
                ck(Q(p[pk])==Q(r[rk]),'all_side_dual_and_primal_coordinates_agree')
            for pk in ('slope','intercept'):
                ck(Q(p['child'][pk])==Q(r['support'][pk]),'child_affine_supports_agree')
            ck((int(p['child']['p']),int(p['child']['q']))==(int(r['support']['J']),int(r['support']['K'])),
               'child_chord_endpoint_integers_agree')
            ppieces=sorted((int(v['lo']),int(v['hi']),v['sign'],Q(v['sum'])) for v in p['negative_pieces'])
            rpieces=sorted((int(v['l']),int(v['u']),v['eps'],Q(v['sum'])) for v in r['negative_intervals'])
            ck(ppieces==rpieces and len(ppieces)==2,'exact_negative_contiguous_pieces_agree')
            ck(Q(p['nu'])>0 and Q(p['signed_mass'])==Q(p['mass_lower']) and Q(r['boundary_child_value'])==1,
               'all_original_positive_nu_select_lower_mass_and_unit_child_boundary')
    pref=producer['retained_native_input'];rref=huge['retained_source']
    psource=json.loads((ROOT/'r770/subdivide_7k2.json').read_text())
    rsource=json.loads((ROOT/'r770/review/subdivision_review.json').read_text())
    ck(pref['source_ref']=='r770/subdivide_7k2.json' and pref['source_sha256']==sha(ROOT/pref['source_ref']),
       'native_producer_data_retained_by_exact_reference')
    native=psource
    # Read inherited scientific data from its already hash-bound owner, rather
    # than keeping another copy of observations, blocks and full native values.
    other={'cutoffs':rsource['cutoffs'],'blocks':rsource['blocks'],
       'complete_interval':rsource['intersection'],'center_exact':rsource['center_exact'],
       'radius_exact':rsource['radius_exact'],'target_band':rsource['target_band'],
       **{k:rsource['physical_consumer'][k] for k in ('all_twenty_original_components','full_original_chart',
          'literal_N','gap_barrier_retained')}}
    ck(rref['cutoffs']==other['cutoffs'] and rref['all_twenty_original_components']==other['all_twenty_original_components'],
       'independent_retained_reference_identifies_same_original_inputs')
    ck(rref['source_reference']['path']=='r770/review/subdivision_review.json' and
       rref['source_reference']['sha256']==sha(ROOT/rref['source_reference']['path']),
       'native_independent_data_retained_by_exact_reference')
    ck(native['cutoffs']==other['cutoffs']==psource['cutoffs'],'all_eighteen_original_cutoffs_literal')
    for label,cut in zip(psource['labels'],psource['cutoffs'],strict=True):
        for kind in ('X','Z','V','W'):
            ck(Q(native['moments_exact'][kind+'_'+label])==Q(rsource['original_moments'][cut][kind]),
               'all_seventytwo_original_moments_agree')
    for p,r in zip(psource['blocks'],other['blocks'],strict=True):
        for pk,rk in (('a','a'),('b','b'),('sum_exact','S'),('first_moment_exact','T'),
                      ('t','t'),('z','z'),('lower','lo'),('upper','hi')):
            ck(Q(p[pk])==Q(r[rk]),'all_seventeen_original_blocks_and_both_moments_agree')
    for pk,rk in (('intersection_center_exact','center_exact'),('intersection_radius_exact','radius_exact')):
        ck(Q(native[pk])==Q(other[rk]),'complete_32K_interval_center_and_radius_agree')
    ck(list(map(Q,native['intersection_bounds_exact']))==list(map(Q,other['complete_interval'])),
       'complete_32K_interval_endpoints_agree')
    ck(native['all_twenty_original_components']==other['all_twenty_original_components'],
       'all_twenty_original_occurrences_and_multiplicities_agree')
    for k in ('cutoffs','all_twenty_original_components','conditional_target_band','literal_N','gap_barrier_retained'):
        ck(pref[k]==psource[k],'producer_native_consumer_retained_literal')
    ck(native['conditional_target_band']==other['target_band']==['509461/1000000','509695/1000000'],
       'same_conditional_band_no_new_root_claim')
    ck(native['literal_N']==other['literal_N'] and native['gap_barrier_retained']==other['gap_barrier_retained'],
       'literal_N_and_original_gap_barrier_agree')
    ck(all(native[k] for k in ('both_original_equations_retained','both_actual_roots_same_W_required','both_anchored_errors_retained')),
       'all_original_root_window_and_anchored_error_premises_retained')
    ck(not any(native[k] for k in ('universal_prefix_validity_verified','physical_realization_verified',
          'fresh_supplier_to_current_Lean_linkage_verified','Lean_acceptance_claimed','original_pair_excluded','shift61_used')),
       'unverified_analytic_and_physical_boundaries_preserved')
    ck(not producer['complete_interval_improvement_claimed'] and not producer['arithmetic_orbit_attainability_claimed']
       and huge['complete_interval_improvement_this_round']==0,'box_certificate_not_new_interval_or_orbit_claim')
    # Reconstruct the full producer chart and compare the independent retained chart.
    cc=json.loads((ROOT/'r611/native_child.json').read_text())['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev']);u0=Q(*map(int,cc['r']))*q
    ck(u0.denominator==1,'native_chart_numerator_integral')
    U0=int(u0);U1,remainder=divmod(U0*q0+1,q)
    D,E=166884076*q+34305871*q0,2768313*q+569074*q0
    P,R0=166884076*U0+34305871*U1,2768313*U0+569074*U1
    chart=other['full_original_chart']
    ck((D,E,P,R0)==tuple(int(chart[k]) for k in ('D60','E','P','R0')) and remainder==0 and P*E-R0*D==-1,
       'full_original_chart_denominators_and_determinant_agree')
    paths=['mass_band_dual.py','mass_band_dual.json','review/dual_review.py','review/dual_review.json']
    result={'scope':__doc__,'source_sha256':sha(Path(__file__)),
      'bound_result_sha256':{p:sha(HERE/p) for p in paths},'checks':dict(CHECKS),'total_checks':sum(CHECKS.values()),
      'exact_gain_coverage_both_endpoints':'1','Lean_acceptance_claimed':False,'verified_milestone_delta':0}
    dest=HERE/'comparison.json';dest.write_text(json.dumps(result,indent=2)+'\n')
    print('COMPARISON_CHECKS',result['total_checks'],'SOURCE_SHA256',sha(Path(__file__)),'RESULT_SHA256',sha(dest))

if __name__=='__main__':main()
