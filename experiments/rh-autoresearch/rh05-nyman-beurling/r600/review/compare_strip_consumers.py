"""Compare the saved blind consumer with owner output, and audit constants."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
COUNT=Counter()
def ck(ok,key):
    assert ok,key
    COUNT[key]+=1
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def iv(v):return arb(v[0]).union(arb(v[1]))
def ob(v):return [v.lower().str(110,more=True),v.upper().str(110,more=True)]
def b(q):return arb(q.numerator)/q.denominator

def main():
    ctx.prec=2048
    own=read(HERE/'physical_strip_audit.json')
    owner=read(HERE.parent/'native_child.json')
    src=read(HERE.parent/'refined_source.json')
    old=read(ROOT/'r597/refined_source.json')
    ck(own['program_sha256']==sha(HERE/'physical_strip_audit.py'),'saved_blind_physical_producer_identity')
    ck(own['owner_r600_result_read'] is False,'saved_blind_consumer_precedes_owner_read')
    ck(src['program_sha256']==owner['program_sha256']==sha(HERE.parent/'strip_refinement.py'),'current_owner_source_and_physical_producer_identity')
    ck(owner['source_sha256']==sha(HERE.parent/'refined_source.json'),'owner_physical_binds_current_source')
    ck(src['old_source_sha256']==own['r597_source_sha256']==sha(ROOT/'r597/refined_source.json'),'all_use_same_r597_finite_source')
    ck(src['finite_grid']==own['unchanged_finite_grid']==old['finite_grid'],'identical_complete_serialized_finite_grid')
    ck(src['new_grid_nodes']==own['new_grid_node_count']==0,'zero_new_grid_nodes_both_consumers')
    d=3*arb.pi()/8;h=arb(1)/90
    # The owner's deliberately weaker A<=5/12 is independently valid:
    # zeta2,zeta3<=2 and |B2|<=1/6,|B3|<=1/8.
    boundary=(arb(5)/6)/d.cos()**3
    ck(0<d<arb.pi()/2 and d.cos()>arb(1)/3,'owner_strip_domain_and_cosine_lower_bound')
    ck(boundary<24,'owner_24_constant_dominates_both_boundary_integrals')
    disc=24/((2*arb.pi()*d/h).exp()-1)
    ck(arb(src['discretization_bound']).contains(disc),'owner_serialized_strip_debit_contains_recomputation')
    ck(disc<arb('2e-287'),'owner_discretization_threshold')
    olddisc=5/((2*arb.pi()**2/(3*h)).exp()-1)
    ck(arb(old['error_components']['discretization']).contains(olddisc),'old_discretization_formula_containment')
    for k,v in old['error_components'].items():
        if k!='discretization':
            ck(src['error_components'][k]==v==own['all_nontarget_debit_strings'][k],'all_eight_nontarget_debits_identical')
    ck(src['reverse_conversion_debit_already_in_baseline']==old['reverse_conversion_debit_already_in_baseline']==own['reverse_conversion_debit_already_in_baseline'],'complete_reverse_conversion_debit_preserved')
    ck(iv(own['discretization'])<disc,'independent_strip_bound_strictly_smaller')
    ck(arb(src['complete_source']).overlaps(arb(own['complete_source'])),'same_source_complete_balls_overlap')
    ck(iv(owner['complete_source_radius']).overlaps(iv(own['source_radius'])),'rounded_physical_source_radii_agree')
    ck(iv(owner['F_third_child']).overlaps(iv(own['third_child']['F'])),'physical_third_child_height_enclosures_overlap')
    ck(iv(owner['F_third_child'])<0 and own['third_child']['sign']==-1,'both_certify_strict_negative_height')
    ck(owner['third_child']==own['third_child']['center'],'same_exact_physical_third_child')
    ck((owner['full_parent_denominator_bits'],owner['full_child_denominator_bits'])==(own['parent_q_bits'],own['child_q_bits'])==(4793,4795),'same_full_parent_and_child_denominator_bits')
    ck(owner['new_common_cf_length']==own['common_cf_length']==2804,'same_new_common_cf_length')
    ck(owner['new_common_digits_after_2803']==own['new_digits_after2803']==[3],'same_acquired_digit_three')
    ck(owner['unresolved_next_digit_range']==own['next_digit_range']==[12,215],'same_remaining_next_digit_range')
    ck(iv(owner['parent_reciprocal_root_phase']).overlaps(iv(own['third_child']['reciprocal_phase'])),'same_reciprocal_phase_tube')
    ck(owner['fixed_child_actual_crossing_and_both_ties_excluded'] and own['third_child']['strict_crossing_excluded_by_containing_tube'] and own['third_child']['both_ties_excluded_by_containing_tube'],'same_strict_crossing_and_both_tie_exclusion')
    olo,ohi=(Q(int(x[0]),int(x[1])) for x in owner['original_root_band'])
    ilo,ihi=(Q(int(x[0]),int(x[1])) for x in own['physical']['root_band'])
    ck(max(olo,ilo)<min(ohi,ihi),'exact_root_bands_overlap')
    ratio=b((ohi-olo)/(ihi-ilo))
    ck(abs(ratio-1)<arb('1e-100'),'exact_root_band_width_agreement_100_digits')
    ck(iv(owner['contraction']).overlaps(iv(own['contraction_from_r597'])),'contraction_factors_agree')
    ck(owner['gap_barrier_full_denominator']==own['physical']['complete_source_gap_consumer']['q_latest'],'identical_full_latest_gap_denominator')
    ck(iv(owner['complete_source_gap_barrier']).overlaps(iv(own['physical']['complete_source_gap_consumer']['new_gap'])),'same_complete_original_pair_gap_barrier')
    ck(owner['original_pair_exclusion_claimed'] is False and own['original_pair_exclusion_claimed'] is False,'neither_claims_original_pair_exclusion')
    out={'scope':'post-blind comparison and owner-strip audit; finite supporting checks, no Lean',
         'program_sha256':sha(Path(__file__)),'blind_result_sha256':sha(HERE/'physical_strip_audit.json'),
         'owner_source_result_sha256':sha(HERE.parent/'refined_source.json'),
         'owner_physical_result_sha256':sha(HERE.parent/'native_child.json'),
         'owner_strip_program_sha256':sha(HERE.parent/'strip_refinement.py'),
         'old_strip_formula_containment':True,'owner_boundary_constant':ob(boundary),
         'exact_band_width_ratio':ob(ratio),'both_same_mathematical_verdicts':True,
         'counts':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'compare_strip_consumers.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'total_assertions':out['total_assertions'],'old_strip_formula_containment':True,
                      'owner_boundary_constant':out['owner_boundary_constant'],
                      'both_same_mathematical_verdicts':True},indent=2))

if __name__=='__main__':main()
