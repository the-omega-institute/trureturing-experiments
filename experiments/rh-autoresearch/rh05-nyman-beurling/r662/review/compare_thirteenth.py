"""Compare sealed independent and owner thirteen-return finite evidence."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent.parent;C=Counter()
def ck(x,k):
    assert x,k
    C[k]+=1
def read(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def st(v):return v.str(180,more=True)
def main():
    ctx.prec=4096
    owner=read('r662/twenty_six_integral_return.json')
    independent=read('r662/review/independent_thirteenth.json')
    src=read('r661/refined_source.json');old=read('r660/refined_source.json')
    ck(owner['program_sha256']==sha(ROOT/'r662/twenty_six_integral_return.py'),'current_owner_program')
    ck(independent['program_sha256']==sha(HERE/'independent_thirteenth.py'),'current_sealed_independent_program')
    ck(independent['owner_r662_artifacts_read'] is False,'independent_conclusion_sealed_before_owner_read')
    for result in (owner,independent):
        for p,h in result['dependency_sha256'].items():ck(sha(ROOT/p)==h,'exact_pinned_scientific_dependency')
    ck(owner['dependency_sha256']['r661/refined_source.json']==
       independent['dependency_sha256']['r661/refined_source.json']==sha(ROOT/'r661/refined_source.json'),'same_complete_R661_source')
    digest=hashlib.sha256(json.dumps(src['error_components'],sort_keys=True).encode()).hexdigest()
    ck(digest==owner['error_components_sha256']==independent['error_components_sha256'],'all_twenty_analytic_digest')
    for k,v in src['error_components'].items():
        ck(v==old['error_components'][k]==independent['error_components'][k] and arb(v)>0,'all_twenty_positive_strings_byte_exact')
    ck(independent['reverse_conversion_explicit_radius']==src['reverse_conversion_explicit_radius'],'reverse_conversion_radius_retained')
    for k in ('physical_realization_verified','original_pair_excluded','Lean_acceptance_claimed'):
        ck(owner[k] is False and independent[k] is False,'same_explicit_unproved_boundary')
    for k in ('integral_terms','raw_offsets','physical_orientation','K12_derivative_error_bound',
              'parent_modular_inverse','parent_physical_denominator_digits','parent_original_H_denominator_digits'):
        ck(owner[k]==independent[k],'same_complete_return_and_parent_metadata')
    ck(owner['complete_K12_derivative_debit']==independent['complete_derivative_error_debit']=='2576980387831/192','same_complete_actual_supplier_debit')
    ck(owner['next_parent_V13']==independent['parent_v']=='97/32' and
       owner['next_parent_native_w']==independent['parent_native_w']=='18371799/89371312','same_literal_original_parent')
    l,u=map(Q,owner['safe_V13_band']);L,U=map(Q,independent['safe_v_band'])
    ck(L<l<u<U,'owner_rectangle_strictly_inside_independent_rectangle')
    for a,b in zip(owner['actual_V13_band'],independent['actual_v_band']):
        ck(arb(a).overlaps(arb(b)) and abs(arb(a)-arb(b))<arb('1e-170'),'same_full_original_root_band')
    ck(arb(owner['sharp_joint_lambda_coefficient'])>arb(independent['sharp_joint_lambda_coefficient']),'narrower_rectangle_larger_sharp_coefficient')
    ck(arb(owner['finite_joint_debit'])<arb(independent['finite_joint_debit']),'narrower_rectangle_smaller_complete_debit')
    ck(arb(owner['necessary_gap_log_lower'])>arb(independent['necessary_gap_log_lower']),'narrower_rectangle_stronger_log_gap_barrier')
    ck(arb(owner['literal_N_tail_upper'])<arb(independent['literal_N_tail_upper']),'narrower_rectangle_smaller_literal_N_tail')
    for k in ('parent_level_bounds',):
        for a,b in zip(owner[k],independent[k]):
            ck(arb(a).overlaps(arb(b)) and abs(arb(a)-arb(b))<arb('1e-460'),'same_complete_physical_parent_bounds')
    for k in ('actual_finite_radius','complete_analytic_radius','single_radius_separation_threshold','parent_straddle_log_window_lower'):
        ck(arb(owner[k]).overlaps(arb(independent[k])),'same_physical_uncertainty_or_full_parent_window')
    ck(owner['parent_level_contains_zero'] and independent['parent_level_contains_zero'],'parent_still_unresolved')
    # Recheck the even-12 identity independently with exact rational errors.
    for shift in range(1,17):
        es=[Q(i*i+shift,19+i) for i in range(13)];cs=[Q(i+shift,23+i) for i in range(12)]
        prod=Q(1);total=Q(0)
        for i,c in enumerate(cs):total+=(-1)**i*prod*(es[i]+c*es[i+1]);prod*=c
        ck(total==es[0]-prod*es[12],'eleven_internal_errors_cancel_even_final_parity')
    out={'scope':'finite comparison, not universal infinite or Lean verification',
         'program_sha256':sha(Path(__file__)),
         'dependency_sha256':{p:sha(ROOT/p) for p in ('r662/twenty_six_integral_return.py','r662/twenty_six_integral_return.json','r662/review/independent_thirteenth.py','r662/review/independent_thirteenth.json','r661/refined_source.json')},
         'owner_rectangle_strictly_narrower':True,'same_original_parent_bounds':True,
         'owner_necessary_gap_log_lower':owner['necessary_gap_log_lower'],
         'independent_necessary_gap_log_lower':independent['necessary_gap_log_lower'],
         'all_twenty_analytic_strings_retained':True,'complete_even_twelve_transport_parity_verified':True,
         'owner_assertions':owner['total_assertions'],'independent_assertions':independent['total_assertions'],
         'assertions':dict(C),'total_comparison_assertions':sum(C.values()),
         'physical_realization_verified':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False}
    (HERE/'comparison_thirteenth.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('owner_rectangle_strictly_narrower','owner_assertions','independent_assertions','total_comparison_assertions')},indent=2))
if __name__=='__main__':main()
