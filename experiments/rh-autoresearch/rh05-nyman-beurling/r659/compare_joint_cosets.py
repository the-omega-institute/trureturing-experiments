"""Compare sealed independent finite acquisitions and complete physical carriers."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent; C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def st(v): return v.str(180,more=True)
def main():
    ctx.prec=60000
    old,src,par,ind=map(read,('r658/refined_source.json','r659/refined_source.json',
                            'r659/fixed_parent_level.json','r659/review/independent_joint.json'))
    si,ci=ind['source'],ind['consumer']
    ck(not ind['owner_r659_outputs_read'],'independent_acquisition_sealed_without_owner_read')
    ck(src['previous_source_sha256']==si['previous_source_sha256']==sha(ROOT/'r658/refined_source.json'),
       'same_fixed_complete_predecessor')
    ck(src['input_sha256']==si['input_sha256']==old['input_sha256'],'same_literal_input')
    ck(src['new_signed_nodes']==ind['node_count']==576,'both_complete_576_banks')
    expected=[('second_odd_left',j) for j in range(-122985,-121836,2)]+[('odd_right',2354)]
    worst=arb(0)
    for a,b in zip(src['nodes'],ind['nodes'],strict=True):
        ck((a['bank'],a['j'])==(b['bank'],b['j']) and a['coordinate']==b['coordinate']
           and a['weight']==b['weight']=='1/360','same_actual_node_bank_coordinates_weights')
        av,bv=arb(a['weighted_value']),arb(b['weighted_value'])
        ck(av.overlaps(bv) and abs(av-bv)<arb('1e-650'),'independently_evaluated_signed_nodes_agree')
        worst=max(worst,abs(av-bv).upper())
    ck([(r['bank'],r['j']) for r in src['nodes']]==expected,'all_and_only_requested_banks')
    for k in ('signed_added_block','finite_grid','analytic_radius','complete_source'):
        a,b=arb(src[k]),arb(si[k] if k in si else ind[k])
        ck(a.overlaps(b) and abs(a.mid()-b.mid())<arb('1e-650'),'complete_sum_and_carriers_agree')
    for bank in ('second_odd_left','odd_right'):
        owner=arb(src['signed_added_blocks'][bank])
        independent=sum((arb(r['weighted_value']) for r in ind['nodes'] if r['bank']==bank),arb(0))
        ck(owner.overlaps(independent) and abs(owner-independent)<arb('1e-650'),'both_signed_subtotals_agree')
        ck(arb(src['complete_remaining_tails'][bank]).overlaps(arb(ind['new_complete_coset_tails'][bank])),
           'both_complete_remaining_tails_agree')
    for k,v in old['error_components'].items():
        if k not in ('second_odd_left','odd_right'):
            ck(v==src['error_components'][k]==si['error_components'][k],'eighteen_other_strings_byte_unchanged')
        else:
            ck(arb(src['error_components'][k]).overlaps(arb(si['error_components'][k])),'replacement_tail_agrees')
    for z in (src,si):
        ck(z['K_bits']==496 and z['B_bits']==512,'new_overall_source_cutoffs_retained')
        ck(z['reverse_conversion_explicit_radius']==old['reverse_conversion_explicit_radius'],
           'reverse_conversion_radius_byte_exact')
        ck(arb(z['finite_grid']).rad()>=arb(old['finite_grid']).rad(),'inherited_finite_radius_preserved')
        ck(arb(old['complete_source']).contains(arb(z['complete_source'])),'complete_same_original_source_nested')
    def effective(z):
        er=sum((arb(v).upper() for v in z['error_components'].values()),arb(0))
        return (arb(z['finite_grid'])+arb(0,er.upper())).union(arb(z['complete_source']))
    eo,ei=effective(src),effective(si)
    ck(abs(eo.mid()-ei.mid())<arb('1e-650') and abs(eo.rad()-ei.rad())<arb('1e-650'),
       'effective_physical_source_carriers_agree')
    ck(par['parent_level_bounds']==ci['parent_level_bounds'],'complete_physical_endpoints_identical')
    ck(par['parent_level_contains_zero']==ci['parent_contains_zero']==True and
       par['parent_sign']==ci['parent_sign']==0,'both_complete_parents_unresolved')
    ck(par['necessary_gap_log_lower']==ci['necessary_gap_log_lower']==
       read('r656/twenty_four_integral_return.json')['necessary_gap_log_lower'],'unchanged_necessary_gap_supplier')
    ck(par['parent_straddle_log_window_lower']==ci['parent_straddle_log_window_lower'],
       'same_complete_parent_straddle_window')
    lo,hi=map(arb,ci['actual_V12_band'])
    ck(lo<arb(4)/3<hi,'same_original_root_band_still_crosses_parent')
    theta=arb(par['single_radius_separation_threshold'])
    for v in src['error_components'].values():
        ck(arb(v)<theta,'each_analytic_debit_below_current_scalar_threshold')
    ck(arb(src['finite_grid']).rad()>theta,'whole_inherited_finite_radius_now_above_threshold')
    for z in (src,par,si,ci):
        ck(not z['original_pair_excluded'] and not z['physical_realization_verified']
           and not z['Lean_acceptance_claimed'],'no_original_pair_or_kernel_acceptance')
    paths=('r659/acquire_joint_cosets.py','r659/refined_source.json','r659/fixed_parent_level.json',
           'r659/review/independent_joint.py','r659/review/independent_joint.json')
    out={'scope':'agreement of finite directed evidence; infinite physical bridge unverified',
         'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in paths},
         'compared_nodes':576,'largest_node_absolute_disagreement':st(worst),
         'actual_V12_band':ci['actual_V12_band'],'parent_level_bounds':par['parent_level_bounds'],
         'parent_contains_zero':True,'effective_source_radius':st(eo.rad()),
         'single_radius_separation_threshold':st(theta),
         'parent_straddle_excluded':False,'original_pair_excluded':False,
         'physical_realization_verified':False,'Lean_acceptance_claimed':False,
         'assertions':dict(C),'total_assertions':sum(C.values())}
    (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('compared_nodes','largest_node_absolute_disagreement',
          'actual_V12_band','single_radius_separation_threshold','total_assertions')},indent=2))
if __name__=='__main__': main()
