"""Compare independently sealed nested execution with the producer's paired nodes."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
C=Counter()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((ROOT/p).read_text())
def ck(ok,label):
    assert ok,label
    C[label]+=1
def st(x):return x.str(180,more=True)
def main():
    ctx.prec=60000
    producer=ROOT/'r672/acquire_four_differences.py'
    independent=HERE/'independent_four_difference.py'
    a=read('r672/acquired_nodes.json');s=read('r672/refined_source.json')
    p=read('r672/fixed_parent_level.json');r=read('r672/review/independent_four_difference.json')
    old=read('r670/refined_source.json')
    ck(a['program_sha256']==s['program_sha256']==p['program_sha256']==sha(producer),'producer_source_binding')
    ck(r['program_sha256']==sha(independent)==
       '51053c32661ca45686cdfa1d1813cd10a854978284d2b977e816fb47630f8978','sealed_independent_source_binding')
    ck(not r['owner_r672_outputs_read'],'independent_result_sealed_before_producer_access')
    for k,v in p['dependency_sha256'].items():ck(sha(ROOT/k)==v,'producer_dependency_binding')
    for k,v in r['dependency_sha256'].items():ck(sha(ROOT/k)==v,'independent_dependency_binding')
    ck(s['acquisition_sha256']==sha(ROOT/'r672/acquired_nodes.json'),'source_acquisition_binding')
    ck(p['new_complete_source_sha256']==sha(ROOT/'r672/refined_source.json'),'parent_source_binding')
    ck([z['j'] for z in a['nodes']]==r['grid_js']==list(range(-27054,-27050)),'four_exact_grid_indices')
    for z,y in zip(a['nodes'],r['nodes']):
        ck(z['j']==y['j'] and z['coordinate']==y['coordinate'] and z['weight']==y['weight']=='1/360','each_exact_coordinate_and_weight')
        ck(arb(z['weighted_value']).overlaps(arb(y['weighted_value'])),'each_paired_nested_node_overlap')
        ck(arb(z['seven_jet_value']).overlaps(arb(y['weighted_value'])),'each_flattened_nested_node_overlap')
    ck(arb(a['weighted_value']).overlaps(arb(r['correction'])),'signed_four_node_sum_overlap')
    ck(a['C2']==r['C2'] and a['C3']==r['C3'] and a['complete_rational_mean']==r['rational_mean'],'exact_independent_prefix_budgets_and_mean')
    ck(arb(a['new_complete_tail']).overlaps(arb(r['new_tail'])),'complete_strict_remainder_overlap')
    ck(a['remaining_indices']==r['remaining_historical_indices']=='j>-27051','strict_endpoint_convention')
    for k,v in s['error_components'].items():
        ck(arb(v)>0,'positive_analytic_component')
        if k!='omitted_r605_cutoff_increment':ck(v==old['error_components'][k]==r['error_components'][k],'other_nineteen_strings_identical')
    ck(len(s['error_components'])==len(r['error_components'])==20,'all_twenty_components')
    for k in ('reconstructed_R630_parts','reconstruction_stages','reverse_conversion_explicit_radius',
        'full_infinite_source_tail_retained','literal_N_changed','fixed_T0_changed','old_coarse_complete_source_unioned_into_fine'):
        ck(s[k]==old[k],'inherited_source_leaves_unchanged')
    pf,rf=arb(s['finite_grid']),arb(r['finite_grid'])
    ps,rs=arb(s['complete_source']),arb(r['complete_source'])
    ck(pf.contains(rf),'producer_finite_ball_contains_independent')
    ck(ps.contains(rs),'producer_complete_source_contains_independent')
    finite_units=(pf.rad()-rf.rad())/(arb(2)**-1023)
    source_units=(ps.rad()-rs.rad())/(arb(2)**-1004)
    ck(finite_units.is_exact() and finite_units.unique_fmpz() is not None,'exact_finite_radial_unit_difference')
    ck(source_units.is_exact() and source_units.unique_fmpz() is not None,'exact_complete_radial_unit_difference')
    pl,pu=map(arb,p['parent_level_bounds']);rl,ru=map(arb,r['parent_level_bounds'])
    ck(pl<rl and ru<pu<0,'producer_parent_outward_contains_independent_and_negative')
    ck(p['parent_sign']==r['parent_sign']==-1 and p['parent_straddle_excluded'] and r['parent_straddle_excluded'],'same_signed_parent_straddle_verdict')
    ck(p['actual_same_root_side_of_parent']==r['same_original_side_of_parent']==-1,'same_original_pair_below_parent')
    lo,hi=map(arb,p['actual_shift47_return_band']);ilo,ihi=map(arb,r['same_original_v_band'])
    ck(0<lo<ilo<ihi<hi<1,'producer_same_pair_band_contains_independent')
    ck(p['necessary_gap_log_lower']==r['necessary_gap_log_lower'],'same_stronger_gap_barrier')
    ck(p['parent_native_w']==r['parent_native_w']=='27476983/133664320','same_native_parent')
    ck(p['parent_physical_denominator_digits']==r['physical_denominator_digits'] and
       p['parent_original_H_denominator_digits']==r['original_H_denominator_digits'],'full_physical_denominators')
    for d in (p,r):
        ck(not d['literal_N_changed'] and not d['fixed_T0_changed'] and not d['physical_realization_verified'] and
           not d['original_pair_excluded'] and not d['Lean_acceptance_claimed'],'honest_physical_and_Lean_boundary')
    nxtlo,nxthi=lo/(1-lo),hi/(1-hi)
    out={'scope':'sealed independent execution compared with actual producer; finite evidence only',
        'program_sha256':sha(Path(__file__)),'producer_program_sha256':sha(producer),
        'independent_program_sha256':sha(independent),'producer_assertions':p['total_assertions'],
        'independent_assertions':r['total_assertions'], 'producer_parent_bounds':p['parent_level_bounds'],
        'independent_parent_bounds':r['parent_level_bounds'],
        'producer_finite_radius_man_exp':list(map(int,pf.rad().man_exp())),
        'independent_finite_radius_man_exp':list(map(int,rf.rad().man_exp())),
        'producer_source_radius_man_exp':list(map(int,ps.rad().man_exp())),
        'independent_source_radius_man_exp':list(map(int,rs.rad().man_exp())),
        'finite_excess_units_2pow_minus1023':int(finite_units.unique_fmpz()),
        'source_excess_units_2pow_minus1004':int(source_units.unique_fmpz()),
        'full_shift48_band_from_producer':[st(nxtlo.lower()),st(nxthi.upper())],
        'same_family_independent_execution':True,'model_diverse_numerics_claimed':False,
        'physical_realization_verified':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False,
        'assertions':dict(C),'total_assertions':sum(C.values())}
    (HERE/'producer_comparison.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('finite_excess_units_2pow_minus1023','source_excess_units_2pow_minus1004',
        'full_shift48_band_from_producer','total_assertions')},indent=2))
if __name__=='__main__':main()
