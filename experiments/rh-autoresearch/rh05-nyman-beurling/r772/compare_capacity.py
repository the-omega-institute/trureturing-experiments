"""Compare sealed independent exact capacity-envelope results and native input.

This checks reproducibility and normalization; it is not a Lean proof or a
validation of the inherited universal prefix/physical/root premises.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
import hashlib,json,sys
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(200000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
ownerpath=HERE/'capacity_gain.json'; reviewpath=HERE/'review/capacity_review.json'
a=json.loads(ownerpath.read_text());b=json.loads(reviewpath.read_text())
ck(sha(HERE/'review/capacity_review.py')=='a35aed3c5103632f70d5e351beee62d55443ec42698c0d412bb3a0458b5b1c37','sealed_independent_program')
ck(sha(reviewpath)=='57dbefa6efd1bbc0fe152d246b601b7c69bc084cb3497519ac9ab78113726ea3','sealed_independent_result')
ck(sha(HERE/'capacity_gain.py')==a['source_sha256'],'producer_source_bound_to_result')
for rel,h in a['dependency_sha256'].items():ck(sha(ROOT/rel)==h,'producer_inputs_unchanged')
for rel,h in b['huge_original']['dependency_sha256'].items():ck(sha(ROOT/rel)==h,'independent_inputs_unchanged')
sp=spec_from_file_location('capacity_producer',HERE/'capacity_gain.py');mod=module_from_spec(sp);sp.loader.exec_module(mod)
K=2**496;s=K//2
for x,y in zip(a['rows'],b['huge_original']['rows']):
    ck((x['kind']=='maximum')==y['maximum'],'same_extremizer_min_or_complement')
    for key in ('j','k','s'):ck(x[key]==y[key],'same_exact_parent_and_cut_indices')
    for u,v in (('capacity_bound','capacity_bound_exact'),('secant_bound','secant_bound_exact'),
                ('actual_gain','actual_gain_exact'),('capacity_to_actual_ratio','capacity_to_actual_ratio_exact'),
                ('capacity_to_secant_ratio','capacity_to_secant_ratio_exact'),
                ('certified_additional_gain','additional_certified_gain_exact')):
        ck(Q(x[u])==Q(y[v]),'exact_original_bound_and_ratio_agreement')
    j,k=int(x['j']),int(x['k'])
    for side in ('left','right'):
        l,r=x[side],y[side]
        ck(l['pivot']==r['pivot'],'same_exact_fractional_pivot')
        ck(Q(l['pivot_fraction'])==Q(r['fraction']),'same_exact_pivot_fraction')
        ck(Q(l['prefix_resource'])==Q(r['used_capacity']),'same_exact_prefix_resource')
        ck(Q(x[side+'_envelope'])==Q(r['bound']),'same_exact_side_energy')
        ck(Q(l['target'])==Q(r['target']),'same_exact_original_resource')
        # Producer's raw count contains the zero-resource endpoint when passed;
        # independent count explicitly omits it. Bind the different conventions.
        p=int(l['pivot']);raw=int(l['filled_raw_count'])
        skipped=(j>p) if side=='left' else (k<p)
        ck(raw-int(skipped)==int(r['full_sites']),'raw_vs_eligible_site_count_convention')
    eq=y['joint_equality']
    ck(Q(x['forced_vj'])==Q(eq['v_j']) and Q(x['forced_vk'])==Q(eq['v_k']),
       'same_exact_forced_common_boundary_values')
    ck(not eq['feasible'] and not x['joint_box_fiber_attainable'], 'no_joint_attainability_claim')
    ml,pl=mod.greedy_signed_moments(x['left'],j,k,s,'left')
    mr,pr=mod.greedy_signed_moments(x['right'],j,k,s,'right')
    TL,TR=Q(x['left']['target']),Q(x['right']['target'])
    delta=(TR-TL)/(k-j)
    vj,vk=Q(x['forced_vj']),Q(x['forced_vk'])
    ck(pl==j*ml-TL and pr==k*mr+TR,'signed_nonboundary_first_moments')
    ck(vj==delta-ml and vk==-delta-mr,'side_mass_formula_uses_resource_difference')
    ck(ml+mr+vj+vk==pl+pr+j*vj+k*vk==0,'forced_profile_both_global_moments')
    ck(ml+vj==delta and pl+j*vj==j*delta-TL,'actual_left_child_mass_and_first_moment')
    ck(vj>1 and vk>1,'greedy_boundary_capacity_failure_independent_of_endpoint_values')
old=json.loads((ROOT/'r770/subdivide_7k2.json').read_text())
for key0,key1 in (('inherited_complete_32K_interval','intersection_bounds_exact'),
                  ('inherited_complete_32K_radius','intersection_radius_exact'),
                  ('inherited_conditional_band','conditional_target_band'),('inherited_literal_N','literal_N')):
    ck(a[key0]==old[key1],'complete_interval_band_and_literal_N_unchanged')
ck(len(old['cutoffs'])==18 and len(old['blocks'])==17 and len(old['all_twenty_original_components'])==20,
   'all_acquired_blocks_and_twenty_occurrences_preserved')
for key in ('requested_band_certified','both_original_equations_retained',
            'both_actual_roots_same_W_required','both_anchored_errors_retained','gap_barrier_retained'):
    ck(old[key],'inherited_native_obligations_remain_premises')
ck(not old['shift61_used'] and a['new_cutoffs']==a['new_log_grid_nodes']==0,'no_new_cutoff_grid_or_shift')
for key in ('complete_interval_improvement_claimed','universal_prefix_validity_verified',
            'physical_realization_verified','fresh_supplier_to_current_Lean_linkage_verified',
            'Lean_acceptance_claimed','original_pair_excluded','joint_relaxation_attainability_claimed'):
    ck(not a[key],'unverified_boundary_not_upgraded')
# Small exact strict example, evaluated from its definitions.
d=[mod.weight(0,i) for i in range(4)]
star=list(map(Q,[0,1,1,0])); child=[Q(1,2),Q(1,4),Q(1),Q(1,4)]
ck(sum(star)==sum(child) and sum(i*v for i,v in enumerate(star))==sum(i*v for i,v in enumerate(child)),
   'strict_example_common_moments')
ck(d[1]-2*d[2]+d[3]==Q(77,1200)>0,'strict_example_child_objective_slope')
gap=sum((d[i]*(child[i]-star[i]) for i in range(4)),Q(0))
bound=mod.envelope(0,4,0,2,1,'right',Q(1))[0]
ck(bound==Q(25,96) and gap==Q(1327,4800) and gap-bound==Q(77,4800),'strict_example_exact_gains')
# Counterexample to replacing TR-TL by TR+TL in shared-mass elimination.
# r=3,j=0,k=2,s=2, star=(1/2,1,1/2), y=(3/5,4/5,3/5).
v=[Q(1,10),-Q(1,5),Q(1,10)];TL=Q(1,5);TR=Q(0);ml=-Q(1,5);mr=Q(0)
ck(sum(v)==sum(i*v[i] for i in range(3))==0,'resource_sign_regression_common_moments')
ck((TR-TL)/2-ml==v[0] and -(TR-TL)/2-mr==v[2],'difference_sign_regression_correct_boundaries')
ck((TL+TR)/2-ml!=v[0] and -(TL+TR)/2-mr!=v[2],'sum_sign_variant_is_false')
result={'source_sha256':sha(Path(__file__)),'inputs':{str(p.relative_to(HERE)):sha(p) for p in
   (HERE/'capacity_gain.py',ownerpath,HERE/'review/capacity_review.py',reviewpath)},
   'checks':dict(C),'comparison_checks':sum(C.values()),'producer_checks':a['total_checks'],
   'independent_checks':b['total_checks'],'total_supporting_assertions':sum(C.values())+a['total_checks']+b['total_checks'],
   'exact_agreement':True,'complete_interval_changed':False,'Lean_acceptance_claimed':False,
   'strict_example':{'side_bound':'25/96','child_gain':'1327/4800','strict_slack':'77/4800'},
   'correct_mass_coupling':'delta=(TR-TL)/(k-j); v_j=delta-M_L; v_k=-delta-M_R',
   'sign_counterexample':{'r':3,'j':0,'k':2,'s':2,'v':['1/10','-1/5','1/10'],'TL':'1/5','TR':'0'}}
dest=HERE/'comparison.json';dest.write_text(json.dumps(result,indent=2)+'\n')
print('CHECKS',sum(C.values()),'TOTAL_SUPPORTING_ASSERTIONS',result['total_supporting_assertions'],
      'SOURCE_SHA256',sha(Path(__file__)),'RESULT_SHA256',sha(dest),flush=True)
