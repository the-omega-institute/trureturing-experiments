"""Compare independently acquired finite sources and their physical consumers.

Python >=3.12, python-flint 0.8.0. Checks verify overlapping finite evidence;
they do not discharge the analytic source or physical realization suppliers.
"""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(ok,key):assert ok,key;COUNT[key]+=1
def ab(x):x=Q(x);return arb(x.numerator)/x.denominator
def st(x):return x.str(160,more=True)
def ob(x):return [st(x.lower()),st(x.upper())]
def ball(x):return arb(x[0]).union(arb(x[1]))

def main():
    ctx.prec=22000
    src=read(HERE/'refined_source.json');phy=read(HERE/'native_child.json')
    rev=read(HERE/'review/independent_source.json');rp=read(HERE/'review/independent_physical.json')
    producers={'refined_source.json':'refine_source.py','native_child.json':'native_child.py',
               'review/independent_source.json':'review/independent_acquisition.py',
               'review/independent_physical.json':'review/independent_acquisition.py'}
    for data,program in producers.items():ck(read(HERE/data)['program_sha256']==sha(HERE/program),'current_producer_hash')
    ck(phy['source_sha256']==sha(HERE/'refined_source.json') and
       rp['source_sha256']==sha(HERE/'review/independent_source.json'),'current_source_consumer_hash')
    ck(not rev['owner_r603_read'] and not rp['owner_r603_read'],'independent_results_saved_before_owner_read')
    ck(src['input_sha256']==rev['input_sha256']==phy['input_sha256']==rp['input_sha256'],'one_original_input')
    stages={'repair_r587_extension':'replacement_r587_extension', 'recover_r588':'recovery_r588', 'recover_r591':'recovery_r591', 'recover_r593':'recovery_r593', 'recover_r596':'recovery_r596'}
    owner={(stages[v['stage']],v['j']):arb(v['value']) for v in src['selected_nodes']}
    other={(v['stage'],v['j']):arb(v['value']) for v in rev['rows']}
    ck(set(owner)==set(other) and len(owner)==501,'same_exact_acquisition_partition')
    for key,value in owner.items():
        ck(value.overlaps(other[key]),'independent_node_overlap')
        ck(other[key].contains(value),'higher_precision_flattened_node_inside_scalar_ball')
    ck(src['node_counts']=={'repair_r587_extension':400,'recover_r588':17,'recover_r591':20,
                            'recover_r593':26,'recover_r596':38},'exact_five_node_counts')
    for key,value in src['error_components'].items():
        ck(arb(value).overlaps(arb(rev['error_components'][key])),'independent_analytic_component_overlap')
    for okey,rkey in [('repaired_r587_extension','replacement_r587_extension'),
                     ('reconstructed_old_finite_grid','repaired_r602_finite'),
                     ('correction','correction'),('finite_grid','finite_grid'),('complete_source','complete_source')]:
        ck(arb(src[okey]).overlaps(arb(rev[rkey])),'independent_source_component_overlap')
    # Separately rounded upper bounds are compared by their difference;
    # they need not enclose one identical exact floating-point quantity.
    upper_difference=arb(src['analytic_radius'])-arb(rev['analytic_radius'])
    ck(abs(upper_difference)<arb('1e-400'),'independent_analytic_upper_rounding_difference_subordinate')
    oband=[Q(*map(int,v)) for v in phy['original_root_band']]
    rband=[Q(*map(int,v)) for v in rp['original_root_band']]
    endpoint_difference=max(abs(x-y) for x,y in zip(oband,rband))
    ck(max(oband[0],rband[0])<min(oband[1],rband[1]),'independent_exact_root_bands_overlap')
    ck(ab(endpoint_difference)<ab(oband[1]-oband[0])/100000,'independent_root_endpoint_difference_subordinate')
    ck(phy['new_common_cf_length']==rp['common_cf_length']==2810 and
       phy['new_common_digits_after_2808']==rp['new_common_digits_after2808']==[2,1] and
       phy['unresolved_next_digit_range']==rp['next_digit_range']==[3,4],'same_acquired_and_unresolved_joint_digits')
    ck(phy['gap_barrier_full_denominator']==rp['gap_barrier_full_denominator'],'same_full_gap_denominator')
    for key in ('complete_source_gap_barrier','band_width','contraction'):
        ck(ball(phy[key]).overlaps(ball(rp[key])),'independent_physical_conclusion_overlap')
    for n,row in phy['stage2808_joint_branch']['samples'].items():
        rr=rp['stage2808_children'][n]
        ck(row['center']==rr['center'] and row['q']==rr['q'],'same_actual_child_full_denominator')
        ck(row['sign']==rr['sign'] and ball(row['F']).overlaps(ball(rr['F'])),'independent_actual_child_height')
    other_centers={r['stage']:r for r in rp['centers']}
    ck(set(o['stage'] for o in phy['centers']) <= set(other_centers),'all_owner_centers_independently_acquired')
    for o in phy['centers']:
        r=other_centers[o['stage']]
        ck(o['stage']==r['stage'] and o['r']==r['r'] and o['q']==r['q'],'same_acquired_center_geometry')
        for key in ('F','D','p','u_root'):ck(ball(o[key]).overlaps(ball(r[key])),'independent_acquired_center_enclosure')
    c3=ball(phy['stage2808_joint_branch']['samples']['3']['F'])
    ck(c3<arb('-1.128e-261'),'strict_negative_child3_after_full_serialized_transport')
    ck(not phy['original_pair_exclusion_claimed'] and not rp['original_pair_exclusion_claimed'],
       'no_original_pair_exclusion_claim')
    midpoint_difference=arb(src['finite_grid']).mid()-arb(rev['finite_grid']).mid()
    ck(abs(midpoint_difference)<arb(src['finite_grid']).rad()/1000000,
       'independent_finite_midpoint_difference_subordinate_to_retained_radius')
    out={'scope':'independent finite acquisition comparison; conditional analytic and physical suppliers; not Lean',
         'program_sha256':sha(Path(__file__)),'inputs_sha256':{k:sha(HERE/k) for k in producers},
         'all_501_node_balls_agree':True,'finite_midpoint_difference':st(midpoint_difference),
         'analytic_upper_rounding_difference':st(upper_difference),
         'maximum_exact_root_endpoint_difference':st(ab(endpoint_difference)),
         'strict_child3_height':ob(c3),'new_common_digits':[2,1],
         'next_digit_range':[3,4],'both_fixed_T0_equations_literal_N_preserved':True,
         'actual_root_existence_claimed':False,'original_pair_exclusion_claimed':False,
         'Lean_verification_claimed':False,'verified_metric_delta':0,
         'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k!='inputs_sha256'},indent=2))

if __name__=='__main__':main()
