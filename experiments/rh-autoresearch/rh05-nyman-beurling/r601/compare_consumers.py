"""Compare independent evaluators and locate the retained certification floor.

Python >=3.12, python-flint 0.8.0. This is directed finite evidence,
not an assertion of realizable error endpoints or a Lean proof.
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
def from_outer(x):return arb(x[0]).union(arb(x[1]))

def main():
    ctx.prec=22000
    src=read(HERE/'refined_source.json');phy=read(HERE/'native_child.json')
    rev=read(HERE/'review/independent_source.json');rp=read(HERE/'review/independent_physical.json')
    rf=read(HERE/'review/source_floor_audit.json')
    producers={'refined_source.json':'refine_source.py','native_child.json':'native_child.py',
               'review/independent_source.json':'review/independent_acquisition.py',
               'review/independent_physical.json':'review/independent_acquisition.py',
               'review/source_floor_audit.json':'review/source_floor_audit.py'}
    for data,program in producers.items():ck(read(HERE/data)['program_sha256']==sha(HERE/program),'current_producer_hash')
    ck(phy['source_sha256']==sha(HERE/'refined_source.json') and
       rp['source_sha256']==rf['source_sha256']==sha(HERE/'review/independent_source.json'),'current_source_consumer_hash')
    ck(not rev['owner_r601_read'] and not rp['owner_r601_read'],'blind_independent_outputs')
    ck(src['input_sha256']==rev['input_sha256']==phy['input_sha256']==rp['input_sha256'],'same_original_input')
    owner={(v['stage'],v['j']):arb(v['value']) for v in src['selected_nodes']}
    other={(v['stage'],v['j']):arb(v['value']) for v in rev['rows']}
    ck(set(owner)==set(other) and len(owner)==201,'same_exact_node_partition')
    for k,v in owner.items():
        ck(v.overlaps(other[k]),'independent_node_overlap')
        ck(other[k].contains(v),'higher_precision_node_inside_independent_scalar_ball')
    for k,v in src['error_components'].items():ck(arb(v).overlaps(arb(rev['error_components'][k])),'independent_analytic_debit_overlap')
    for key in ('correction','finite_grid','complete_source'):
        ck(arb(src[key]).overlaps(arb(rev[key])),'independent_complete_source_overlap')
    # These are independently rounded upper bounds, not two enclosures
    # of one exact value. Their serialization widths need not overlap.
    ck(abs(arb(src['analytic_radius'])-arb(rev['analytic_radius']))<arb('1e-398'),
       'independent_analytic_upper_rounding_difference_subordinate')
    oband=[Q(*map(int,v)) for v in phy['original_root_band']]
    rband=[Q(*map(int,v)) for v in rp['original_root_band']]
    endpoint_difference=max(abs(x-y) for x,y in zip(oband,rband))
    ck(max(oband[0],rband[0])<min(oband[1],rband[1]) and
       ab(endpoint_difference)<arb('1e-3002'),'overlapping_independent_exact_root_bands')
    ck(phy['new_common_cf_length']==rp['common_cf_length']==2804 and
       phy['unresolved_next_digit_range']==rp['next_digit_range']==[23,24],'same_unresolved_next_joint_branch')
    ck(phy['gap_barrier_full_denominator']==rp['gap_barrier_full_denominator'],'same_full_gap_denominator')
    for key in ('complete_source_gap_barrier','band_width','contraction'):
        ck(from_outer(phy[key]).overlaps(from_outer(rp[key])),'independent_physical_conclusion_overlap')
    for n,row in phy['stage2804_joint_branch']['samples'].items():
        rr=rp['stage2804_children'][n]
        ck(row['center']==rr['center'] and row['q']==rr['q'],'same_actual_child_and_full_denominator')
        ck(row['sign']==rr['sign'] and from_outer(row['F']).overlaps(from_outer(rr['F'])),'independent_physical_child_sign')
    inp=read(ROOT/'r519/input.json');sm=read(ROOT/'r519/smooth.json')
    phys=read(ROOT/'r558/joint_supplier.json')['physical']
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    c24=Q(*map(int,phy['stage2804_joint_branch']['samples']['24']['center']))
    scale=arb(10)**sm['smooth_floor_places'];smoothmid=arb(2*int(sm['smooth_floor'])+1)/(2*scale)
    Y=arb(phys['fresh_Y_ball_absolute_precision_retained']);finite=arb(src['finite_grid'])
    nominal=smoothmid-finite.mid()+Y*ab(c24-yc)
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    hh=ab(abs(c24-yc));physical=1/(2*scale)+green+hh*(14-hh.log()+arb(3)/2)
    removable=sum((arb(v).upper() for k,v in src['error_components'].items() if k!='source'),arb(0))+physical.upper()
    retained=finite.rad()+arb(src['error_components']['source']).lower()
    reachable=abs(nominal).upper()+removable.upper();margin=retained.lower()-reachable.upper()
    ck(nominal<0 and margin>arb('1.748e-259'),'owner_strict_retained_bound_obstruction')
    midpoint_difference=finite.mid()-arb(rev['finite_grid']).mid()
    ck((nominal+midpoint_difference).overlaps(from_outer(rf['nominal_child24_height'])),
       'independent_nominal_height_matches_after_explicit_midpoint_translation')
    ck(abs(midpoint_difference)<arb('1e-365'),'independent_midpoint_translation_subordinate')
    base=read(ROOT/'r587/extended_source.json');old588=read(ROOT/'r588/refined_source.json')
    ck(arb(old588['correction']).rad()>arb('3.33e-259') and
       arb(base['finite_grid']).rad()<arb('3.161e-261'),'dominant_retained_arithmetic_origin_measured')
    # Only prospective: replace the old R588 correction from a fresh exact
    # evaluator with radius <=1e-300, then assemble the finite components.
    retained_other=arb(base['finite_grid'])
    for n in (591,593,594,595,596):retained_other+=arb(read(ROOT/f'r{n}/refined_source.json')['correction'])
    repair597=read(ROOT/'r597/refined_source.json')
    for value in repair597['replacement_corrections'].values():retained_other+=arb(value)
    retained_other+=arb(src['correction'])
    repaired_radius=retained_other.rad()+arb('1e-300')
    prospective_analytic=from_outer(rf['prospective']['prospective_analytic_radius'])
    prospective_repaired=repaired_radius+prospective_analytic
    ck(repaired_radius<arb('3.195e-261'),'prospective_R588_repair_radius_before_serialization')
    ck(prospective_repaired<arb('6.658e-261'),'prospective_combined_radius_before_new_arithmetic')
    out={'scope':'independent finite comparison and retained-bound obstruction; not physical counterexample or Lean',
         'program_sha256':sha(Path(__file__)),'inputs_sha256':{k:sha(HERE/k) for k in producers},
         'independent_exact_root_bands_overlap':True,
         'maximum_root_band_endpoint_difference':st(ab(endpoint_difference)),
         'all_201_independent_nodes_agree':True,
         'finite_serialization_midpoint_difference':st(midpoint_difference),
         'nominal_child24_height':ob(nominal),'maximum_removable_shift':ob(removable),
         'owner_retained_radius_lower_bound':ob(retained),'maximum_reachable_magnitude':ob(reachable),
         'owner_strict_obstruction_margin':ob(margin),'old_R588_correction_radius':st(arb(old588['correction']).rad()),
         'retained_R587_finite_radius':st(arb(base['finite_grid']).rad()),
         'prospective_R588_repair_finite_radius':st(repaired_radius),
         'prospective_K440_B456_combined_repaired_radius':st(prospective_repaired),
         'prospective_new_arithmetic_and_serialization_not_charged':True,
         'future_child24_sign_claimed':False,'physical_error_endpoint_realizability_claimed':False,
         'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,
         'counts':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k not in ('inputs_sha256',)},indent=2))

if __name__=='__main__':main()
