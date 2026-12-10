"""Compare separately saved scalar and flattened source/physical enclosures.

Python >=3.12, python-flint 0.8.0. Finite agreement does not discharge the
conditional infinite source, convergence or physical realization suppliers.
"""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info>=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(v,k):assert v,k;COUNT[k]+=1
def ab(q):q=Q(q);return arb(q.numerator)/q.denominator
def st(v):return v.str(160,more=True)
def ob(v):return [st(v.lower()),st(v.upper())]
def ball(v):return arb(v[0]).union(arb(v[1]))

def main():
    ctx.prec=22000
    src=read(HERE/'refined_source.json');phy=read(HERE/'native_child.json')
    rev=read(HERE/'review/independent_source.json');rp=read(HERE/'review/independent_physical.json')
    producers={'refined_source.json':'refine_source.py','native_child.json':'native_child.py',
        'review/independent_source.json':'review/independent_acquisition.py',
        'review/independent_physical.json':'review/independent_acquisition.py'}
    for data,program in producers.items():ck(read(HERE/data)['program_sha256']==sha(HERE/program),'producer_identity')
    ck(phy['source_sha256']==sha(HERE/'refined_source.json') and
       rp['source_sha256']==sha(HERE/'review/independent_source.json'),'source_consumer_identity')
    ck(not rev['owner_r604_read'] and not rp['owner_r604_read'],'blind_outputs_saved_before_comparison')
    ck(src['input_sha256']==rev['input_sha256']==phy['input_sha256']==rp['input_sha256'],'same_original_input')
    stage={'repair_r573_new_left':'replacement_r573_new_left',
           'repair_r591_correction':'replacement_r591_correction',
           'new_left':'new_K440_left','recover_r602':'new_K432_K440_difference'}
    owner={(stage[v['stage']],v['j']):arb(v['value']) for v in src['selected_nodes']}
    other={(v['stage'],v['j']):arb(v['value']) for v in rev['rows']}
    ck(set(owner)==set(other) and len(owner)==2035,'identical_2035_node_partition')
    for key,value in owner.items():
        ck(value.overlaps(other[key]),'independent_node_overlap')
        ck(other[key].contains(value),'flattened_node_inside_scalar_ball')
    ck(src['node_counts']==dict(repair_r573_new_left=1796,repair_r591_correction=34,new_left=158,recover_r602=47),
       'exact_four_group_counts')
    for key,value in src['error_components'].items():
        ck(arb(value).overlaps(arb(rev['error_components'][key])),'independent_analytic_component')
    for o,r in [('repaired_r573_new_left','replacement_r573_new_left'),
                ('repaired_r591_correction','replacement_r591_correction'),
                ('reconstructed_old_finite_grid','repaired_r603_finite'),
                ('correction','correction'),('finite_grid','finite_grid'),('complete_source','complete_source')]:
        ck(arb(src[o]).overlaps(arb(rev[r])),'independent_source_component')
    adiff=arb(src['analytic_radius'])-arb(rev['analytic_radius'])
    ck(abs(adiff)<arb('1e-400'),'analytic_upper_rounding_difference')
    bs=[Q(*map(int,v)) for v in phy['original_root_band']]
    br=[Q(*map(int,v)) for v in rp['original_root_band']]
    ediff=max(abs(x-y) for x,y in zip(bs,br))
    ck(max(bs[0],br[0])<min(bs[1],br[1]),'independent_rational_bands_overlap')
    ck(ab(ediff)<ab(bs[1]-bs[0])/100000,'band_endpoint_difference_subordinate')
    ck(phy['new_common_cf_length']==rp['common_cf_length']==2811 and
       phy['new_common_digits_after_2810']==rp['new_common_digits_after2810']==[4] and
       phy['unresolved_next_digit_range']==rp['next_digit_range']==[12,40],'same_common_and_unresolved_digits')
    ck(phy['gap_barrier_full_denominator']==rp['gap_barrier_full_denominator'],'same_full_gap_denominator')
    for key in ('complete_source_gap_barrier','band_width','contraction'):
        ck(ball(phy[key]).overlaps(ball(rp[key])),'independent_physical_conclusion')
    for n,row in phy['stage2810_joint_branch']['samples'].items():
        rr=rp['stage2810_children'][n]
        ck(row['center']==rr['center'] and row['q']==rr['q'],'same_child_full_denominator')
        ck(row['sign']==rr['sign'] and ball(row['F']).overlaps(ball(rr['F'])),'independent_child_height')
    centers={c['stage']:c for c in rp['centers']}
    for c in phy['centers']:
        r=centers[c['stage']]
        ck(c['r']==r['r'] and c['q']==r['q'],'same_acquired_center')
        for key in ('F','D','p','u_root'):ck(ball(c[key]).overlaps(ball(r[key])),'independent_center_enclosure')
    c4=ball(phy['stage2810_joint_branch']['samples']['4']['F'])
    ck(c4>arb('6.6839e-264'),'strict_child4_positive_after_serialized_transport')
    ck(not phy['original_pair_exclusion_claimed'] and not rp['original_pair_exclusion_claimed'],'no_pair_exclusion_claim')
    mdiff=arb(src['finite_grid']).mid()-arb(rev['finite_grid']).mid()
    ck(abs(mdiff)<arb(src['finite_grid']).rad()/1000000,'finite_midpoint_difference_subordinate')
    out={'scope':'conditional independent finite comparison; not Lean',
        'program_sha256':sha(Path(__file__)),'inputs_sha256':{f:sha(HERE/f) for f in producers},
        'all_2035_node_balls_agree':True,'finite_midpoint_difference':st(mdiff),
        'analytic_upper_rounding_difference':st(adiff),'maximum_exact_root_endpoint_difference':st(ab(ediff)),
        'strict_child4_height':ob(c4),'new_common_digits':[4],'next_digit_range':[12,40],
        'both_fixed_T0_equations_literal_N_preserved':True,'root_existence_claimed':False,
        'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,'verified_metric_delta':0,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'comparison.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k!='inputs_sha256'},indent=2))

if __name__=='__main__':main()
