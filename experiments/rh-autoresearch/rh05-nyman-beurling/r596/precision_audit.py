"""Arithmetic provenance and an unacquired same-source precision repair.

Requires Python >=3.12 and python-flint. No replacement nodes, future signs,
original-root exclusion or Lean acceptance are acquired by this forecast.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
COUNTS=Counter()
def read(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(v,n): assert v,n; COUNTS[n]+=1
def ab(q): q=Q(q); return arb(q.numerator)/q.denominator
def st(v): return v.str(140,more=True)
def ob(v): return [st(v.lower()),st(v.upper())]
def rational(v): return Q(int(v[0]),int(v[1]))

def main():
    ctx.prec=1536
    rounds=(588,590,591,592,593,594,595,596)
    data={n:read(ROOT/f'r{n}/refined_source.json') for n in rounds}
    inp=read(ROOT/'r519/input.json')
    for n,d in data.items():
        ck(d['input_sha256']==sha(ROOT/'r519/input.json'),'unchanged_original_input')
        ck(d['program_sha256']==sha(ROOT/f'r{n}/refine_source.py'),'producer_identity')
    for before,after in zip(rounds,rounds[1:]):
        ck(data[after]['old_source_sha256']==sha(ROOT/f'r{before}/refined_source.json'),
           'exact_finite_baseline_chain')
    rebuilt=arb(data[588]['finite_grid'])
    for n in rounds[1:]: rebuilt+=arb(data[n]['correction'])
    ck(arb(data[596]['finite_grid']).contains(rebuilt),
       'retained_corrections_reconstruct_inside_current_finite_ball')
    correction_radii={str(n):arb(data[n]['correction']).rad() for n in rounds[1:]}
    dominant=correction_radii['590']+correction_radii['592']
    ck(dominant>arb('8.63e-257'),'two_old_corrections_dominate_arithmetic')
    # Retain complete error balls for every other finite correction.
    retained=arb(data[588]['finite_grid'])
    for n in (591,593,594,595,596): retained+=arb(data[n]['correction'])
    replacement_target=arb('1e-280')
    forecast_finite_radius=retained.rad()+2*replacement_target
    analytic=sum((arb(v).upper() for v in data[596]['error_components'].values()),arb(0))
    forecast_total=forecast_finite_radius+analytic
    ck(retained.rad()<arb('3.371e-259'),'retained_finite_radius_without_two_corrections')
    ck(forecast_total<arb('6.261e-257'),'conditional_raw_radius_repair_target')
    left=set(range(-25900,-25400))
    old_left=set(range(-25800,-25400))|set(range(-25900,-25800))
    difference=set(range(-25400,-25159))
    ck(left==old_left and len(left)==500 and len(difference)==241,
       'exact_741_node_replacement_partition')
    ck(data[590]['node_counts']=={'new_left':400,'signed_cutoff_difference':241}
       and data[592]['node_counts']=={'new_left':100},'recorded_partition_matches_replacement')
    # The actual present unresolved third child remains a full physical point.
    ctx.prec=22000
    native=read(HERE/'native_child.json')
    row=next(v for v in native['centers'] if v['stage']==2803)
    r=rational(row['r']);q=int(row['q']);qp=int(row['qprev'])
    child=r-Q(1,q*(3*q+qp));qc=3*q+qp
    ck(row['epsilon']==-1 and child.denominator==qc,'next_child_full_denominator')
    sm=read(ROOT/'r519/smooth.json')
    phys=read(ROOT/'r558/joint_supplier.json')['physical']
    scale=arb(10)**sm['smooth_floor_places']
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    source=(arb(data[596]['finite_grid'])+arb(0,analytic.upper())).union(arb(data[596]['complete_source']))
    green=max(arb(sm['complete_Green_error']).upper(),
              sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    Y=arb(phys['fresh_Y_ball_absolute_precision_retained'])
    yc=Q(int(inp['y_num']),int(inp['y_den']));h=ab(abs(child-yc))
    ck(abs(arb(sm['original_window_coordinate'])+Y*ab(child-yc))<1,
       'next_child_original_physical_domain')
    affine=smooth-source+Y*ab(child-yc)
    value=affine+arb(0,(green+h*(14-h.log()+arb(3)/2)).upper())
    ck(value.contains(0),'next_child_sign_unresolved_with_present_full_source')
    a=Q(int(inp['a_num']),int(inp['a_den']))
    ck(a==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),
       'literal_source_coefficient_uses_2001')
    out={
        'scope':'finite arithmetic provenance and conditional forecast; no replacement acquisition or Lean',
        'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
        'source_sha256':sha(HERE/'refined_source.json'),
        'finite_chain_rounds':list(rounds),
        'correction_radii':{k:st(v) for k,v in correction_radii.items()},
        'sum_two_old_correction_radii':st(dominant),
        'current_serialized_finite_radius':st(arb(data[596]['finite_grid']).rad()),
        'finite_radius_after_reassociating_retained_corrections':st(rebuilt.rad()),
        'retained_finite_radius_excluding_r590_r592':st(retained.rad()),
        'replacement_nodes':{
            'new_left_K_bits':416,'left_first':-25900,'left_last':-25401,'left_count':500,
            'difference_old_K_bits':408,'difference_new_K_bits':416,
            'difference_first':-25400,'difference_last':-25160,'difference_count':241,
            'total':741,'h':'1/90','suggested_bits':1536},
        'conditional_replacement_correction_radius_target_each':st(replacement_target),
        'forecast_finite_radius':st(forecast_finite_radius),
        'unchanged_complete_analytic_radius':st(analytic),
        'forecast_raw_complete_radius_before_serialization':st(forecast_total),
        'new_source_parameters_unchanged':{
            k:data[596][k] for k in ('K_bits','B_bits','left','right','h')},
        'next_fixed_odd_stage':2803,'third_child_F':ob(value),
        'third_child_full_q_bits':qc.bit_length(),
        'replacement_correction_acquired':False,'future_sign_claimed':False,
        'all_analytic_debits_retained':True,'original_pair_exclusion_claimed':False,
        'Lean_verification_claimed':False,'counts':dict(COUNTS),'total_assertions':sum(COUNTS.values())}
    (HERE/'precision_audit.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))

if __name__=='__main__': main()
