"""Complete scalar enclosure floor and next two-coset acquisition geometry.

The next signed bank is not executed. These interval-model deductions do not
establish the infinite physical reconstruction or original-pair exclusion.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
COUNT=Counter()


def ck(v,label):
    assert v,label
    COUNT[label]+=1


def read(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def st(x):return x.str(180,more=True)
def ab(q):
    q=Q(q)
    return arb(q.numerator)/q.denominator


def main():
    ctx.prec=60000
    src,band=read('r647/refined_source.json'),read('r647/fixed_parent_level.json')
    inp,sm,phy,native=[read(p) for p in ('r519/input.json','r519/smooth.json',
                                      'r558/joint_supplier.json','r611/native_child.json')]
    ck(src['program_sha256']==band['program_sha256']==sha(HERE/'odd_left_extension.py'),
       'executed_owner_program_hash')
    ck(band['source_sha256']==sha(HERE/'refined_source.json'),'actual_complete_source_hash')
    b=native['centers'][-1]
    q,q0=int(b['q']),int(b['qprev'])
    U0=int(Q(*map(int,b['r']))*q);U1=(U0*q0+1)//q
    D=412425*q+84781*q0;p=412425*U0+84781*U1
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),
              sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    dx=ab(Q(p,D)-yc)
    transport=abs(dx)*(arb(31)/2-abs(dx).log())
    finite=arb(src['finite_grid'])
    analytic=sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
    raw=smooth-finite-arb(0,analytic.upper())+Y*dx+arb(0,green)+arb(0,transport.upper())
    complete_source=(finite+arb(0,analytic.upper())).union(arb(src['complete_source']))
    complete=smooth-complete_source+Y*dx+arb(0,green)+arb(0,transport.upper())
    for a,b in zip((complete.lower(),complete.upper()),band['same_T0_parent_level_bounds']):
        ck(a.overlaps(arb(b)),'actual_complete_parent_endpoints')
    ck(complete.contains(raw),'complete_union_contains_unserialized_carrier')
    E=arb(src['error_components']['second_odd_left']).upper()
    floor=min(-complete.lower(),complete.upper())-2*E
    rawfloor=min(-raw.lower(),raw.upper())-2*E
    ck(floor>arb('3.12e-291'),'fixed_serialized_model_second_odd_only_floor')
    ck(rawfloor>arb('3e-291'),'second_odd_only_floor_survives_removing_complete_serialization_slack')
    # Abstract exact interval countermodel: c+[-R,R], unknown signed bank |s|<=E.
    # Removing this entire radius can raise the lower endpoint by at most2E.
    # If both endpoint distances exceed2E, zero remains in every such enclosure.
    examples=0
    for c in range(-12,13):
        for R in range(abs(c)+1,16):
            for e in range(1,5):
                if 2*e < R-abs(c):
                    for signed in (-e,0,e):
                        ck(c-signed-(R-e)<0<c-signed+(R-e),
                           'exact_independent_radius_no_single_tail_separation')
                        examples+=1
    threshold=(complete.rad()-abs(complete.mid()))/2
    possible=[]
    for name,value in src['error_components'].items():
        ck(arb(value)>0,'all_twenty_positive_obligations')
        if arb(value).upper()>threshold:possible.append(name)
    ck('second_odd_left' not in possible,'new_second_odd_tail_below_single_component_threshold')
    # At current grid spacing: base nodes are0mod4, first odd nodes2mod4.
    base=list(range(-121344,-120627,4))
    odd=list(range(-121342,-120625,4))
    bank=sorted(base+odd)
    ck(len(base)==len(odd)==180 and len(bank)==360,'next_two_cosets_have360_nodes')
    ck(bank==list(range(-121344,-120625,2)),'next_bank_is_exactly360_omitted_even_nodes')
    ck(all(j%4==0 and j<-120624 for j in base),'original_even_coset_precedes_retained_bank')
    ck(all(j%4==2 and j<-120622 for j in odd),'first_odd_coset_precedes_retained_bank')
    ck(not set(bank)&{node['j'] for node in src['added_nodes']},'next_bank_disjoint_from_all360_current_nodes')
    spec=spec_from_file_location('disc_r647_obstruction',ROOT/'r563/denominator_discrepancy.py')
    mod=module_from_spec(spec);spec.loader.exec_module(mod)
    A,S=int(inp['A']),int(inp['S']);budget=mod.budget(Q(A,S),2**488)
    C2,C3=ab(budget['C2']),ab(budget['C3'])
    mu=arb(1)/(6*arb(S)**2);aa=ab(Q(int(inp['a_num']),int(inp['a_den'])))
    L=lambda t:mu*t/2+C2*t*t/(2*arb(1).exp())+abs(aa)*C3*t**3/18
    for name,index in (('left',-120624),('odd_left',-120622)):
        ck(arb(src['error_components'][name]).contains(L((arb(index)/360).exp())/4),
           'actual_quarter_weight_old_left_coset_tail_recomputed')
    newbase=L((arb(base[0])/360).exp())/4
    newodd=L((arb(odd[0])/360).exp())/4
    oldsum=arb(src['error_components']['left'])+arb(src['error_components']['odd_left'])
    newsum=newbase+newodd
    ck(newsum<(-arb(2)).exp()*oldsum,'next_complete_two_coset_tail_two_log_unit_bound')
    ck(oldsum-newsum>-complete.lower(),'next_zero_signed_block_would_clear_lower_endpoint_before_rounding')
    for j in bank:
        ck(0<2**488*(arb(j)/360).exp()<1024,'every_next_node_requires_literal_full_K')
    out={'scope':'finite interval-model obstruction; next signed bank not acquired',
         'program_sha256':sha(Path(__file__)),
         'source_sha256':sha(HERE/'refined_source.json'),
         'parent_result_sha256':sha(HERE/'fixed_parent_level.json'),
         'dependency_sha256':{'r563/denominator_discrepancy.py':sha(ROOT/'r563/denominator_discrepancy.py')},
         'complete_parent_endpoints':[st(complete.lower()),st(complete.upper())],
         'unserialized_carrier_parent_endpoints':[st(raw.lower()),st(raw.upper())],
         'remaining_second_odd_left':st(E),
         'single_component_threshold':st(threshold),
         'second_odd_only_serialized_model_floor':st(floor),
         'second_odd_only_unserialized_carrier_floor':st(rawfloor),
         'single_components_above_threshold':possible,
         'exact_interval_countermodels_checked':examples,
         'next_added_bank':[-121344,-120626,2,360],
         'next_base_coset':[-121344,-120628,4,180],
         'next_first_odd_coset':[-121342,-120626,4,180],
         'next_base_complete_tail':st(newbase),'next_first_odd_complete_tail':st(newodd),
         'next_two_component_old_radius':st(oldsum),'next_two_component_new_radius':st(newsum),
         'next_zero_signed_block_lower_endpoint_margin':st(complete.lower()+oldsum-newsum),
         'next_signed_bank_acquired':False,'same_original_T0_preserved':True,'literal_N_changed':False,
         'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,
         'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'enclosure_obstruction.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('second_odd_only_serialized_model_floor',
        'second_odd_only_unserialized_carrier_floor','single_components_above_threshold',
        'next_two_component_new_radius','next_zero_signed_block_lower_endpoint_margin','total_assertions')},indent=2))


if __name__=='__main__':main()
