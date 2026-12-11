"""Independent full-bank sample audit and same-physical-parent consumption.

The independently executed second_grid_independent derivation predates access
to owner r645 artifacts. All analytic physical claims remain conditional on
the inherited reconstruction; finite directed evidence is not Lean acceptance.
Python >=3.12 and python-flint are required.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib
import json
import sys
import time
from flint import arb, ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
COUNTS=Counter()
FIXED='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'


def ck(value,label):
    assert value,label
    COUNTS[label]+=1


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((ROOT/p).read_text())
def ab(q):
    q=Q(q)
    return arb(q.numerator)/q.denominator
def st(x,n=650):return x.str(n,more=True)
def module(name,path):
    spec=spec_from_file_location(name,ROOT/path)
    mod=module_from_spec(spec);spec.loader.exec_module(mod)
    return mod


def bank(src):
    ctx.prec=3072
    old=read('r643/refined_source.json')
    ref=read('r645/review/second_grid_independent.json')
    inp=read('r519/input.json')
    ck(ref['program_sha256']==sha(HERE/'second_grid_independent.py'),
       'successful_pre_owner_independent_program_bound')
    ck(ref['owner_r645_artifacts_read'] is False,'independent_first_result_did_not_read_owner')
    ck(src['program_sha256']==sha(ROOT/'r645/second_interlaced_source.py'),
       'actual_owner_program_bound')
    ck(src['previous_source_sha256']==ref['old_source_sha256']==sha(ROOT/'r643/refined_source.json'),
       'exact_same_inherited_source')
    ck(src['input_sha256']==sha(ROOT/'r519/input.json')==FIXED,'literal_original_input')
    ck((src['K_bits'],src['B_bits'],src['h'],src['left'],src['right'])==
       (488,504,'1/360',120624,2352),'literal_second_interlace_bank')
    ck(src['old_coarse_complete_source_unioned_into_fine'] is False,
       'obsolete_coarse_source_not_reintroduced')
    ck(src['fixed_T0_changed'] is False and src['literal_N_changed'] is False,
       'original_level_and_cutoff_unchanged')
    ck(set(src['error_components'])==set(ref['error_components']) and len(src['error_components'])==20,
       'complete_twenty_component_error_set')
    for name,want in ref['error_components'].items():
        got=arb(src['error_components'][name])
        ck(got>0 and got.overlaps(arb(want)),'every_independent_analytic_component_agrees')
    ck(src['error_components']['source']==old['error_components']['source'],
       'full_infinite_source_tail_byte_exact')
    for key in ('odd_left','odd_right'):
        ck(arb(src['error_components'][key]).contains(arb(old['error_components'][key])/2),
           'first_interlace_odd_omission_retained_at_half_weight')
    analytic=sum((arb(z).upper() for z in src['error_components'].values()),arb(0))
    ck(arb(src['analytic_radius']).contains(analytic),'complete_serialized_analytic_radius')
    A,S=int(inp['A']),int(inp['S']);aa=ab(Q(int(inp['a_num']),int(inp['a_den'])))
    ck(abs(aa)<=1,'actual_moving_coefficient_obeys_complete_strip_and_right_majorant_domain')
    jet=module('ind645_every_full_K_sample','r501/flattened_laplace.py')
    full=jet.Evaluator(2**488+1,A,S)
    blocks=[];sums=[];sample_records=[]
    for rel,digest in sorted(src['block_sha256'].items()):
        path=ROOT/'r645'/rel;data=json.loads(path.read_text())
        ck(sha(path)==digest,'every_finite_block_hash')
        ck(data['program_sha256']==src['program_sha256'] and data['input_sha256']==FIXED,
           'every_block_original_producer_and_input')
        ck(data['nodes']==(data['last_j']-data['first_j'])//2+1,
           'every_block_literal_odd_node_count')
        ck(sum(data['cutoff_histogram'].values())==data['nodes'] and
           all(int(bits) in range(0,489,8) for bits in data['cutoff_histogram']),
           'every_block_complete_adaptive_cutoff_partition')
        ck(arb(data['sum']).rad()>=arb(data['raw_finite_radius']),
           'every_block_serialization_keeps_finite_arithmetic_radius')
        blocks.append((data['first_j'],data['last_j'],data['nodes']))
        sums.append(arb(data['sum']))
        for sample in data['samples']:
            j,bits=sample['j'],sample['cutoff_bits'];t=(arb(j)/360).exp()
            literal=jet.extract(full.flattened(t),aa)*t**3/720
            got=arb(sample['full_K_weighted_value'])
            ck(j%2==1 and data['first_j']<=j<=data['last_j'],
               'every_sample_is_actual_second_odd_bank_member')
            ck(got.contains(literal),'every_saved_sample_contains_independent_literal_full_K_jet')
            k=2**bits
            if k<2**488:
                q,d=(-t).exp(),-(-t).expm1()
                tail=t**3/720*(-(k+1)*t).exp()*((k+1)/(6*d)+q/(6*d*d)+abs(aa)/(24*d))
                ck(k*t>=1024 and arb(sample['absolute_finite_n_tail_radius']).contains(tail),
                   'every_sample_complete_literal_finite_n_tail')
            else:
                ck(arb(sample['absolute_finite_n_tail_radius'])==0,
                   'literal_full_K_sample_has_zero_adaptive_omission')
            sample_records.append({'j':j,'independent_literal_full_K_weighted_value':st(literal)})
    blocks.sort()
    ck(len(blocks)==121 and blocks[0][0]==-120623 and blocks[-1][1]==2351,
       'all_second_odd_block_endpoints')
    ck(all(x[1]+2==y[0] for x,y in zip(blocks,blocks[1:])) and sum(x[2] for x in blocks)==61488,
       'complete_61488_node_bank_without_gap_or_repetition')
    ck(len(sample_records)==3*len(blocks)==363,'all_saved_samples_examined')
    odd=sum(sums,arb(0))
    ck(arb(src['odd_grid']).contains(odd),'complete_odd_carrier_sum')
    finite=arb(old['finite_grid'])/2+odd
    ck(arb(src['finite_grid']).contains(finite),'half_original_even_carrier_plus_all_new_odd_blocks')
    ck(arb(src['finite_grid']).rad()>=arb(old['raw_finite_radius'])/2,
       'half_original_finite_interval_radius_retained')
    raw,assembled=read('r586/precise_grid.json'),read('r630/refined_source.json')
    reverse=raw['omitted_grid_difference_radius']
    embedded=arb(assembled['reconstructed_parts']['baseline_reverse_conversion_allowance'])
    ck(src['reverse_conversion_explicit_radius']==old['reverse_conversion_explicit_radius']==reverse,
       'original_reverse_conversion_metadata_byte_exact')
    ck(embedded.contains(arb(0,arb(reverse).upper())),'original_reverse_conversion_embedded_in_carrier')
    ck(arb(src['finite_grid']).rad()>=(embedded/4).rad(),
       'second_interlace_quarter_baseline_reverse_radius_retained')
    source=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    ck(arb(old['complete_source']).contains(source),'complete_new_source_nested_in_old')
    return source,sample_records,{'raw_original_radius':reverse,
        'original_embedded_allowance':st(embedded),'second_even_embedded_allowance':st(embedded/4),
        'already_in_finite_carrier':True,'separate_extra_physical_debit_required':False}


def physical(src):
    ctx.prec=60000
    paths=('r519/input.json','r519/smooth.json','r558/joint_supplier.json',
           'r611/native_child.json','r644/sixteen_integral_return.json')
    inp,sm,sup,native,prior=map(read,paths)
    for path,digest in prior['supplier_sha256'].items():
        ck(sha(ROOT/path)==digest,'every_original_complete_return_supplier_retained')
    center=native['centers'][-1]
    q,q0=int(center['q']),int(center['qprev'])
    p0=int(Q(*map(int,center['r']))*q);p1=(p0*q0+1)//q
    B=5*q+q0;H=Q(34*q+7*q0,B)
    d6,p6=5317*q+1093*q0,5317*p0+1093*p1
    d7,p7=5784*q+1189*q0,5784*p0+1189*p1
    phys=lambda T:Q(p7*T+p6,d7*T+d6)
    tt=lambda T:Q(161*T+148,(62+161*H)*T+57+148*H)
    D,p,inv=47*d7+19*d6,47*p7+19*p6,42*d7+17*d6
    parent=Q(p,D)
    ck(p1*q-p0*q0==1 and p7*d6-p6*d7==1,'same_original_positive_unimodular_chart')
    ck(parent==phys(Q(47,19)) and p*inv%D==1,'same_original_parent_and_inverse')
    ck(parent==Q(372871*p0+76650*p1,372871*q+76650*q0),'same_parent_native_chart')
    digits=len(str(D)),len(str(((1000*parent+1)/(2001*parent+2)).denominator))
    ck(digits==(1461,4096),'both_full_physical_denominators')
    for eps in (Q(-3,10000),Q(-1,10000),Q(1,10000),Q(3,10000)):
        ss=D*D*(phys(Q(47,19)+eps)-parent)
        ck(ss==361*eps/(1+Q(19*d7,D)*eps),'complete_parent_displacement_both_sides')
        ck(Q(inv,D)+1/ss==Q(17,19)+1/(361*eps),'complete_parent_reciprocal_phase_both_sides')
    for lo,hi in ((Q(2473,1000),Q(2474,1000)),(Q(2474,1000),Q(2475,1000)),
                  (Q(2475,1000),Q(2476,1000))):
        gap=phys(hi)-phys(lo)
        N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
        ck(gap>0 and hi-lo==gap*(d7*lo+d6)*(d7*hi+d6),'same_original_gap_and_both_denominators')
        ck(tt(hi)-tt(lo)==B*B*gap,'same_original_t_gap')
        ck(Q(1,2)<=N*gap<1,'literal_original_N')
    Y=arb(sup['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(Y>4 and 2/Y<ab(Q(1,2)),'original_two_root_window_implies_Delta_below_one_half')
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    ck(sm['smooth_floor_places']==4037,'same_complete_original_smooth_floor')
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),
        sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    analytic=sum((arb(z).upper() for z in src['error_components'].values()),arb(0))
    source=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    def level(x):
        dx=ab(x-yc);transport=abs(dx)*(arb(31)/2-abs(dx).log())
        ck(-1<arb(sm['original_window_coordinate'])+Y*dx<1,'same_original_fixed_T0_physical_window')
        return smooth-source+Y*dx+arb(0,green)+arb(0,transport.upper())
    value,alpha_level=level(parent),level(Q(5*p0+p1,B))
    qprime=4*q+q0
    E2=2*(2+arb(qprime).log()+5/Y)/arb(qprime)**2+8/arb(qprime)**3+2/arb(qprime)**4
    tlo=(-alpha_level.upper()-2*E2)*arb(B)**2/Y
    thi=(-alpha_level.lower()+2*E2)*arb(B)**2/Y
    # Invert the exact t chart, independent of successive reciprocal returns.
    inverse=lambda t:(148-ab(57+148*H)*t)/(ab(62+161*H)*t-161)
    Tlo,Thi=inverse(tlo),inverse(thi)
    oldlo,oldhi=map(arb,prior['actual_T_band'])
    ck(oldlo<Tlo<Thi<oldhi,'both_original_roots_remain_inside_old_actual_T_band')
    c=1-(2*arb.pi()).log()+arb.const_euler();delta=5*arb(D)/Y
    Up=arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-c-1
    Kp=-2*arb(D).log()+c+arb(2).log()+delta+1
    window=Up+(2*arb(D)).log()-(Up+Kp).log()
    ck(delta<arb(1)/4 and Up+Kp>1,'complete_original_parent_straddle_domain')
    sign=1 if value>0 else -1 if value<0 else 0
    if sign>0:ck(Thi<ab(Q(47,19)),'positive_parent_keeps_lower_T_same_side')
    if sign<0:ck(Tlo>ab(Q(47,19)),'negative_parent_keeps_upper_T_same_side')
    negative_log=-(-value).log() if sign<0 else None
    return {'supplier_sha256':{p:sha(ROOT/p) for p in paths},
        'same_T0_parent_level_bounds':[st(value.lower(),160),st(value.upper(),160)],
        'actual_T_band':[st(Tlo.lower(),160),st(Thi.upper(),160)],
        'parent_T':'47/19','parent_native_w':'76650/372871',
        'parent_physical_denominator_digits':digits[0],'parent_H_denominator_digits':digits[1],
        'parent_sign':sign,'parent_level_contains_zero':value.contains(0),
        'parent_negative_log_inverse':st(negative_log,160) if negative_log is not None else None,
        'parent_straddle_log_window_lower':st(window.lower(),160),
        'parent_endpoint_excluded':sign!=0,
        'parent_straddle_excluded':sign>0 or bool(negative_log is not None and negative_log<window),
        'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False}


def compare_owner(out):
    owner=read('r645/fixed_parent_level.json')
    ck(owner['source_sha256']==sha(ROOT/'r645/refined_source.json'),'same_completed_source_consumer')
    ck(owner['program_sha256']==sha(ROOT/'r645/second_interlaced_source.py'),'completed_owner_consumer_program')
    for field in ('same_T0_parent_level_bounds','actual_T_band'):
        for x,y in zip(out[field],owner[field]):
            ck(arb(x).overlaps(arb(y)),'independent_original_physical_numerics_agree')
    ck(arb(out['parent_straddle_log_window_lower']).overlaps(arb(owner['parent_straddle_log_window_lower'])),
       'independent_complete_parent_straddle_window_agrees')
    ck(out['parent_endpoint_excluded']==owner['parent_endpoint_root_excluded'] and
       out['parent_straddle_excluded']==owner['parent_straddle_excluded'],
       'independent_endpoint_and_straddle_decisions_agree')
    ck(owner['original_pair_excluded'] is False and owner['physical_realization_verified'] is False and
       owner['Lean_acceptance_claimed'] is False,'no_false_original_pair_or_kernel_claim')
    return sha(ROOT/'r645/fixed_parent_level.json')


if __name__=='__main__':
    started=time.perf_counter();src=read('r645/refined_source.json')
    source,samples,reverse=bank(src);out=physical(src)
    out['owner_consumer_sha256']=compare_owner(out)
    out.update(program_sha256=sha(Path(__file__)),source_sha256=sha(ROOT/'r645/refined_source.json'),
        independent_first_result_sha256=sha(HERE/'second_grid_independent.json'),
        samples=samples,reverse_conversion=reverse,assertions=dict(COUNTS),
        total_assertions=sum(COUNTS.values()),seconds=time.perf_counter()-started)
    (HERE/'review_second_source.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('same_T0_parent_level_bounds','actual_T_band','parent_sign',
        'parent_straddle_excluded','total_assertions','seconds')},indent=2),flush=True)
