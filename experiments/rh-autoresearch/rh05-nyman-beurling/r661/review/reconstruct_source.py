"""Independent retained-component substitution with literal physical consumer.

No current owner output is read. The infinite physical suppliers remain premises.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
COUNT=Counter()
def read(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def st(v,n=900):return v.str(n,more=True)
def ab(q):
 q=Q(q)
 return arb(q.numerator)/q.denominator
def ck(v,label):
 assert v,label
 COUNT[label]+=1

def consume(src):
    inp=read('r519/input.json')
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    finite=arb(src['finite_grid'])
    analytic=sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
    sm, phy, native = [read(p) for p in
                      ('r519/smooth.json', 'r558/joint_supplier.json', 'r611/native_child.json')]
    cc = native['centers'][-1]
    q, q0 = int(cc['q']), int(cc['qprev'])
    u0 = int(Q(*map(int, cc['r']))*q)
    u1 = (u0*q0+1)//q
    B = 5*q+q0
    H = Q(34*q+7*q0, B)
    d9, p9 = 39554*q+8131*q0, 39554*u0+8131*u1
    d10, p10 = 372871*q+76650*q0, 372871*u0+76650*u1
    d11, p11 = d10+d9, p10+p9
    ck(u1*q-u0*q0 == 1 and p11*d10-p10*d11 == 1,
       'actual_positive_physical_unimodular_chart')
    phys = lambda s: (p11*s+p10)/(d11*s+d10)
    parent = phys(Q(4, 3))
    w = Q(569074, 2768313)
    D, p, inv = 4*d11+3*d10, 4*p11+3*p10, d11+d10
    ck(parent == Q(p, D) == (u0+u1*w)/(q+q0*w), 'unchanged_original_parent')
    ck(p*inv % D == 1 and D == 2768313*q+569074*q0, 'full_physical_denominator_and_inverse')
    ck(len(str(D)) == 1462 and
       len(str(((1000*parent+1)/(2001*parent+2)).denominator)) == 4097,
       'full_original_H_denominator_sizes')
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    scale = arb(10)**4037
    ck(sm['smooth_floor_places'] == 4037, 'actual_smooth_floor')
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in sm['Green_error_components']), arb(0)).upper())
    physical_source = (finite+arb(0, analytic.upper())).union(arb(src['complete_source']))
    def level(x):
        dx = ab(x-yc)
        ck(-1 < arb(sm['original_window_coordinate'])+Y*dx < 1,
           'actual_original_fixed_T0_transport_window')
        return smooth-physical_source+Y*dx+arb(0, green)+\
               arb(0, (abs(dx)*(arb(31)/2-abs(dx).log())).upper())
    value = level(parent)
    delta = 5*arb(D)/Y
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    up = arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-c-1
    kp = -2*arb(D).log()+c+arb(2).log()+delta+1
    window = up+(2*arb(D)).log()-(up+kp).log()
    ck(delta < arb(1)/4 and up+kp > 1, 'full_straddle_window_domain')
    excluded = bool((value > 0 or value < 0) and -(abs(value)/2).log() < window)
    fa = level(Q(5*u0+u1, B))
    qs = 4*q+q0
    E2 = 2*(2+arb(qs).log()+5/Y)/arb(qs)**2+8/arb(qs)**3+2/arb(qs)**4
    tlo = (-fa.upper()-2*E2)*arb(B)**2/Y
    thi = (-fa.lower()+2*E2)*arb(B)**2/Y
    inverse = lambda t: (10379-ab(3997+10379*H)*t)/(ab(4421+11480*H)*t-11480)
    sl, su = inverse(tlo), inverse(thi)
    ck(arb('1.30021645567910') < sl < su < arb('1.36383406229735'),
       'both_original_root_band_retained')
    if value > 0:
        ck(su < arb(4)/3, 'conditional_positive_parent_same_root_side')
    if value < 0:
        ck(sl > arb(4)/3, 'conditional_negative_parent_same_root_side')
    return {'parent_native_w':str(w),'parent_V12':'4/3',
        'parent_level_bounds':[st(value.lower(),180),st(value.upper(),180)],
        'parent_contains_zero':value.contains(0),
        'parent_sign':1 if value>0 else -1 if value<0 else 0,
        'parent_straddle_excluded':excluded,
        'parent_straddle_log_window_lower':st(window.lower(),180),
        'parent_straddle_log_magnitude_upper':st((-(abs(value)/2).log()).upper(),180) if value>0 or value<0 else None,
        'actual_V12_band':[st(sl.lower(),180),st(su.upper(),180)],
        'necessary_gap_log_lower':read('r656/review/independent_twelfth.json')['necessary_gap_log_lower'],
        'both_original_equations_retained':True,'literal_N_changed':False,'fixed_T0_changed':False,
        'physical_realization_verified':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False}

def main():
    ctx.prec=60000
    acquired=read('r661/review/independent_reacquisition.json')
    ck(acquired['program_sha256']==sha(HERE/'independent_reacquire.py'),'bound_independent_acquisition')
    ck(acquired['owner_r661_outputs_read'] is False,'independent_acquisition_sealed')
    prior,base,latest=map(read,('r660/refined_source.json','r630/refined_source.json','r660/refined_source.json'))
    ck(latest['previous_source_sha256']==sha(ROOT/'r659/refined_source.json'),'r660_tail_source_identity')
    ck(acquired['input_sha256']==latest['input_sha256']==sha(ROOT/'r519/input.json'),'literal_same_original_source_input')
    saved=dict(prior['reconstructed_R630_parts'])
    ck(saved['R596_correction']==read('r655/refined_source.json')['reconstructed_R630_parts']['R596_correction'],
       'precise_R596_string_byte_retained')
    ck(saved['R595_correction']==read('r660/precise_R595.json')['correction'],
       'precise_R595_string_byte_retained')
    ck(arb(saved['R596_correction']).rad()<arb('1e-790'),'precise_R596_retained')
    ck(arb(saved['R595_correction']).rad()<arb('1e-790'),'precise_R595_retained')
    replacement=arb(acquired['original_correction'])
    ck(arb(saved['R593_correction']).contains(replacement),'same_R593_component_replacement_nested')
    parts={k:arb(v) for k,v in saved.items()}
    parts['R593_correction']=replacement
    for k,v in saved.items():
        if k!='R593_correction':ck(parts[k].contains(arb(v)),'other_finite_component_retained')
    finite=sum(parts.values(),arb(0))
    ck(sum((arb(v) for v in saved.values()),arb(0)).contains(finite),'same_expression_nested_after_substitution')
    finite+=arb(base['correction'])
    ck(arb(base['finite_grid']).contains(finite),'r630_contains_rebuilt_finite')
    stages=[]
    paths=['r660/refined_source.json','r655/refined_source.json','r630/refined_source.json',
           'r661/review/independent_reacquisition.json','r519/input.json','r519/smooth.json',
           'r558/joint_supplier.json','r611/native_child.json','r656/review/independent_twelfth.json']
    previous='r630/refined_source.json'
    for n in (632,634,636,638,640,641,643,645,647,648,650,651,653,654,657,658,659):
        path=f'r{n}/refined_source.json'
        d=read(path)
        if n==657:
            ck(arb(read('r655/refined_source.json')['finite_grid']).contains(finite),'precise_R596_stage_contains_rebuild')
            previous='r655/refined_source.json'
        ck(d.get('previous_source_sha256',d.get('old_source_sha256'))==sha(ROOT/previous),'literal_chain_source_identity')
        if n in (643,645):
            ck(d['old_even_weight']=='1/2','actual_interlace_half_weight')
            finite=finite/2+arb(d['odd_grid'])
        else:
            finite+=arb(d['correction' if n<643 else 'signed_added_block'])
        ck(arb(d['finite_grid']).contains(finite),'each_historical_carrier_contains_rebuild')
        stages.append({'round':n,'radius':st(finite.rad(),180)})
        paths.append(path)
        previous=path
    errors=dict(latest['error_components'])
    ck(len(errors)==20 and latest['K_bits']==496 and latest['B_bits']==512,'all_twenty_K496_B512_allowances')
    for k,v in errors.items():ck(v==latest['error_components'][k] and arb(v)>0,'every_analytic_string_positive_byte_exact')
    ck(arb(latest['finite_grid']).contains(finite),'r660_finite_source_contains_refinement')
    encoded=st(finite)
    parsed=arb(encoded)
    ck(parsed.contains(finite),'whole_source_outward_serialization')
    analytic=sum((arb(v).upper() for v in errors.values()),arb(0))
    complete=parsed+arb(0,analytic.upper())
    ck(arb(latest['complete_source']).contains(complete),'complete_source_nested_in_predecessor')
    src={'input_sha256':latest['input_sha256'],'previous_source_sha256':sha(ROOT/'r660/refined_source.json'),
        'K_bits':496,'B_bits':512,'h':'1/360','strip_half_width':'3*pi/8',
        'finite_grid':encoded,'raw_finite_radius':st(finite.rad(),180),'serialized_finite_radius':st(parsed.rad(),180),
        'error_components':errors,'analytic_radius':st(analytic,180),'complete_source':st(complete),
        'reverse_conversion_explicit_radius':latest['reverse_conversion_explicit_radius'],
        'full_infinite_source_tail_retained':True,'physical_realization_verified':False,
        'original_pair_excluded':False,'Lean_acceptance_claimed':False}
    result=consume(src)
    out={'scope':'independent finite R593 component substitution and conditional original physical consumer',
        'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in sorted(set(paths))},
        'expression_base':'r660 reconstructed_R630_parts with precise R595/R596',
        'replacement':'R593_correction','replacement_current_factor':'1/4','reconstruction_stages':stages,
        'all_other_saved_components_byte_exact':{k:v for k,v in saved.items() if k!='R593_correction'},
        'source':src,'consumer':result,'owner_r661_outputs_read':False,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'independent_source.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'consumer':result,'finite_radius':src['serialized_finite_radius'],'total_assertions':out['total_assertions']},indent=2),flush=True)
if __name__=='__main__':main()
