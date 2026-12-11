"""Acquire five complete historical increments at their actual grid weight.

Directed finite arithmetic supports conditional physical reconstruction only.
No infinite realization, original-pair exclusion or Lean acceptance is claimed.
Requires Python >=3.12 and python-flint 0.8.0.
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

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNT = Counter()
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
STAGES = [('omitted_r611_cutoff_increment',464,472,-28623,-28605),
          ('omitted_r606_cutoff_increment',448,456,-27580,-27569),
          ('omitted_r596_cutoff_increment',424,432,-26042,-26035),
          ('omitted_r588_cutoff_increment',400,408,-24517,-24511),
          ('omitted_r605_cutoff_increment',440,448,-27065,-27056)]


def ck(v, label):
    assert v, label
    COUNT[label] += 1


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(v, digits=650): return v.str(digits, more=True)
def load(name, path):
    spec = spec_from_file_location(name, ROOT/path)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def acquire():
    start = time.perf_counter()
    ctx.prec = 3072
    inp, old, prior = [read(p) for p in ('r519/input.json',
        'r650/refined_source.json','r649/twenty_integral_return.json')]
    ck(sha(ROOT/'r519/input.json') == FIXED == old['input_sha256'], 'literal_original_input')
    for p, digest in prior['supplier_sha256'].items():
        ck(sha(ROOT/p) == digest, 'fixed_previous_return_suppliers')
    ck(prior['program_sha256'] == sha(ROOT/'r649/twenty_integral_return.py'),
       'previous_complete_return_bound')
    ck((old['K_bits'],old['B_bits'],old['h'],old['strip_half_width']) ==
       (488,504,'1/360','3*pi/8'), 'unchanged_actual_cutoffs_grid_strip')
    A,S = int(inp['A']),int(inp['S'])
    yc, aq = Q(int(inp['y_num']),int(inp['y_den'])), Q(int(inp['a_num']),int(inp['a_den']))
    ck(yc % 1 == Q(A,S), 'unchanged_actual_phase')
    ck(aq == -2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))), 'both_full_physical_denominators')
    aa, mu = ab(aq), arb(1)/(6*arb(S)**2)
    disc = load('disc651','r563/denominator_discrepancy.py')
    pair = load('pair651','r630/recover_carrier.py')
    flat = load('flat651','r501/flattened_laplace.py')
    bits = sorted({b for _,ob,nb,_,_ in STAGES for b in (ob,nb)})
    evaluators = {b:pair.Paired(A,S,2**b+1,aa) for b in bits}
    jets = {b:flat.Evaluator(2**b+1,A,S) for b in bits}
    errors, nodes, parts, stages = dict(old['error_components']), [], {}, {}
    proposal_data = read('r650/refinement_obstruction.json')
    for p,digest in proposal_data['dependency_sha256'].items():
        ck(sha(ROOT/p)==digest, 'fixed_signed_acquisition_proposal_inputs')
    ck(proposal_data['program_sha256']==sha(ROOT/'r650/refinement_obstruction.py'),
       'fixed_signed_acquisition_proposal_program')
    proposal = {v['debit']:v for v in proposal_data['next_five_historical_banks']}
    for key,ob,nb,last,end in STAGES:
        p = proposal[key]
        ck((p['first_j'],p['last_j'],p['nodes'],p['actual_weight']) ==
           (last+1,end,end-last,'1/360'), 'exact_prescribed_historical_bank')
        budget = disc.budget(Q(A,S),2**nb)
        C2,C3,n0 = ab(budget['C2']),ab(budget['C3']),arb(2**ob+1)
        mean = mu*(2**nb-2**ob)/2
        def tail(j):
            T = (arb(j)/90).exp()
            ck(n0*T>3, 'complete_monotone_historical_tail_domain')
            return (C2+mean+abs(aa)*C3/(3*n0))*(-n0*T).exp()*(T*T+2*T/n0+2/n0**2)/4
        ck(arb(errors[key]).contains(tail(last)), 'actual_inherited_quarter_weight_debit')
        ck(tail(end)<arb('1e-294')<tail(end-1), 'minimal_complete_residual_endpoint')
        ck(mean>0, 'complete_rational_mean_kept')
        subtotal = arb(0)
        for j in range(last+1,end+1):
            t = (arb(j)/90).exp()
            val = (evaluators[nb].value(t)-evaluators[ob].value(t))*t**3/720
            other = (flat.extract(jets[nb].flattened(t),aa)
                     -flat.extract(jets[ob].flattened(t),aa))*t**3/720
            ck(val.is_finite() and val.rad()<arb('1e-500'), 'actual_signed_finite_increment')
            ck(val.overlaps(other) and abs(val-other)<arb('1e-450'), 'all_nodes_seven_jet_crosscheck')
            text = st(val)
            ck(arb(text).contains(val), 'node_serialization_contains_actual_radius')
            ck(Q(4*j,360)==Q(j,90) and Q(1,360)==Q(1,90)/4,
               'historical_coordinate_and_refined_weight')
            nodes.append({'stage':key,'old_bits':ob,'new_bits':nb,'j':j,
                          'coordinate':str(Q(j,90)),'weight':'1/360','weighted_value':text})
            subtotal += val
        residual = tail(end)
        ck(abs(subtotal)+residual<arb(old['error_components'][key]),
           'signed_bank_and_complete_tail_fit_previous_omission')
        errors[key] = st(residual,180)
        parts[key] = st(subtotal)
        stages[key] = {'old_bits':ob,'new_bits':nb,'old_last_j':last,'first_j':last+1,
            'last_j':end,'nodes':end-last,'remaining_indices':f'j>{end}',
            'C2':str(budget['C2']),'C3':str(budget['C3']),
            'rational_mean_coefficient':st(mean,180),'complete_residual':errors[key]}
        print(json.dumps({'stage':key,'nodes':end-last,'signed_weighted_sum':st(subtotal,30),
                          'complete_residual':st(residual,30)}),flush=True)
    ck(len(nodes)==51 and len({(n['stage'],n['j']) for n in nodes})==51,
       'exact_51_distinct_stage_nodes')
    targeted = {s[0] for s in STAGES}
    for key,val in old['error_components'].items():
        ck(arb(errors[key])>0, 'every_analytic_debit_positive')
        if key not in targeted:
            ck(errors[key]==val, 'other_fifteen_debit_strings_byte_exact')
    ck(len(errors)==20 and errors['source']==old['error_components']['source'],
       'twenty_allowances_and_complete_infinite_source_tail_retained')
    correction = sum((arb(v) for v in parts.values()),arb(0))
    finite = arb(old['finite_grid'])+correction
    ck(finite.rad()>=arb(old['finite_grid']).rad(), 'inherited_serialized_finite_radius_preserved')
    analytic = sum((arb(v).upper() for v in errors.values()),arb(0))
    complete = finite+arb(0,analytic.upper())
    ck(arb(old['complete_source']).contains(complete), 'complete_source_nested_in_previous_enclosure')
    out = {'scope':'conditional signed historical acquisition; infinite physical realization unverified',
        'program_sha256':sha(Path(__file__)),'input_sha256':FIXED,
        'previous_source_sha256':sha(ROOT/'r650/refined_source.json'),
        'dependency_sha256':{p:sha(ROOT/p) for p in ('r563/denominator_discrepancy.py',
            'r630/recover_carrier.py','r501/flattened_laplace.py','r501/review/scalar_flatten.py',
            'r649/twenty_integral_return.json','r650/refinement_obstruction.json')},
        'bits':3072,'K_bits':488,'B_bits':504,'h':'1/360','historical_coordinate_spacing':'1/90',
        'strip_half_width':'3*pi/8','new_signed_nodes':51,'added_nodes':nodes,
        'parts':parts,'stages':stages,'signed_added_block':st(correction),
        'finite_grid':st(finite),'raw_finite_radius':st(finite.rad(),180),
        'error_components':errors,'analytic_radius':st(analytic,180),'complete_source':st(complete),
        'reverse_conversion_explicit_radius':old['reverse_conversion_explicit_radius'],
        'old_coarse_complete_source_unioned_into_fine':False,'full_infinite_source_tail_retained':True,
        'fixed_T0_changed':False,'literal_N_changed':False,
        'physical_realization_verified':False,'Lean_acceptance_claimed':False,
        'seconds':time.perf_counter()-start}
    for key,value in (('finite_grid',finite),('complete_source',complete),('signed_added_block',correction)):
        ck(arb(out[key]).contains(value), 'outward_serialized_carrier')
    out['assertions'],out['total_assertions'] = dict(COUNT),sum(COUNT.values())
    (HERE/'refined_source.json').write_text(json.dumps(out,indent=2)+'\n')
    return out


def consume(src):
    ctx.prec = 60000
    inp,sm,phy,native,prior = [read(p) for p in ('r519/input.json','r519/smooth.json',
        'r558/joint_supplier.json','r611/native_child.json','r649/twenty_integral_return.json')]
    c0 = native['centers'][-1]
    q,q0 = int(c0['q']),int(c0['qprev'])
    U0 = int(Q(*map(int,c0['r']))*q)
    U1 = (U0*q0+1)//q
    B = 5*q+q0
    D8,P8 = 16885*q+3471*q0,16885*U0+3471*U1
    D9,P9 = 39554*q+8131*q0,39554*U0+8131*U1
    H = Q(34*q+7*q0,B)
    ck(U1*q-U0*q0==1 and P9*D8-P8*D9==1, 'actual_positive_unimodular_chart')
    parent = Q(19*P9+2*P8,19*D9+2*D8)
    D,p = parent.denominator,parent.numerator
    inv = 9*D9+D8
    ck(D==785296*q+161431*q0 and p*inv%D==1, 'literal_parent_full_denominator_and_inverse')
    w = Q(161431,785296)
    ck(parent==(U0+U1*w)/(q+q0*w), 'actual_parent_native_coordinate')
    ck((len(str(D)),len(str(((1000*parent+1)/(2001*parent+2)).denominator)))==(1461,4096),
       'both_full_physical_denominators')
    yc = Q(int(inp['y_num']),int(inp['y_den']))
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places']==4037, 'unchanged_smooth_floor')
    scale = arb(10)**4037
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
        sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    analytic = sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
    source = (arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    def level(x):
        d = ab(x-yc)
        ck(-1<arb(sm['original_window_coordinate'])+Y*d<1, 'original_same_fixed_T0_window')
        transport = abs(d)*(arb(31)/2-abs(d).log())
        return smooth-source+Y*d+arb(0,green)+arb(0,transport.upper()),transport
    value,transport = level(parent)
    cc = 1-(2*arb.pi()).log()+arb.const_euler()
    dp = 5*arb(D)/Y
    Up = arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-cc-1
    Kp = -2*arb(D).log()+cc+arb(2).log()+dp+1
    window = Up+(2*arb(D)).log()-(Up+Kp).log()
    ck(dp<arb(1)/4 and Up+Kp>1, 'complete_parent_straddle_domain')
    separated = not value.contains(0)
    sign = 'positive' if value>0 else 'negative' if value<0 else 'unresolved'
    lognegative = -(-value).log() if value<0 else None
    straddle_excluded = bool(value>0 or (lognegative is not None and lognegative<window))
    if separated: ck(straddle_excluded, 'signed_level_outside_parent_straddle_window')
    alpha = Q(5*U0+U1,B)
    fa,_ = level(alpha)
    Q0 = 4*q+q0
    E2 = 2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo,thi = (-fa.upper()-2*E2)*arb(B)**2/Y,(-fa.lower()+2*E2)*arb(B)**2/Y
    inverse = lambda t:(470-(181+470*ab(H))*t)/((424+1101*ab(H))*t-1101)
    zl,zu = inverse(tlo),inverse(thi)
    ck(9<zl<zu<10, 'same_two_original_roots_in_tenth_cell')
    oldlevel = read('r650/fixed_parent_level.json')
    oldl,oldu = map(arb,oldlevel['actual_Z_band'])
    ck(oldl<zl<zu<oldu, 'complete_same_root_band_strictly_nested')
    if separated:
        ck(zu<arb(19)/2 if value>0 else zl>arb(19)/2, 'branch_from_complete_same_root_band')
    for i in range(1,20):
        lo,hi = Q(9)+Q(i,21),Q(9)+Q(i+1,21)
        phys = lambda z:Q(P9*z+P8,D9*z+D8)
        gap = phys(hi)-phys(lo)
        ck(gap>0 and hi-lo==gap*(D9*hi+D8)*(D9*lo+D8), 'positive_full_physical_gap')
        N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
        ck(Q(1,2)<=N*gap<1, 'literal_original_N_not_chart_gap')
        ck(Q(1,4*N*(hi-lo))<=Q(1,2*(D9*hi+D8)*(D9*lo+D8)), 'full_denominator_original_N_tail')
    out = {'scope':'conditional same-T0 parent test; original-pair exclusion unproved',
        'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),
        'supplier_sha256':{p0:sha(ROOT/p0) for p0 in ('r519/input.json','r519/smooth.json',
            'r558/joint_supplier.json','r611/native_child.json','r649/twenty_integral_return.json')},
        'parent':[str(p),str(D)],'parent_native_w':str(w),'parent_Z':'19/2',
        'physical_denominator_digits':1461,'original_H_denominator_digits':4096,
        'same_fixed_T0_level':st(value,180),'level_bounds':[st(value.lower(),180),st(value.upper(),180)],
        'sign':sign,'parent_level_contains_zero':value.contains(0),
        'parent_endpoint_roots_conditionally_excluded':separated,
        'parent_strict_straddles_conditionally_excluded':straddle_excluded,
        'parent_straddle_log_window_lower':st(window.lower(),180),
        'actual_negative_log_inverse_upper':st(lognegative.upper(),180) if lognegative is not None else None,
        'transport_allowance':st(transport,180),'complete_Green_allowance':st(green,180),
        'effective_complete_source':st(source),'effective_finite_radius':st(arb(src['finite_grid']).rad(),180),
        'analytic_radius':st(analytic,180),'actual_t_band':[st(tlo.lower(),180),st(thi.upper(),180)],
        'actual_Z_band':[st(zl.lower(),180),st(zu.upper(),180)],
        'inherited_gap_log_lower':prior['necessary_gap_log_lower'],
        'previous_level_sha256':sha(ROOT/'r650/fixed_parent_level.json'),
        'all_twenty_allowances_retained':True,'integral_terms_retained':20,'raw_offsets_retained':9,
        'literal_N_changed':False,'fixed_T0_changed':False,'same_side_pairs_unresolved':True,
        'original_pair_excluded':False,'physical_realization_verified':False,
        'Lean_acceptance_claimed':False,'verified_metric_delta':0,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'fixed_parent_level.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('sign','level_bounds','actual_Z_band',
        'parent_strict_straddles_conditionally_excluded','total_assertions')},indent=2),flush=True)


if __name__=='__main__': consume(acquire())
