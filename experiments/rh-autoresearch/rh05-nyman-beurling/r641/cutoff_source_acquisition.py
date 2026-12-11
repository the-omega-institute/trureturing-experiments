"""Signed historical cutoff corrections with a complete same-level consumer.

Requires Python >=3.12 and python-flint 0.8.0. Directed finite arithmetic
does not verify the infinite physical reconstruction or Lean acceptance.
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


def ck(value, name):
    assert value, name
    COUNT[name] += 1

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(x, digits=650): return x.str(digits, more=True)
def load(name, path):
    spec = spec_from_file_location(name, path)
    m = module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def acquire():
    ctx.prec = 3072
    start = time.perf_counter()
    inp, old = read('r519/input.json'), read('r640/refined_source.json')
    ck(sha(ROOT/'r519/input.json') == old['input_sha256'] == FIXED,
       'unchanged_literal_original_input')
    ck(sha(ROOT/'r640/refined_source.json') ==
       'b23d762dc311ebd18ffe86b487190e805b5020c4b1513c2e32b040cc6b2d3536',
       'exact_previous_source_snapshot')
    ck(old['program_sha256'] == sha(ROOT/'r640/historical_early_recovery.py'),
       'actual_previous_source_producer_binding')
    ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h']) ==
       (480,496,29845,588,'1/90'), 'previous_actual_grid_and_cutoffs')
    A,S = int(inp['A']),int(inp['S'])
    yc = Q(int(inp['y_num']),int(inp['y_den']))
    aq = Q(int(inp['a_num']),int(inp['a_den']))
    ck(yc%1==Q(A,S), 'unchanged_source_phase')
    ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(aq)<1,
       'unchanged_original_moving_coefficient')
    disc = load('r641_disc',ROOT/'r563/denominator_discrepancy.py')
    pair = load('r641_pair',ROOT/'r630/recover_carrier.py')
    flat = load('r641_jet',ROOT/'r501/flattened_laplace.py')
    Kold,Knew,Bnew,Mold = 2**480,2**488,2**504,29845
    ck(1<Kold<Knew<Bnew<S, 'actual_power_of_two_cutoffs_and_rational_period')
    bk,bb,bg = (disc.budget(Q(A,S),k) for k in (Knew,Bnew,S-1))
    C2,C3,BC2,BC3,G2,G3 = [ab(x) for x in
        (bk['C2'],bk['C3'],bb['C2'],bb['C3'],bg['C2'],bg['C3'])]
    a,h,mu,n0 = ab(aq),arb(1)/90,arb(1)/(6*arb(S)**2),arb(Kold+1)
    def left(m):
        T = (-m*h).exp()
        return mu*T/2+C2*T*T/(2*arb(1).exp())+abs(a)*C3*T**3/18
    def tail(j):
        T = (j*h).exp()
        ck(n0*T>3, 'complete_difference_tail_monotone_domain')
        return (C2+mu*(Knew-Kold)/2+abs(a)*C3/(3*n0))*(-n0*T).exp()*(T*T+2*T/n0+2/n0**2)
    M=Mold
    while not left(M)<arb('1e-290'):
        M+=1
    ck(M>Mold and left(M)<arb('1e-290')<left(M-1),
       'minimal_complete_new_cutoff_left_endpoint')
    J=-Mold
    while not n0*(J*h).exp()>3:
        J+=1
    while not tail(J)<arb('1e-291'):
        J+=1
    ck(tail(J)<arb('1e-291')<tail(J-1),
       'minimal_complete_new_difference_right_endpoint')
    source = mu/Knew+2*BC2/(Knew+1)**2+2*G2/(Bnew+1)**2+abs(a)/3*(2*BC3/(Knew+1)**3+2*G3/(Bnew+1)**3)
    errors=dict(old['error_components'])
    ck(len(errors)==15 and all(arb(v)>0 for v in errors.values()),
       'all_fifteen_prior_positive_obligations')
    errors.update(left=st(left(M),180),source=st(source,180),
                  omitted_r641_cutoff_increment=st(tail(J),180))
    for key,value in old['error_components'].items():
        if key not in ('left','source'):
            ck(errors[key]==value,'thirteen_other_old_debits_byte_exact')
    ck(len(errors)==16 and all(arb(v)>0 for v in errors.values()),
       'all_sixteen_positive_obligations')
    ev={b:pair.Paired(A,S,2**b+1,a) for b in (480,488)}
    jets={b:flat.Evaluator(2**b+1,A,S) for b in (480,488)}
    rows,parts=[],{}
    for stage,first,last in [('new_cutoff_left_extension',-M,-Mold-1),
                             ('new_cutoff_increment',-Mold,J)]:
        total=arb(0)
        for j in range(first,last+1):
            t=(j*h).exp()
            laplace=ev[488].value(t)
            if stage=='new_cutoff_increment':
                laplace-=ev[480].value(t)
            value=laplace*t**3/2
            ck(value.is_finite() and value.rad()<arb('1e-500'),
               'actual_signed_original_grid_node')
            encoded=st(value)
            ck(arb(encoded).contains(value),'outward_original_node_serialization')
            rows.append({'stage':stage,'j':j,'value':encoded})
            total+=value
            if j in (first,(first+last)//2,last):
                other=flat.extract(jets[488].flattened(t),a)
                if stage=='new_cutoff_increment':
                    other-=flat.extract(jets[480].flattened(t),a)
                other*=t**3/2
                ck(other.overlaps(value) and abs(other-value)<arb('1e-450'),
                   'distinct_seven_jet_selected_node_check')
        parts[stage]=st(h*total)
        print(json.dumps({'stage':stage,'first_j':first,'last_j':last,
            'nodes':last-first+1,'seconds':round(time.perf_counter()-start,2)}),flush=True)
    ck(len(rows)==M+J+1 and len({r['j'] for r in rows})==len(rows),
       'complete_contiguous_partition_no_node_omitted_or_repeated')
    correction=sum((arb(v) for v in parts.values()),arb(0))
    finite=arb(old['finite_grid'])+correction
    analytic=sum((arb(v).upper() for v in errors.values()),arb(0))
    complete=finite+arb(0,analytic.upper())
    ck(finite.rad()>=arb(old['raw_finite_radius']) and finite.rad()<arb('1e-289'),
       'actual_inherited_finite_radius_retained')
    ck(arb(old['complete_source']).contains(complete), 'new_complete_source_nested_in_previous')
    out={'scope':'finite original-phase source acquisition; infinite physical realization conditional',
        'program_sha256':sha(Path(__file__)),'input_sha256':FIXED,
        'previous_source_sha256':sha(ROOT/'r640/refined_source.json'),
        'dependency_sha256':{p:sha(ROOT/p) for p in ['r563/denominator_discrepancy.py',
            'r630/recover_carrier.py','r501/flattened_laplace.py','r501/review/scalar_flatten.py']},
        'bits':3072,'old_K_bits':480,'K_bits':488,'B_bits':504,
        'old_left':Mold,'left':M,'right':old['right'],'h':'1/90','strip_half_width':'3*pi/8',
        'first_j':-M,'last_j':J,'nodes':len(rows),'selected_nodes':rows,
        'parts':parts,'correction':st(correction),'finite_grid':st(finite),
        'raw_finite_radius':st(finite.rad(),100),'error_components':errors,
        'analytic_radius':st(analytic,180),'complete_source':st(complete),
        'new_difference_mean_coefficient':st(mu*(Knew-Kold)/2,100),
        'right_n0_times_T':st(n0*(J*h).exp(),100),
        'left_previous_node_bound':st(left(M-1),180),
        'right_previous_node_bound':st(tail(J-1),180),
        'source_prefix_budget_bits':504,'source_interval_prefix_factor':2,
        'reverse_conversion_explicit_radius':old['reverse_conversion_explicit_radius'],
        'literal_N_changed':False,'fixed_T0_changed':False,'source_floor_phase_changed':False,
        'all_fifteen_prior_debits_retained':True,'all_sixteen_debits_positive':True,
        'physical_realization_verified':False,'Lean_acceptance_claimed':False,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values()),
        'seconds':time.perf_counter()-start}
    (HERE/'refined_source.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['nodes','left','last_j','parts',
        'analytic_radius','total_assertions','seconds']},indent=2),flush=True)
    return out

def consume(src):
    ctx.prec = 60000
    inp,sm,phy,native = [read(p) for p in [
        'r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']]
    prior = read('r639/twelve_integral_return.json')
    ck(prior['program_sha256']==sha(ROOT/'r639/twelve_integral_return.py'),
       'previous_complete_return_producer_bound')
    for p,digest in prior['supplier_sha256'].items():
        ck(sha(ROOT/p)==digest,'unchanged_original_supplier')
    c = native['centers'][-1]
    q,q0 = int(c['q']),int(c['qprev'])
    U0 = int(Q(*map(int,c['r']))*q)
    U1 = (U0*q0+1)//q
    B,P,Q0 = 5*q+q0,5*U0+U1,4*q+q0
    D4,P4 = 180*q+37*q0,180*U0+37*U1
    D5,P5 = 467*q+96*q0,467*U0+96*U1
    D,p = 16885*q+3471*q0,16885*U0+3471*U1
    inv = 11101*q+2282*q0
    parent,alpha,theta = Q(p,D),Q(P,B),Q(q,B)
    ck(U1*q-U0*q0==1 and P5*D4-P4*D5==1, 'full_positive_unimodular_chart')
    ck((D,p)==(35*D5+3*D4,35*P5+3*P4) and p*inv%D==1,
       'literal_parent_coordinates_and_inverse')
    ck(parent==(U0+U1*Q(3471,16885))/(q+q0*Q(3471,16885)),
       'actual_X_3471_over_16885_not_refit')
    digits = (len(str(D)),len(str(((1000*parent+1)/(2001*parent+2)).denominator)))
    ck(digits==(1460,4095),'full_physical_and_original_H_denominators')
    yc = Q(int(inp['y_num']),int(inp['y_den']))
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places']==4037,'original_smooth_floor_preserved')
    scale = arb(10)**4037
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    analytic = sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
    source = (arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    def level(x):
        d = ab(x-yc)
        transport = abs(d)*(arb(31)/2-abs(d).log())
        ck(-1<arb(sm['original_window_coordinate'])+Y*d<1,
           'same_original_fixed_T0_physical_window')
        return smooth-source+Y*d+arb(0,green)+arb(0,transport.upper()),transport
    value,transport = level(parent)
    cc = 1-(2*arb.pi()).log()+arb.const_euler()
    delta = 5*arb(D)/Y
    Up = arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-cc-1
    Kp = -2*arb(D).log()+cc+arb(2).log()+delta+1
    window = Up+(2*arb(D)).log()-(Up+Kp).log()
    ck(delta<arb(1)/4 and Up+Kp>1,'complete_original_parent_straddle_domain')
    separated = not value.contains(0)
    lognegative = -(-value).log() if value<0 else None
    straddle_excluded = bool(value>0 or (lognegative is not None and lognegative<window))
    fa,_ = level(alpha)
    E2 = 2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo = (-fa.upper()-2*E2)*arb(B)**2/Y
    thi = (-fa.lower()+2*E2)*arb(B)**2/Y
    w = lambda t:(arb(B)+q*t)/(5*arb(B)-q0*t)
    blo,bhi = ab(theta)+1/thi,ab(theta)+1/tlo
    vlo,vhi = 1/(bhi-7),1/(blo-7)
    Wlo,Whi = 1/(vhi-2),1/(vlo-2)
    Vlo,Vhi = 1/(Whi-1),1/(Wlo-1)
    Rlo,Rhi = 1/(Vhi-1),1/(Vlo-1)
    Slo,Shi = 1/(Rhi-2),1/(Rlo-2)
    ck(tlo>0 and 7<blo<bhi<8 and 2<vlo<vhi<3 and 1<Wlo<Whi<2,
       'all_unchanged_previous_reciprocal_cells')
    oldband = read('r640/fixed_parent_level.json')['R_strip']
    ck(Rlo>arb(oldband[0]) and Rhi<arb(oldband[1]), 'new_native_R_band_strictly_nested')
    ck(Slo>arb(prior['new_S_band'][0]) and Shi<arb(prior['new_S_band'][1]),
       'new_native_S_band_strictly_nested')
    ck(11<Slo<Shi<12, 'unchanged_S_integer_cell')
    if value>0:
        ck(Shi<arb(35)/3,'positive_parent_selects_lower_actual_S_branch')
    elif value<0:
        ck(Slo>arb(35)/3,'negative_parent_selects_upper_actual_S_branch')
    # Test exact parent phase on both orientations and retain physical N.
    phys = lambda s:Q(P5*s+P4,D5*s+D4)
    for eps in (Q(-1,10000),Q(1,10000),Q(-1,30000),Q(1,30000)):
        point = phys(Q(35,3)+eps)
        displacement = D*D*(point-parent)
        ck(displacement==9*eps/(1+Q(3*D5,D)*eps),
           'both_orientations_exact_parent_displacement')
        ck(Q(inv,D)+1/displacement==Q(2,3)+1/(9*eps),
           'complete_original_reciprocal_parent_phase')
    xl,xu = Q('11.52736364738718'),Q('11.90294261658792')
    for i in range(1,18):
        u = xl+(xu-xl)*Q(i,20)
        v = xl+(xu-xl)*Q(i+1,20)
        gap = phys(v)-phys(u)
        ck(gap>0 and v-u==gap*(D5*u+D4)*(D5*v+D4),
           'full_denominator_positive_physical_gap_identity')
        N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
        ck(Q(1,2)<=N*gap<1,'literal_original_N_not_returned_cutoff')
        tail = Q(1,4*N*(v-u))
        ck(tail==Q(1,4*N*gap*(D5*u+D4)*(D5*v+D4)),
           'literal_N_complete_returned_tail')
        ck(tail<=Q(1,2*(D5*u+D4)*(D5*v+D4)),
           'same_physical_N_times_gap_tail_bound')
    out = {'scope':'conditional same-T0 parent test and native root localization',
        'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),
        'supplier_sha256':{p:sha(ROOT/p) for p in [
            'r519/input.json','r519/smooth.json','r558/joint_supplier.json',
            'r611/native_child.json','r639/twelve_integral_return.json']},
        'parent':[str(p),str(D)],'parent_native_w':'3471/16885','parent_S':'35/3',
        'physical_denominator_digits':digits[0],'original_H_denominator_digits':digits[1],
        'same_fixed_T0_level':st(value,180),
        'level_bounds':[st(value.lower(),180),st(value.upper(),180)],
        'sign':'positive' if value>0 else ('negative' if value<0 else 'unresolved'),
        'transport_allowance':st(transport,100),'complete_Green_allowance':st(green,100),
        'parent_straddle_log_window_lower':st(window.lower(),100),
        'actual_negative_log_inverse_upper':st(lognegative.upper(),100) if lognegative is not None else None,
        'same_alpha_level':st(fa,180),'native_error_2E2':st(2*E2,100),
        'native_t_strip':[st(tlo.lower(),100),st(thi.upper(),100)],
        'native_w_strip':[st(w(tlo).lower(),100),st(w(thi).upper(),100)],
        'reciprocal_beta_strip':[st(blo.lower(),100),st(bhi.upper(),100)],
        'v_strip':[st(vlo.lower(),100),st(vhi.upper(),100)],
        'W_strip':[st(Wlo.lower(),100),st(Whi.upper(),100)],
        'V_strip':[st(Vlo.lower(),100),st(Vhi.upper(),100)],
        'R_strip':[st(Rlo.lower(),100),st(Rhi.upper(),100)],
        'S_strip':[st(Slo.lower(),100),st(Shi.upper(),100)],
        'inherited_gap_log_lower':prior['necessary_gap_log_lower'],
        'all_fifteen_prior_debits_retained':True,'all_sixteen_debits_positive':True,'literal_N_changed':False,'fixed_T0_changed':False,
        'parent_endpoint_roots_conditionally_excluded':separated,
        'parent_strict_straddles_conditionally_excluded':straddle_excluded,'same_side_pairs_unresolved':True,
        'original_pair_excluded':False,'physical_realization_verified':False,
        'Lean_acceptance_claimed':False,'verified_metric_delta':0,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'fixed_parent_level.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['sign','level_bounds','S_strip','total_assertions']},indent=2),flush=True)

if __name__=='__main__':
    consume(acquire())
