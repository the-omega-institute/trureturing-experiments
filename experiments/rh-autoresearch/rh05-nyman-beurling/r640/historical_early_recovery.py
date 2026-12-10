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
STAGES = [('omitted_r588_cutoff_increment',400,408,-24522),
          ('omitted_new_cutoff_increment',408,416,-25030),
          ('omitted_r593_cutoff_increment',416,424,-25539),
          ('omitted_r596_cutoff_increment',424,432,-26049)]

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
    inp, old = read('r519/input.json'), read('r638/refined_source.json')
    ck(sha(ROOT/'r519/input.json') == old['input_sha256'] == FIXED,
       'unchanged_original_input')
    ck(old['program_sha256'] == sha(ROOT/'r638/historical_right_recovery.py'),
       'previous_source_producer_bound')
    ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h']) ==
       (480,496,29845,588,'1/90'), 'unchanged_current_grid_and_cutoffs')
    history = read('r630/source_increment.json')['selected_nodes']
    for key,_,_,end in STAGES:
        ck(max(r['j'] for r in history if r['stage']==key)==end,
           'actual_historical_last_acquired_grid_index')
    A,S = int(inp['A']),int(inp['S'])
    yc = Q(int(inp['y_num']),int(inp['y_den']))
    aq = Q(int(inp['a_num']),int(inp['a_den']))
    ck(yc%1==Q(A,S), 'literal_original_phase')
    ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(aq)<1,
       'literal_original_moving_coefficient')
    disc = load('r640_disc',ROOT/'r563/denominator_discrepancy.py')
    pair = load('r640_pair',ROOT/'r630/recover_carrier.py')
    flat = load('r640_jet',ROOT/'r501/flattened_laplace.py')
    a,h,mu = ab(aq),arb(1)/90,arb(1)/(6*arb(S)**2)
    errors = dict(old['error_components'])
    ck(len(errors)==15 and all(arb(v)>0 for v in errors.values()),
       'all_fifteen_original_debits_positive')
    ev = {b:pair.Paired(A,S,2**b+1,a) for b in (400,408,416,424,432)}
    jets = {b:flat.Evaluator(2**b+1,A,S) for b in (400,408,416,424,432)}
    rows,parts,bounds = [],{},{}
    for key,ob,nb,lastj in STAGES:
        budget = disc.budget(Q(A,S),2**nb)
        C2,C3,n0 = ab(budget['C2']),ab(budget['C3']),arb(2**ob+1)
        mean = mu*(2**nb-2**ob)/2
        def tail(j, with_mean=True):
            T = (j*h).exp()
            ck(n0*T>3, 'complete_Abel_monotone_log_grid_domain')
            return (C2+(mean if with_mean else 0)+abs(a)*C3/(3*n0))*(-n0*T).exp()*(T*T+2*T/n0+2/n0**2)
        oldformula = tail(lastj)
        ck(arb(errors[key]).contains(oldformula), 'old_debit_contains_complete_formula')
        end = lastj
        while not tail(end)<arb('1e-290'):
            end += 1
        ck(tail(end)<arb('1e-290')<tail(end-1),
           'minimal_new_complete_tail_endpoint')
        ck(mean>0 and mu>0, 'positive_rational_mean_retained_in_complete_formula')
        subtotal = arb(0)
        for j in range(lastj+1,end+1):
            t = (j*h).exp()
            value = (ev[nb].value(t)-ev[ob].value(t))*t**3/2
            ck(value.is_finite() and value.rad()<arb('1e-500'),
               'actual_signed_original_grid_difference')
            encoded = st(value)
            ck(arb(encoded).contains(value), 'outward_node_serialization')
            rows.append({'stage':key,'old_bits':ob,'new_bits':nb,'j':j,'value':encoded})
            subtotal += value
            if j in (lastj+1,(lastj+1+end)//2,end):
                vjet = (flat.extract(jets[nb].flattened(t),a)-flat.extract(jets[ob].flattened(t),a))*t**3/2
                ck(vjet.overlaps(value) and abs(vjet-value)<arb('1e-450'),
                   'independent_seven_jet_original_node')
        correction = h*subtotal
        errors[key] = st(tail(end),180)
        ck(abs(correction)+tail(end)<arb(old['error_components'][key]),
           'signed_acquisition_and_complete_tail_fit_old_debit')
        parts[key] = st(correction)
        bounds[key] = {'old_bits':ob,'new_bits':nb,'old_last_j':lastj,'last_j':end,
                       'first_j':lastj+1,'nodes':end-lastj,
                       'complete_mean_coefficient':st(mean,100),
                       'complete_residual':errors[key],
                       'previous_node_residual':st(tail(end-1),180)}
        print(json.dumps({'stage':key,'first_j':lastj+1,'last_j':end,
                          'nodes':end-lastj,'seconds':round(time.perf_counter()-start,2)}),flush=True)
    targeted = {x[0] for x in STAGES}
    for key,value in old['error_components'].items():
        if key not in targeted:
            ck(errors[key]==value,'all_eleven_untargeted_debits_byte_exact')
    ck(len(errors)==15 and all(arb(v)>0 for v in errors.values()),
       'all_fifteen_obligations_retained')
    ck(len(rows)==len({(r['stage'],r['j']) for r in rows}),
       'all_new_nodes_no_overlap')
    correction = sum((arb(v) for v in parts.values()),arb(0))
    finite = arb(old['finite_grid'])+correction
    analytic = sum((arb(v).upper() for v in errors.values()),arb(0))
    complete = finite+arb(0,analytic.upper())
    ck(finite.rad()<arb('1e-289') and finite.rad()>=arb(old['raw_finite_radius']),
       'inherited_finite_radius_preserved')
    ck(arb(old['complete_source']).contains(complete), 'complete_source_strictly_nested')
    out = {'scope':'finite original-phase carrier; infinite realization conditional',
        'program_sha256':sha(Path(__file__)),'input_sha256':FIXED,
        'previous_source_sha256':sha(ROOT/'r638/refined_source.json'),
        'dependency_sha256':{p:sha(ROOT/p) for p in [
            'r630/source_increment.json','r630/refine_x7.py','r638/refined_source.json',
            'r563/denominator_discrepancy.py','r630/recover_carrier.py',
            'r501/flattened_laplace.py','r501/review/scalar_flatten.py']},
        'bits':3072,'K_bits':480,'B_bits':496,'left':29845,'right':588,
        'h':'1/90','strip_half_width':'3*pi/8','nodes':len(rows),'selected_nodes':rows,
        'parts':parts,'stages':bounds,'correction':st(correction),
        'finite_grid':st(finite),'raw_finite_radius':st(finite.rad(),100),
        'error_components':errors,'analytic_radius':st(analytic,180),
        'complete_source':st(complete),
        'source_prefix_budget_bits':old['source_prefix_budget_bits'],
        'source_interval_prefix_factor':old['source_interval_prefix_factor'],
        'reverse_conversion_explicit_radius':old['reverse_conversion_explicit_radius'],
        'literal_N_changed':False,'fixed_T0_changed':False,'source_floor_phase_changed':False,
        'all_fifteen_debits_retained':True,'physical_realization_verified':False,
        'Lean_acceptance_claimed':False,'assertions':dict(COUNT),
        'total_assertions':sum(COUNT.values()),'seconds':time.perf_counter()-start}
    (HERE/'refined_source.json').write_text(json.dumps(out,indent=2)+'\n')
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
    oldband = read('r638/fixed_parent_level.json')['R_strip']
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
        'all_fifteen_debits_retained':True,'literal_N_changed':False,'fixed_T0_changed':False,
        'parent_endpoint_roots_conditionally_excluded':separated,
        'parent_strict_straddles_conditionally_excluded':straddle_excluded,'same_side_pairs_unresolved':True,
        'original_pair_excluded':False,'physical_realization_verified':False,
        'Lean_acceptance_claimed':False,'verified_metric_delta':0,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'fixed_parent_level.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['sign','level_bounds','S_strip','total_assertions']},indent=2),flush=True)

if __name__=='__main__':
    consume(acquire())
