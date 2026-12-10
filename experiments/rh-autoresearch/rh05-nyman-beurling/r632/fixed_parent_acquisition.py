"""Signed original-phase frequency recovery and a complete same-T0 consumer.

Directed finite arithmetic supplies no proof of the inherited infinite
physical/source suppliers. All old debit obligations and the new right
omission are explicit; no new root pair or Lean acceptance is claimed.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import spec_from_file_location, module_from_spec
from pathlib import Path
import hashlib, json, sys, time
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNT = Counter()
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'

def ck(value, key):
    assert value, key
    COUNT[key] += 1

def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def read(name): return json.loads((ROOT/name).read_text())
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(value, digits=650): return value.str(digits, more=True)
def load(name, path):
    spec = spec_from_file_location(name, path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

def acquire():
    ctx.prec = 3072
    start = time.perf_counter()
    inp, old = read('r519/input.json'), read('r630/refined_source.json')
    ck(sha(ROOT/'r519/input.json') == old['input_sha256'] == FIXED, 'unchanged_original_input')
    ck(old['program_sha256'] == sha(ROOT/'r630/refine_x7.py'), 'previous_source_producer_binding')
    ck((old['K_bits'], old['B_bits'], old['left'], old['h']) == (472, 488, 29454, '1/90'), 'actual_previous_finite_grid')
    A, S = int(inp['A']), int(inp['S'])
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    ck(yc % 1 == Q(A, S), 'original_source_phase')
    ck(aq == -2*(1/(yc+Q(1, 1000))+1/(yc+Q(2, 2001))) and abs(aq) <= 1, 'original_moving_coefficient')
    disc = load('r632_budget', ROOT/'r563/denominator_discrepancy.py')
    paired = load('r632_paired', ROOT/'r630/recover_carrier.py')
    flat = load('r632_jet', ROOT/'r501/flattened_laplace.py')
    Kold, Knew, Bnew, M = 2**472, 2**480, 2**496, 29454
    data, bdata, glob = (disc.budget(Q(A, S), cutoff) for cutoff in (Knew, Bnew, S-1))
    C2, C3, G2, G3 = [ab(v) for v in (data['C2'], data['C3'], glob['C2'], glob['C3'])]
    BC2, BC3 = ab(bdata['C2']), ab(bdata['C3'])
    a, h, mu = ab(aq), arb(1)/90, arb(1)/(6*arb(S)**2)
    n0 = arb(Kold+1)
    # Centered original prefixes give raw range bounds
    # A2=2*C2+mu*(Knew-Kold), A3=2*C3. The t^3/2 factor
    # and monotone logarithmic-grid integral cancel the factors two.
    def tail(j):
        T = (j*h).exp()
        ck(n0*T > 3, 'new_right_monotone_log_grid_domain')
        return (C2+mu*(Knew-Kold)/2+abs(a)*C3/(3*n0))*(-n0*T).exp()*(T*T+2*T/n0+2/n0**2)
    J = -29454
    while not n0*(J*h).exp() > 3:
        J += 1
    while not tail(J) < arb('1e-287'):
        J += 1
    ck(tail(J) < arb('1e-287') < tail(J-1), 'minimal_complete_tail_target')
    Tleft = (-M*h).exp()
    left = mu*Tleft/2+C2*Tleft*Tleft/(2*arb(1).exp())+abs(a)*C3*Tleft**3/18
    # Complete source tail splits at Bnew, so its local constants must cover
    # original prefixes THROUGH Bnew, not merely Knew. Two prefix bounds
    # give interval bounds with factor two; this conservative consumer
    # requires no uniform shifted-prefix premise.
    source = mu/Knew+2*BC2/(Knew+1)**2+2*G2/(Bnew+1)**2+abs(a)/3*(2*BC3/(Knew+1)**3+2*G3/(Bnew+1)**3)
    errors = dict(old['error_components'])
    ck(len(errors) == 14 and all(arb(v)>0 for v in errors.values()), 'all_fourteen_previous_debit_obligations')
    errors.update(left=st(left, 180), source=st(source, 180), omitted_r632_cutoff_increment=st(tail(J), 180))
    for key, value in old['error_components'].items():
        if key not in ('left', 'source'):
            ck(errors[key] == value, 'every_untargeted_debit_preserved_verbatim')
    ck(len(errors) == 15 and all(arb(v)>0 for v in errors.values()), 'fifteen_explicit_nonzero_debits')
    ev = {b: paired.Paired(A, S, 2**b+1, a) for b in (472, 480)}
    jets = {b: flat.Evaluator(2**b+1, A, S) for b in (472, 480)}
    total, rows = arb(0), []
    for j in range(-M, J+1):
        t = (j*h).exp()
        value = (ev[480].value(t)-ev[472].value(t))*t**3/2
        ck(value.is_finite() and value.rad() < arb('1e-500'), 'actual_signed_difference_node')
        encoded = st(value)
        ck(arb(encoded).contains(value), 'outward_node_serialization')
        rows.append({'j':j, 'value':encoded})
        total += value
        if j in (-M, (-M+J)//2, J):
            want = (flat.extract(jets[480].flattened(t), a)-flat.extract(jets[472].flattened(t), a))*t**3/2
            ck(want.overlaps(value) and abs(want-value)<arb('1e-450'), 'independent_seven_jet_native_node')
    correction = h*total
    ck(len(rows) == J+M+1 and len({r['j'] for r in rows}) == len(rows), 'each_original_grid_difference_once')
    ck(arb(st(correction)).contains(correction), 'outward_signed_correction')
    finite = arb(old['finite_grid'])+correction
    analytic = sum((arb(v).upper() for v in errors.values()), arb(0))
    complete = finite+arb(0, analytic.upper())
    ck(arb(old['complete_source']).contains(complete), 'new_complete_source_nested_in_previous')
    ck(finite.rad()<arb('1e-289'), 'actual_inherited_finite_radius_preserved')
    out = {'scope':'finite original-phase source only, conditional infinite physical realization',
        'program_sha256':sha(Path(__file__)), 'input_sha256':FIXED,
        'old_source_sha256':sha(ROOT/'r630/refined_source.json'),
        'dependency_sha256':{p:sha(ROOT/p) for p in ['r563/denominator_discrepancy.py', 'r630/recover_carrier.py', 'r501/flattened_laplace.py', 'r501/review/scalar_flatten.py']},
        'bits':3072, 'old_K_bits':472, 'K_bits':480, 'B_bits':496, 'left':M, 'right':old['right'], 'h':'1/90', 'strip_half_width':'3*pi/8',
        'first_j':-M, 'last_j':J, 'nodes':len(rows), 'selected_nodes':rows,
        'correction':st(correction), 'correction_radius':st(correction.rad(),100),
        'finite_grid':st(finite), 'raw_finite_radius':st(finite.rad(),100),
        'complete_source':st(complete), 'serialized_complete_radius':st(arb(st(complete)).rad(),100),
        'error_components':errors, 'analytic_radius':st(analytic,180),
        'complete_tail_mean_contribution_in_coefficient':st(mu*(Knew-Kold)/2,100),
        'source_prefix_budget_bits':496, 'source_interval_prefix_factor':2,
        'right_tail_n0_T':st(n0*(J*h).exp(),100),
        'reverse_conversion_explicit_radius':old['reverse_conversion_explicit_radius'],
        'source_floor_phase_changed':False, 'fixed_T0_changed':False, 'literal_N_changed':False,
        'all_fourteen_prior_allowance_obligations_retained':True, 'new_right_omission_explicit':True,
        'physical_realization_verified':False, 'Lean_acceptance_claimed':False,
        'assertions':dict(COUNT), 'total_assertions':sum(COUNT.values()), 'seconds':time.perf_counter()-start}
    (HERE/'refined_source.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['nodes','last_j','correction','analytic_radius','total_assertions','seconds']},indent=2),flush=True)
    return out

def consume(src):
    ctx.prec = 60000
    inp, sm, native, phy, previous = [read(p) for p in ['r519/input.json','r519/smooth.json','r611/native_child.json','r558/joint_supplier.json','r631/same_cell_descent.json']]
    ck(previous['program_sha256'] == sha(ROOT/'r631/same_cell_descent.py'), 'actual_previous_parent_consumer_binding')
    c = native['centers'][-1]
    q, q0 = int(c['q']), int(c['qprev'])
    U = int(Q(*map(int,c['r']))*q)
    V = (U*q0+1)//q
    B, P, D7, P7 = 5*q+q0, 5*U+V, 34*q+7*q0, 34*U+7*V
    D, p = 107*q+22*q0, 107*U+22*V
    parent = Q(p,D)
    ck(V*q-U*q0 == 1 and P7*B-P*D7 == 1 and D == B+3*D7, 'full_physical_unimodular_chart')
    ck(parent == (U+V*Q(22,107))/(q+q0*Q(22,107)), 'actual_X_22_over_107')
    ck(p*(D-D7)%D == 1, 'actual_physical_modular_inverse')
    ck(len(str(D))==1457 and len(str(((1000*parent+1)/(2001*parent+2)).denominator))==4092, 'unchanged_physical_denominators')
    yc = Q(int(inp['y_num']),int(inp['y_den']))
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    scale = arb(10)**sm['smooth_floor_places']
    ck(sm['smooth_floor_places']==4037, 'original_smooth_floor')
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    analytic = sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
    source = (arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    def level(x):
        d = ab(x-yc)
        dist = abs(d)
        transport = dist*(arb(31)/2-dist.log())
        coord = arb(sm['original_window_coordinate'])+Y*d
        ck(-1<coord<1, 'same_original_physical_window')
        return smooth-source+Y*d+arb(0,green)+arb(0,transport.upper()), transport
    value, transport = level(parent)
    ck(not value.contains(0), 'actual_same_fixed_T0_parent_separated')
    cc = 1-(2*arb.pi()).log()+arb.const_euler()
    delta = 5*arb(D)/Y
    Up = arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-cc-1
    Kp = -2*arb(D).log()+cc+arb(2).log()+delta+1
    window = Up+(2*arb(D)).log()-(Up+Kp).log()
    ck(delta<arb(1)/4 and Up+Kp>1, 'complete_original_straddle_window_domain')
    ck(window>arb('3.81278037525658e4088'), 'actual_original_negative_level_window')
    actual_log = None
    if value<0:
        actual_log = -(-value).log()
        ck(actual_log<window, 'negative_actual_level_outside_exponential_window')
    else:
        ck(value>0, 'positive_actual_parent_level')
    # Reuse the unchanged complete native envelope, not monotonicity of F.
    alpha, theta = Q(P,B), Q(q,B)
    fa, _ = level(alpha)
    Q0 = 4*q+q0
    E2 = 2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo = (-fa.upper()-2*E2)*arb(B)**2/Y
    thi = (-fa.lower()+2*E2)*arb(B)**2/Y
    w = lambda t:(arb(B)+q*t)/(5*arb(B)-q0*t)
    beta_lo, beta_hi = ab(theta)+1/thi, ab(theta)+1/tlo
    v_lo, v_hi = 1/(beta_hi-7),1/(beta_lo-7)
    ck(tlo>0 and 7<beta_lo<beta_hi<8, 'retained_same_reciprocal_cell')
    if value<0:
        ck(3<v_lo<v_hi<4, 'native_band_selects_v_greater_than_three')
    else:
        ck(2<v_lo<v_hi<3, 'native_band_selects_v_less_than_three')
    old_band = read('r630/fixed_seventh_level.json')['native_w_strip']
    ck(w(tlo)>arb(old_band[0]) and w(thi)<arb(old_band[1]), 'refined_native_band_nested')
    out = {'scope':'conditional same-fixed-T0 parent sign and native localization; general pair exclusion unproved',
        'program_sha256':sha(Path(__file__)), 'source_sha256':sha(HERE/'refined_source.json'),
        'supplier_sha256':{p:sha(ROOT/p) for p in ['r519/input.json','r519/smooth.json','r611/native_child.json','r558/joint_supplier.json','r631/same_cell_descent.json']},
        'parent':[str(p),str(D)], 'physical_denominator_digits':1457,'original_H_denominator_digits':4092,
        'same_fixed_T0_level':st(value,180), 'level_bounds':[st(value.lower(),180),st(value.upper(),180)],
        'sign':'negative' if value<0 else 'positive', 'transport_allowance':st(transport,100),'complete_Green_allowance':st(green,100),
        'parent_straddle_log_window_lower':st(window.lower(),100), 'actual_negative_log_inverse_upper':st(actual_log.upper(),100) if actual_log is not None else None,
        'same_alpha_level':st(fa,180), 'native_error_2E2':st(2*E2,100),
        'native_w_strip':[st(w(tlo).lower(),100),st(w(thi).upper(),100)],
        'reciprocal_beta_strip':[st(beta_lo.lower(),100),st(beta_hi.upper(),100)],
        'next_v_strip':[st(v_lo.lower(),100),st(v_hi.upper(),100)],
        'literal_N_changed':False,'fixed_T0_changed':False,'parent_endpoint_roots_conditionally_excluded':True,'parent_strict_straddles_conditionally_excluded':True,
        'same_side_pairs_unresolved':True,'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,'verified_metric_delta':0,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'fixed_parent_level.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ['sign','level_bounds','reciprocal_beta_strip','next_v_strip','total_assertions']},indent=2),flush=True)

if __name__=='__main__':
    consume(acquire())
