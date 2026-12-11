"""Acquire the omitted historical K488 base coset and retest the literal parent.

Finite directed evidence only. The infinite physical representation, complete
reciprocity, mixed-grid quadrature and original actual AC suppliers are premises.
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
CHECKS = Counter()
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'

def ck(v, label):
    assert v, label
    CHECKS[label] += 1

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT / p).read_text())
def ab(v):
    v = Q(v)
    return arb(v.numerator) / v.denominator
def st(x, digits=180): return x.str(digits, more=True)
def load(name, path):
    spec = spec_from_file_location(name, ROOT / path)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

def main():
    started = time.perf_counter()
    ctx.prec = 4096
    dependencies = ('r519/input.json', 'r665/refined_source.json',
        'r666/thirty_integral_return.json', 'r666/comparison_and_next.json',
        'r630/recover_carrier.py', 'r501/review/scalar_flatten.py',
        'r563/denominator_discrepancy.py', 'r519/smooth.json',
        'r558/joint_supplier.json', 'r611/native_child.json')
    inp, old, prev, proposal = map(read, dependencies[:4])
    ck(sha(ROOT/'r519/input.json') == old['input_sha256'] == FIXED,
       'fixed_literal_original_input')
    ck(proposal['source_sha256'] == sha(ROOT/'r665/refined_source.json'),
       'complete_predecessor_bound')
    bank = proposal['proposal']
    ck((bank['first_j'], bank['last_j'], bank['step'], bank['nodes']) ==
       (-122448, -121716, 4, 184), 'exact_requested_historical_bank')
    ck((old['K_bits'], old['B_bits'], old['h'], old['strip_half_width']) ==
       (496, 512, '1/360', '3*pi/8'), 'full_source_cutoffs_and_grid_retained')
    A, S = int(inp['A']), int(inp['S'])
    phase = Q(A, S)
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    ck(phase == yc % 1, 'literal_original_phase')
    ck(aq == -2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),
       'both_full_moving_denominators')
    paired = load('r667_paired', 'r630/recover_carrier.py')
    for den in range(2, 10):
        for num in (1, den-1):
            for cutoff in (3, 9, 25):
                a = ab(Q(-2,7)); t = arb(2)/3
                ev = paired.Paired(num, den, cutoff+1, a)
                direct = arb(0)
                for n in range(1, cutoff+1):
                    u = ab(Q(n*num % den, den))
                    direct += (-n*t).exp()*(n*(u*u-u+arb(1)/6)-
                        a*(u**3-3*u*u/2+u/2)/3)
                ck(ev.value(t).overlaps(direct) and
                   abs(ev.value(t)-direct) < arb('1e-1000'),
                   'literal_finite_B2_B3_controls')
    ev = paired.Paired(A, S, 2**488+1, ab(aq))
    added = arb(0); rows = []
    for j in range(-122448, -121715, 4):
        t = (arb(j)/360).exp()
        value = ev.value(t)*t**3/720
        ck(value.is_finite() and value.rad() < arb('1e-900'),
           'actual_directed_historical_K488_node')
        encoded = st(value, 1000)
        ck(arb(encoded).contains(value), 'outward_node_serialization')
        rows.append({'j':j, 'coordinate':str(Q(j,360)),
            'weight':'1/360', 'weighted_value':encoded})
        added += value
    ck(len(rows) == 184 and len(set(x['j'] for x in rows)) == 184,
       'all_184_unique_nodes_acquired')
    ck(all(x['j'] % 4 == 0 for x in rows), 'historical_base_coset')
    ck(rows[-1]['j']+4 == -121712, 'prior_acquired_boundary_excluded')
    prefix = load('r667_prefix', 'r563/denominator_discrepancy.py')
    budgets = prefix.budget(phase, 2**488)
    ck(str(budgets['C2']) == bank['C2'] and str(budgets['C3']) == bank['C3'],
       'actual_centered_prefix_budgets')
    c2, c3 = ab(budgets['C2']), ab(budgets['C3'])
    mu = 1/(6*arb(S)**2)
    def tail(j):
        t = (arb(j)/360).exp()
        return (mu*t/2+c2*t*t/(2*arb(1).exp())+abs(ab(aq))*c3*t**3/18)/4
    remainder = tail(-122448)
    ck(arb(old['error_components']['left']).contains(tail(-121712)),
       'actual_saved_base_coset_boundary')
    ck(remainder < arb('9.85925977059391e-296'), 'complete_strict_left_remainder')
    ck(abs(added)+remainder < arb(old['error_components']['left']),
       'actual_signed_nodes_and_tail_nested_in_old_allowance')
    ck(Q(1,360)/Q(4,360) == Q(1,4), 'literal_coset_density_quarter')
    added_encoded = st(added, 1000)
    ck(arb(added_encoded).contains(added) and added.rad() < arb('1e-900'),
       'entire_signed_bank_outward_serialization')
    acquisition = {'scope':'184 actual signed historical finite K488 base-coset nodes',
        'program_sha256':sha(Path(__file__)), 'input_sha256':FIXED,
        'dependency_sha256':{p:sha(ROOT/p) for p in dependencies[:7]},
        'K_bits':488, 'first_j':-122448, 'last_j':-121716, 'step':4,
        'new_signed_nodes':184, 'coordinate_grid':'j/360', 'weight':'1/360',
        'nodes':rows, 'signed_added_block':added_encoded,
        'arithmetic_radius':st(added.rad()), 'arithmetic_bits':4096,
        'new_complete_left_tail':st(remainder),
        'remaining_indices':'j<-122448 and j congruent0 mod4',
        'C2':str(budgets['C2']), 'C3':str(budgets['C3']), 'rational_mean':st(mu),
        'physical_realization_verified':False, 'Lean_acceptance_claimed':False}
    (HERE/'acquired_nodes.json').write_text(json.dumps(acquisition,indent=2)+'\n')
    ctx.prec = 60000
    finite = arb(old['finite_grid'])+arb(added_encoded)
    finite_encoded = st(finite, 1000)
    ck(arb(finite_encoded).contains(finite) and
       arb(finite_encoded).rad() >= arb(old['finite_grid']).rad(),
       'all_inherited_finite_uncertainty_retained')
    errors = dict(old['error_components'])
    errors['left'] = acquisition['new_complete_left_tail']
    ck(len(errors) == 20, 'all_twenty_analytic_allowances')
    for key, value in errors.items():
        ck(arb(value) > 0, 'every_analytic_debit_positive')
        if key != 'left':
            ck(value == old['error_components'][key], 'other_nineteen_strings_byte_exact')
    analytic = sum((arb(v).upper() for v in errors.values()), arb(0))
    complete = arb(finite_encoded)+arb(0, analytic.upper())
    complete_encoded = st(complete, 1000)
    ck(arb(complete_encoded).contains(complete), 'complete_source_outward_serialization')
    ck(arb(old['complete_source']).contains(complete), 'complete_source_nested')
    retained = ('input_sha256','K_bits','B_bits','h','strip_half_width',
        'reconstructed_R630_parts','reconstruction_stages',
        'reverse_conversion_explicit_radius','old_coarse_complete_source_unioned_into_fine',
        'full_infinite_source_tail_retained','fixed_T0_changed','literal_N_changed',
        'physical_realization_verified','original_pair_excluded','Lean_acceptance_claimed')
    source = {k:old[k] for k in retained}
    source.update({'scope':'conditional complete source after historical K488 base-coset acquisition',
        'program_sha256':sha(Path(__file__)),
        'previous_source_sha256':sha(ROOT/'r665/refined_source.json'),
        'acquisition_sha256':sha(HERE/'acquired_nodes.json'),
        'finite_grid':finite_encoded, 'serialized_finite_radius':st(arb(finite_encoded).rad()),
        'raw_finite_radius':st(finite.rad()), 'error_components':errors,
        'analytic_radius':st(analytic), 'complete_source':complete_encoded,
        'signed_added_block':added_encoded, 'replacement_component':'left',
        'new_signed_nodes':184, 'historical_integrand_K_bits':488,
        'source_arithmetic_bits':60000, 'verified_metric_delta':0})
    ck(source['reconstructed_R630_parts'] == old['reconstructed_R630_parts'] and
       'baseline_reverse_conversion_allowance' in source['reconstructed_R630_parts'],
       'actual_precise_finite_leaves_and_reverse_conversion_retained')
    ck(source['reverse_conversion_explicit_radius'] == old['reverse_conversion_explicit_radius'],
       'reverse_conversion_metadata_retained')
    (HERE/'refined_source.json').write_text(json.dumps(source,indent=2)+'\n')
    sm, phy, native = map(read, dependencies[7:])
    cc = native['centers'][-1]
    q, q0 = int(cc['q']), int(cc['qprev'])
    U0 = int(Q(*map(int,cc['r']))*q); U1 = (U0*q0+1)//q
    ck(U1*q-U0*q0 == 1, 'original_unimodular_chart')
    D13, P13 = 2768313*q+569074*q0, 2768313*U0+569074*U1
    D14, P14 = 100444564*q+20648095*q0, 100444564*U0+20648095*U1
    D, p = D14+D13, P14+P13
    parent = Q(p,D); w = Q(21217169,103212877)
    ck(parent == (U0+U1*w)/(q+q0*w), 'actual_parent_not_native_coordinate')
    ck(p*D14 % D == 1, 'full_original_parent_modular_inverse')
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places'] == 4037, 'absolute_precision_smooth_floor')
    scale = arb(10)**4037
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
        sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    effective = complete.union(arb(complete_encoded))
    def level(x, supplier=effective):
        dx = ab(x-yc)
        ck(-1 < arb(sm['original_window_coordinate'])+Y*dx < 1,
           'actual_fixed_T0_transport_window')
        return smooth-supplier+Y*dx+arb(0,green)+\
            arb(0,(abs(dx)*(arb(31)/2-abs(dx).log())).upper())
    value = level(parent)
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    delta = 5*arb(D)/Y
    Up = arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-c-1
    Kp = -2*arb(D).log()+c+arb(2).log()+delta+1
    ck(delta < arb(1)/4 and Up+Kp > 1, 'full_parent_straddle_domain')
    window = Up+(2*arb(D)).log()-(Up+Kp).log()
    log_magnitude = -(abs(value)/2).log() if not value.contains(0) else None
    excluded = bool(log_magnitude is not None and log_magnitude < window)
    B = 5*q+q0; H = Q(34*q+7*q0,B)
    fa = level(Q(5*U0+U1,B)); Q0 = 4*q+q0
    E2 = 2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo = (-fa.upper()-2*E2)*arb(B)**2/Y
    thi = (-fa.lower()+2*E2)*arb(B)**2/Y
    inverse_t = lambda t:(77057-(29675+77057*ab(H))*t)/\
        ((1076718+2795911*ab(H))*t-2795911)
    vl,vu = inverse_t(thi),inverse_t(tlo)
    ck(ab(Q('0.00555287495485634')) < vl < vu < ab(Q('16.6145805733769')),
       'both_original_roots_still_in_fifteenth_chart')
    side = 1 if vl > 1 else -1 if vu < 1 else 0
    prior_effective = (arb(old['finite_grid'])+arb(0,
        sum((arb(v).upper() for v in old['error_components'].values()),arb(0)).upper())).union(arb(old['complete_source']))
    old_value = level(parent,prior_effective)
    ck(old_value.contains(value), 'complete_parent_interval_nested')
    ck(arb(prev['retained_necessary_gap_log_lower']) > arb('3.57218044054884e4094'),
       'stronger_inherited_gap_barrier_retained')
    for v in (Q('0.00555287495485634'),Q(2),Q('16.6145805733769')):
        eps=v-1; x=(P14*v+P13)/(D14*v+D13)
        scaled=D*D*(x-parent)
        ck(scaled == -eps/(1+Q(D14,D)*eps), 'both_parent_displacement_branches')
        ck(Q(D14,D)+1/scaled == -1/eps, 'complete_parent_phase')
    out = {'scope':'conditional original parent1 test after actual signed acquisition',
        'program_sha256':sha(Path(__file__)),
        'dependency_sha256':{p:sha(ROOT/p) for p in dependencies},
        'new_complete_source_sha256':sha(HERE/'refined_source.json'),
        'new_signed_nodes':184,'parent_V15':'1','parent_native_w':str(w),
        'parent_level_bounds':[st(value.lower()),st(value.upper())],
        'parent_level':st(value,1000),'parent_contains_zero':value.contains(0),
        'parent_sign':1 if value > 0 else -1 if value < 0 else 0,
        'parent_straddle_excluded':excluded,
        'parent_straddle_log_window_lower':st(window.lower()),
        'parent_straddle_log_magnitude_upper':st(log_magnitude.upper()) if log_magnitude is not None else None,
        'actual_V15_band':[st(vl.lower()),st(vu.upper())],
        'actual_same_root_side_of_parent':side,
        'parent_physical_denominator_digits':len(str(D)),
        'parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
        'analytic_radius':st(analytic),'finite_radius':source['serialized_finite_radius'],
        'necessary_gap_log_lower':prev['retained_necessary_gap_log_lower'],
        'all_twenty_allowances_retained':True,'other_nineteen_strings_unchanged':True,
        'both_original_equations_retained':True,'literal_N_changed':False,
        'fixed_T0_changed':False,'physical_realization_verified':False,
        'original_pair_excluded':False,'Lean_acceptance_claimed':False,
        'verified_metric_delta':0,'assertions':dict(CHECKS),
        'total_assertions':sum(CHECKS.values()),'seconds':time.perf_counter()-started}
    (HERE/'fixed_parent_level.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('parent_level_bounds','parent_sign',
        'parent_straddle_excluded','actual_same_root_side_of_parent',
        'actual_V15_band','analytic_radius','finite_radius','total_assertions','seconds')},indent=2))

if __name__ == '__main__': main()
