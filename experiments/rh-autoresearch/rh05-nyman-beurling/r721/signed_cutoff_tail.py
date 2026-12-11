"""Complete signed K432-to-K440 tail with the unchanged physical consumer.

Exact and directed finite calculations support a conditional written argument.
All-prefix and physical realization premises remain uncompiled.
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
C = Counter()
KEY = 'omitted_r602_cutoff_increment'
SECOND_PRIOR_KEY = 'omitted_r608_cutoff_increment'
PREVIOUS_KEY = 'omitted_r632_cutoff_increment'
INPUT_SHA = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
SOURCE_SHA = '32a082d750023cbbe68969dafd889afdeb5eb544c62ae4901c9532897b1da897'

def ck(v, k):
    assert v, k
    C[k] += 1

def read(p): return json.loads((ROOT/p).read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator

def st(x, digits=180): return x.str(digits, more=True)
def load(name, p):
    spec = spec_from_file_location(name, ROOT/p)
    obj = module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj

def complete_bounds(D, n0, T, h, w):
    """T is acquired; the geometric majorant starts at T exp(h)."""
    ck(n0*T > 3, 'complete_monotone_log_grid_domain')
    nxt = T*h.exp()
    q = (3*h-n0*nxt*h.expm1()).exp()
    ck(0 < q < 1, 'strict_next_node_geometric_ratio')
    integral = w/h*D*(-n0*T).exp()*(T*T+2*T/n0+2/arb(n0)**2)
    geometric = w*D*n0*nxt**3*(-n0*nxt).exp()/(1-q)
    return integral, geometric, q

def main():
    start = time.perf_counter()
    ctx.prec = 3072
    inp, src, historic = read('r519/input.json'), read('r696/refined_source.json'), read('r654/refined_source.json')
    ck(sha(ROOT/'r519/input.json') == INPUT_SHA == src['input_sha256'], 'fixed_original_input')
    ck(sha(ROOT/'r696/refined_source.json') == SOURCE_SHA, 'fixed_complete_source')
    stage = historic['stages'][KEY]
    K, L, J, H = 2**432, 2**440, -26542, 32
    h, w, n0 = arb(1)/90, arb(1)/360, K+1
    ck((stage['old_bits'], stage['new_bits'], stage['last_j'], stage['remaining_indices']) ==
       (432, 440, J, 'j>-26542'), 'actual_latest_acquired_historical_endpoint')
    ck(stage['complete_residual'] == src['error_components'][KEY], 'exact_historical_component_retained')
    ck((src['K_bits'], src['B_bits'], src['h']) == (496, 512, '1/360'), 'global_cutoffs_remain_separate')
    A, S = int(inp['A']), int(inp['S'])
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    ck(yc % 1 == Q(A, S), 'same_original_source_phase')
    ck(aq == -2*(1/(yc+Q(1, 1000))+1/(yc+Q(2, 2001))), 'both_full_physical_coefficient_denominators')
    disc = load('r721_discrepancy', 'r563/denominator_discrepancy.py')
    budget = disc.budget(Q(A, S), L)
    ck(str(budget['C2']) == stage['C2'] and str(budget['C3']) == stage['C3'], 'source_specific_exact_prefix_budget')
    mu = Q(1, 6*S*S)
    Dq = budget['C2']+mu*(L-K)/2+abs(aq)*budget['C3']/(3*n0)
    ck(mu*(L-K)/2 > 0, 'positive_rational_mean_kept')
    D, a = ab(Dq), ab(aq)
    T = (J*h).exp()
    oldcap = complete_bounds(D, n0, T, h, w)[0]
    ck(arb(src['error_components'][KEY]).contains(oldcap), 'old_complete_quarter_weight_cap_reproduced')
    pair = load('r721_paired', 'r630/recover_carrier.py')
    jet = load('r721_jet', 'r501/flattened_laplace.py')
    ev = {N: pair.Paired(A, S, N+1, a) for N in [K, L]}
    jets = {N: jet.Evaluator(N+1, A, S) for N in [K, L]}
    head, nodes, diagnostics = arb(0), [], {}
    for k in range(1, H+1):
        j = J+k
        t = (j*h).exp()
        value = (ev[L].value(t)-ev[K].value(t))*w*t**3/2
        other = (jet.extract(jets[L].flattened(t), a)-jet.extract(jets[K].flattened(t), a))*w*t**3/2
        ck(value.overlaps(other) and abs(value-other) < arb('1e-450'), 'every_signed_head_node_seven_jet_crosscheck')
        ck(value.rad() < arb('1e-700'), 'directed_native_node_precision')
        ck(abs(value) < w*D*n0*t**3*(-n0*t).exp(), 'native_head_inside_complete_node_envelope')
        text = st(value, 500)
        ck(arb(text).contains(value), 'outward_signed_node_serialization')
        nodes.append({'j': j, 'coordinate': str(Q(j, 90)), 'weight': '1/360', 'value': text})
        head += value
        integ, geom, qratio = complete_bounds(D, n0, t, h, w)
        ck(geom < integ, 'discrete_geometric_cap_stronger_at_every_head')
        if k in [1, 16, 32]:
            diagnostics[str(k)] = {'signed_head': st(head), 'integral_cap': st(integ),
                'geometric_cap': st(geom), 'ratio': st(qratio)}
    ck(len(nodes) == H and nodes[0]['j'] == -26541 and nodes[-1]['j'] == -26510,
       'strict_unacquired_head_indices_exactly_once')
    radius = min(integ.upper(), geom.upper())
    cut = head+arb(0, radius)
    ck((cut > 0 or cut < 0) and abs(cut) < oldcap, 'complete_signed_cutoff_tail_has_strict_sign_and_nested')

    # Retain all three previous signed tails and every other occurrence verbatim.
    ctx.prec = 60000
    left, prior, previous = read('r718/signed_left_laplace.json'), read('r719/signed_cutoff_tail.json'), read('r720/signed_cutoff_tail.json')
    for d in [left, prior, previous]:
        for p, digest in d['dependency_sha256'].items():
            ck(sha(ROOT/p) == digest, 'prior_signed_tail_dependencies_still_fixed')
    errors = dict(src['error_components'])
    ck(errors == left['all_twenty_error_components'] == previous['all_twenty_original_components'] and len(errors) == 20,
       'all_twenty_original_occurrences_accounted')
    remaining = {key: value for key, value in errors.items() if key not in ['left', KEY, PREVIOUS_KEY, SECOND_PRIOR_KEY]}
    ck(len(remaining) == 16 and all(arb(v) > 0 for v in remaining.values()), 'sixteen_other_allowances_verbatim')
    Lcenter, Lradius = arb(left['signed_polynomial']), arb(left['complete_Taylor_remainder']).upper()
    Pcenter, Pradius = arb(prior['signed_head']), arb(prior['geometric_remainder']).upper()
    Bcenter, Bradius = arb(previous['signed_head']), arb(previous['geometric_remainder']).upper()
    other17 = sum((arb(v).upper() for key, v in errors.items() if key not in ['left', PREVIOUS_KEY, SECOND_PRIOR_KEY]), arb(0))
    other16 = sum((arb(v).upper() for v in remaining.values()), arb(0))
    finite = arb(src['finite_grid'])
    previous_source = finite+Lcenter+Pcenter+Bcenter+arb(0, (other17+Lradius+Pradius+Bradius).upper())
    new_source = finite+Lcenter+Pcenter+Bcenter+head+arb(0, (other16+Lradius+Pradius+Bradius+radius).upper())
    ck(previous_source.contains(new_source), 'complete_source_refinement_with_every_error_charged')
    phy, sm, native = read('r558/joint_supplier.json'), read('r519/smooth.json'), read('r611/native_child.json')
    cc = native['centers'][-1]
    q, q0 = int(cc['q']), int(cc['qprev'])
    U0 = int(Q(*map(int, cc['r']))*q)
    U1 = (U0*q0+1)//q
    D13, P13 = 2768313*q+569074*q0, 2768313*U0+569074*U1
    D60, P60 = 166884076*q+34305871*q0, 166884076*U0+34305871*U1
    parent = Q(P60+P13, D60+D13)
    wn = Q(34874945, 169652389)
    ck(parent == (U0+U1*wn)/(q+q0*wn), 'unchanged_original_shift60_u1_parent')
    ck(U1*q-U0*q0 == 1 and P60*D13-P13*D60 == -1, 'full_negative_orientation_denominator_identity')
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    d = ab(parent-yc)
    ck(-1 < arb(sm['original_window_coordinate'])+Y*d < 1, 'unchanged_physical_window')
    ck(sm['smooth_floor_places'] == 4037, 'entire_smooth_floor_retained')
    scale = arb(10)**4037
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in sm['Green_error_components']), arb(0)).upper())
    transport = abs(d)*(arb(31)/2-abs(d).log())
    level = lambda ss: smooth-ss+Y*d+arb(0, green)+arb(0, transport.upper())
    previous_value, value = level(previous_source), level(new_source)
    for endpoint, saved in zip([previous_value.lower(), previous_value.upper()], previous['complete_parent_level_bounds']):
        ck(abs(endpoint-arb(saved)) < arb('1e-470'), 'round720_complete_parent_reproduced')
    ck(previous_value.contains(value), 'nested_complete_point_enclosure')
    ck(value < 0, 'unchanged_physical_u1_point_strictly_negative')
    Harg = (1000*parent+1)/(2001*parent+2)
    ck((len(str(parent.denominator)), len(str(Harg.denominator))) == (1464, 4099), 'literal_full_physical_denominators')
    out = {'scope': 'conditional complete signed historical K432-to-K440 strict cutoff tail',
        'program_sha256': sha(Path(__file__)),
        'dependency_sha256': {p: sha(ROOT/p) for p in ['r519/input.json', 'r654/refined_source.json',
            'r696/refined_source.json', 'r563/denominator_discrepancy.py', 'r630/recover_carrier.py',
            'r501/flattened_laplace.py', 'r501/review/scalar_flatten.py', 'r718/signed_left_laplace.json',
            'r719/signed_cutoff_tail.json', 'r720/signed_cutoff_tail.json', 'r519/smooth.json', 'r558/joint_supplier.json', 'r611/native_child.json']},
        'component': KEY, 'old_bits': 432, 'new_bits': 440, 'global_bits': [496, 512],
        'already_acquired_j': J, 'head_terms': H, 'first_head_j': J+1, 'last_head_j': J+H,
        'first_strict_remaining_j': J+H+1, 'coordinate_spacing': '1/90', 'weight': '1/360',
        'prefix_C2': str(budget['C2']), 'prefix_C3': str(budget['C3']), 'mean': str(mu),
        'D': str(Dq), 'signed_head': st(head, 500), 'nodes': nodes, 'head_diagnostics': diagnostics,
        'integral_remainder': st(integ), 'geometric_remainder': st(geom),
        'strict_next_node_ratio': st(qratio), 'complete_signed_cutoff_bounds': [st(cut.lower()), st(cut.upper())],
        'old_cutoff_cap': errors[KEY], 'all_twenty_original_components': errors,
        'sixteen_untargeted_components': remaining,
        'left_center_retained': left['signed_polynomial'], 'left_radius_retained': left['complete_Taylor_remainder'],
        'r632_center_retained': prior['signed_head'], 'r632_radius_retained': prior['geometric_remainder'],
        'r608_center_retained': previous['signed_head'], 'r608_radius_retained': previous['geometric_remainder'],
        'unchanged_finite_grid_sha256': hashlib.sha256(src['finite_grid'].encode()).hexdigest(),
        'finite_radius_retained': src['serialized_finite_radius'],
        'reverse_conversion_explicit_radius_retained': src['reverse_conversion_explicit_radius'],
        'complete_analytic_radius': st(other16+Lradius+Pradius+Bradius+radius),
        'previous_parent_level_bounds': [st(previous_value.lower()), st(previous_value.upper())],
        'complete_parent_level_bounds': [st(value.lower()), st(value.upper())],
        'parent_interval_width_ratio': st((value.upper()-value.lower())/(previous_value.upper()-previous_value.lower())),
        'physical_parent_native_w': str(wn), 'physical_denominator_digits': [1464, 4099],
        'both_original_equations_retained': True, 'literal_N': 'ceil(1/(2Delta))',
        'both_anchored_errors_retained': True, 'retained_gap_barrier': left['retained_gap_barrier'],
        'shift61_used': False, 'u1_point_strictly_negative': True, 'whole_region_excluded': False, 'original_parent_excluded': False, 'original_pair_excluded': False,
        'Lean_acceptance_claimed': False, 'physical_realization_verified': False,
        'assertions': dict(C), 'total_assertions': sum(C.values()), 'seconds': time.perf_counter()-start}
    (HERE/'signed_cutoff_tail.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k: out[k] for k in ['signed_head', 'geometric_remainder',
        'complete_signed_cutoff_bounds', 'complete_parent_level_bounds', 'parent_interval_width_ratio',
        'total_assertions', 'seconds']}, indent=2), flush=True)

if __name__ == '__main__': main()
