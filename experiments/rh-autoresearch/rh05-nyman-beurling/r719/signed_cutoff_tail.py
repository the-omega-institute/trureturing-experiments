"""Complete signed historical cutoff tail and unchanged physical-parent consumer.

Finite Arb calculations support a conditional written argument. All-prefix
and physical-source realization premises, and Lean acceptance, remain open.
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
KEY = 'omitted_r632_cutoff_increment'
INPUT_SHA = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
SOURCE_SHA = '32a082d750023cbbe68969dafd889afdeb5eb544c62ae4901c9532897b1da897'

def ck(value, name):
    assert value, name
    C[name] += 1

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

def bounds(D, n0, T, h, w):
    """Strictly after acquired T: integral and next-node geometric caps."""
    ck(n0*T > 3, 'complete_monotone_log_grid_domain')
    nxt = T*h.exp()
    q = (3*h-n0*nxt*h.expm1()).exp()
    ck(0 < q < 1, 'strict_next_node_geometric_ratio')
    integral = w/h*D*(-n0*T).exp()*(T*T+2*T/n0+2/arb(n0)**2)
    geometric = w*D*n0*nxt**3*(-n0*nxt).exp()/(1-q)
    return integral, geometric, q

def small_checks(pair):
    ctx.prec = 512
    for S in range(2, 11):
        for A in range(1, S):
            for K, L in [(1, 5), (3, 9)]:
                mu, centered2, prefix3 = Q(1, 6*S*S), Q(0), Q(0)
                C2 = C3 = Q(0)
                b, c = {}, {}
                for n in range(1, L+1):
                    u = Q(n*A % S, S)
                    b[n], c[n] = u*u-u+Q(1, 6), u**3-Q(3, 2)*u*u+u/2
                    centered2 += b[n]-mu
                    prefix3 += c[n]
                    C2, C3 = max(C2, abs(centered2)), max(C3, abs(prefix3))
                for aq in [Q(-2, 3), Q(1, 2)]:
                    aa, h, w, n0 = ab(aq), arb(1)/9, arb(1)/36, K+1
                    D = ab(C2+mu*(L-K)/2+abs(aq)*C3/(3*n0))
                    ev = {N: pair.Paired(A, S, N+1, aa) for N in [K, L]}
                    T = arb(4)/n0
                    literal_tail = arb(0)
                    integ, geom, q = bounds(D, n0, T, h, w)
                    for k in range(1, 31):
                        t = T*(k*h).exp()
                        literal = sum((ab(n*b[n]-aq*c[n]/3)*(-n*t).exp()
                                       for n in range(K+1, L+1)), arb(0))*w*t**3/2
                        if k <= 3:
                            val = (ev[L].value(t)-ev[K].value(t))*w*t**3/2
                            ck(val.overlaps(literal) and abs(val-literal) < arb('1e-100'),
                               'paired_cutoff_matches_literal_finite_Bernoulli_sum')
                        g = w*D*n0*t**3*(-n0*t).exp()
                        ck(abs(literal) <= g, 'prefix_budget_terminal_inclusive_node_envelope')
                        if k > 1:
                            ck(g.overlaps(previous*q) if k == 2 else g < previous*q,
                               'global_ratio_from_strict_first_node')
                        previous = g
                        literal_tail += literal
                    # The computed diagnostic is not substituted for an infinite tail.
                    last = T*(30*h).exp()
                    rest = bounds(D, n0, last, h, w)[0]
                    ck(abs(literal_tail)+rest < integ and abs(literal_tail)+rest < geom,
                       'literal_finite_head_with_complete_remaining_tail')

def main():
    start = time.perf_counter()
    pair = load('r719_paired', 'r630/recover_carrier.py')
    small_checks(pair)
    ctx.prec = 3072
    inp, src, historic = read('r519/input.json'), read('r696/refined_source.json'), read('r654/refined_source.json')
    ck(sha(ROOT/'r519/input.json') == INPUT_SHA == src['input_sha256'], 'fixed_original_input')
    ck(sha(ROOT/'r696/refined_source.json') == SOURCE_SHA, 'fixed_complete_source')
    stage = historic['stages'][KEY]
    K, L, J, H = 2**472, 2**480, -29125, 32
    h, w, n0 = arb(1)/90, arb(1)/360, K+1
    ck((stage['old_bits'], stage['new_bits'], stage['last_j']) == (472, 480, J),
       'actual_latest_acquired_historical_endpoint')
    ck(stage['complete_residual'] == src['error_components'][KEY], 'exact_historical_component_retained')
    ck((src['K_bits'], src['B_bits'], src['h']) == (496, 512, '1/360'), 'global_cutoffs_remain_separate')
    A, S = int(inp['A']), int(inp['S'])
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    aq = Q(int(inp['a_num']), int(inp['a_den']))
    ck(yc % 1 == Q(A, S), 'same_original_source_phase')
    ck(aq == -2*(1/(yc+Q(1, 1000))+1/(yc+Q(2, 2001))), 'both_full_physical_coefficient_denominators')
    disc = load('r719_discrepancy', 'r563/denominator_discrepancy.py')
    budget = disc.budget(Q(A, S), L)
    ck(str(budget['C2']) == stage['C2'] and str(budget['C3']) == stage['C3'], 'source_specific_exact_prefix_budget')
    mu = Q(1, 6*S*S)
    Dq = budget['C2']+mu*(L-K)/2+abs(aq)*budget['C3']/(3*n0)
    D, a = ab(Dq), ab(aq)
    T = (J*h).exp()
    oldcap = bounds(D, n0, T, h, w)[0]
    ck(arb(src['error_components'][KEY]).contains(oldcap), 'old_complete_quarter_weight_cap_reproduced')
    ev = {N: pair.Paired(A, S, N+1, a) for N in [K, L]}
    jet = load('r719_jet', 'r501/flattened_laplace.py')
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
        integ, geom, qratio = bounds(D, n0, t, h, w)
        ck(geom < integ, 'discrete_geometric_cap_stronger_at_every_head')
        if k in [1, 16, 32]:
            diagnostics[str(k)] = {'signed_head': st(head), 'integral_cap': st(integ),
                'geometric_cap': st(geom), 'ratio': st(qratio)}
    ck(len(nodes) == H and nodes[0]['j'] == J+1 and nodes[-1]['j'] == J+H,
       'strict_unacquired_head_indices_exactly_once')
    cut = head+arb(0, geom.upper())
    ck(0 < cut and abs(cut) < oldcap, 'complete_signed_cutoff_tail_strictly_positive_and_nested')

    # The previous signed left enclosure is consumed without recomputation or weakening.
    ctx.prec = 60000
    left = read('r718/signed_left_laplace.json')
    for p, digest in left['dependency_sha256'].items():
        ck(sha(ROOT/p) == digest, 'signed_left_dependencies_still_fixed')
    errors = dict(src['error_components'])
    ck(errors == left['all_twenty_error_components'] and len(errors) == 20, 'all_twenty_original_occurrences_accounted')
    remaining = {key: value for key, value in errors.items() if key not in ['left', KEY]}
    ck(len(remaining) == 18 and all(arb(v) > 0 for v in remaining.values()), 'eighteen_other_allowances_verbatim')
    Lcenter, Lradius = arb(left['signed_polynomial']), arb(left['complete_Taylor_remainder']).upper()
    other19 = sum((arb(v).upper() for key, v in errors.items() if key != 'left'), arb(0))
    other18 = sum((arb(v).upper() for v in remaining.values()), arb(0))
    finite = arb(src['finite_grid'])
    previous_source = finite+Lcenter+arb(0, (other19+Lradius).upper())
    new_source = finite+Lcenter+head+arb(0, (other18+Lradius+geom.upper()).upper())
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
    previous, value = level(previous_source), level(new_source)
    for endpoint, saved in zip([previous.lower(), previous.upper()], left['complete_parent_level_bounds']):
        ck(abs(endpoint-arb(saved)) < arb('1e-470'), 'round718_complete_parent_independently_reproduced')
    ck(previous.contains(value) and value.contains(0), 'nested_complete_parent_still_unresolved')
    Harg = (1000*parent+1)/(2001*parent+2)
    ck((len(str(parent.denominator)), len(str(Harg.denominator))) == (1464, 4099), 'literal_full_physical_denominators')
    out = {'scope': 'conditional complete signed historical K472-to-K480 strict cutoff tail',
        'program_sha256': sha(Path(__file__)),
        'dependency_sha256': {p: sha(ROOT/p) for p in ['r519/input.json', 'r654/refined_source.json',
            'r696/refined_source.json', 'r563/denominator_discrepancy.py', 'r630/recover_carrier.py',
            'r501/flattened_laplace.py', 'r501/review/scalar_flatten.py', 'r718/signed_left_laplace.json',
            'r519/smooth.json', 'r558/joint_supplier.json', 'r611/native_child.json']},
        'component': KEY, 'old_bits': 472, 'new_bits': 480, 'global_bits': [496, 512],
        'already_acquired_j': J, 'head_terms': H, 'first_head_j': J+1, 'last_head_j': J+H,
        'first_strict_remaining_j': J+H+1, 'coordinate_spacing': '1/90', 'weight': '1/360',
        'prefix_C2': str(budget['C2']), 'prefix_C3': str(budget['C3']), 'mean': str(mu),
        'D': str(Dq), 'signed_head': st(head, 500), 'nodes': nodes, 'head_diagnostics': diagnostics,
        'integral_remainder': st(integ), 'geometric_remainder': st(geom),
        'strict_next_node_ratio': st(qratio), 'complete_signed_cutoff_bounds': [st(cut.lower()), st(cut.upper())],
        'old_cutoff_cap': errors[KEY], 'all_twenty_original_components': errors,
        'eighteen_untargeted_components': remaining,
        'left_center_retained': left['signed_polynomial'], 'left_radius_retained': left['complete_Taylor_remainder'],
        'unchanged_finite_grid_sha256': hashlib.sha256(src['finite_grid'].encode()).hexdigest(),
        'finite_radius_retained': src['serialized_finite_radius'],
        'reverse_conversion_explicit_radius_retained': src['reverse_conversion_explicit_radius'],
        'complete_analytic_radius': st(other18+Lradius+geom.upper()),
        'previous_parent_level_bounds': [st(previous.lower()), st(previous.upper())],
        'complete_parent_level_bounds': [st(value.lower()), st(value.upper())],
        'parent_interval_width_ratio': st((value.upper()-value.lower())/(previous.upper()-previous.lower())),
        'physical_parent_native_w': str(wn), 'physical_denominator_digits': [1464, 4099],
        'both_original_equations_retained': True, 'literal_N': 'ceil(1/(2Delta))',
        'both_anchored_errors_retained': True, 'retained_gap_barrier': left['retained_gap_barrier'],
        'shift61_used': False, 'original_parent_excluded': False, 'original_pair_excluded': False,
        'Lean_acceptance_claimed': False, 'physical_realization_verified': False,
        'assertions': dict(C), 'total_assertions': sum(C.values()), 'seconds': time.perf_counter()-start}
    (HERE/'signed_cutoff_tail.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k: v for k, v in out.items() if k in ['signed_head', 'geometric_remainder',
        'complete_signed_cutoff_bounds', 'complete_parent_level_bounds', 'parent_interval_width_ratio',
        'total_assertions', 'seconds']}, indent=2))

if __name__ == '__main__': main()
