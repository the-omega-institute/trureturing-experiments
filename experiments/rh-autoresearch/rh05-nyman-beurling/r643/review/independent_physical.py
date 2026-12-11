"""Independent complete fine-source, native sample and physical reconsumption.

Requires the completed r643 source. The independent half-grid derivation was
executed before access to the owner source. All claims remain conditional on
the inherited infinite physical reconstruction; no Lean acceptance is claimed.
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
ROOT = HERE.parent.parent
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
    spec = spec_from_file_location(name, ROOT/path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def bank_check(src):
    ctx.prec = 3072
    old = read('r641/refined_source.json')
    ref = read('r643/review/independent_half_grid.json')
    inp = read('r519/input.json')
    ck(ref['program_sha256'] == sha(HERE/'independent_half_grid.py'),
       'independent_first_executed_program_bound')
    ck(src['input_sha256'] == FIXED == sha(ROOT/'r519/input.json'),
       'literal_original_input_bound')
    ck(src['previous_source_sha256'] == sha(ROOT/'r641/refined_source.json') == ref['coarse_source_sha256'],
       'same_original_coarse_source')
    ck(src['program_sha256'] == sha(ROOT/'r643/interlaced_source.py'),
       'completed_owner_program_bound')
    ck(src['old_coarse_complete_source_unioned_into_fine'] is False,
       'no_obsolete_coarse_union')
    ck((src['K_bits'], src['B_bits'], src['h'], src['left'], src['right'])
       == (488, 504, '1/180', 60312, 1176), 'same_literal_interlaced_source')
    ck(set(src['error_components']) == set(ref['error_components']),
       'independent_complete_eighteen_component_set')
    for name, expected in ref['error_components'].items():
        ck(arb(expected).overlaps(arb(src['error_components'][name])) and arb(src['error_components'][name]) > 0,
           'every_independent_analytic_debit_agrees')
    ck(src['error_components']['source'] == old['error_components']['source'],
       'full_infinite_source_tail_byte_exact')
    analytic = sum((arb(v).upper() for v in src['error_components'].values()), arb(0))
    ck(arb(src['analytic_radius']).contains(analytic), 'complete_serialized_analytic_radius')
    A, S = int(inp['A']), int(inp['S'])
    aa = ab(Q(int(inp['a_num']), int(inp['a_den'])))
    jets = load('ind643_all_samples_jet', 'r501/flattened_laplace.py')
    full = jets.Evaluator(2**488+1, A, S)
    blocks, weighted_sums, samples = [], [], []
    for rel, digest in src['block_sha256'].items():
        path = ROOT/'r643'/rel
        ck(sha(path) == digest, 'every_finite_block_content_bound')
        block = json.loads(path.read_text())
        ck(block['program_sha256'] == src['program_sha256'] and block['input_sha256'] == FIXED,
           'every_block_same_input_and_producer')
        ck(block['nodes'] == (block['last_j']-block['first_j'])//2+1,
           'every_block_literal_odd_node_count')
        ck(sum(block['cutoff_histogram'].values()) == block['nodes'] and
           all(int(b) in range(0, 489, 8) for b in block['cutoff_histogram']),
           'every_adaptive_cutoff_bank_exhaustive')
        ck(arb(block['sum']).rad() >= arb(block['raw_finite_radius']),
           'every_serialized_block_keeps_raw_radius')
        weighted_sums.append(arb(block['sum']))
        blocks.append((block['first_j'], block['last_j'], block['nodes']))
        for sample in block['samples']:
            j, bits = sample['j'], sample['cutoff_bits']
            t = (arb(j)/180).exp()
            exact = jets.extract(full.flattened(t), aa)*t**3/360
            got = arb(sample['full_K_weighted_value'])
            ck(j % 2 == 1 and block['first_j'] <= j <= block['last_j'],
               'sample_is_actual_odd_bank_member')
            ck(got.contains(exact), 'every_owner_sample_contains_independent_full_K_sevenjet')
            k = 2**bits
            if bits < 488:
                q, d = (-t).exp(), -(-t).expm1()
                tail = t**3/360*(-(k+1)*t).exp()*((k+1)/(6*d)+q/(6*d*d)+abs(aa)/(24*d))
                ck(k*t >= 1024 and arb(sample['absolute_finite_n_tail_radius']).contains(tail),
                   'sample_has_complete_literal_adaptive_tail')
            else:
                ck(arb(sample['absolute_finite_n_tail_radius']) == 0,
                   'full_K_sample_has_no_adaptive_omission')
            samples.append({'j':j, 'independent_full_K_weighted':st(exact)})
    blocks.sort()
    ck(len(blocks) == 61 and blocks[0][0] == -60311 and blocks[-1][1] == 1175,
       'complete_native_block_endpoints')
    ck(all(left[1]+2 == right[0] for left,right in zip(blocks,blocks[1:])) and
       sum(b[2] for b in blocks) == 30744, 'complete_native_bank_no_gap_or_repetition')
    odd = sum(weighted_sums, arb(0))
    ck(arb(src['odd_grid']).contains(odd), 'literal_complete_odd_carrier_sum')
    fine = arb(old['finite_grid'])/2+odd
    ck(arb(src['finite_grid']).contains(fine), 'half_even_carrier_plus_every_odd_segment')
    ck(arb(src['finite_grid']).rad() >= arb(old['raw_finite_radius'])/2,
       'half_inherited_interval_radius_retained')
    # The reverse conversion allowance is already included as an interval in
    # the coarse finite carrier; its contribution scales with the even weight.
    raw, assembled = read('r586/precise_grid.json'), read('r630/refined_source.json')
    reverse = raw['omitted_grid_difference_radius']
    embedded = arb(assembled['reconstructed_parts']['baseline_reverse_conversion_allowance'])
    ck(src['reverse_conversion_explicit_radius'] == old['reverse_conversion_explicit_radius'] == reverse,
       'original_reverse_conversion_metadata_byte_exact')
    ck(embedded.contains(arb(0, arb(reverse).upper())),
       'reverse_conversion_radius_explicitly_embedded_in_coarse_carrier')
    ck(arb(src['finite_grid']).rad() >= (embedded/2).rad(),
       'embedded_reverse_allowance_half_even_weight_retained')
    # Strict source rebuilding plus serialization union: never union the
    # superseded coarse source into the fine source used by the consumer.
    rebuilt = arb(src['finite_grid'])+arb(0, analytic.upper())
    new_source = rebuilt.union(arb(src['complete_source']))
    ck(arb(old['complete_source']).contains(new_source), 'complete_fine_source_nested_in_coarse')
    return new_source, samples, {'old_reverse_radius':reverse,
       'coarse_embedded_allowance':st(embedded), 'fine_even_embedded_allowance':st(embedded/2),
       'already_in_finite_carrier':True, 'separate_extra_physical_debit_required':False}


def physical(src, source):
    ctx.prec = 60000
    inp, sm, phy, native, prior = [read(p) for p in ('r519/input.json','r519/smooth.json',
       'r558/joint_supplier.json','r611/native_child.json','r642/fourteen_integral_return.json')]
    for path, digest in prior['supplier_sha256'].items():
        ck(sha(ROOT/path) == digest, 'every_original_supplier_retained')
    center = native['centers'][-1]
    q, qprev = int(center['q']), int(center['qprev'])
    u0 = int(Q(*map(int, center['r']))*q)
    u1 = (u0*qprev+1)//q
    B, P = 5*q+qprev, 5*u0+u1
    H = Q(34*q+7*qprev, B)
    d5, p5 = 467*q+96*qprev, 467*u0+96*u1
    d6, p6 = 5317*q+1093*qprev, 5317*u0+1093*u1
    D, p, inv = 39554*q+8131*qprev, 39554*u0+8131*u1, 16885*q+3471*qprev
    parent = Q(p,D)
    phys = lambda u:Q(p6*u+p5,d6*u+d5)
    ck(u1*q-u0*qprev == 1 and p6*d5-p5*d6 == -1,
       'actual_unimodular_negative_physical_chart')
    ck(parent == phys(Q(7,5)) and p*inv%D == 1,
       'same_original_parent_and_modular_inverse')
    digits = len(str(D)), len(str(((1000*parent+1)/(2001*parent+2)).denominator))
    ck(digits == (1460,4095), 'full_physical_and_original_H_denominators')
    for eps in (Q(-3,1000),Q(-1,1000),Q(1,1000),Q(3,1000)):
        scaled = D*D*(phys(Q(7,5)+eps)-parent)
        ck(scaled == -25*eps/(1+Q(5*d6,D)*eps), 'both_parent_displacement_orientations')
        ck(Q(inv,D)+1/scaled == Q(2,5)-1/(25*eps), 'complete_parent_reciprocal_phase')
    for i in range(1,40):
        lo, hi = Q(1394,1000)+Q(i,10000), Q(1402,1000)+Q(i,10000)
        gap = phys(lo)-phys(hi)
        N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
        ck(gap > 0 and hi-lo == gap*(d6*lo+d5)*(d6*hi+d5),
           'original_gap_keeps_both_full_physical_denominators')
        ck(Q(1,2) <= N*gap < 1, 'literal_original_N_ceil_inverse_twice_original_gap')
        t = lambda u:Q(148*u+13,(57+148*H)*u+5+13*H)
        ck(t(lo)-t(hi) == B*B*gap,
           'same_original_t_gap_without_refitted_cutoff')
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    yc = Q(int(inp['y_num']),int(inp['y_den']))
    ck(sm['smooth_floor_places'] == 4037, 'same_original_smooth_floor')
    scale = arb(10)**4037
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
       sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    # Rebuild at physical precision from the completed fine source, keeping
    # the serialized interval union and the larger complete Green bound.
    analytic = sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
    source = (arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    def level(x):
        dx = ab(x-yc)
        transport = abs(dx)*(arb(31)/2-abs(dx).log())
        ck(-1 < arb(sm['original_window_coordinate'])+Y*dx < 1,
           'same_original_fixed_T0_physical_window')
        return smooth-source+Y*dx+arb(0,green)+arb(0,transport.upper())
    value, alpha_level = level(parent), level(Q(P,B))
    q0 = 4*q+qprev
    E2 = 2*(2+arb(q0).log()+5/Y)/arb(q0)**2+8/arb(q0)**3+2/arb(q0)**4
    tlo = (-alpha_level.upper()-2*E2)*arb(B)**2/Y
    thi = (-alpha_level.lower()+2*E2)*arb(B)**2/Y
    # Direct inverse of t=(148U+13)/[(57+148H)U+(5+13H)]
    # independently avoids the six successive reciprocal implementations.
    from_t = lambda t:(13-ab(5+13*H)*t)/(ab(57+148*H)*t-148)
    Ulo, Uhi = from_t(thi), from_t(tlo)
    ck(ab(Q(prior['safe_U_band'][0])) < Ulo < Uhi < ab(Q(prior['safe_U_band'][1])),
       'both_same_original_roots_inside_inherited_U_band')
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    delta = 5*arb(D)/Y
    Up = arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-c-1
    Kp = -2*arb(D).log()+c+arb(2).log()+delta+1
    window = Up+(2*arb(D)).log()-(Up+Kp).log()
    ck(delta < arb(1)/4 and Up+Kp > 1, 'full_original_parent_straddle_domain')
    sign = 1 if value > 0 else -1 if value < 0 else 0
    if sign == 1:
        ck(Ulo > ab(Q(7,5)), 'positive_parent_level_keeps_upper_U_same_side')
    elif sign == -1:
        ck(Uhi < ab(Q(7,5)), 'negative_parent_level_keeps_lower_U_same_side')
    lognegative = -(-value).log() if sign == -1 else None
    return {'same_T0_parent_level_bounds':[st(value.lower(),160),st(value.upper(),160)],
       'actual_U_band':[st(Ulo.lower(),160),st(Uhi.upper(),160)],
       'parent_sign':sign,'parent_level_contains_zero':value.contains(0),
       'parent_straddle_log_window_lower':st(window.lower(),160),
       'parent_negative_log_inverse':st(lognegative,160) if lognegative is not None else None,
       'parent_endpoint_excluded':sign != 0,
       'parent_straddle_excluded':sign == 1 or bool(lognegative is not None and lognegative < window),
       'parent_U':'7/5','parent_native_w':'8131/39554',
       'parent_physical_denominator_digits':digits[0], 'parent_H_denominator_digits':digits[1],
       'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False}


if __name__ == '__main__':
    started = time.perf_counter()
    src = read('r643/refined_source.json')
    source, samples, reverse = bank_check(src)
    result = physical(src, source)
    result.update(program_sha256=sha(Path(__file__)),source_sha256=sha(ROOT/'r643/refined_source.json'),
       samples=samples, reverse_conversion=reverse, assertions=dict(COUNT),
       total_assertions=sum(COUNT.values()),seconds=time.perf_counter()-started)
    (HERE/'independent_physical.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ('same_T0_parent_level_bounds','actual_U_band',
       'parent_sign','parent_straddle_excluded','total_assertions','seconds')},indent=2),flush=True)
