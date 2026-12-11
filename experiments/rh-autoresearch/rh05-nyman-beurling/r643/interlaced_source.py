"""Interlaced literal Bernoulli quadrature with complete physical consumer.

Python >=3.12, python-flint 0.8.0. Finite enclosures do not verify the
infinite physical reconstruction, original-pair exclusion or Lean acceptance.
"""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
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
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
SOURCE = '719c49bc05b3ec819add6b1e70787c171b062eb7da4973c5883ecae157c3c27d'
COUNT = Counter()


def ck(v, key):
    assert v, key
    COUNT[key] += 1


def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT / p).read_text())
def ab(q):
    q = Q(q)
    return arb(q.numerator) / q.denominator
def st(v, n=650): return v.str(n, more=True)
def load(n, p):
    spec = spec_from_file_location(n, p)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def omitted_node_tail(t, k, aa):
    """Absolute infinite n>k tail, before quadrature weight and t^3/2."""
    q, d = (-t).exp(), -(-t).expm1()
    return (-(k+1)*t).exp() * ((arb(k+1)/6+abs(aa)/24)/d+q/(6*d*d))


def block(job):
    first, last = job
    ctx.prec = 1536
    inp = read('r519/input.json')
    assert sha(ROOT/'r519/input.json') == FIXED
    path = HERE/'blocks'/f'{first}_{last}.json'
    dependencies = {p: sha(ROOT/p) for p in
                    ('r630/recover_carrier.py', 'r501/review/scalar_flatten.py')}
    if path.exists():
        out = json.loads(path.read_text())
        assert out['program_sha256'] == sha(Path(__file__))
        assert out['dependency_sha256'] == dependencies
        assert out['input_sha256'] == FIXED
        assert (out['first_j'], out['last_j'], out['bits']) == (first, last, 1536)
        return out
    A, S = int(inp['A']), int(inp['S'])
    aa = ab(Q(int(inp['a_num']), int(inp['a_den'])))
    paired = load('paired_643', ROOT/'r630/recover_carrier.py')
    evaluators, cutoffs, samples = {}, Counter(), []
    total, truncation = arb(0), arb(0)
    start = time.perf_counter()
    for j in range(first, last+1, 2):
        t = (arb(j)/180).exp()
        required = int(((arb(1024)/t).log()/arb(2).log()).ceil().unique_fmpz())
        bits = min(488, max(0, 8*((required+7)//8)))
        k = 2**bits
        if bits not in evaluators:
            evaluators[bits] = paired.Paired(A, S, k+1, aa)
        partial = evaluators[bits].value(t)*t**3/360
        tail = arb(0)
        if k < 2**488:
            assert k*t >= 1024
            tail = omitted_node_tail(t, k, aa)*t**3/360
            assert 0 < tail < arb('1e-430')
        value = partial+arb(0, tail.upper())
        assert value.is_finite() and value.rad() < arb('1e-310'), (j, value)
        total += value
        truncation += tail.upper()
        cutoffs[bits] += 1
        if j in (first, first+2*((last-first)//4), last):
            samples.append({'j': j, 'cutoff_bits': bits,
                            'full_K_weighted_value': st(value),
                            'partial_weighted_value': st(partial),
                            'absolute_finite_n_tail_radius': st(tail, 120)})
    assert total.rad() < arb('1e-307')
    out = {'scope': 'finite enclosure of literal K488 odd-grid segment',
           'program_sha256': sha(Path(__file__)), 'input_sha256': FIXED,
           'dependency_sha256': dependencies, 'first_j': first, 'last_j': last,
           'nodes': (last-first)//2+1, 'bits': 1536, 'h': '1/180', 'K_bits': 488,
           'cutoff_histogram': dict(cutoffs), 'sum': st(total),
           'raw_finite_radius': st(total.rad(), 150),
           'finite_n_tail_radius': st(truncation, 150), 'samples': samples,
           'seconds': time.perf_counter()-start}
    assert arb(out['sum']).contains(total)
    path.write_text(json.dumps(out, indent=2)+'\n')
    return out


def acquire():
    start = time.perf_counter()
    ctx.prec = 4096
    old, inp = read('r641/refined_source.json'), read('r519/input.json')
    ck(sha(ROOT/'r641/refined_source.json') == SOURCE, 'exact_original_coarse_source')
    ck(sha(ROOT/'r519/input.json') == old['input_sha256'] == FIXED, 'unchanged_literal_input')
    ck((old['K_bits'], old['B_bits'], old['left'], old['right'], old['h']) ==
       (488, 504, 30156, 588, '1/90'), 'exact_inherited_grid_and_source_cutoffs')
    (HERE/'blocks').mkdir(exist_ok=True)
    first, last = -60311, 1175
    jobs = [(j, min(j+1022, last)) for j in range(first, last+1, 1024)]
    results = []
    with ProcessPoolExecutor(max_workers=3) as pool:
        for future in as_completed([pool.submit(block, job) for job in jobs]):
            result = future.result()
            results.append(result)
            print(json.dumps({'completed_blocks': len(results), 'total_blocks': len(jobs),
                              'nodes': sum(r['nodes'] for r in results),
                              'seconds': round(time.perf_counter()-start, 1)}), flush=True)
    results.sort(key=lambda r: r['first_j'])
    ck(results[0]['first_j'] == first and results[-1]['last_j'] == last,
       'complete_odd_grid_endpoints')
    ck(all(a['last_j']+2 == b['first_j'] for a, b in zip(results, results[1:])),
       'complete_odd_grid_partition_without_overlap_or_gaps')
    ck(sum(r['nodes'] for r in results) == 30744, 'literal_odd_grid_node_count')
    odd = sum((arb(r['sum']) for r in results), arb(0))
    finite = arb(old['finite_grid'])/2+odd
    ck(finite.rad() >= arb(old['raw_finite_radius'])/2,
       'half_actual_old_radius_and_all_odd_radii_retained')
    A, S = int(inp['A']), int(inp['S'])
    aa = ab(Q(int(inp['a_num']), int(inp['a_den'])))
    disc = load('disc_643', ROOT/'r563/denominator_discrepancy.py')
    budget = disc.budget(Q(A, S), 2**488)
    C2, C3 = ab(budget['C2']), ab(budget['C3'])
    mu, h = arb(1)/(6*arb(S)**2), arb(1)/180
    Tleft, Tright = (first*h).exp(), (last*h).exp()
    # Omitted odd points are spaced by 2h and weighted by h.
    # Following intervals on the increasing left envelope end at first*h;
    # preceding intervals on the decreasing right envelope start at last*h.
    oddleft = (mu*Tleft/2+C2*Tleft**2/(2*arb(1).exp())
               +abs(aa)*C3*Tleft**3/18)/2
    oddright = 5*(-Tright).exp()*(Tright**2+2*Tright+2)/(96*(1-(-Tright).exp())**2)
    ck(Tright > 3, 'complete_odd_right_majorant_decreasing')
    errors = {}
    for key, value in old['error_components'].items():
        ck(arb(value) > 0, 'all_sixteen_inherited_positive_debits')
        if key == 'source':
            errors[key] = value
        elif key == 'discretization':
            errors[key] = st(24/((2*arb.pi()*(3*arb.pi()/8)/h).exp()-1), 180)
        else:
            errors[key] = st(arb(value)/2, 180)
    errors['odd_left'] = st(oddleft, 180)
    errors['odd_right'] = st(oddright, 180)
    ck(errors['source'] == old['error_components']['source'], 'full_infinite_source_tail_byte_exact')
    ck(len(errors) == 18 and all(arb(v) > 0 for v in errors.values()),
       'sixteen_preserved_obligations_plus_two_odd_tails')
    analytic = sum((arb(v).upper() for v in errors.values()), arb(0))
    complete = finite+arb(0, analytic.upper())
    ck(arb(old['complete_source']).contains(complete), 'fine_complete_source_nested_in_coarse_source')
    out = {'scope': 'conditional interlaced source; infinite physical reconstruction unverified',
           'program_sha256': sha(Path(__file__)), 'input_sha256': FIXED,
           'previous_source_sha256': SOURCE,
           'dependency_sha256': {p: sha(ROOT/p) for p in
                                ('r630/recover_carrier.py', 'r501/review/scalar_flatten.py',
                                 'r563/denominator_discrepancy.py')},
           'block_sha256': {f"blocks/{r['first_j']}_{r['last_j']}.json":
                            sha(HERE/'blocks'/f"{r['first_j']}_{r['last_j']}.json")
                            for r in results},
           'bits': 1536, 'K_bits': 488, 'B_bits': 504, 'left': 60312, 'right': 1176,
           'first_odd_j': first, 'last_odd_j': last, 'h': '1/180',
           'strip_half_width': '3*pi/8', 'new_signed_nodes': 30744,
           'old_even_weight': '1/2', 'odd_grid': st(odd), 'finite_grid': st(finite),
           'raw_finite_radius': st(finite.rad(), 150),
           'odd_finite_n_tail_radius': st(sum((arb(r['finite_n_tail_radius']) for r in results), arb(0)), 150),
           'error_components': errors, 'analytic_radius': st(analytic, 180),
           'complete_source': st(complete),
           'reverse_conversion_explicit_radius': old['reverse_conversion_explicit_radius'],
           'old_coarse_complete_source_unioned_into_fine': False,
           'full_infinite_source_tail_retained': True,
           'fixed_T0_changed': False, 'literal_N_changed': False,
           'physical_realization_verified': False, 'Lean_acceptance_claimed': False,
           'assertions': dict(COUNT), 'total_assertions': sum(COUNT.values()),
           'seconds': time.perf_counter()-start}
    (HERE/'refined_source.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k: out[k] for k in ('new_signed_nodes', 'analytic_radius',
                                         'raw_finite_radius', 'total_assertions', 'seconds')}, indent=2), flush=True)
    return out


def consume(src):
    ctx.prec = 60000
    paths = ('r519/input.json', 'r519/smooth.json', 'r558/joint_supplier.json',
             'r611/native_child.json', 'r642/fourteen_integral_return.json')
    inp, sm, phy, native, prior = [read(p) for p in paths]
    for p, digest in prior['supplier_sha256'].items():
        ck(sha(ROOT/p) == digest, 'unchanged_original_complete_return_supplier')
    c = native['centers'][-1]
    q, q0 = int(c['q']), int(c['qprev'])
    U0 = int(Q(*map(int, c['r']))*q)
    U1 = (U0*q0+1)//q
    B, P, Q0 = 5*q+q0, 5*U0+U1, 4*q+q0
    D4, P4 = 180*q+37*q0, 180*U0+37*U1
    D5, P5 = 467*q+96*q0, 467*U0+96*U1
    D6, P6 = 11*D5+D4, 11*P5+P4
    D, p, inv = 7*D6+5*D5, 7*P6+5*P5, 3*D6+2*D5
    parent, alpha = Q(p, D), Q(P, B)
    ck(U1*q-U0*q0 == 1 and P6*D5-P5*D6 == -1, 'full_original_negative_physical_chart')
    ck(parent == (U0+U1*Q(8131, 39554))/(q+q0*Q(8131, 39554)),
       'same_actual_parent_X_8131_over_39554')
    ck(p*inv % D == 1, 'literal_original_parent_modular_inverse')
    digits = len(str(D)), len(str(((1000*parent+1)/(2001*parent+2)).denominator))
    ck(digits == (1460, 4095), 'full_physical_and_H_denominators')
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places'] == 4037, 'unchanged_original_smooth_floor')
    scale = arb(10)**4037
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in sm['Green_error_components']), arb(0)).upper())
    analytic = sum((arb(v).upper() for v in src['error_components'].values()), arb(0))
    source = (arb(src['finite_grid'])+arb(0, analytic.upper())).union(arb(src['complete_source']))
    def level(x):
        dx = ab(x-yc)
        transport = abs(dx)*(arb(31)/2-abs(dx).log())
        ck(-1 < arb(sm['original_window_coordinate'])+Y*dx < 1,
           'unchanged_same_fixed_T0_original_physical_window')
        return smooth-source+Y*dx+arb(0, green)+arb(0, transport.upper())
    value, fa = level(parent), level(alpha)
    E2 = 2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo = (-fa.upper()-2*E2)*arb(B)**2/Y
    thi = (-fa.lower()+2*E2)*arb(B)**2/Y
    blo, bhi = ab(Q(q, B))+1/thi, ab(Q(q, B))+1/tlo
    vlo, vhi = 1/(bhi-7), 1/(blo-7)
    Wlo, Whi = 1/(vhi-2), 1/(vlo-2)
    Vlo, Vhi = 1/(Whi-1), 1/(Wlo-1)
    Rlo, Rhi = 1/(Vhi-1), 1/(Vlo-1)
    Slo, Shi = 1/(Rhi-2), 1/(Rlo-2)
    Ulo, Uhi = 1/(Shi-11), 1/(Slo-11)
    ck(ab(Q(prior['safe_U_band'][0])) < Ulo < Uhi < ab(Q(prior['safe_U_band'][1])),
       'both_original_roots_retained_in_inherited_U_band')
    cc = 1-(2*arb.pi()).log()+arb.const_euler()
    delta = 5*arb(D)/Y
    Up = arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-cc-1
    Kp = -2*arb(D).log()+cc+arb(2).log()+delta+1
    window = Up+(2*arb(D)).log()-(Up+Kp).log()
    ck(delta < arb(1)/4 and Up+Kp > 1, 'complete_original_parent_straddle_domain')
    negative_log = -(-value).log() if value < 0 else None
    separated = not value.contains(0)
    straddle_excluded = bool(value > 0 or (negative_log is not None and negative_log < window))
    if value > 0:
        ck(Ulo > ab(Q(7, 5)), 'positive_level_lower_physical_branch_upper_U_branch')
    if value < 0:
        ck(Uhi < ab(Q(7, 5)), 'negative_level_upper_physical_branch_lower_U_branch')
    # No refitted original N, root pair or physical equation enters this finite consumer.
    for m in range(2, 32):
        lo = Q(7, 5)+Q(m, 10**5)
        hi = lo+Q(1, 10**8)
        x = (P6*lo+P5)/(D6*lo+D5)
        y = (P6*hi+P5)/(D6*hi+D5)
        gap = x-y
        N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
        ck(gap > 0 and hi-lo == gap*(D6*lo+D5)*(D6*hi+D5),
           'same_original_reversed_gap_and_full_denominators')
        ck(Q(1, 2) <= N*gap < 1, 'literal_original_N_ceil_inverse_twice_gap')
    out = {'scope': 'conditional same-fixed-T0 parent separation; original pair exclusion unproved',
           'program_sha256': sha(Path(__file__)), 'source_sha256': sha(HERE/'refined_source.json'),
           'input_sha256': FIXED, 'supplier_sha256': {p: sha(ROOT/p) for p in paths},
           'same_T0_parent_level_bounds': [st(value.lower(), 160), st(value.upper(), 160)],
           'actual_U_band': [st(Ulo.lower(), 160), st(Uhi.upper(), 160)],
           'parent_U': '7/5', 'parent_native_w': '8131/39554',
           'parent_physical_denominator_digits': digits[0], 'parent_H_denominator_digits': digits[1],
           'parent_straddle_log_window_lower': st(window.lower(), 160),
           'negative_level_log_inverse': st(negative_log, 160) if negative_log is not None else None,
           'parent_level_separated': separated, 'parent_straddle_excluded': straddle_excluded,
           'parent_endpoint_root_excluded': separated,
           'inherited_gap_log_lower': prior['necessary_gap_log_lower'],
           'all_original_sixteen_obligations_retained': True,
           'fixed_T0_changed': False, 'literal_N_changed': False,
           'original_pair_excluded': False, 'physical_realization_verified': False,
           'Lean_acceptance_claimed': False, 'verified_metric_delta': 0,
           'assertions': dict(COUNT), 'total_assertions': sum(COUNT.values())}
    (HERE/'fixed_parent_level.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k: out[k] for k in ('same_T0_parent_level_bounds', 'actual_U_band',
                                         'parent_level_separated', 'parent_straddle_excluded',
                                         'total_assertions')}, indent=2), flush=True)
    return out


if __name__ == '__main__':
    consume(acquire())
