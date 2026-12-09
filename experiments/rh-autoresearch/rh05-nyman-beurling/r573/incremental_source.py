"""Incremental, directed evaluation of the unchanged complete Bernoulli source.

Python 3.12 and python-flint. Analytic suppliers remain written mathematics.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import sys
import time
from pathlib import Path

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
M_NEW, R_NEW, J_SPLIT, K_BITS = 24600, 580, -22300, 400


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ball(x):
    return arb(x.numerator)/x.denominator


def compute():
    flat = load('r573_flat', ROOT/'r501/flattened_laplace.py')
    discrepancy = load('r573_discrepancy', ROOT/'r563/denominator_discrepancy.py')
    data = json.loads((ROOT/'r519/input.json').read_text())
    old = json.loads((ROOT/'r519/source704.json').read_text())
    assert sha(ROOT/'r519/input.json') == old['input_sha256'] == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
    assert (old['K_bits'], old['left'], old['right'], old['p']) == (367, 22804, 562, 704)
    ctx.prec = 1280
    k_old, k_new = 2**367, 2**K_BITS
    a = arb(int(data['a_num']))/int(data['a_den'])
    assert abs(a) <= 1
    old_ev = flat.Evaluator(k_old+1, int(data['A']), int(data['S']))
    new_ev = flat.Evaluator(k_new+1, int(data['A']), int(data['S']))
    h = arb(1)/90
    stages = [('new_left', range(-M_NEW, -old['left'])),
              ('overlap_difference', range(-old['left'], J_SPLIT+1)),
              ('old_right', range(old['right']+1, R_NEW+1))]
    checkpoint = HERE/'partial.json'
    parts, counts, escalation = {}, {}, 0
    start = time.perf_counter()
    for name, indices in stages:
        total, count = arb(0), 0
        for j in indices:
            t = (j*h).exp()
            if name == 'new_left':
                value = t**3*flat.extract(new_ev.flattened(t), a)/2
            elif name == 'overlap_difference':
                value = t**3*flat.extract(flat.sub(new_ev.flattened(t), old_ev.flattened(t)), a)/2
            else:
                value = t**3*flat.extract(old_ev.flattened(t), a)/2
            if not value.rad() < arb('1e-247'):
                raise ArithmeticError(f'node radius exceeded fixed budget at {name} {j}: {value.rad()}')
            total += value
            count += 1
            if count % 256 == 0:
                checkpoint.write_text(json.dumps({'stage': name, 'last_index': j,
                    'stage_partial_sum': total.str(400), 'completed_parts': parts,
                    'counts': counts, 'elapsed_seconds': time.perf_counter()-start}, indent=2)+'\n')
                print(json.dumps({'stage': name, 'nodes': count, 'last_index': j,
                                  'elapsed_seconds': round(time.perf_counter()-start, 2)}), flush=True)
        parts[name], counts[name] = total.str(400, more=True), count
        print(json.dumps({'completed': name, 'nodes': count, 'seconds': round(time.perf_counter()-start, 2)}), flush=True)

    correction = h*sum((arb(s) for s in parts.values()), arb(0))
    old_finite = arb(old['approximation'])
    approximate = old_finite+correction
    assert old_finite.rad() >= arb(old['arithmetic_radius']).upper()
    x = discrepancy.Q(int(data['A']), int(data['S']))
    b = 2**416
    assert k_old < k_new < b < x.denominator
    bk = discrepancy.budget(x, k_new)
    bb = discrepancy.budget(x, b)
    bg = discrepancy.budget(x, x.denominator-1)
    mu = arb(1)/(6*arb(x.denominator)**2)
    t_left, t_right, t_split = (-M_NEW*h).exp(), (R_NEW*h).exp(), (J_SPLIT*h).exp()
    left = mu*t_left/2+ball(bk['C2'])*t_left**2/(2*arb(1).exp())+abs(a)*ball(bk['C3'])*t_left**3/18
    source = mu/k_new+ball(bb['C2'])/(k_new+1)**2+ball(bg['C2'])/(b+1)**2
    source += abs(a)/3*(ball(bb['C3'])/(k_new+1)**3+ball(bg['C3'])/(b+1)**3)
    right = arb(5)/48*(-t_right).exp()/(-(-t_right).expm1())*(t_right**2+2*t_right+2)
    discretization = 5/((2*arb.pi()**2/(3*h)).exp()-1)
    n0 = arb(k_old+1)
    assert n0*t_split >= 3
    omitted = arb(5)/48*(-n0*t_split).exp()/(-(-t_split).expm1())*(t_split**2+2*t_split/n0+2/n0**2)
    errors = {'left': left, 'source': source, 'right': right,
              'discretization': discretization, 'omitted_increment': omitted}
    radius = sum((v.upper() for v in errors.values()), arb(0))
    complete = approximate+arb(0, radius.upper())
    assert approximate.rad() < arb('1e-233')
    assert complete.rad() < arb('2e-234')
    result = {'scope': 'directed finite acquisition conditional on written analytic suppliers; not Lean',
        'program_sha256': sha(Path(__file__)), 'input_sha256': sha(ROOT/'r519/input.json'),
        'old_source_sha256': sha(ROOT/'r519/source704.json'),
        'flat_evaluator_sha256': sha(ROOT/'r501/flattened_laplace.py'),
        'discrepancy_program_sha256': sha(ROOT/'r563/denominator_discrepancy.py'),
        'bits': ctx.prec, 'K_bits': K_BITS, 'B_bits': 416, 'h': '1/90',
        'left': M_NEW, 'right': R_NEW, 'split': J_SPLIT, 'new_evaluator_levels': len(new_ev.levels),
        'node_counts': counts, 'total_nodes': sum(counts.values()),
        'grid_correction': correction.str(300, more=True), 'approximation': approximate.str(300, more=True),
        'complete_source': complete.str(300, more=True), 'analytic_radius': radius.str(80, more=True),
        'complete_radius': complete.rad().str(80),
        'old_serialized_radius_retained': old_finite.rad().str(80),
        'error_components': {k: v.str(80) for k, v in errors.items()},
        'discrepancy': {name: {'C2': str(v['C2']), 'C3': str(v['C3']), 'J': v['J']}
                        for name, v in [('K', bk), ('B', bb), ('global', bg)]},
        'parts': parts, 'seconds': time.perf_counter()-start,
        'Lean_verification_claimed': False, 'verified_metric_delta': 0}
    assert arb(result['complete_source']).contains(complete)
    assert arb(result['complete_source']).rad() < arb('2e-234')
    (HERE/'incremental_source.json').write_text(json.dumps(result, indent=2)+'\n')
    checkpoint.unlink(missing_ok=True)
    print(json.dumps({k: v for k, v in result.items() if k not in ['parts', 'discrepancy']}, indent=2), flush=True)


def serialize_saved_parts():
    """Reconstruct the result from the preserved directed component sums."""
    ctx.prec = 1280
    path = HERE/'incremental_source.json'
    result = json.loads(path.read_text())
    old = json.loads((ROOT/'r519/source704.json').read_text())
    assert result['old_source_sha256'] == sha(ROOT/'r519/source704.json')
    assert result['flat_evaluator_sha256'] == sha(ROOT/'r501/flattened_laplace.py')
    assert result['discrepancy_program_sha256'] == sha(ROOT/'r563/denominator_discrepancy.py')
    correction = sum((arb(v) for v in result['parts'].values()), arb(0))/90
    approximate = arb(old['approximation'])+correction
    radius = sum((arb(v).upper() for v in result['error_components'].values()), arb(0))
    complete = approximate+arb(0, radius.upper())
    result.update({'program_sha256': sha(Path(__file__)),
        'grid_correction': correction.str(300, more=True),
        'approximation': approximate.str(300, more=True),
        'complete_source': complete.str(300, more=True),
        'analytic_radius': radius.str(80, more=True),
        'complete_radius': complete.rad().str(80, more=True)})
    assert arb(result['approximation']).contains(approximate)
    assert arb(result['complete_source']).contains(complete)
    assert arb(result['complete_source']).rad() < arb('2e-234')
    path.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'serialized_complete_radius': arb(result['complete_source']).rad().str(80),
                      'component_reconstruction_contains_original_quadrature': True}))


if __name__ == '__main__':
    if sys.argv[1:] == ['--serialize']:
        serialize_saved_parts()
    else:
        assert not sys.argv[1:]
        compute()
