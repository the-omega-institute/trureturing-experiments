from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
import json
import runpy

SOURCES = Path(__file__).resolve().parent
TARGET, BASE = F(14333, 1000), F(7167, 500)
SCALE = 10**12
S = F(5427, 20000)

def load_pins():
    return {
        **runpy.run_path(str(SOURCES / "corrections.py")),
        "EXTERIOR": SOURCES / "r256-exterior",
        "COFACTOR": SOURCES / "r257-cofactor",
        "CORRECTION": SOURCES / "correction",
        "CORRECTION_SCRIPT": "verify_residual_gram_crossing_14335.py",
    }

def patch(source, changes):
    for old, new in changes.items():
        assert source.count(old) == 1, old
        source = source.replace(old, new)
    return source

def bind(path, code):
    ns = {'__file__': str(path), '__name__': 'scoped_trial'}
    exec(compile(code, str(path), 'exec'), ns)
    return ns

def load_pr(package, trial, repaired=True):
    path = package['CORRECTION'] / package['CORRECTION_SCRIPT']
    changes = {
        'TRIAL = F(2867, 200)': f'TRIAL = F({trial.numerator}, {trial.denominator})',
        'F(3349, 10000)': 'F(3339, 10000)',
        'F(121, 1000), F(221, 500)': 'F(59, 500), F(111, 250)',
        'F(6, 125)': 'F(49, 1000)',
        'F_JOIN = F(301, 10000)': 'F_JOIN = F(7, 200)',
        'F(9, 100)': 'F(1, 10)',
    }
    if trial == TARGET and repaired:
        changes.update({
            'F(3349, 10000)': 'F(3329, 10000)',
            'F(121, 1000), F(221, 500)': 'F(57, 500), F(447, 1000)',
            'F(6, 125)': 'F(1, 20)',
        })
    return bind(path, patch(path.read_text(), changes))

def load_exterior(package, pr):
    path = package['EXTERIOR'] / 'verify.py'
    ext = bind(path, patch(path.read_text(), {
        '    code = source[begin:end]': '    code = corrected_quadratic(source[begin:end])',
    }))
    ext['corrected_quadratic'] = package['corrected_quadratic']
    ext['R253'] = SOURCES / 'r253-coupled.py'
    ext['R255'] = SOURCES / 'r255-refinement.py'
    improved = {**pr, 'ref': pr, 'young': pr['theta_young'], 'SPREAD_CUT': F(1, 50)}
    return ext, ext['evaluator'](pr, ext['refine'](pr, improved))

def load_bottom(package, trial, *, parts=32, spread=F(19, 1600), single_deficit=False,
                endpoint=False):
    path = package['COFACTOR'] / 'verify.py'
    source = patch(path.read_text(), {
        'TRIAL = F(7167, 500)': f'TRIAL = F({trial.numerator}, {trial.denominator})',
        'SPREAD_MAX = F(19, 1600)': f'SPREAD_MAX = F({spread.numerator}, {spread.denominator})',
        'PARTS = 32': f'PARTS = {parts}',
    })
    if single_deficit:
        source = patch(source, {
            'def norm_floor(cell, *, axis=True):': 'def norm_floor(cell, *, axis=True, deficit=None):',
            '        gain = min(1, left+2*shift_l)': (
                '        if deficit is not None:\n'
                '            assert 0 <= deficit <= end\n'
                '            left = right = deficit\n'
                '        gain = min(1, left+2*shift_l)'),
            '    return min(floors)': '    return floors[0] if deficit is not None else min(floors)',
            '    for i in range(PARTS):': '    for i in range(PARTS if deficit is None else 1):',
        })
    if endpoint:
        source = patch(source, {
            '    floors = []': (
                '    endpoint_slope = F(13, 50)\n'
                '    assert 1 / (2*(1+lo(1-D))) <= endpoint_slope\n'
                '    first_gain = rho_l*min(S*(1-D-r_hi), (1-S)*wl)\n'
                '    assert first_gain > 0\n'
                '    endpoint = first_gain*lo(fl)\n'
                '    endpoint_root = first_gain*hi(2*endpoint_slope)\n'
                '    floors = []'),
            '        floors.append(scalar + weight_k*kernel**2 + weight_e*bottom**2\n'
            '                      - (trace_loss*top_trace)**2/(4*d_credit)\n'
            '                      - (trace_loss*z_trace)**2/(4*z_credit))': (
                '        core = scalar + weight_k*kernel**2 + weight_e*bottom**2\n'
                '        core -= (trace_loss*z_trace)**2/(4*z_credit)\n'
                '        root = trace_loss*top_trace\n'
                '        endpoint_credit = d_credit-endpoint*endpoint_slope\n'
                '        assert endpoint_credit > 0\n'
                '        floors.append(max(core-root**2/(4*d_credit),\n'
                '                          core+endpoint-(root+endpoint_root)**2/(4*endpoint_credit)))'),
        })
    return bind(path, source)

def singleton(point):
    return tuple(x for value in point for x in (value, value))

def interval(value):
    return [value * SCALE // 1, -(-value * SCALE // 1)]

def exterior_values(pr, methods, cell):
    values = {'three-plane': pr['exterior_floor'](*cell[:4])}
    values.update((name, fn(cell)) for name, fn in methods[1:]
                  if name != '#3441 third moment' or cell[5] <= F(7, 10))
    return {name: interval(value) for name,value in values.items()}


def residual_cover(package):
    bottom = load_bottom(package, TARGET, spread=F(21, 1600), endpoint=True, parts=64)
    leaves = bottom['closed_cover']()
    rows = [[*map(str, cell), interval(floor)[0], depth] for cell, floor, depth in leaves]
    return {
        'root_y_f_q': bottom['RESIDUAL'],
        'Delta_max': bottom['SPREAD_MAX'],
        'slices': bottom['PARTS'],
        'closed_leaves': len(leaves),
        'maximum_depth': max(depth for _, _, depth in leaves),
        'minimum_floor_down_1e12': min(row[-2] for row in rows),
        'leaf_sha256': sha256(json.dumps(rows, separators=(',', ':')).encode()).hexdigest(),
    }
