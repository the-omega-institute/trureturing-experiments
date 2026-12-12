"""Exact right exterior and seam replay for the Chapter 39 trial 14333/1000."""
from fractions import Fraction as F
from itertools import pairwise, product
import json
from pathlib import Path
import runpy
from types import FunctionType

HERE = Path(__file__).resolve().parent
BARRIER = HERE / "sources" / "barrier.py"
EXPECTED = HERE / "expected"
TARGET = F(14333, 1000)
F_JOIN = F(19, 500)
F_LOW_MAX = F(39, 1000)
F_CAP = F(27, 250)
F_CAP_MIN = F(43, 400)
SCALE = 10**12
Q = (F(0), F(1))
Q_WING = (F(61, 200), F(89, 250), F(0), F(9, 2500), F(18, 25), F(1))
SLACK_CUT = F(37, 4000)
SPREAD_MAX = SLACK_CUT / F(4, 5)


def load_inputs():
    barrier = runpy.run_path(str(BARRIER))
    package = barrier['load_pins']()
    path = package['CORRECTION'] / package['CORRECTION_SCRIPT']
    source = barrier['patch'](path.read_text(), {
        'TRIAL = F(2867, 200)': 'TRIAL = F(14333, 1000)',
        'F(3349, 10000)': 'F(3329, 10000)',
        'F(121, 1000), F(221, 500)': 'F(57, 500), F(447, 1000)',
        'F(6, 125)': 'F(1, 20)',
        'F_JOIN = F(301, 10000)': 'F_JOIN = F(39, 1000)',
        'F(9, 100)': 'F(27, 250)',
    })
    pr = barrier['bind'](path, source)
    assert (pr['TRIAL'], pr['s'], pr['F_JOIN'], pr['F_CAP']) == (
        TARGET, F(5427, 20000), F_LOW_MAX, F_CAP
    )
    return barrier, package, pr


def high_f_floor(pr, cell):
    yl, yu = cell[:2]
    d, r_cap, a, b, s, h, g = (pr[key] for key in ('d', 'r_cap', 'A', 'B', 's', 'h', 'gamma'))
    rho_l, rho_u = pr['cert'].rho(yl), pr['cert'].rho(yu)
    b0 = F_CAP_MIN
    k = rho_l*s*(2-a-yu)/2
    product_weight = 2+rho_l*(1+2*s)/5
    linear_r = 2*s+rho_l*s/5
    r_lower = h-yu
    r0 = max(r_lower, 2*b0)
    spread_credit = F(5, 6)-5*rho_u*s*r_cap/2
    delta_credit = 2*(1-r_cap+b0-d)-d/2-rho_u*(1+s)/5
    assert 0 < rho_l <= rho_u and 0 < k and d < r_lower < r_cap
    assert 2-a-yu-5*pr['spread'] > 0
    delta_debit = k/2
    if r_lower < 2*b0:
        delta_debit += linear_r+product_weight*b0+k/2
    assert spread_credit > 0 and delta_credit > delta_debit
    p = (product_weight*b0+k)*(r0-b0)
    square = product_weight*r0**2/4+k*r0/2
    return g*yl**2-b+linear_r*r0+min(p, square)


def seam_check(roots, intended):
    """Test every open or singleton Cartesian stratum of all closed roots."""
    cuts = [sorted({x for cell in (*roots, *intended) for x in cell[i:i+2]})
            for i in (0, 2, 4)]
    axes = [[*axis, *((a+b)/2 for a,b in pairwise(axis))] for axis in cuts]

    def contains(cell, point):
        return all(lo <= x <= hi for lo, x, hi in zip(cell[::2], point, cell[1::2]))

    checked = 0
    for point in product(*axes):
        if any(contains(cell, point) for cell in intended):
            assert any(contains(cell, point) for cell in roots), point
            checked += 1
    return checked


def wing_and_seams(pr):
    yl, yu = pr['Y_LO'], pr['Y_HI']
    y_right = pr['RESIDUAL_BOX'][1]
    cover = pr['cover']
    scalar = (('scalar endpoint', lambda cell: pr['scalar_floor'](*cell[:4])),)
    methods = (('three-plane', lambda cell: pr['exterior_floor'](*cell[:4])),
               ('restricted surplus', pr['restricted_surplus_floor']),
               ('rank one', pr['residual_gram']))
    split = F(1, 100)
    low = [
        cover((y_right, yu, F(0), split, *Q), (0, 1, 2), methods, 25),
        cover((y_right, yu, split, F_LOW_MAX, *Q), (0, 1, 2), methods, 25),
        cover((yl, yu, F(7, 200), F_LOW_MAX, *Q), (0, 1, 2), methods, 25),
    ]
    faces = [cover((yl, yu, f, f, *Q), (0,), scalar, 25) for f in (F_JOIN, F_CAP)]
    high = cover((yl, yu, F_CAP_MIN, F(1), *Q), (0,),
                 (('retained product cap', lambda cell: high_f_floor(pr, cell)),), 25)
    rows = [*low, *faces, high]
    assert min(row['minimum_floor_down_1e12'] for row in rows) > 0
    band = (yl, yu, F_JOIN, F_CAP, *Q)
    intended = [(y_right, yu, F(0), F(1), *Q), (yl, yu, F(7, 200), F(1), *Q)]
    strata = seam_check([row['root_y_f_q'] for row in rows]+[band], intended)
    return {
        'checked_roots': rows,
        'scalar_band_closed': band,
        'low_f_scalar_overlap': [F_JOIN, F_LOW_MAX],
        'scalar_cap_overlap': [F_CAP_MIN, F_CAP],
        'excluded_union': intended,
        'covered_seam_strata': strata,
        'closed_checks': sum(row['closed_leaves'] for row in rows),
        'minimum_floor_down_1e12': min(row['minimum_floor_down_1e12']*SCALE for row in rows),
    }


def q_high_slack(barrier, package, pr):
    path = package['EXTERIOR'] / 'verify.py'
    source = barrier['patch'](path.read_text(), {
        'assert root == (F(305, 1000), F(356, 1000), F(0), F(36, 10000), F(52, 100), F(72, 100))':
            'assert root == (F(61, 200), F(89, 250), F(0), F(9, 2500), F(18, 25), F(1))',
        'range(52, 72)': 'range(72, 73)',
        'ql, qu = F(q, 100), F(q + 1, 100)': 'ql, qu = F(18, 25), F(1)',
        'base_cut = F(19, 2000)': 'base_cut = F(37, 4000)',
        '51 * 36 * 20': '51 * 36',
    })
    result = barrier['bind'](path, source)['high_slack'](pr, Q_WING)
    assert result['necessary_strict_upper'] == SLACK_CUT
    assert result['minimum_floor_on_excluded_slacks_down_1e12'] > 0
    return result


def q_seed(barrier, package):
    bottom = barrier['load_bottom'](package, TARGET, parts=64, spread=SPREAD_MAX, endpoint=True)
    floor = bottom['norm_floor']
    floor.__globals__['RESIDUAL'] = Q_WING
    seed = tuple(map(F, ('3289/10000', '3291/10000', '9/100000', '11/100000',
                         '739/1000', '741/1000')))
    value = floor(seed)
    assert value > 0
    return {'closed_box_y_f_q': seed, 'Delta_max': SPREAD_MAX, 'deficit_slices': 64,
            'floor_down_1e12': value*SCALE//1}


def inherited_failures(barrier, package, pr):
    inherited = barrier['load_pr'](package, TARGET)
    y_right, y_join, y_cap = F(2, 5), F(347, 1000), F(3, 8)
    old_join = inherited['F_JOIN']
    three_plane = inherited['exterior_floor'](y_right, y_right, F(0), F(0))
    scalar = inherited['scalar_floor'](y_join, y_join, old_join, old_join)

    # Maximize the pinned cap expression in its cutoff at the fixed y.
    a, b, s, h, g = (pr[key] for key in ('A', 'B', 's', 'h', 'gamma'))
    r = h-y_cap
    rho = pr['cert'].rho(y_cap)
    cap_max = g*y_cap**2-b+2*s*r+r**2/2+rho*s*r*(F(1, 5)+(2-a-y_cap)/4)
    assert max(three_plane, scalar, cap_max) < 0
    return {
        'three_plane_y_f': [y_right, 0],
        'three_plane_floor': three_plane,
        'scalar_y_f': [y_join, old_join],
        'scalar_floor': scalar,
        'inherited_cap_obstruction_y': y_cap,
        'maximizing_cutoff_for_inherited_cap': r/2,
        'maximum_inherited_cap_singleton_floor': cap_max,
    }


def q_cover(barrier, package, pr):
    _, outer = barrier['load_exterior'](package, pr)

    def bind_with_scalar(path, source):
        source = barrier['patch'](source, {
            '    young_loss =': (
                '    scalar = max(scalar, scalar_floor(yl, yu, fl, fu) + rho_l*m*surplus*ql/2)\n'
                '    young_loss ='
            ),
        })
        return barrier['bind'](path, source)

    load_bottom = barrier['load_bottom']
    loader = FunctionType(load_bottom.__code__, {**load_bottom.__globals__, 'bind': bind_with_scalar})
    floors = []
    for parts in (16, 32, 64):
        floor = loader(package, TARGET, spread=SPREAD_MAX, single_deficit=False, endpoint=True, parts=parts)['norm_floor']
        floor.__globals__.update(RESIDUAL=Q_WING, scalar_floor=pr['scalar_floor'])
        floors.append(floor)

    def with_cofactor(cell):
        if cell[3]+cell[5] >= 1:
            return F(0)
        for floor in floors:
            value = floor(cell)
            if value > F(1, SCALE) or value < -F(1, 500):
                break
        return value

    methods = outer[0], outer[1], ('joint endpoint and cofactor', with_cofactor), outer[3]
    q_cuts = tuple(F(x, 100) for x in (72, 78, 84, 90, 95, 100))
    roots = [(*Q_WING[:4], lo, hi) for lo, hi in pairwise(q_cuts)]
    rows = [pr['cover'](root, (0, 1, 2), methods, 24) for root in roots]
    minimum = min(row['minimum_floor_down_1e12']*SCALE for row in rows)
    assert minimum > 0
    return {
        'checked_roots': rows,
        'seam_strata': seam_check(roots, [Q_WING]),
        'Delta_max': SPREAD_MAX,
        'deficit_slice_counts': [16, 32, 64],
        'closed_checks': sum(row['closed_leaves'] for row in rows),
        'minimum_floor_down_1e12': minimum,
    }


def main():
    assert __debug__
    barrier, package, pr = load_inputs()
    archived = json.loads((EXPECTED / 'guards.json').read_bytes())
    guards = pr['check_preliminary']()
    assert json.loads(json.dumps(guards, default=str)) == archived['retargeted_guards']
    print(json.dumps({
        'trial': TARGET,
        'final_crossing': pr['s'],
        'preliminary': guards,
        'inherited_certificate_obstructions': inherited_failures(barrier, package, pr),
        'right_exterior_and_seams': wing_and_seams(pr),
        'right_q_wing': {
            'root_y_f_q': Q_WING,
            'high_slack': q_high_slack(barrier, package, pr),
            'seed_all_slacks': q_seed(barrier, package),
            'low_spread': q_cover(barrier, package, pr),
        },
    }, default=str, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
