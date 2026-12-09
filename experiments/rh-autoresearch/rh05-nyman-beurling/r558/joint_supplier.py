"""Shared-supplier root feasibility and original physical sign acquisition.

Python >= 3.12 and python-flint are required. Exact finite interpolation and
directed physical arithmetic support written mathematics, not Lean acceptance.
All original source and Green allowances remain in the physical enclosure.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()


def ck(ok, label):
    assert ok, label
    COUNTS[label] += 1


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ball(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator


def outer(x, digits=85):
    return [x.lower().str(digits), x.upper().str(digits)]


def omega(h):
    return h * ((1/h).log() + arb(3)/2)


def common_y_band(u, v, h, gap, zlo, zhi, ylo, yhi, L):
    return (max(ylo, v/gap-L, (u-zhi)/h-L),
            min(yhi, v/gap+L, (u-zlo)/h+L))


def common_z(u, h, Y, zlo, zhi, L):
    return max(zlo, u-(Y+L)*h), min(zhi, u-(Y-L)*h)


def interpolate_segment(m, r, L):
    """Derivative knots of a unit segment with exact mean m and endpoints r."""
    if abs(m) == L:
        assert m == r
        return [(Q(0), r), (Q(1), r)]
    eps = (L-abs(m))/(4*L)
    c = (m-eps*r)/(1-eps)
    ck(0 < eps <= Q(1, 4), 'positive_short_ramps')
    ck(abs(c) < L, 'strict_plateau_bound')
    knots = [(Q(0), r), (eps, c), (1-eps, c), (Q(1), r)]
    area = sum(((b-a)*(v+w)/2 for (a, v), (b, w)
                in zip(knots, knots[1:])), Q(0))
    ck(area == m, 'exact_derivative_integral')
    ck(all(abs(v) <= L for _, v in knots), 'entire_linear_derivative_bounded')
    return knots


def finite_controls():
    L = Q(14)
    slopes = [L*Q(k, 12) for k in range(-12, 13)]
    for p in slopes:
        for q in slopes:
            bad = (p == L and q == -L) or (p == -L and q == L)
            if bad:
                ck(abs(p) == abs(q) == L and p != q,
                   'opposite_saturation_is_lipschitz_but_not_C1')
                continue
            r = p if abs(p) == L else q if abs(q) == L else Q(0)
            a, b = interpolate_segment(p, r, L), interpolate_segment(q, r, L)
            ck(a[-1][1] == b[0][1], 'one_continuous_derivative_at_joint')

    # Test elimination with one common Y and one common anchor, never two
    # independently optimized copies of either quantity.
    for u in map(Q, range(-6, 7)):
        for v in map(Q, range(-5, 6)):
            for h in (Q(1, 3), Q(1), Q(5, 2)):
                for gap in (Q(1, 7), Q(1), Q(3)):
                    zlo, zhi, ylo, yhi, L0 = Q(-2), Q(3), Q(-1), Q(4), Q(1)
                    lo, hi = common_y_band(u, v, h, gap, zlo, zhi, ylo, yhi, L0)
                    if lo <= hi:
                        Y = (lo+hi)/2
                        zl, zh = common_z(u, h, Y, zlo, zhi, L0)
                        ck(zl <= zh, 'eliminated_band_has_common_anchor')
                        z = (zl+zh)/2
                        p, q = (u-z)/h-Y, v/gap-Y
                        ck(abs(p) <= L0 and abs(q) <= L0,
                           'eliminated_band_has_both_adjacent_slopes')
                        ck(abs((u+v-z)/(h+gap)-Y) <= L0,
                           'second_anchor_tube_is_redundant')
                    else:
                        ck(lo > hi, 'empty_common_band_retained_as_empty')

    # Two separate anchor tubes pass even though the common smooth correction
    # would need slope 2L on the actual pair.
    h, gap, Y, L0 = Q(10), Q(1), Q(100), Q(1)
    z, u, v = Q(0), Y*h, (Y+2*L0)*gap
    ck(abs(u-Y*h-z) <= L0*h, 'independent_first_anchor_tube_passes')
    ck(abs(u+v-Y*(h+gap)-z) <= L0*(h+gap),
       'independent_second_anchor_tube_passes')
    ck(abs(v/gap-Y) > L0, 'common_supplier_rejects_false_pair')

    # Intersect all three Y bands simultaneously.
    lo, hi = common_y_band(Q(9), Q(1), Q(1), Q(1),
                          Q(0), Q(0), Q(0), Q(10), Q(1))
    ck(lo == 8 and hi == 2, 'separate_Y_intersections_do_not_suffice')


def physical_acquisition():
    ctx.prec = 22000
    folder = ROOT/'r519'
    inp, sm, src, geom = [read(folder/name) for name in
        ('input.json', 'smooth.json', 'source704.json', 'anchor_exclusion.json')]
    ck(sm['input_sha256'] == src['input_sha256'] == digest(folder/'input.json'),
       'same_original_physical_input')
    ck(geom['source_sha256'] == digest(folder/'source704.json'),
       'same_complete_source')
    ck((inp['b'], inp['d'], inp['sigma']) == (1000, 2001, 1),
       'unchanged_fixed_height_parameters')
    ck(len(src['error_components']) == 4, 'all_four_source_debits')
    finite = arb(src['approximation'])
    ck(finite.rad() >= arb(src['arithmetic_radius']).upper(),
       'serialized_source_arithmetic_radius_retained')
    source_radius = max(arb(src['analytic_radius']).upper(),
        sum((arb(v).upper() for v in src['error_components'].values()), arb(0)).upper())
    source = finite+arb(0, source_radius)
    scale = arb(10)**sm['smooth_floor_places']
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green_radius = max(arb(sm['complete_Green_error']).upper(),
        sum((arb(v).upper() for v in sm['Green_error_components']), arb(0)).upper())
    F0 = smooth-source+arb(0, green_radius)
    ck(F0 < 0, 'original_anchor_sign')

    # Reuse the fixed exact cotangent expression. Raising Arb precision on the
    # old serialized 60-digit logarithm cannot reduce its input uncertainty.
    parent_path = ROOT/'r503'/'transport.py'
    spec = spec_from_file_location('r503_fixed_parent', parent_path)
    parent = module_from_spec(spec)
    spec.loader.exec_module(parent)
    T, lam, Y, alpha = parent.original_parent()
    Yold = (arb(sm['log10_Y'])*arb(10).log()).exp()
    ck(Yold.contains(Y), 'fresh_exact_Y_inside_old_serialized_enclosure')
    ck(Yold.rad() > arb('1e2570'), 'old_Y_uncertainty_exceeds_absolute_secant_band')
    ck(Y.rad() < arb('1e-3900'), 'exact_formula_restores_absolute_Y_precision')
    ck(abs(T-arb(sm['T'])) < arb('1e-55'), 'same_unfitted_height')

    qc, rc, pn, pv, integer = (int(inp[k]) for k in
        ('chart_q', 'chart_r', 'chart_P', 'chart_Pprev', 'chart_integer'))
    p, pp, q, r = map(int, geom['surviving_root_candidate_odd_chart']['matrix'])
    ck(pv*qc-pn*rc == 1 and pp*q-p*r == -1, 'unchanged_unimodular_charts')
    S0, S1 = qc*q+rc*p, qc*r+rc*pp
    D0, D1 = 2*S0+S1, S0+S1

    def coordinate(s):
        z = (1+s)/(2+s)
        t = (p+pp*z)/(q+r*z)
        return integer+(pn+pv*t)/(qc+rc*t)

    rstar = Q(253213163, 1337468359)
    ystar = coordinate(rstar)
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    Qstar = ystar.denominator
    ck(Qstar == D0*rstar.denominator+D1*rstar.numerator,
       'full_physical_denominator_without_cancellation')
    R = Q(1, 2*Qstar*Qstar)
    h0 = ystar-yc
    ck(0 < h0 < 1, 'positive_same_anchor_transport')
    transport = 14*ball(h0)+omega(ball(h0))
    Fstar = F0+Y*ball(h0)+arb(0, transport.upper())
    ck(Fstar < 0, 'same_secondary_cusp_negative_with_exact_Y')
    Amin, Amax = -Fstar.upper(), -Fstar.lower()
    lo, hi = map(Q, read(ROOT/'r521'/'complete_two_step.json')['terminal_s_box'])
    physical_left, physical_right = coordinate(hi), coordinate(lo)
    signs = []
    for k in (4, 16):
        x = ystar+k*R
        h = ball(k*R)
        ck(physical_left < x < physical_right,
           'signed_center_in_original_physical_terminal_box')
        ck(abs(arb(sm['original_window_coordinate'])+Y*ball(x-yc)) < 1,
           'entire_original_supplier_segment_valid')
        error = 14*h+omega(h)
        Fx = Fstar+Y*h+arb(0, error.upper())
        ck(Fx < 0 if k == 4 else Fx > 0, 'strict_opposite_original_graph_signs')
        signs.append({'offset_in_cusp_radii': k, 'F_enclosure': outer(Fx),
                      'normalized_by_Y_R': outer(Fx/(Y*ball(R))),
                      'global_transport_radius': outer(error)})
    # The existing root band still contains every root in the original box.
    rho = ball(6*R)
    log_bound = (1/rho).log()+arb(3)/2
    a = Amin/(Y.upper()+14+log_bound)
    b = Amax/(Y.lower()-14-log_bound)
    ck(a > rho and b < ball(16*R), 'same_surviving_root_band')
    ck(b-a > 0, 'no_uniqueness_from_signs')

    A_bound = arb(166*10**4053)
    ck(A_bound > Y+100, 'inherited_tiny_gap_modulus_still_contains_required_slope')
    # Do not evaluate exp(-A_bound) or pretend a physical gap has been acquired.
    return {
        'fixed_height': 'T0=H(1000/2001); original exact cotangent formula retained',
        'source_inputs': {str(p.relative_to(ROOT)): digest(p) for p in
            (folder/'input.json', folder/'smooth.json', folder/'source704.json',
             folder/'anchor_exclusion.json', parent_path)},
        'all_four_source_errors': src['error_components'],
        'source_analytic_radius_used': outer(source_radius),
        'source_serialized_arithmetic_radius': outer(finite.rad()),
        'complete_Green_radius_used': outer(green_radius),
        'fresh_Y_ball_absolute_precision_retained': Y.str(3000),
        'fresh_Y_arithmetic_radius': outer(Y.rad()),
        'old_Y_enclosure_radius_from_60_digit_log': outer(Yold.rad()),
        'unchanged_secondary_cusp_F': outer(Fstar),
        'physical_cusp_radius': outer(ball(R)),
        'original_physical_signs': signs,
        'remaining_root_offset_in_cusp_radii': outer(a/ball(R))[0:1]+outer(b/ball(R))[1:2],
        'root_existence': 'IVT on literal complete continuous source, conditional on inherited physical suppliers',
        'root_uniqueness': False,
        'actual_pair_source_secant_acquired': False,
        'original_actual_gap_cutoff_unchanged': True,
        'new_Lean_kernel_evidence': False,
    }


def main():
    finite_controls()
    physical = physical_acquisition()
    result = {
        'scope': 'exact finite controls and conditional directed physical arithmetic; not Lean/kernel acceptance',
        'physical': physical,
        'assertions': dict(COUNTS),
        'total_assertions': sum(COUNTS.values()),
    }
    (HERE/'joint_supplier.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'total_assertions': result['total_assertions'],
                      'original_physical_signs': physical['original_physical_signs'],
                      'fresh_Y_radius': physical['fresh_Y_arithmetic_radius'],
                      'old_Y_radius': physical['old_Y_enclosure_radius_from_60_digit_log']}))


if __name__ == '__main__':
    main()
