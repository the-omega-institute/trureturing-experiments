"""Exact finite audits of shared-anchor Lipschitz and C1 supplier feasibility.

The source values in these interpolation controls are synthetic finite data.
No reacquisition of the complete Bernoulli source or physical roots is claimed.
The physical sign audit uses inherited complete-supplier enclosures. Python
>= 3.12 and python-flint are required; output is source-relative.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import hashlib
import json
import random
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
HERE = Path(__file__).resolve().parent
COUNTS = Counter()


def ck(condition, label):
    assert condition, label
    COUNTS[label] += 1


def forbidden(p, q, bound):
    return bound > 0 and (p, q) in ((bound, -bound), (-bound, bound))


def elimination(h, gap, bound, u, v, ybox, zbox):
    """Eliminate common z, then choose one common Y and one common z."""
    yl, yu = ybox
    zl, zu = zbox
    lower = max(yl, v/gap-bound, (u-zu)/h-bound)
    upper = min(yu, v/gap+bound, (u-zl)/h+bound)
    if lower > upper:
        return None
    y = (lower+upper)/2
    zlower = max(zl, u-(y+bound)*h)
    zupper = min(zu, u-(y-bound)*h)
    ck(zlower <= zupper, 'eliminated_anchor_interval_is_nonempty')
    z = (zlower+zupper)/2
    p, q = (u-z)/h-y, v/gap-y
    ck(abs(p) <= bound and abs(q) <= bound, 'common_midpoint_slopes_obey_bound')
    return y, z, p, q


def polygon_vertices(h, gap, bound, u, v, ybox, zbox):
    """Independent bounded 2D half-plane feasibility by boundary intersections."""
    yl, yu = ybox
    zl, zu = zbox
    halfplanes = [
        (Q(1), Q(0), yu), (Q(-1), Q(0), -yl),
        (Q(0), Q(1), zu), (Q(0), Q(-1), -zl),
        (h, Q(1), u+bound*h), (-h, Q(-1), -u+bound*h),
        (gap, Q(0), v+bound*gap), (-gap, Q(0), -v+bound*gap),
    ]
    vertices = set()
    for (a, b, c), (d, e, f) in combinations(halfplanes, 2):
        determinant = a*e-b*d
        if determinant == 0:
            continue
        y, z = (c*e-b*f)/determinant, (a*f-c*d)/determinant
        if all(aa*y+bb*z <= cc for aa, bb, cc in halfplanes):
            vertices.add((y, z))
    return vertices


def segment_derivative(mean, endpoint, bound):
    """Continuous piecewise affine derivative, returned as exact trapezoids."""
    if abs(mean) == bound:
        ck(mean == endpoint, 'saturated_segment_has_matching_endpoint')
        return [(Q(0), Q(1), mean, mean)]
    epsilon = (bound-abs(mean))/(4*bound)
    plateau = (mean-epsilon*endpoint)/(1-epsilon)
    ck(0 < epsilon <= Q(1, 4), 'positive_short_transition_width')
    ck(abs(plateau) < bound, 'unsaturated_plateau_strictly_inside_bound')
    return [
        (Q(0), epsilon, endpoint, plateau),
        (epsilon, 1-epsilon, plateau, plateau),
        (1-epsilon, Q(1), plateau, endpoint),
    ]


def check_segment(mean, endpoint, bound):
    pieces = segment_derivative(mean, endpoint, bound)
    ck(pieces[0][0] == 0 and pieces[-1][1] == 1,
       'derivative_covers_entire_normalized_segment')
    ck(pieces[0][2] == endpoint and pieces[-1][3] == endpoint,
       'common_endpoint_derivative_is_preserved')
    area = Q(0)
    for left, right, vl, vr in pieces:
        ck(left < right, 'nonempty_derivative_piece')
        ck(max(abs(vl), abs(vr)) <= bound, 'linear_derivative_extrema_obey_bound')
        area += (right-left)*(vl+vr)/2
    ck(area == mean, 'integrated_derivative_matches_exact_secant')
    for before, after in zip(pieces, pieces[1:]):
        ck(before[1] == after[0] and before[3] == after[2],
           'piecewise_derivative_is_continuous')


def audit_fixture(h, gap, bound, u, v, ybox, zbox):
    result = elimination(h, gap, bound, u, v, ybox, zbox)
    vertices = polygon_vertices(h, gap, bound, u, v, ybox, zbox)
    ck((result is not None) == bool(vertices),
       'interval_elimination_equals_independent_polygon_feasibility')
    if not vertices:
        return
    y, z, p, q = result
    ck(ybox[0] <= y <= ybox[1] and zbox[0] <= z <= zbox[1],
       'single_common_witness_stays_in_both_input_intervals')
    # A convex polygon has a non-forbidden point iff its vertex barycenter
    # is non-forbidden: the only forbidden points are the two opposite
    # saturation vertices, and their nontrivial convex combination is allowed.
    vy = sum((point[0] for point in vertices), Q(0))/len(vertices)
    vz = sum((point[1] for point in vertices), Q(0))/len(vertices)
    vp, vq = (u-vz)/h-vy, v/gap-vy
    ck(forbidden(p, q, bound) == forbidden(vp, vq, bound),
       'C1_boundary_test_equals_polygon_barycenter_test')


def physical_sign_audit():
    """Directed arithmetic on inherited full suppliers, not source reacquisition."""
    ctx.prec = 1024
    lane = HERE.parent.parent
    inherited_path = lane/'r541'/'signed_secondary_cusp.json'
    inherited = json.loads(inherited_path.read_text())

    def hull(serialized):
        ck(len(serialized) == 2, 'two_serialized_outward_endpoint_balls')
        # Each serialized endpoint is itself a ball. Neither midpoint is
        # substituted for an outward endpoint before taking the complete hull.
        return arb(serialized[0]).union(arb(serialized[1]))

    def outer(value):
        return [value.lower().str(90), value.upper().str(90)]

    original = lane/'r519'
    source_path = original/'source704.json'
    source = json.loads(source_path.read_text())
    for filename, key in (('input.json', 'input_sha256'),
                          ('smooth.json', 'smooth_sha256'),
                          ('source704.json', 'complete_source_sha256')):
        ck(hashlib.sha256((original/filename).read_bytes()).hexdigest() == inherited[key],
           'unchanged_original_physical_supplier_digest')
    components = inherited['all_four_source_errors']
    ck(len(components) == 4 and components == source['error_components'],
       'all_four_original_analytic_source_allocations_are_retained')
    component_upper_sum = sum((arb(value).upper() for value in components.values()), arb(0))
    analytic_radius = hull(inherited['analytic_radius_used'])
    ck(analytic_radius >= component_upper_sum,
       'serialized_analytic_radius_covers_sum_of_all_original_component_uppers')
    original_total_radius = arb(source['analytic_radius']).upper()
    ck(analytic_radius.contains(original_total_radius),
       'serialized_analytic_radius_retains_original_total_allocation')
    arithmetic_radius = hull(inherited['serialized_source_arithmetic_radius'])
    green_radius = hull(inherited['complete_anchor_Green_radius'])
    fstar = hull(inherited['signed_F_at_secondary_cusp'])
    y = hull(inherited['Y'])
    radius = hull(inherited['physical_cusp_radius'])
    right_branch = hull(inherited['right_box_distance_over_cusp_radius'])
    window = hull(inherited['same_window_coordinate'])
    ck(y > 14 and radius > 0 and fstar < 0,
       'inherited_positive_physical_scale_and_negative_secondary_cusp')
    ck(fstar.rad() >= (analytic_radius+arithmetic_radius+green_radius).upper(),
       'saved_physical_residual_hull_covers_all_saved_source_and_Green_radii')

    signs = []
    for multiplier in (4, 16):
        t = multiplier*radius
        ck(t > 0 and t < 1, 'complete_global_modulus_domain')
        omega = t*((1/t).log()+arb(3)/2)
        transport = 14*t+omega
        value = fstar+y*t+arb(0, transport.upper())
        ck(multiplier < right_branch,
           'physical_sample_inside_unchanged_original_right_branch')
        ck(abs(window)+abs(y*t) < 1,
           'physical_sample_inside_original_normalized_supplier_window')
        ck((value < 0) if multiplier == 4 else (value > 0),
           'inherited_full_supplier_strict_physical_sign')
        signs.append({
            'physical_offset_in_cusp_radii': multiplier,
            'physical_offset': outer(t),
            'complete_global_source_modulus': outer(omega),
            'smooth_plus_complete_source_transport_radius': outer(transport),
            'F_enclosure': outer(value),
            'normalized_window_absolute_upper': outer(abs(window)+abs(y*t)),
            'sign': 'negative' if multiplier == 4 else 'positive',
        })
    return {
        'scope': 'directed finite arithmetic on inherited full analytic suppliers; no source reacquisition or Lean/kernel acceptance',
        'arb_precision_bits': ctx.prec,
        'inherited_result_sha256': hashlib.sha256(inherited_path.read_bytes()).hexdigest(),
        'original_source_sha256': inherited['complete_source_sha256'],
        'all_four_source_allocation_strings': components,
        'sum_of_all_analytic_component_uppers': outer(component_upper_sum),
        'original_total_analytic_radius_upper': outer(original_total_radius),
        'retained_analytic_radius': outer(analytic_radius),
        'arithmetic_source_radius': outer(arithmetic_radius),
        'complete_Green_radius': outer(green_radius),
        'saved_residual_full_endpoint_hull': outer(fstar),
        'original_right_branch_extent_in_cusp_radii': outer(right_branch),
        'samples': signs,
        'conditional_original_root_existence_by_continuity': True,
        'root_uniqueness_or_two_root_existence_claimed': False,
    }


def main():
    constructions = 0
    for bound in (Q(1), Q(14), Q(3, 2)):
        for i in range(-8, 9):
            for j in range(-8, 9):
                p, q = bound*Q(i, 8), bound*Q(j, 8)
                if forbidden(p, q, bound):
                    ck(abs(p) == abs(q) == bound and p != q,
                       'opposite_saturations_have_incompatible_node_derivatives')
                    continue
                saturated = [value for value in (p, q) if abs(value) == bound]
                endpoint = saturated[0] if saturated else Q(0)
                check_segment(p, endpoint, bound)
                check_segment(q, endpoint, bound)
                constructions += 1

    fixtures = 0
    for bound in (Q(0), Q(1), Q(14)):
        for i in range(-8, 9):
            for j in range(-8, 9):
                p, q = bound*Q(i, 8), bound*Q(j, 8)
                h, gap, y, z = Q(7, 3), Q(2, 11), Q(3, 7), Q(-4, 9)
                u, v = z+h*(y+p), gap*(y+q)
                for ys, zs in ((Q(0), Q(0)), (Q(1), Q(0)),
                               (Q(0), Q(1)), (Q(1), Q(1))):
                    audit_fixture(h, gap, bound, u, v, (y-ys, y+ys), (z-zs, z+zs))
                    fixtures += 1

    generator = random.Random(558)
    def random_fraction():
        return Q(generator.randrange(-15, 16), generator.randrange(1, 8))
    for _ in range(4000):
        h = Q(generator.randrange(1, 8), generator.randrange(1, 8))
        gap = Q(generator.randrange(1, 8), generator.randrange(1, 8))
        bound = generator.choice((Q(0), Q(1, 3), Q(1), Q(14)))
        u, v = random_fraction(), random_fraction()
        ybox = tuple(sorted((random_fraction(), random_fraction())))
        zbox = tuple(sorted((random_fraction(), random_fraction())))
        audit_fixture(h, gap, bound, u, v, ybox, zbox)
        fixtures += 1

    # Each individual intersection with Y exists, but there is no COMMON Y.
    pair, anchor, ybox = (Q(0), Q(2)), (Q(8), Q(10)), (Q(0), Q(10))
    ck(max(ybox[0], pair[0]) <= min(ybox[1], pair[1]),
       'separate_pair_Y_intersection_countercontrol')
    ck(max(ybox[0], anchor[0]) <= min(ybox[1], anchor[1]),
       'separate_anchor_Y_intersection_countercontrol')
    ck(elimination(Q(1), Q(1), Q(1), Q(9), Q(1), ybox, (Q(0), Q(0))) is None,
       'triple_common_Y_intersection_is_required')

    for p, q in ((Q(1), Q(-1)), (Q(-1), Q(1))):
        result = elimination(Q(1), Q(1), Q(1), p, q,
                             (Q(0), Q(0)), (Q(0), Q(0)))
        ck(result is not None and forbidden(result[2], result[3], Q(1)),
           'Lipschitz_feasible_but_C1_impossible_saturated_countercontrol')

    physical = physical_sign_audit()
    result = {
        'scope': 'exact finite synthetic interpolation and inherited physical sign audits; no complete-source reacquisition or Lean/kernel acceptance',
        'python_minimum': '3.12',
        'arithmetic': 'exact fractions.Fraction interpolation; Arb 1024-bit inherited physical signs',
        'random_seed': 558,
        'common_Y_requires_one_triple_intersection': True,
        'C1_excludes_only_opposite_saturated_adjacent_slopes_for_positive_L': True,
        'finite_C1_slope_pair_constructions': constructions,
        'joint_interval_and_polygon_fixtures': fixtures,
        'physical_sign_audit': physical,
        'assertions': dict(sorted(COUNTS.items())),
        'total_assertions': sum(COUNTS.values()),
        'source_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'original_physical_sign_check_performed': True,
        'trureturing_sources_or_git_state_mutated': False,
    }
    Path(__file__).resolve().with_suffix('.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
