"""Directed rational checks for four closed double-zero exclusions."""

import json
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import isqrt


TAU = F(1429, 100)
MEAN = TAU / 5
SPREAD = 4 * (3 - MEAN)
BUDGET = 10 * (3 - MEAN)**2
RADICAL_SCALE = 10**12

BOXES = (
    ("head_strip", 58, 150, 150, F(31, 50), F(1, 1000)),
    ("joint_extension", 62, 55, 55, F(3, 5), F(1, 1000)),
    ("equal_tail_ceilings", 110, 20, 20, F(11, 20), F(1, 1000)),
    ("split_tail_ceilings", 115, 14, 42, F(14, 25), F(1, 200)),
)


PREDECESSOR_BOXES = {
    "pr_3712": (F(1, 19600),) * 3,
    "pr_3716_symmetric": (F(1, 3969),) * 3,
    "pr_3716_asymmetric": (F(1, 16384), F(1, 529), F(1, 529)),
    "r453_all_trace_bridge": (F(1, 16384), F(1, 200), F(1, 2000)),
}
CENTRAL_TRACE_FLOOR = F(2607, 1000)


def check_cofactors():
    """Check the squared weights before the signed Gram contribution."""
    indices = range(5)
    pairs = tuple(combinations(indices, 2))
    weights = {entry: Counter() for entry in product(indices, repeat=2)}
    crosses = []
    for rows, cols in product(pairs, repeat=2):
        terms = []
        for r, c in product(range(2), repeat=2):
            other = rows[1-r]
            if other == cols[1-c]:
                entry = (rows[r], cols[c])
                sign = (-1)**(r+c)
                terms.append((sign, entry))
                weights[entry][other] += sign**2
        if len(terms) == 2:
            i, j = rows
            assert rows == cols and terms == [(1, (i, i)), (1, (j, j))]
            crosses.append(rows)
    assert tuple(crosses) == pairs
    for (i, j), weight in weights.items():
        assert weight == Counter(k for k in indices if k not in {i, j})
    return {"minors": len(pairs)**2, "principal_cross_terms": len(crosses)}


def sqrt_bounds(value):
    assert value >= 0
    lower = F(
        isqrt((value.numerator * RADICAL_SCALE**2) // value.denominator),
        RADICAL_SCALE,
    )
    upper = lower + F(1, RADICAL_SCALE)
    assert lower**2 <= value < upper**2
    return lower, upper if lower**2 < value else lower


def compare_boxes(ceilings, spectrum, predecessors):
    def sample_receipt(profile):
        x1, x2, x3, x4, x5 = profile
        assert 1 >= x1 >= x2 >= x3 >= x4 >= x5 >= 0
        coordinates = (1 - x2, x4, x5)
        assert all(value <= ceiling for value, ceiling in zip(coordinates, ceilings))
        differences = {
            name: [value - cap for value, cap in zip(coordinates, old)]
            for name, old in predecessors.items()
        }
        assert all(any(delta > 0 for delta in row) for row in differences.values())
        trace = sum(profile)
        assert trace < CENTRAL_TRACE_FLOOR
        return {
            "spectrum": profile,
            "trace": trace,
            "coordinate_minus_predecessor_ceiling": differences,
            "gap_below_central_trace_floor": CENTRAL_TRACE_FLOOR - trace,
        }

    factors = {
        name: [new / old for new, old in zip(ceilings, previous)]
        for name, previous in predecessors.items()
    }
    eta, b, c = ceilings
    head, fourth, fifth = eta * F(99, 100), b * F(99, 100), c * F(98, 100)
    assert 0 < head < eta and 0 < fifth < fourth < b and fifth < c
    interior = (1 - head / 2, 1 - head, F(1, 2), fourth, fifth)
    assert 1 > interior[0] > interior[1] > interior[2] > interior[3] > interior[4] > 0
    return {
        "new_over_old_ceiling_factors": factors,
        "contains_predecessor": {
            name: all(factor >= 1 for factor in ratios)
            for name, ratios in factors.items()
        },
        "closed_ceiling_sample": sample_receipt(spectrum),
        "strict_interior_sample": sample_receipt(interior),
    }


def certify(
    name, head_den, fourth_den, fifth_den, dilation_factor, margin, *,
    predecessors=PREDECESSOR_BOXES, cross_block_cap=None,
):
    d = F(1, head_den)
    eta = d**2
    b, c = F(1, fourth_den)**2, F(1, fifth_den)**2
    beta_max = b + c
    Z = F(1, fourth_den) + F(1, fifth_den)
    R = 2 * d + Z
    gram_offset = MEAN - 2 - beta_max
    floor = gram_offset - SPREAD
    assert 0 < 2 * eta < floor < gram_offset < 1
    assert 0 < c <= b <= 1 and 12 + beta_max < TAU < 15
    assert F(5, 8) * SPREAD**2 == BUDGET

    k = 1 + dilation_factor * d
    rho = k**2 - 1
    Q = (1 + eta / rho) / (k * (k + 1 - eta) / 2)
    a = 4 * eta / (2 - eta)
    row_score_error = (TAU - 12) * 2 * eta + (18 - TAU) * beta_max
    row_score_error += 2 * eta**2 + b**2 + c**2
    if cross_block_cap is None:
        root_lower, root_upper = sqrt_bounds(F(5))
        cross_block_cap = 7 - root_upper, 7 - root_lower
    cross_lower, cross_upper = cross_block_cap
    assert 0 <= cross_lower <= cross_upper <= 6
    base_lower = TAU - 6 - 2 * cross_upper
    base_upper = TAU - 6 - 2 * cross_lower
    assert base_lower + 6 * sqrt_bounds(floor)[0] - 2 * floor > 0

    def dilation(x):
        return 8 * ((1 - x + rho) * Q - (1 - x))

    def charge_caps(x, gram_bound, constrain_head=False):
        coefficient = (1 - x - eta) / (rho + eta)
        universal = 4 * R * gram_bound + 2 * R**2
        universal += max(0, -2 * coefficient) * 6 * eta
        if coefficient <= 2:
            return universal, None
        coupled = 4 * Z * gram_bound + 2 * Z**2
        slope = 4 * (gram_bound + Z)
        curvature = coefficient - 2
        if constrain_head:
            head = min(2 * d, slope / (2 * curvature))
            coupled += slope * head - curvature * head**2
        else:
            coupled += slope**2 / (4 * curvature)
        return universal, coupled

    def lower_residual(left, right):
        trace_gap = max(0, gram_offset - right)
        gram_squared = F(5, 8) * (SPREAD**2 - trace_gap**2)
        gram_upper = sqrt_bounds(gram_squared)[1]
        charge_upper = min(
            bound for bound in charge_caps(right, gram_upper) if bound is not None
        )
        lead_lower = left * (base_lower + 4 * sqrt_bounds(left)[0] - left)
        pair_upper = right * (
            a * sqrt_bounds(right)[1] + 4 * d * sqrt_bounds(1 - left)[1]
        )
        return (
            lead_lower + F(5, 8) * trace_gap**2 - BUDGET
            - pair_upper - max(dilation(left), dilation(right))
            - row_score_error - charge_upper
        )

    todo = [(floor, F(1), 0)]
    leaves = []
    while todo:
        left, right, depth = todo.pop()
        bound = lower_residual(left, right)
        if bound > margin:
            leaves.append((left, right, depth, bound))
        else:
            assert depth < 18, (name, left, right, bound)
            midpoint = (left + right) / 2
            todo.append((midpoint, right, depth + 1))
            todo.append((left, midpoint, depth + 1))
    assert leaves[0][0] == floor and leaves[-1][1] == 1
    assert all(leaf[0] < leaf[1] and leaf[3] > margin for leaf in leaves)
    assert all(prev[1] == nxt[0] for prev, nxt in zip(leaves, leaves[1:]))
    worst_leaf = min(leaves, key=lambda leaf: leaf[3])

    spectrum = (1 - eta / 2, 1 - eta, F(1, 2), b, c)
    comparison = compare_boxes((eta, b, c), spectrum, predecessors)

    receipt = {
        "name": name,
        "radii_denominators": [head_den, fourth_den, fifth_den],
        "closed_ceilings": [eta, b, c],
        "dilation_k": k,
        "rho": rho,
        "Q": Q,
        "row_score_error_upper": row_score_error,
        "middle_square_interval": [floor, F(1)],
        "margin_floor": margin,
        "leaf_count": len(leaves),
        "max_depth": max(leaf[2] for leaf in leaves),
        "minimizing_leaf": worst_leaf,
        "leaves_sha256": sha256(
            json.dumps(leaves, default=str, separators=(",", ":")).encode()
        ).hexdigest(),
        "new_box_sample": spectrum,
        "sample_trace": sum(spectrum),
        "sample_residual_lower": lower_residual(F(1, 2), F(1, 2)),
    }

    if name == "joint_extension":
        x = F(3, 10)
        trace_gap = gram_offset - x
        assert floor < x < gram_offset and (1 - x - eta) / (rho + eta) > 2
        local_gram = sqrt_bounds(F(5, 8) * (SPREAD**2 - trace_gap**2))
        uniform_gram = sqrt_bounds(BUDGET)
        root_x, root_g = sqrt_bounds(x), sqrt_bounds(1 - x)
        common = [
            x * (base + 4 * root_x[i] - x) + F(5, 8) * trace_gap**2 - BUDGET
            - x * (a * root_x[1 - i] + 4 * d * root_g[1 - i])
            - dilation(x) - row_score_error
            for i, base in enumerate((base_lower, base_upper))
        ]
        localized = [common[i] - min(charge_caps(x, local_gram[1 - i])) for i in range(2)]
        omitted = [common[i] - charge_caps(x, local_gram[1 - i])[0] for i in range(2)]
        uniform = [common[i] - min(charge_caps(x, uniform_gram[1 - i])) for i in range(2)]
        constrained = [
            common[i] - min(charge_caps(x, uniform_gram[1 - i], constrain_head=True))
            for i in range(2)
        ]
        assert localized[0] == lower_residual(x, x) > margin
        assert omitted[1] < -F(1, 100) and uniform[1] < -F(7, 100)
        assert constrained == uniform
        receipt["comparison_at_x3_3_over_10"] = {
            "coupled_localized_lower": localized[0],
            "dropped_head_charge_residual_upper": omitted[1],
            "uniform_gram_column_residual_upper": uniform[1],
        }
        comparison["scalar_residual_enclosures_at_x3_3_over_10"] = {
            "coupled_localized": localized,
            "head_charge_omitted": omitted,
            "uniform_gram": uniform,
            "uniform_gram_constrained_head_optimum": constrained,
        }

    assert receipt["sample_residual_lower"] > margin
    comparison["x3_floor_margin_lower"] = lower_residual(floor, floor)
    comparison["x3_one_margin_lower"] = lower_residual(F(1), F(1))
    assert comparison["x3_floor_margin_lower"] > margin
    assert comparison["x3_one_margin_lower"] > margin
    receipt["comparisons"] = comparison
    return receipt


def main():
    assert [n*(n-1) - 4*n + 6 for n in range(6)] == [6, 2, 0, 0, 2, 6]
    t_mean, t_second = F(1, 5), F(1, 15)
    assert 15 * (t_mean - t_second) == 2 and 15 * t_second == 1
    assert 15 * F(1, 24) == F(5, 8) and 15 * F(1, 30) == F(1, 2)
    print(json.dumps({
        "radical_scale": RADICAL_SCALE,
        "boxes": [certify(*box) for box in BOXES],
        "cofactors": check_cofactors(),
    }, default=str, indent=2))


if __name__ == "__main__":
    main()
