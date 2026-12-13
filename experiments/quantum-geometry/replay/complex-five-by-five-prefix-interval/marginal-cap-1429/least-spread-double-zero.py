"""Replay the directed constants for the closed 1/40000 exclusion."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
import json


def check_linear_cofactors():
    indices = range(5)
    index_pairs = tuple(combinations(indices, 2))
    entry_weights = {entry: Counter() for entry in product(indices, repeat=2)}
    principal_pairs = Counter()

    for rows, columns in product(index_pairs, repeat=2):
        terms = []
        for row_pos, col_pos in product(range(2), repeat=2):
            diagonal_index = rows[1 - row_pos]
            if diagonal_index == columns[1 - col_pos]:
                sign = (-1) ** (row_pos + col_pos)
                entry = (rows[row_pos], columns[col_pos])
                terms.append((sign, diagonal_index, entry))
                entry_weights[entry][diagonal_index] += sign**2
        if len(terms) == 2:
            assert rows == columns
            first, second = rows
            assert terms == [(1, second, (first, first)), (1, first, (second, second))]
            principal_pairs[rows] += 1

    assert principal_pairs == Counter(index_pairs)
    reference_weights = {
        "head_to_middle": (1, 0),
        "head_to_tail": (1, 1),
        "middle_and_middle_to_tail": (2, 0),
        "tail_to_tail": (2, 1),
    }
    for (row, col), weights in entry_weights.items():
        assert weights == Counter(index for index in indices if index not in {row, col})
        low, high = sorted((row, col))
        if high < 2:
            continue
        if low < 2:
            group = "head_to_middle" if high == 2 else "head_to_tail"
        else:
            group = "middle_and_middle_to_tail" if low == 2 else "tail_to_tail"
        assert (weights[0] + weights[1], weights[2]) == reference_weights[group]

    return {
        "minors": len(index_pairs)**2,
        "principal_cross_terms": len(principal_pairs),
        "reference_weights_constant_and_middle_square": reference_weights,
    }


tau_min = Q(1429, 100)
m_min = tau_min / 5
delta = Q(1, 200)
epsilon = delta**2
root_width = Q(1, 400000000)
assert epsilon == Q(1, 40000) == 10000 * root_width

phases = ((1, 0), (0, 1), (-1, 0), (0, -1))
phase_sums = {
    power: tuple(sum(phases[(power * phase_index) % 4][part] for phase_index in range(4))
                 for part in range(2))
    for power in range(-2, 3)
}
assert phase_sums == {-2: (0, 0), -1: (0, 0), 0: (4, 0), 1: (0, 0), 2: (0, 0)}
vertices = [count * (count - 1) - 4 * count + 6 for count in range(6)]
assert vertices == [6, 2, 0, 0, 2, 6]

# Haar projector prefactors and the identical Gram and score terms.
haar_second = Q(1, 5 * 6)
assert 2 * 5 * haar_second == Q(1, 3)
assert 15 * Q(2, 3) == 10
assert Q(5, 4) * haar_second == Q(1, 24)
assert 15 * Q(1, 24) == Q(5, 8)
assert 15 * haar_second == Q(1, 2)
mixing_moment = Q(1, 5) - 2 * haar_second
assert mixing_moment == Q(2, 15)
assert mixing_moment * Q(2, 4) == Q(1, 15)
assert 15 * mixing_moment == 2

x_floor = Q(2899, 10000)
y_upper = 4 * (3 - m_min)
trace_offset = m_min - 2 - 2 * epsilon
x_lower = trace_offset - y_upper
assert y_upper == Q(71, 125)
assert 0 < x_floor < x_lower == Q(5799, 20000) < trace_offset < 1
gram_bound = Q(9, 20)
gram_square_upper = Q(5, 8) * y_upper**2
assert 0 < gram_square_upper < gram_bound**2
gram_error = 8 * gram_bound * delta + 16 * epsilon
assert gram_error == Q(18, 5) * delta + 16 * epsilon

cross_block_root_lower = Q(559, 250)
middle_root_lower = Q(673, 1250)
assert 0 < cross_block_root_lower**2 < 5
assert 0 < middle_root_lower**2 < x_floor

# The dilation gap is positive throughout 0 <= g <= 1 - x_floor.
k = 1 + Q(3, 8) * delta
rho = k**2 - 1
head_factor_lower = 1 - epsilon / 2
dilation_factor = (1 + epsilon / rho) / head_factor_lower
g_upper = 1 - x_floor
assert 0 < rho and 0 < head_factor_lower and 1 < dilation_factor
assert 0 < g_upper < 1
# The numerator of (g + rho)/(1 + rho) - g is affine in g.
cleared_differences = [(g + rho) - g * (1 + rho) for g in (0, g_upper)]
assert cleared_differences == [rho, rho * (1 - g_upper)]
assert min(cleared_differences) > 0
endpoint_head_charge = 2 * rho * dilation_factor
dilation_error = 4 * (rho + (g_upper + rho) * (dilation_factor - 1))

head_mass_error = 6 * epsilon
trace_error = 2 * epsilon
head_to_middle_mass_error = 4 * (delta + epsilon)
mass_error_before_x = head_mass_error + trace_error + head_to_middle_mass_error
assert mass_error_before_x == 4 * delta + 12 * epsilon
other_diagonal_sum = 4 * delta
minor_error = (
    4 * epsilon * 5
    + 4 * head_mass_error
    + 4 * trace_error
    + 2 * other_diagonal_sum
    + 2 * other_diagonal_sum**2
)
assert minor_error == 8 * delta + 84 * epsilon
mixed_error = dilation_error + minor_error

base = tau_min - 20 + 2 * cross_block_root_lower
# 6 sqrt(x) - 2x increases since x <= 1 gives 3/sqrt(x) - 2 >= 1.
# (trace_offset - x)_+ decreases, with value trace_offset - x_floor at x_floor.
minimum_slope = (
    base + 6 * middle_root_lower - 2 * x_floor - mass_error_before_x
    - Q(5, 4) * (trace_offset - x_floor)
)
assert minimum_slope == Q(54579, 80000) > 0
strict_lower = (
    x_floor * (base + 4 * middle_root_lower - x_floor - mass_error_before_x)
    + Q(5, 8) * (trace_offset - x_floor)**2
)
upper = 10 * (3 - m_min)**2 + 2 * mixed_error + gram_error
assert strict_lower == Q(1206979077, 3200000000)
assert upper == Q(298176767099, 800739990625)
rounded_lower = Q(377, 1000)
rounded_upper = Q(373, 1000)
assert strict_lower > rounded_lower > rounded_upper > upper
assert rounded_lower - rounded_upper == Q(1, 250)

print(json.dumps({
    "tau_min": tau_min,
    "delta": delta,
    "epsilon": epsilon,
    "root_width": root_width,
    "width_ratio": epsilon / root_width,
    "y_upper_derived": y_upper,
    "x_lower_derived": x_lower,
    "x_floor_for_replay": x_floor,
    "trace_offset": trace_offset,
    "sqrt5_strict_lower": cross_block_root_lower,
    "sqrt_x_floor_strict_lower": middle_root_lower,
    "gram_square_upper": gram_square_upper,
    "gram_norm_strict_upper": gram_bound,
    "gram_error_after_cancellation": gram_error,
    "mass_error_before_x": mass_error_before_x,
    "k": k,
    "rho": rho,
    "Q": dilation_factor,
    "g_upper": g_upper,
    "x3_equal_1_head_to_middle_charge_upper": endpoint_head_charge,
    "dilation_error": dilation_error,
    "minor_error": minor_error,
    "mixed_error": mixed_error,
    "cofactors": check_linear_cofactors(),
    "four_phase_sums": phase_sums,
    "cube_vertex_values": vertices,
    "haar_t_times_one_minus_t": mixing_moment,
    "cancelled_y_squared_coefficient": Q(5, 8),
    "lower_function_slope_bound": minimum_slope,
    "lower_function_strict_lower": strict_lower,
    "contradiction_upper": upper,
    "directed_gap_before_rounding": strict_lower - upper,
    "rounded_strict_lower": rounded_lower,
    "rounded_strict_upper": rounded_upper,
    "rounded_directed_gap": rounded_lower - rounded_upper,
}, default=str, indent=2))
