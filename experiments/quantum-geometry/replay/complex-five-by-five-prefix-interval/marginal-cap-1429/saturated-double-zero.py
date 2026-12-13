"""Exact replay of the scalar and second-minor identities."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from hashlib import sha256
from json import dumps

HEAD, NULL = {0, 1}, {3, 4}
INDICES = range(5)
PAIRS = tuple(combinations(INDICES, 2))
D_SUPPORT = {0, 1, 2}
ENTRIES = {(i, j) for i, j in product(INDICES, repeat=2)
           if not (i in HEAD and j in HEAD)}

def minor_weights():
    # A derivative term is (sign, base index, transverse entry).
    def term(sign, i, j, k, l):
        return [(sign, i, (k, l))] if i == j and i in D_SUPPORT and (k, l) in ENTRIES else []

    weights = defaultdict(lambda: [0, 0])
    for (i, k), (j, l) in product(PAIRS, repeat=2):
        terms = (term(1, i, j, k, l) + term(1, k, l, i, j)
                 + term(-1, i, l, k, j) + term(-1, k, j, i, l))
        # Once the head block is zero no minor contributes cross terms.
        assert len(terms) <= 1
        for sign, d, entry in terms:
            weights[entry][int(d == 2)] += sign**2
    groups = {
        "head_to_third": (HEAD, {2}, [1, 0]),
        "head_to_null": (HEAD, NULL, [1, 1]),
        "third_and_third_to_null": ({2}, {2} | NULL, [2, 0]),
        "null_to_null": (NULL, NULL, [2, 1]),
    }
    covered = set()
    for rows, cols, expected in groups.values():
        group = {(i, j) for i, j in product(rows, cols)} | {(j, i) for i, j in product(rows, cols)}
        assert covered.isdisjoint(group) and all(weights[entry] == expected for entry in group)
        covered.update(group)
    assert covered == ENTRIES
    return {name: weight for name, (_, _, weight) in groups.items()}

# Gaussian integers represented by (real, imaginary) pairs.
PHASES = ((1, 0), (0, 1), (-1, 0), (0, -1))
phase_sum = {k: tuple(sum(PHASES[(k*j) % 4][component] for j in range(4))
                      for component in range(2)) for k in range(-2, 3)}
assert phase_sum == {-2: (0, 0), -1: (0, 0), 0: (4, 0), 1: (0, 0), 2: (0, 0)}

vertices = [k*(k-1) - 4*k + 6 for k in range(6)]
assert vertices == [6, 2, 0, 0, 2, 6]
assert Q(11, 5)**2 < 5
# On [24/5,6], N-4 is at least 4/5 and (6-N)^2/2 at most 18/25.
assert Q(24, 5)-4 == Q(4, 5) > (6-Q(24, 5))**2/2 == Q(18, 25)

tau_min = Q(1429, 100)
y_min, y_max = Q(147, 500), Q(153, 500)
z_min, z_max = Q(11, 200), Q(13, 200)
x_min = tau_min/5 - y_max + z_min - 2
x_max = tau_min/5 - y_min + z_max - 2
sqrt_lower = Q(779, 1000)
assert x_min == Q(607, 1000) and x_max == Q(629, 1000)
assert sqrt_lower**2 < x_min
lower = tau_min - Q(83, 5) + 4*sqrt_lower
assert lower == Q(403, 500)
haar_factor = (Q(1, 5) - Q(1, 15)) * 2/4
assert haar_factor == Q(1, 15)
haar_ceiling = ((4*(3-tau_min/5))**2-y_min**2)/24
assert haar_ceiling == Q(59047, 6000000)
upper = haar_ceiling / (haar_factor*x_min)
assert upper < Q(1, 4)
margin = lower - Q(1, 4)
assert margin == Q(139, 250)

receipt = dumps({
    "guard_x": [x_min, x_max],
    "minor_weights_constant_and_x": minor_weights(),
    "four_phase_frequency_sums": phase_sum,
    "cube_vertex_values": vertices,
    "cross_block_cap_strict": Q(24, 5),
    "sqrt_x_rational_lower": sqrt_lower,
    "M_strict_lower": lower,
    "haar_factor_times_x": haar_factor,
    "haar_score_upper": haar_ceiling,
    "M_direct_upper": upper,
    "M_relaxed_strict_upper": Q(1, 4),
    "margin_strict": margin,
}, default=str, indent=2) + "\n"
assert sha256(receipt.encode()).hexdigest() == "337dcf2b8cc5f99284fd19083a00fc94ef2f99df7135b6da76830c189f5eebd3"

epsilon = Q(1, 10**12)
delta = Q(1, 10**6)
radius = 1 + Q(1, 10**5)
radius_gap = radius**2 - 1
nearby_x_min = x_min - 2 * epsilon
nearby_x_max = x_max + 2 * epsilon
weight_correction = (1 + radius_gap / (1 - nearby_x_max)) / (1 - epsilon / 2)
assert 2 * (1 + epsilon / radius_gap) * weight_correction < Q(2001, 1000)

assert delta**2 == epsilon
assert Q(2237, 1000)**2 > 5 and Q(2829, 1000)**2 > 8
assert 2 * Q(2237, 1000) * (2 + Q(2829, 1000)) < 22
mixed_error = 880 * delta + 64 * epsilon + Q(1, 500)
assert mixed_error < Q(1, 250)

assert Q(779, 1000)**2 <= nearby_x_min
nearby_lower = Q(1429, 100) - Q(83, 5) + 4 * Q(779, 1000) - 4 * delta - 14 * epsilon
nearby_upper = 15 * (haar_ceiling + Q(2, 15) * Q(1, 250)) / nearby_x_min
assert nearby_lower > Q(4, 5)
assert nearby_upper < Q(27, 100)

# Coefficient spread only, with no least-spread or trace-band condition.
spread = Q(21, 50)

trace_bound = tau_min / 5 - spread - 2 - 2 * epsilon
smallest_middle_square = Q(437999, 10**6)
middle_root_lower = Q(3309, 5000)
assert trace_bound >= smallest_middle_square > middle_root_lower**2
cross_root_lower = Q(559, 250)
assert cross_root_lower**2 < 5

gram_root_upper = Q(3321, 10000)
assert gram_root_upper**2 > Q(5, 8) * spread**2
diagonal_upper = (gram_root_upper + 4 * delta)**2 / smallest_middle_square
assert diagonal_upper < Q(63, 250)

spread_lower = (tau_min - 20 + 2 * cross_root_lower
         + 4 * middle_root_lower - smallest_middle_square
         - Q(63, 250) - 4 * delta - 14 * epsilon)
assert spread_lower > Q(719, 1000)

k = 1 + delta
h = k**2 - 1
directional_budget = 2 * (1 + epsilon / h) / (1 - epsilon / 2)
spread_mixed_error = (2 * (directional_budget - 2) + 2 * h * directional_budget
               + 880 * delta + 64 * epsilon)
assert spread_mixed_error < Q(1, 1000)

mean_upper = Q(2, 3) * (3 - tau_min / 5)**2 + spread**2 / 24
assert mean_upper == Q(31189, 1500000)
spread_upper = (15 * mean_upper + Q(2, 1000)) / smallest_middle_square
assert spread_upper < Q(717, 1000)

print("Exact double-zero face and both neighborhoods verified.")
