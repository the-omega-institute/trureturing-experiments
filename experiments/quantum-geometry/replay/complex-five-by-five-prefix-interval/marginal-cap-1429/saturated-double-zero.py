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
print("Exact saturated double-zero contradiction verified.")
