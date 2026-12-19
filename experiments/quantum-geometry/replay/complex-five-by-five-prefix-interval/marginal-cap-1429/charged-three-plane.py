"""Exact rational replay of the charged cap and the three trace comparison."""
from hashlib import sha256
import json
from fractions import Fraction as Q

r, k = Q(99999, 100000), Q(201, 200)
y = (Q(147, 500), Q(153, 500))
z = (Q(11, 200), Q(13, 200))
tail = (Q(9, 100), Q(19, 200))
tau0 = Q(1429, 100)

h = k**2 - 1
assert h == Q(401, 40000)
trace_lower = tau0 / 5 - y[1] + z[0]
third_lower = trace_lower - 2 - 2 * tail[1]
assert third_lower == Q(417, 1000) > tail[1]

assert Q(3, 10)**2 == tail[0]
assert 1 - r <= Q(1, 300)**2
rect = 4 - 4 * (r * Q(3, 10) - Q(1, 300))
cap = Q(141, 50)
assert rect == Q(2110009, 750000) < cap

rho = Q(3, 10) / k
s = Q(14, 25)
assert Q(37, 50)**2 <= s
charge_gap = s + 2 * rho * Q(37, 50) - 1
assert rho == Q(20, 67)
assert charge_gap == Q(3, 1675) > 0
budget = (3 + s) * (2 + 2 * (1 - r) / h)
assert budget == Q(357246, 50125)

def cost(x):
    assert k**2 > x
    return k * (k + r) / (2 * (k**2 - x))

c3, cf = cost(third_lower), cost(tail[0])
assert c3 == Q(13433433, 7907000)
assert cf == Q(4477811, 4089000)
price = 1 / c3
residual = 1 - price * cf
assert price > 0 and residual == Q(4360, 12267) > 0
leading_two = 4 + 8 * (1 - r) + price * budget + 2 * residual * cap
assert leading_two == Q(19917196609022357, 1952717404462500) < Q(51, 5)

haar = 2 * tau0 - 12 - Q(40, 3) * (3 - tau0 / 5)**2 + Q(5, 6) * y[0]**2
upper = 2 * Q(51, 5) + 2 * tau0 - 2 * haar
assert haar == Q(4914953, 300000)
assert upper == Q(2432047, 150000)
assert haar - upper == Q(16953, 100000) > 0

sample = (Q(1), Q(1), Q(433, 1000), Q(93, 1000), Q(92, 1000))
assert list(sample) == sorted(sample, reverse=True)
assert y[0] <= Q(3, 10) <= y[1]
assert z[0] <= Q(3, 50) <= z[1]
assert sum(sample) == tau0 / 5 - Q(3, 10) + Q(3, 50)
assert r <= sample[1] <= 1 and all(tail[0] <= t <= tail[1] for t in sample[3:])

report = json.dumps({
    "box": {"y": y, "z": z, "x2": (r, Q(1)), "x4": tail, "x5": tail},
    "trace_rank_guards_sample": sample,
    "h": h, "x3_lower": third_lower, "rho_lower": rho,
    "charged_guard_excess": charge_gap, "charged_budget_upper": budget,
    "tail_rectangle_upper": rect, "tail_caps": cap, "costs": (c3, cf, cf),
    "dual_price": price, "tail_residual": residual, "leading_two_upper": leading_two,
    "U_lower": haar, "U_upper": upper, "exclusion_gap": haar - upper,
}, default=str, sort_keys=True, indent=2, allow_nan=False) + "\n"
assert sha256(report.encode()).hexdigest() == "cec51ff47d3db491918f0fc81251c43366b0a88bfc3a8ab4219a5853d8ff8026"

physical_budget = Q(4, 3) * (3 - tau0 / 5)**2 - y[0]**2 / 12
assert physical_budget == Q(59047, 3000000)
for plane, endpoint_weight, inner in ((1, Q(1, 25), Q(1, 6)), (2, Q(1, 10), Q(1, 3))):
    assert endpoint_weight + (1 - endpoint_weight) * inner == Q(plane, 5)
    assert endpoint_weight + (1 - endpoint_weight) * inner**2 == Q(plane * (plane + 1), 30)
trace_ceiling = 3 + Q(25, 2) * physical_budget
gamma = 2 - Q(4, 25) * trace_ceiling
coefficient = (Q(1, 5) + Q(9, 10) * gamma * Q(1, 3)**4) / 2
assert trace_ceiling == Q(779047, 240000)
assert gamma == Q(2220953, 1500000)
assert coefficient == Q(29220953, 270000000)
stronger_floor = 2 * tau0 - 12 - physical_budget / coefficient
assert stronger_floor == Q(23958458537, 1461047650) > haar

extended_head = Q(9999, 10000)
extended_tail = Q(17, 200)
extended_radius = Q(1007, 1000)
tail_square_root = Q(583, 2000)
assert tail_square_root**2 <= extended_tail < tail[0]
assert 1 - extended_head == Q(1, 100)**2
tail_cap = Q(23, 8)
assert 4 - 4 * (extended_head * tail_square_root - Q(1, 100)) < tail_cap

extended_h = extended_radius**2 - 1
extended_rho = tail_square_root / extended_radius
extended_surplus = Q(113, 200)
surplus_square_root = Q(1503, 2000)
assert extended_rho == Q(11, 38) and surplus_square_root**2 <= extended_surplus
assert extended_surplus + 2 * extended_rho * surplus_square_root - 1 == Q(3, 38000)
extended_budget = (3 + extended_surplus) * (2 + 2 * (1 - extended_head) / extended_h)
assert extended_budget == Q(10088237, 1404900)

def extended_cost(square):
    return extended_radius * (extended_radius + extended_head) / (2 * (extended_radius**2 - square))

extended_third_cost = extended_cost(third_lower)
extended_tail_cost = extended_cost(extended_tail)
extended_price = 1 / extended_third_cost
extended_residual = 1 - extended_tail_cost * extended_price
assert extended_third_cost == Q(20209483, 11940980)
assert extended_tail_cost == Q(429989, 395340)
assert extended_residual > 0
extended_l = 4 + 8 * (1 - extended_head) + extended_price * extended_budget + 2 * extended_residual * tail_cap
assert extended_l == Q(24082429490297538113, 2338461028386078750) < Q(103, 10)
assert 3 * stronger_floor - 2 * Q(103, 10) - 2 * tau0 == Q(10526092, 730523825) > Q(7, 500)

print("Exact charged three-plane exclusion verified.")
