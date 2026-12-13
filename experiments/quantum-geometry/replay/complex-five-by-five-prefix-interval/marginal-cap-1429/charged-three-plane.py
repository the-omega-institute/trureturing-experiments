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
print("Exact charged three-plane exclusion verified.")
