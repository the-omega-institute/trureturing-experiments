"""Replay exact arithmetic for the complex fourth-minor bound."""
from fractions import Fraction as Q
from math import isqrt
import json

CUTOFF = Q(717, 50)
A, S, GAMMA = 3 - CUTOFF / 5, Q(69, 250), Q(25, 24)
B = Q(50, 3) * A**2
H = 1 - A - S


def rho(y):
    denominator = 3 + Q(7, 40) + (B - GAMMA * y**2) / Q(21, 20)
    return Q(5, 9) / denominator


assert 0 < S < Q(1, 2)
assert 2 < 3 - A - A / S
assert 3 + A * (1 / S - 1) < 4
assert B == GAMMA * (4 * A)**2
assert Q(7, 80) + B / Q(21, 10) < Q(1, 4)

WINDOW = (Q(2, 25), Q(9, 20))
Y_LO, Y_HI = WINDOW
V0 = Q(9, 40)
assert 6 * V0**2 > B
preliminary = S * (2 + 1 / (9 * (3 + 2 * V0)))
vertex = preliminary / (2 * GAMMA)
assert 0 < Y_LO < vertex < Y_HI < 4 * A
assert all(GAMMA * y**2 + preliminary * (H - y) > B for y in WINDOW)
defect_max = B - preliminary * H + GAMMA * vertex**2
assert defect_max < Q(1, 25)
R_MAX, DELTA_MAX = Q(13, 25), Q(1, 20)
assert (B - GAMMA * Y_LO**2) / preliminary < R_MAX
assert R_MAX + 2 * DELTA_MAX < 1
assert 2 * DELTA_MAX * (1 - DELTA_MAX - R_MAX) > defect_max
assert S + R_MAX + DELTA_MAX < 1
assert max(S, R_MAX + DELTA_MAX) < 1 - DELTA_MAX
assert Q(2, 5) / Y_LO == 5

F_MAX = Q(1, 500000)
MINOR_RESIDUAL = Q(4690416, 10**9)
LINEAR_RESIDUAL = Q(1414214, 10**9)
marginal_upper = 3 + Y_HI
assert 2 - A - Y_HI - 6 * defect_max - F_MAX > Q(7, 6)
squared_residual = (
    Q(3, 5) * 2 * (2 + R_MAX + DELTA_MAX) * Q(3, 8)
    * marginal_upper * (marginal_upper - Q(7, 9))
)
assert squared_residual < 11
SPREAD_LOSS = Q(1, 5)
assert H - Y_HI - F_MAX > F_MAX
assert S > F_MAX
assert MINOR_RESIDUAL**2 > 11 * F_MAX
assert LINEAR_RESIDUAL**2 > F_MAX
assert 2 * DELTA_MAX < Q(1, 9)
assert (1 + Q(1, 3))**2 / 2 < 1
assert 1 - A - Y_HI - 6 * defect_max - F_MAX > 0
assert S * (H - Y_LO) * (2 * (2 - A - Y_LO) + 2) / 4 < SPREAD_LOSS

rho_max = rho(Y_HI)
assert 2 * (1 - R_MAX - DELTA_MAX) - rho_max * S / 2 > 0
spread_margin = Q(5, 6) - rho_max * (5 * S / 2 + 5 * SPREAD_LOSS)
assert spread_margin > 0


def sqrt_upper(value):
    scale = 10**9
    integer = value.numerator * scale**2 // value.denominator
    bound = Q(isqrt(integer) + 1, scale)
    assert bound**2 >= value
    return bound


def j2_base(y):
    bottom_mass = 2 - A - y - F_MAX
    assert bottom_mass > 0
    product = bottom_mass**2 + max(Q(0), 2 * bottom_mass - 3)
    signal = S * (H - y - F_MAX) * product / 20
    assert signal > MINOR_RESIDUAL**2
    return signal - 2 * MINOR_RESIDUAL * sqrt_upper(signal) + MINOR_RESIDUAL**2


step = Q(1, 10000)
tile_count = int((Y_HI - Y_LO) / step)
assert Y_LO + tile_count * step == Y_HI
min_floor = None
for j in range(tile_count):
    left = Y_LO + j * step
    right = left + step
    remaining = H - right - F_MAX
    j2 = j2_base(right)
    combined = (
        S * (H - right) / 5 + S * remaining
        + min(S, remaining) * (1 - A - right - F_MAX) / 2
        - LINEAR_RESIDUAL + 5 * j2
    )
    assert combined > 0
    floor = GAMMA * left**2 + 2 * S * (H - right) - B + rho(left) * combined
    assert floor > 0, (left, right, floor)
    if min_floor is None or floor < min_floor:
        min_floor, worst = floor, [str(left), str(right)]

active_right = Q(63, 200)
active_bound = j2_base(active_right) - SPREAD_LOSS * Q(1, 1000)
assert active_bound > Q(17, 2000)

y = Q(5, 16)
alpha = 1 - A - y
assert alpha == Q(1111, 2000)
assert GAMMA * y**2 - B + alpha**2 * (Q(1, 2) + Q(11, 108)) == -Q(510649, 172800000)
exact_tuples = {}
for threshold in (S, alpha / 2):
    remaining = alpha - threshold
    j1 = threshold * remaining + alpha**2 / 4
    j2 = threshold * remaining / 4
    excess_without_j2 = (
        GAMMA * y**2 + (2 + rho(y) / 5) * threshold * remaining + rho(y) * j1 - B
    )
    required = -excess_without_j2 / (5 * rho(y))
    margin = excess_without_j2 + 5 * rho(y) * j2
    assert j2 > required > 0 and margin > 0
    exact_tuples[str(threshold)] = {
        "R": str(remaining),
        "J1_lower": str(j1),
        "J2_lower": str(j2),
        "J2_needed_for_strictness": str(required),
        "budget_excess_lower": str(margin),
    }
assert exact_tuples[str(alpha / 2)]["J2_needed_for_strictness"] == "8152247572453/1075200000000000"

print(json.dumps({
    "trial_cutoff": str(CUTOFF),
    "threshold": str(S),
    "excluded_scalar_crossings": exact_tuples,
    "active_box_J2_strict_floor": "17/2000",
    "active_box_J2_replayed_floor": str(active_bound),
    "crossing_window": list(map(str, WINDOW)),
    "excluded_fifth_squared_singular_value": ["0", str(F_MAX)],
    "tiles": tile_count,
    "worst_tile": worst,
    "minimum_budget_floor": str(min_floor),
    "spread_absorption": str(spread_margin),
}, indent=2))
