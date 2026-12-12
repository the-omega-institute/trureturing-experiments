from fractions import Fraction as Q
import json


def require(condition, message):
    if not condition:
        raise ValueError(message)


def atan_partial(x, terms):
    return sum(((-1) ** j * x ** (2 * j + 1) / (2 * j + 1)
                for j in range(terms)), Q())


# atan(1/2)+atan(1/3)=pi/4. The next term bounds the error.
pi_lo, pi_hi = (4 * (atan_partial(Q(1, 2), n) +
                       atan_partial(Q(1, 3), n)) for n in (4, 5))
require(3 < pi_lo < pi_hi < Q(22, 7), "directed pi bounds")
projection_floor = (9 - Q(45, 9)) / 8
require(projection_floor == Q(1, 2) > Q(7, 10) ** 2, "projection floor")

mass_sq = (1, 2, 3)
c = (-1, 2, -1)
alpha = Q(1, 2)
moments = (sum(ci * alpha ** 2 for ci in c),
           sum(ci * alpha ** 2 * a for ci, a in zip(c, mass_sq)),
           sum(ci * alpha * a for ci, a in zip(c, mass_sq)),
           sum(ci * alpha ** 3 for ci in c))
require(moments == (0, 0, 0, 0), "signed moments")
vacuum_loss = Q(5, 2) * Q(3, 2) * 4 ** 2 / 16
require(vacuum_loss == Q(15, 4), "second-difference bound")
s = 5
require(4 * mass_sq[0] < s < 4 * mass_sq[1], "one open channel")
require((mass_sq[0] - Q(s, 4)) ** 4 * (1 - Q(4, s)) == Q(1, 1280),
        "squared negative scalar-cut witness")

p_occ = 4
omega_shift = 1 + 2 + Q(3, 2 * (p_occ - 1))
vertex = Q(3, p_occ) + omega_shift / 2 + omega_shift ** 2 / (4 * p_occ)
require(vertex == Q(209, 64) < 4, "two-channel vertex bound")
cap = Q(1, 512)
negative_weight = sum(-ci for ci in c if ci < 0)
occupation_loss = negative_weight * cap * 4 * 4 ** 2 * Q(2, 3)
require(occupation_loss == Q(1, 6), "occupation bound")

aux_error_sq = sum((Q(11, 7) * (1 + Q(j ** 2, 2)) + 2 * j) ** 2
                   for j in (1, 2))
require(aux_error_sq == Q(18605, 196) < 100, "auxiliary error")
threshold = 50
require(threshold >= p_occ and Q(7, 10) - Q(10, threshold) > 0,
        "positive lower bound and open momentum triangle")
floor = 3 * (Q(7, 10) - Q(10, threshold)) ** 2 - occupation_loss - vacuum_loss / threshold
require(floor == Q(61, 120) and floor - Q(1, 2) == Q(1, 120),
        "closed threshold")
print(json.dumps({
    "auxiliary_error_squared_constant": str(aux_error_sq),
    "floor_over_pB": str(floor),
    "margin_over_pB": str(floor - Q(1, 2)),
    "occupation_loss_over_pB": str(occupation_loss),
    "p_threshold": threshold,
    "vacuum_loss_over_B": str(vacuum_loss),
}, sort_keys=True))
