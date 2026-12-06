"""Certify fifteen-qubit readout with any number of visible labels."""

from fractions import Fraction
from role_certificate import core_dual_scores, cube_rotations
import sympy as sp
from spin_certificate import cg, sub
import json
from pathlib import Path
from flint import arb, acb, arb_mat, acb_mat, ctx
from spin_certificate import adj, eye, hermitian_positive
from star_certificate import star_columns, star_budget
from verify import RECIPROCAL_SUCCESS

ctx.prec = 384
one = arb(1)
g = arb(RECIPROCAL_SUCCESS.numerator) / RECIPROCAL_SUCCESS.denominator
v, pair, targets, top, Z = star_columns()
w = json.loads(Path(__file__).with_name("all_label_witness.json").read_text())
eta = arb(w["eta"]) / w["star_scale"]
assert 0 < eta < 1
star_cost, scores = star_budget(w, top, Z, eta)

weights = [
    Fraction(84, 1681),
    Fraction(4606, 55473),
    Fraction(15460, 65559),
    Fraction(151725, 240383),
]
moments = [
    Fraction(-84, 1681),
    Fraction(-882, 18491),
    Fraction(-14460, 21853),
    Fraction(-995925, 240383),
]


def to_ball(x):
    return arb(x.numerator) / x.denominator


costs = []
for sign in (-1, 1):
    terms = []
    for l, W, M in zip((1, 3, 5, 7), weights, moments):
        terms += [
            (l + 1) * ((l + 1) * W + sign * M) / (2 * l + 1),
            l * (l * W - sign * M) / (2 * l + 1),
        ]
    costs.append(sum(to_ball(t).sqrt() for t in terms) ** 2)
C = min(costs)
charges = [
    min(x for i, x in enumerate(scores) if max(targets[i]) in group)
    for group in ((0,), (1, 2, 3), (4, 5, 6), (7,))
]
charges[0] = min(charges[0], C)
assert max(charges[1:]) < 16
lower = sum(n * q for n, q in zip((8, 24, 24, 8), charges))
upper = 4 * (star_cost + 2 * eta * C)
print("all-label rate bounds", g * g / upper, g * g / lower, flush=True)
# A uniform lower bound on a branch assigned to one off-diagonal unordered pair.
# Rebuild the two free output-spinor columns at odd signal spin.
for b in (1, 4, 7):
    S = acb_mat(2, 2)
    num = 0
    for l in (1, 3, 5, 7):
        transform = arb_mat(2 * l + 1, 64)
        for k in range(8):
            for t in range(8):
                m = 7 - k - t
                if abs(m) <= l:
                    transform[l - m, 8 * k + t] = cg(7, 7, l, 7 - 2 * k, 7 - 2 * t)
        signal = acb_mat(transform) * sub(pair, range(64), [b])
        for J in (2 * l - 1, 2 * l + 1):
            z = acb_mat(J + 1, 2)
            for a in (0, 1):
                for k in range(2 * l + 1):
                    m = 1 - 2 * a + 2 * (l - k)
                    if abs(m) <= J:
                        coeff = cg(1, 2 * l, sp.Rational(J, 2), 1 - 2 * a, 2 * (l - k))
                        z[(J - m) // 2, a] += (
                            coeff * (arb(J + 1) / 2).sqrt() * signal[k, 0]
                        )
            reg = adj(z) * z + acb_mat(eye(2)) * (one / 10**12)
            delta = reg.det().real.sqrt()
            root = (reg + acb_mat(eye(2)) * delta) / (
                reg.trace().real + 2 * delta
            ).sqrt()
            S += root - acb_mat(eye(2)) * (one / 10**6)
            num += 1
    hermitian_positive(S - acb_mat(eye(2)) * 4)
    print("pair", b, "has per-order cost >16", flush=True)

assert g * g / upper > arb(722602177) / 10**12
assert g * g / lower < arb(722602254) / 10**12

# Bound the supporting price of each off-diagonal class at the exact optimum.
# One percent more demand for just that class has the following feasible cost.
bumped = json.loads(
    Path(__file__).with_name("increased_demand_witness.json").read_text()
)
assert lower > arb(7968) / 10
for class_id, other_vertices, count in [
    (1, (1, 2, 3), 24),
    (2, (4, 5, 6), 24),
    (3, (7,), 8),
]:
    witness = dict(w, **bumped[str(class_id)])
    fraction = arb(witness["eta"]) / witness["star_scale"]
    assert 0 <= fraction <= 1
    indices = [i for i, target in enumerate(targets) if max(target) in other_vertices]
    star, _ = star_budget(witness, top, Z, fraction, indices)
    bumped_cost = 4 * (star + 2 * fraction * C)
    charge_bound = (bumped_cost - arb(7968) / 10) * 100 / count
    assert charge_bound < 16
    print("distance class", class_id, "supporting charge <", charge_bound.upper())

# After excluding single-pair branches, omitting either role type increases
# the exact optimum cost. Rotate the missing role to vertex zero.
assert C > arb(270149) / 10000
assert upper < arb(796828) / 1000
rotation_list = cube_rotations(v)
for missing in ("star", "diagonal"):
    data = json.loads(
        Path(__file__).with_name("missing_" + missing + "_witness.json").read_text()
    )
    representatives = (1, 4, 7) if missing == "star" else (0, 1, 4, 7)
    shrink = one / 100 if missing == "star" else one / 5000
    prices = core_dual_scores(
        data, targets, Z, rotation_list, representatives, one / 100000, shrink
    )
    cell_cost = {}
    for a in range(8):
        for b in range(8):
            choices = [prices[i, a, b] for i in {a, b} if missing != "star" or i != 0]
            if a == b and (missing != "diagonal" or a != 0):
                choices.append(arb(270149) / 10000)
            cell_cost[a, b] = min(choices)
    total = sum(cell_cost.values())
    assert total > (arb(82948) / 100 if missing == "star" else arb(7969667) / 10000)
    print(
        "cost with missing", missing, "role exceeds the attainable cost", total.lower()
    )

    if missing == "diagonal":
        # Permit dedicated single-pair labels on every off-diagonal edge.
        capped_cost = sum(
            price if a == b else min(price, arb(16))
            for (a, b), price in cell_cost.items()
        )
        assert capped_cost > arb(7969667) / 10000
    else:
        # Mix the missing-star prices with the all-label prices. Both charge
        # every available star and dedicated diagonal within its own budget.
        # The convex combination also prices every dedicated edge below 16.
        mixed_cost = arb(0)
        for distance, vertex in enumerate((0, 1, 4, 7)):
            orbit = {(perm[0], perm[vertex]) for perm in rotation_list}
            assert len(orbit) == (8, 24, 24, 8)[distance]
            for cell in orbit:
                price = (4 * charges[distance] + cell_cost[cell]) / 5
                if distance:
                    assert price < 16
                mixed_cost += price
        assert mixed_cost > arb(80335) / 100
        missing_star_bound = g * g / mixed_cost
        print("missing-star rate upper bound", missing_star_bound.upper())

# Seven local upgrades produce a fifteen-label reader. Each upgraded or
# original block supplies the same share to every incident ordered address.
eight = json.loads(Path(__file__).with_name("eight_label_witness.json").read_text())
original_cost, _ = star_budget(eight, top, Z, arb(0))
assert 4 * original_cost < arb(79934) / 100
assert missing_star_bound < g * g / (4 * original_cost)
upgraded_cost = upper / 4
fifteen_lower = 2 * g * g / (original_cost + 7 * upgraded_cost)
fifteen_upper = g * g / (arb(7969667) / 10000)
assert fifteen_lower > arb(722318428) / 10**12
assert fifteen_upper < arb(722475552) / 10**12
print("fifteen-label rate bounds", fifteen_lower.lower(), fifteen_upper.upper())
