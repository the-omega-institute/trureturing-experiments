"""Exact guard and old scalar relaxation comparisons at the strict profiles."""
from fractions import Fraction as Q
from json import dumps
from pathlib import Path
from runpy import run_path

cover = run_path(str(Path(__file__).with_name("central-remaining-connected-guard.py")))
gram = cover["gram"]
BUDGET = cover["BUDGET"]
TAU_MIN = cover["TAU"]
roots = gram["roots"]
rectangle_lower = gram["rectangle_lower"]
all_radius_charge = gram["all_radius_charge"]


def compare_guards(y, z, x, trace):
    _, x2, _, x4, x5 = x
    checks = {
        "outside_3687_exchange_below_fourth_lower": x4 < Q(14499, 50000),
        "satisfies_3687_fourth_ceilings": x4 < min(Q(319, 1000), Q(161, 500), Q(811, 2500)),
        "outside_3690_high_trace": trace < TAU_MIN / 5 - Q(1531, 2500) * y,
        "satisfies_3690_joint_fifth_ceiling": x5 < Q(69, 500),
        "outside_3693_3695_3698_high_tail": x5 < Q(3, 25),
        "outside_3699_high_tail": x5 < Q(57, 500),
        "outside_3700_3697_latitude_tails": Q(507, 2000) < y < Q(14340243, 40000000),
        "outside_3702_rank_four": x5 > 0,
        "outside_3705_three_plane_box": x5 < Q(17, 200),
        "outside_3707_all_seven": x5 < Q(37, 500),
        "outside_3709_and_R451_wider_square": x4 > Q(1, 40000) > Q(1, 10**12),
        "outside_3711_first_box": x4 > Q(3, 100),
        "outside_3711_second_box_and_first_strip": x2 < Q(99999, 100000),
        "outside_3711_other_strips": x5 < Q(11, 1000),
        "outside_R450_Gram_panel": x5 < Q(1, 50),
        "outside_R451_extended_upper_gap": x5 < Q(111, 1000),
    }
    assert all(checks.values())
    assert y == Q(3, 10) and z == Q(59671, 10**6) and trace == Q(2617671, 10**6)
    assert Q(799, 200000) < x5 < Q(9, 1000)
    return checks


def old_model(y, x, trace):
    masses = tuple(map(Q, (".532", "2.641", "3.780")))
    tail_mass, n12 = Q(".418"), Q(0)
    tau, spread = TAU_MIN + Q(1, 10**6), Q(1, 10**6)
    h1, h2, a, b, c = x
    assert 0 < tau / 5 - trace < y and 0 < spread and TAU_MIN < tau < 15
    s, u, delta = a + b + c, b + c, 2 - h1 - h2
    tails = a, b, c
    caps_lower = tuple(rectangle_lower(h1, tail) + rectangle_lower(h2, tail) for tail in tails)
    assert all(mass < cap for mass, cap in zip(masses, caps_lower, strict=True))
    cross_cap_lower = 14 - 2 * roots(Q(5))[1]
    m_star_upper = max(0, tau - 3 - 2 * delta - u - cross_cap_lower - caps_lower[0])
    assert 0 <= m_star_upper < tail_mass < 4 - u and 0 <= n12 < 2 * delta

    leading_trace = 2 * (h1 + h2) + sum(masses) + 2 * n12
    physical_budget = BUDGET * Q(2, 15)
    gamma = 2 - Q(4, 25) * (3 + Q(25, 2) * physical_budget)
    leading_floor = 2 * tau - 18 - Q(3, 2) * physical_budget / (Q(1, 10) + gamma / 180)
    assert leading_trace > leading_floor

    alpha = tau - 3 - 2 * delta - u - sum(masses) - tail_mass
    assert 2 < alpha < 4
    # The piecewise-affine r-term reaches its maximum at b.
    r_max = b * alpha - 2 * (b - c)
    penalty = u * (1 - a)
    # With h = a - theta > 0, the theta term is a*M + penalty - (h*M + a*penalty/h).
    theta_max = a * tail_mass + penalty - 2 * roots(a * penalty * tail_mass)[0]
    f0 = 2 * sum(x[i] * x[j] for i in range(5) for j in range(i + 1, 5)) - 4 * trace + 6
    error_lower = delta * (6 + tau - trace) + 2 * roots((2 - delta) * delta * s * (3 - s))[0]
    loss = sum((3 - trace + tail) * mass for tail, mass in zip(tails, masses, strict=True))
    upper = f0 + 8 * (3 - trace) - error_lower + r_max + theta_max - loss
    budget = 10 * (3 - tau / 5)**2 - Q(5, 8) * y**2 - spread / 2
    assert upper < budget - Q(1, 1000)
    count, depth, slack, digest = all_radius_charge(h2, tails, masses, delta, Q(1, 10000))
    radius_receipt = dict(leaf_count=count, maximum_depth=depth, minimum_slack=slack, leaf_sha256=digest)
    return dict(tau=tau, delta_spread=spread, N=masses, M=tail_mass, n12=n12,
                rectangle_caps_lower=caps_lower, Mstar_upper=m_star_upper,
                leading_trace=leading_trace, leading_floor=leading_floor,
                alpha=alpha, old_r451_lhs_upper=upper, budget=budget,
                strict_slack=budget-upper, all_radius=radius_receipt)


def main():
    samples = cover["samples"]()
    guards = {}
    for key in ("strict", "strict_between_box_bounds"):
        sample = samples[key]
        guards[key] = compare_guards(sample["y"], sample["z"], sample["x"], sample["trace"])
    strict = samples["strict"]
    model = old_model(strict["y"], strict["x"], strict["trace"])
    print(dumps(dict(strict_guard_comparison=guards, old_scalar_model_at_strict_profile=model),
                default=str, indent=2))


if __name__ == "__main__":
    main()
