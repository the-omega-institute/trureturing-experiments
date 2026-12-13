"""Check the finite premises of fixed-retention Pell steering and nonreturn."""

from contextlib import redirect_stdout
from fractions import Fraction as F
from io import StringIO
import json
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CROSSINGS = "ch39-folded-pell-unbounded-crossings"


def audit_steering(bounds, crossings):
    c_min, c_max = map(F, bounds["retention"])
    radial_cap = F(bounds["radial_cap"])
    cap = F(bounds["t_and_abs_h_cap"])
    alpha = F(bounds["transverse_jacobian_bound"])
    beta = F(bounds["log_slope_to_transverse"])
    gamma = F(bounds["h_to_log_slope_increment"])
    decay = F(bounds["matched_slope_decay"])
    assert (radial_cap, cap) == (F(1, 4), F(137, 10000))
    assert (alpha, beta, gamma, decay) == (F(16, 25), F(4, 25), F(11, 100), F(7, 10))
    crossings["audit_contraction"](bounds)

    e_min, e_max = ((1 - c) / (1 + c) for c in (c_max, c_min))
    growth_min, growth_max = F(11, 10), F(6, 5)
    assert 0 < c_min <= c_max < 1 and 0 < e_min <= e_max < 1
    assert (1 - e_max * cap) / (1 - e_min) > growth_min
    assert (1 + e_max * cap) / (1 - e_max) < growth_max
    assert growth_max * c_max**3 < 1
    assert 3 * c_min**2 > F(7, 4)

    # The signed extension of the radial coordinate preserves the derivative
    # majorants because s enters through s^2. Its lower face needs Z <= 5/3.
    scale_sq = F(101, 100)**2
    denominator = F(8, 5)
    assert scale_sq < (1 + radial_cap) / (1 - radial_cap)

    # Only Y and Z depend on P. Their P derivatives are bounded by scale_sq.
    mobius_sq = F(3, 25)**2
    radial_p = 2 * scale_sq / denominator**2
    trace_p = mobius_sq * scale_sq / denominator
    trace_p += mobius_sq * (1 + scale_sq) * scale_sq / denominator**2
    assert max(radial_p, trace_p) < 2

    # On the boundary P=0, row 1 makes t,h positive. Row 3 maps
    # (t,h) to (t^2/(2-s^2), th). It preserves positivity and reduces h.
    assert e_min**2 / 2 > 0 and 0 < cap < 1
    interval, step = crossings["Interval"], crossings["step"]
    zero = interval(0)
    retention = interval(c_min, c_max)
    boundary = step((zero, zero, zero, zero), "1", retention)
    assert boundary[2].lo > 0 and boundary[3].lo > 0
    after_axis = step(boundary, "3", retention)
    assert after_axis[2].lo > 0 and after_axis[3].lo > 0

    return {
        "comparison_retention_closed": [str(c_min), str(c_max)],
        "side_ratio_multiplier_bounds": [str(growth_min), str(growth_max)],
        "transverse_P_derivative_bound": "2",
        "matched_terminal_decay": str(decay),
    }


def audit_language(language, weak):
    follow = language["follow"]
    transitions = language["TRANSITIONS"]
    accepting = language["ACCEPTING"]
    block = weak["block"]
    assert block == "11111111111112333333332132"
    assert len(block) == 26 and gcd(block.count("3"), len(block)) == 1

    # Base cases and two-cycles verify all allowed exponents.
    assert follow("3333") == follow("33", 14) == 14
    assert follow("13", 14) == 14
    assert follow("3", 14) == 9 and follow("33", 9) == 9
    assert follow("11", 9) == 9

    connectors = {4: "1", 9: "", 10: "12", 14: "2"}
    for tag, connector in connectors.items():
        assert follow(connector, 9) == tag
        assert set(transitions[tag]) <= connectors.keys()
    first_class, second_class = {4, 14}, {9, 10}
    assert {state for tag in first_class for state in transitions[tag]} <= second_class
    assert {state for tag in second_class for state in transitions[tag]} <= first_class
    assert {transitions[tag][1] for tag in first_class} == {10}
    assert {transitions[tag][0] for tag in second_class} == {4}
    assert follow(weak["entry"]) == follow(block, 9) == follow(block, 10) == 10
    image = {follow(block, tag) for tag in range(len(transitions))}
    assert image == {10, 14} and image & accepting == {10}
    assert len(weak["native_entry_addresses"]) == len(weak["entry"])
    assert len(weak["native_loop_addresses"]) == len(block)
    return {
        "steering_prefix_terminal_tag": 9,
        "four_state_connectors_from_tag_9": connectors,
        "threshold_suffix_terminal_tags": {"132": 10, "231": 4},
        "block_image": sorted(image),
        "accepted_block_terminal_tag": 10,
        "least_backward_row_period": len(block),
    }


def main():
    if not __debug__:
        raise RuntimeError("Run the replay with Python assertions enabled.")
    bounds = json.loads((HERE / f"{CROSSINGS}-inputs.json").read_text())["matched_terminal_slope"]
    crossings = run_path(str(HERE / f"{CROSSINGS}.py"))
    steering = audit_steering(bounds, crossings)

    # Recompute the landed certificate and native address checks in place.
    critical = run_path(str(HERE / "ch39-folded-pell-critical-return.py"))
    language = run_path(str(HERE / "ch39-folded-pell-native-language.py"))
    with redirect_stdout(StringIO()) as report:
        critical["main"]()
    previous = json.loads(report.getvalue())
    with redirect_stdout(StringIO()):
        language["main"]()

    weak = previous["weaker_first_exit_premises"]
    c_min, c_max = map(F, bounds["retention"])
    weak_min, weak_max = map(F, weak["retention"])
    eta_min, eta_max = 1 - weak_max, 1 - weak_min
    assert c_min < weak_min < weak_max < c_max
    assert eta_max < F(previous["strict_critical_strength_bracket"][0])
    assert weak["positive_outward_faces_and_opposite_endpoint_drifts"]
    assert weak["positive_asymptotic_expansion"]
    assert F(weak["uniform_squared_score_excess_gt"]) == F(17, 10**6)
    print(json.dumps({
        "steering_premises": steering,
        "native_language": audit_language(language, weak),
        "weaker_nonreturn_premises": {
            "block": weak["block"],
            "retention_open": [str(weak_min), str(weak_max)],
            "strength_open": [str(eta_min), str(eta_max)],
            "uniform_squared_score_excess_gt": weak["uniform_squared_score_excess_gt"],
            "outward_faces_and_opposite_endpoint_exits_checked": True,
        },
    }, indent=2))


if __name__ == "__main__":
    main()
