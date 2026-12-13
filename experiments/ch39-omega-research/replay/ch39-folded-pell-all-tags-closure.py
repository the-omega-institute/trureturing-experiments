"""Replay the finite premises of the positive tagged Pell closure theorem."""

from collections import deque
from contextlib import redirect_stdout
from fractions import Fraction as F
from io import StringIO
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
STEM = "ch39-folded-pell-"


def load(name):
    return run_path(str(HERE / f"{STEM}{name}.py"))


def reachable(transitions, start):
    seen = {start}
    pending = deque([start])
    while pending:
        for target in transitions[pending.popleft()]:
            if target not in seen:
                seen.add(target)
                pending.append(target)
    return seen


def reverse_orbit(transitions, accepting_tag):
    singleton = frozenset({accepting_tag})
    orbit = {singleton}
    pending = deque([singleton])
    while pending:
        tags = pending.popleft()
        for column in range(3):
            preimage = frozenset(
                tag for tag, successors in enumerate(transitions)
                if successors[column] in tags
            )
            if preimage not in orbit:
                orbit.add(preimage)
                pending.append(preimage)
    return orbit


def audit_language(language):
    transitions = language["TRANSITIONS"]
    follow = language["follow"]
    accepting = language["ACCEPTING"]
    initial = {0, 2, 3, 7, 8, 13}
    middle = {1, 5, 6, 11, 12, 15}
    terminal = {4, 9, 10, 14}

    with redirect_stdout(StringIO()):
        language["main"]()
    assert accepting == {0, 2, 4, 10}
    all_tags = set(range(len(transitions)))
    assert reachable(transitions, 0) == all_tags == set(range(16))
    for component in (initial, middle, terminal):
        for tag in component:
            mutually_reachable = {
                other for other in reachable(transitions, tag)
                if tag in reachable(transitions, other)
            }
            assert mutually_reachable == component

    middle_exits = [
        (tag, row, target)
        for tag in sorted(middle)
        for row, target in enumerate(transitions[tag], start=1)
        if target not in middle
    ]
    assert middle_exits == [
        (1, 1, 4), (5, 2, 10), (6, 3, 9),
        (11, 3, 14), (12, 2, 14), (15, 1, 9),
    ]
    assert all(set(transitions[tag]) <= terminal for tag in terminal)

    # The defect followed by one shrinking pair returns to its start.
    # Each additional shrinking pair then repeats the same closed path.
    for tag, shrink, defect, grow, defect_tag in (
        (0, "31", "32", "21", 8),
        (2, "32", "31", "12", 13),
    ):
        assert follow(shrink, tag) == follow(grow, tag) == tag
        assert follow(defect, tag) == defect_tag
        assert follow(shrink, defect_tag) == tag
        assert all(
            follow(block[:1], tag) in initial
            for block in (shrink, defect, grow)
        )
        assert follow(shrink[:1], defect_tag) in initial
    assert follow("2", 0) == 2 and follow("1", 2) == 0

    connectors = {4: "1", 9: "", 10: "12", 14: "2"}
    assert all(follow(word, 9) == tag for tag, word in connectors.items())
    even_class, odd_class = {4, 14}, {9, 10}
    for tag in even_class:
        assert set(transitions[tag]) <= odd_class and follow("2", tag) == 10
    for tag in odd_class:
        assert set(transitions[tag]) <= even_class and follow("1", tag) == 4

    orbit_sizes = {}
    for tag in sorted(accepting):
        orbit = reverse_orbit(transitions, tag)
        assert frozenset() in orbit
        if tag in {0, 2}:
            assert len(orbit) == 8 and all(preimage <= initial for preimage in orbit)
        else:
            assert len(orbit) == 16
            assert all(preimage & terminal for preimage in orbit if preimage)
        orbit_sizes[tag] = len(orbit)

    triples = {
        suffix: sorted({follow(suffix, tag) for tag in all_tags} & accepting)
        for suffix in ("132", "231")
    }
    assert triples == {"132": [2, 10], "231": [0, 4]}
    return {
        "reachable_tags": len(all_tags),
        "middle_exits": middle_exits,
        "reverse_orbit_sizes_including_empty": orbit_sizes,
        "threshold_suffix_terminal_tags": triples,
    }


def audit_score_bounds(bounds):
    radial_cap = F(bounds["radial_cap"])
    trace_cap = F(bounds["t_and_abs_h_cap"])
    decay = F(bounds["matched_slope_decay"])
    score_lipschitz = F(bounds["score_lipschitz_at_fixed_slope"])

    # H = 4(1+R)^2/(1+R^2) times (1-s^2)/(1+t)^2.
    # The ratio factor peaks at R=1 with value 8 and is invariant under R -> 1/R.
    def disk_score(ratio):
        return 4 * (1 + ratio)**2 / (1 + ratio**2)

    outside_bound = disk_score(F(1, 2))
    threshold = F(196, 25)
    assert outside_bound == disk_score(F(2)) == F(36, 5)
    assert disk_score(F(1)) * (1 - radial_cap**2) / (1 + trace_cap)**2 > outside_bound
    assert disk_score(F(3, 4)) == disk_score(F(4, 3)) == threshold
    assert 8 * (2 * radial_cap + 2) == score_lipschitz == 20
    assert score_lipschitz * radial_cap == 5
    assert decay == F(7, 10)
    return {
        "compact_maximization_ratio_interval": ["1/2", "2"],
        "outside_squared_score_upper_bound": str(outside_bound),
        "threshold_squared": str(threshold),
        "threshold_ratio_interval": ["3/4", "4/3"],
        "guide_error_factor": "5",
        "guide_error_decay": str(decay),
    }


def main():
    if not __debug__:
        raise RuntimeError("Run the replay with Python assertions enabled.")
    crossings = load("unbounded-crossings")
    fixed_retention = load("fixed-retention")
    inputs = HERE / f"{STEM}unbounded-crossings-inputs.json"
    bounds = json.loads(inputs.read_text())["matched_terminal_slope"]

    c_min, c_max = map(F, bounds["retention"])
    assert (c_min, c_max) == (F(16257, 20000), F(203233, 250000))
    assert c_max * F(6, 5) == F(609699, 625000) < 1
    assert F(3, 25) * F(bounds["t_and_abs_h_cap"]) < 1
    steering = fixed_retention["audit_steering"](bounds, crossings)
    language = audit_language(load("native-language"))

    print(json.dumps({
        "steering_premises": steering,
        "center_side_ratio_multiplier_upper_bound": "609699/625000",
        "native_language": language,
        "score_envelope": audit_score_bounds(bounds),
    }, indent=2))


if __name__ == "__main__":
    main()
