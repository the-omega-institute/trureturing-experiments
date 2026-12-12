"""Replay the exclusive reference-only and joint readout slots."""

from hashlib import sha256
import json
from pathlib import Path
import runpy
import subprocess
import sys


def spacelike_gap(first, second):
    greatest_time_difference = max(first.finish - second.start, second.finish - first.start)
    return abs(first.site - second.site) - greatest_time_difference


def replay(directory):
    placement_program = directory / "verify_detector_placement.py"
    placement_fixture = (directory / "detector-placement.replay.json").read_bytes()
    assert sha256(placement_fixture).hexdigest() == "5c7101d6f90c7108313eb05ad3e0a2709984312e1eca0814c70c7096bdb1e25c"
    previous = subprocess.run(
        [sys.executable, "-IBS", str(placement_program)], capture_output=True, check=True,
    )
    assert previous.stdout == placement_fixture and not previous.stderr

    placement = runpy.run_path(str(placement_program))
    slot = placement["Slot"]
    leg_margin = placement["leg_margin"]
    analyzer = slot(32, 44, 45)
    matcher = slot(16, 64, 65)
    ab_only = slot(32, 46, 47)
    joint = slot(28, 50, 51)
    switch = slot(26, 46, 47)
    reference_only = slot(24, 50, 51)
    r_cut = slot(24, 7, 7)
    r_release = slot(24, 28, 29)
    s_release = slot(16, 28, 29)
    t_release = slot(48, 28, 29)

    box = placement["detector_null_box"](analyzer, matcher)
    assert box == ((14, 46), (78, 78))
    assert (joint.start - joint.site, joint.start + joint.site) == (22, 78)
    assert placement["feasible_release"](t_release.finish, t_release.site, box)
    assert not placement["feasible_release"](t_release.finish + 1, t_release.site, box)

    routes = {
        "shared_AB_record": (analyzer, ab_only, matcher),
        "reference_only": (r_cut, r_release, switch, reference_only, matcher),
        "reference_to_pair": (r_cut, r_release, switch, joint, matcher),
        "S_to_pair": (s_release, joint, matcher),
        "T_to_pair": (t_release, joint, matcher),
        "coherent_AB_to_shifted_detector_if_needed": (analyzer, joint, matcher),
    }
    margins = {
        route: [leg_margin(before, after) for before, after in zip(slots, slots[1:])]
        for route, slots in routes.items()
    }
    assert all(margin >= 1 for legs in margins.values() for margin in legs)
    spacelike_gaps = {
        "switch_to_analyzer": spacelike_gap(switch, analyzer),
        "reference_reader_to_analyzer": spacelike_gap(reference_only, analyzer),
        "switch_to_AB_reader": spacelike_gap(switch, ab_only),
        "reference_reader_to_AB_reader": spacelike_gap(reference_only, ab_only),
        "reference_only_and_pair_arms": spacelike_gap(reference_only, joint),
    }
    assert list(spacelike_gaps.values()) == [3, 1, 5, 3, 3]

    old_detector_latest = ab_only.start - placement["PADDING"]
    no_analyzer_influence_after = analyzer.finish
    assert old_detector_latest == no_analyzer_influence_after == 45
    joint_gate_earliest_t_return = r_cut.finish + abs(t_release.site - r_cut.site)
    assert joint_gate_earliest_t_return == 31 > t_release.finish

    return {
        "placements_site_start_finish": {
            "analyzer": analyzer, "matcher": matcher, "AB_only": ab_only, "switch": switch,
            "reference_only": reference_only, "joint": joint, "T_release": t_release,
        },
        "leg_margins": margins,
        "spacelike_support_gaps": spacelike_gaps,
        "latest_T_release_finish": t_release.finish,
        "old_detector_switch_requires_arrival_expression_at_most": old_detector_latest,
        "avoid_influence_to_analyzer_requires_arrival_expression_above": no_analyzer_influence_after,
        "collocated_post_cut_gate_earliest_T_return_even_without_padding": joint_gate_earliest_t_return,
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    print(json.dumps(replay(Path(__file__).resolve().parent), indent=2))
