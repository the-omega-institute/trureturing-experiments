"""Check timing of the completed AB record in the fixed folded chart."""

from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


SLOT_FIXTURE = "exclusive-reference-slots.replay.json"
SLOT_DIGEST = "f9ee7c97910551576ea97631c353ef5352e76adf9935856f04cee91dedaa8dd3"


def replay(directory):
    raw = (directory / SLOT_FIXTURE).read_bytes()
    assert sha256(raw).hexdigest() == SLOT_DIGEST
    fixed = run_path(str(directory / "verify_exclusive_reference_slots.py"))
    assert (json.dumps(fixed["replay"](directory), indent=2) + "\n").encode() == raw
    fixture = json.loads(raw)
    placement = run_path(str(directory / "verify_detector_placement.py"))
    slot, leg_margin = placement["Slot"], placement["leg_margin"]
    padding, duration = placement["PADDING"], placement["DURATION"]
    supplied = fixture["placements_site_start_finish"]
    ab, pair, matcher = (slot(*supplied[name]) for name in ("AB_only", "joint", "matcher"))
    assert (ab, pair, matcher) == (slot(32, 46, 47), slot(28, 50, 51), slot(16, 64, 65))
    assert padding == duration == 1

    raw_arrival = ab.finish + abs(ab.site - pair.site)
    arrival_with_padding = raw_arrival + padding
    assert pair.start < raw_arrival == 51 and arrival_with_padding == 52
    serial_lower = ab.finish + abs(ab.site - matcher.site) + 2*padding + duration
    assert serial_lower == 66 > matcher.start

    windows = {}
    for opening in range(matcher.start, serial_lower + 1):
        retimed = slot(matcher.site, opening, opening + (matcher.finish - matcher.start))
        windows[opening] = placement["detector_null_box"](ab, retimed)
    assert windows == {64: ((16, 46), (80, 78)),
                       65: ((16, 47), (80, 79)),
                       66: ((16, 48), (80, 80))}
    assert all(v_lo > v_hi for _, (v_lo, v_hi) in (windows[64], windows[65]))

    delayed_pair = slot(pair.site, arrival_with_padding, arrival_with_padding + duration)
    delayed_matcher = slot(matcher.site, serial_lower, serial_lower + duration)
    assert (delayed_pair, delayed_matcher) == (slot(28, 52, 53), slot(16, 66, 67))
    serial_margins = (leg_margin(ab, delayed_pair), leg_margin(delayed_pair, delayed_matcher))
    direct_margins = (leg_margin(ab, matcher), leg_margin(pair, matcher))
    assert serial_margins == direct_margins == (1, 1)
    assert fixed["spacelike_gap"](slot(*supplied["reference_only"]), delayed_pair) == 1
    other_ingress = {name: leg_margin(slot(*supplied[name]), delayed_pair)
                     for name in ("analyzer", "switch", "T_release")}
    assert other_ingress == {"analyzer": 3, "switch": 3, "T_release": 3}

    return {
        "accepted_order_site_start_finish": {"AB": ab, "pair": pair, "matcher": matcher},
        "slot_fixture_sha256": SLOT_DIGEST,
        "required_padding_per_leg": padding,
        "detector_duration": duration,
        "completed_AB_unpadded_arrival_at_pair": raw_arrival,
        "completed_AB_padded_arrival_at_pair": arrival_with_padding,
        "completed_AB_margin_to_accepted_pair": leg_margin(ab, pair),
        "padded_serial_matcher_lower_bound": serial_lower,
        "optimal_sites_closed_for_two_serial_legs": [matcher.site, ab.site],
        "null_coordinate_order": ["t-x", "t+x"],
        "serial_detector_windows_by_matcher_start": windows,
        "retimed_pair": delayed_pair,
        "retimed_matcher": delayed_matcher,
        "retimed_serial_leg_margins": serial_margins,
        "retimed_other_ingress_margins": other_ingress,
        "direct_leg_margins_to_accepted_matcher": direct_margins,
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    print(json.dumps(replay(Path(__file__).resolve().parent), indent=2))
