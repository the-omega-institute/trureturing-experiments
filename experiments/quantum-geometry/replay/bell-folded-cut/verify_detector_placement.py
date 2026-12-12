"""Replay the one-detector placement bound in the finite folded Bell chart."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from typing import NamedTuple


HERE = Path(__file__).resolve().parent
OBSERVER_FIXTURE_SHA256 = "f6de853e78949ba6afb8dfca81bd6bb7e23f66cb518d8543db18f2b7e6dcf46e"
DURATION = 1
PADDING = 1


class Slot(NamedTuple):
    site: int
    start: int
    finish: int


def leg_margin(before, after):
    return after.start - before.finish - abs(after.site - before.site)


def detector_null_box(analyzer, matcher):
    return (
        (analyzer.finish - analyzer.site + PADDING, matcher.start - matcher.site - PADDING - DURATION),
        (analyzer.finish + analyzer.site + PADDING, matcher.start + matcher.site - PADDING - DURATION),
    )


def feasible_release(finish, site, detector_box):
    (u_lo, u_hi), (v_lo, v_hi) = detector_box
    return max(u_lo, finish - site + PADDING) <= u_hi and max(v_lo, finish + site + PADDING) <= v_hi


def observer_inputs():
    fixture = (HERE / "shared-observers.replay.json").read_bytes()
    assert sha256(fixture).hexdigest() == OBSERVER_FIXTURE_SHA256
    replay = subprocess.run([sys.executable, "-IBS", str(HERE / "verify_shared_observers.py")],
                            capture_output=True, check=True)
    assert not replay.stderr and replay.stdout == fixture
    return json.loads(fixture)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    observer = observer_inputs()
    source = Slot(16, -60, -59)
    analyzer = Slot(32, 44, 45)
    matcher = Slot(16, 64, 65)
    alice_delivery, bob_delivery = Slot(0, -42, -41), Slot(32, -42, -41)
    alice_flag, bob_flag = Slot(0, -3, -1), Slot(32, -3, -1)
    alice_commit, bob_commit = Slot(0, 0, 1), Slot(32, 0, 1)
    alice_gate, bob_gate = Slot(0, 2, 4), Slot(32, 2, 4)
    alice_reset, bob_reset = Slot(0, 5, 6), Slot(32, 5, 6)
    alice_release, bob_release = Slot(0, 8, 11), Slot(32, 36, 39)
    s_site, t_site, r_site = 16, 48, 24
    t_delivery, r_delivery = Slot(t_site, -26, -25), Slot(r_site, -42, -41)
    assert [observer["chart_site_orders"][i][2] for i in (0, 1)] == [s_site, t_site]

    # Coordinates (u,v)=(t-x,t+x) turn each padded causal leg into two inequalities.
    box = detector_null_box(analyzer, matcher)
    (u_lo, u_hi), (v_lo, v_hi) = box
    assert box == ((14, 46), (78, 78))
    x_min, x_max = F(v_lo-u_hi, 2), F(v_hi-u_lo, 2)
    latest_t_release = min(u_hi + t_site, v_hi - t_site) - PADDING
    earliest_full_schedule_release = 7 + PADDING + DURATION
    assert (earliest_full_schedule_release, latest_t_release) == (9, 29)
    assert feasible_release(latest_t_release, t_site, box)
    assert not feasible_release(latest_t_release + 1, t_site, box)
    assert not feasible_release(analyzer.finish, t_site, box)
    zero_padding_ceiling = matcher.start + matcher.site - t_site
    assert zero_padding_ceiling == 32 < analyzer.finish

    detector = Slot(int(x_max), int(v_lo-x_max), int(v_lo-x_max)+DURATION)
    assert detector == Slot(32, 46, 47)
    reference_release = {
        name: Slot(site, latest_t_release - 1, latest_t_release)
        for name, site in (("S", s_site), ("T", t_site), ("R", r_site))
    }
    routes = {
        "alice": (source, alice_delivery, alice_flag, alice_commit, alice_gate, alice_reset,
                  Slot(0, 7, 7), alice_release, analyzer, detector, matcher),
        "bob": (source, bob_delivery, bob_flag, bob_commit, bob_gate, bob_reset,
                Slot(32, 7, 7), bob_release, analyzer, detector, matcher),
        "S": (source, Slot(s_site, 7, 7), reference_release["S"], detector, matcher),
        "T": (source, t_delivery, Slot(t_site, 7, 7), reference_release["T"], detector, matcher),
        "R": (source, r_delivery, Slot(r_site, 7, 7), reference_release["R"], detector, matcher),
    }
    margins = {
        name: [leg_margin(before, after) for before, after in zip(route, route[1:])]
        for name, route in routes.items()
    }
    assert all(margin >= PADDING for route in margins.values() for margin in route)
    flag_to_t = [leg_margin(commit, reference_release["T"]) for commit in (alice_commit, bob_commit)]
    flag_to_matcher = [leg_margin(commit, matcher) for commit in (alice_commit, bob_commit)]
    assert flag_to_t == [-21, 11] and flag_to_matcher == [47, 47]
    spacelike_gaps = (bob_release.start + bob_release.site - (alice_release.finish + alice_release.site),
                      alice_release.start - alice_release.site - (bob_release.finish - bob_release.site))
    assert spacelike_gaps == (57, 1)
    assert [margins[name][-2] for name in ("S", "T", "R")] == [1, 1, 9]

    ab_mass = list(map(F, observer["singlet_and_shared_ab_event_left_right"]))
    fidelities = list(map(F, observer["attained_equal_reference_fidelities"]))
    lifted_mass = [mass * fidelity for mass, fidelity in zip(ab_mass, fidelities, strict=True)]
    assert list(map(str, lifted_mass)) == observer["singlet_and_reference_conditioned_event_at_equal_optimum"]
    # The common AB-only effect is (3/4)E_AB. On this product ensemble
    # it gives the same click weight for every record as each pair lift.
    psi_plus_mass = F(19**2, 2600)
    record_click = [[0, 0, psi_plus_mass * fidelity, singlet]
                    for fidelity, singlet in zip(fidelities, lifted_mass, strict=True)]
    assert fidelities == [F(3, 4)] * 2
    record_masses = [list(map(F, row)) for row in observer["record_masses_left_right"]]
    record_miss = [[mass - click for mass, click in zip(masses, clicks, strict=True)]
                   for masses, clicks in zip(record_masses, record_click, strict=True)]
    assert all(miss >= 0 for row in record_miss for miss in row)
    # On |011> in STR order, the SR Bell overlap is zero and the TR overlap is 1/2.
    alternative_str_fidelities = (F(0), F(1, 2))
    assert [ab_mass[0] * alternative_str_fidelities[0], ab_mass[1] * alternative_str_fidelities[1]] != lifted_mass
    print(json.dumps(dict(
        padded_detector_null_box=box, detector_sites_closed=(x_min, x_max),
        detector_past_tip_t_plus_x=v_lo,
        full_schedule_T_release_future_tips_closed=(earliest_full_schedule_release, latest_t_release),
        zero_padding_zero_duration_ceiling=zero_padding_ceiling,
        witness_detector=dict(site=detector.site, ticks=(detector.start, detector.finish)),
        witness_reference_release_sites={name: event.site for name, event in reference_release.items()},
        ordered_leg_margins=margins, spacelike_wing_null_gaps=spacelike_gaps,
        flag_commit_to_T_release_margins=flag_to_t, flag_commit_to_matcher_margins=flag_to_matcher,
        singlet_and_shared_A_plus=observer["singlet_and_site_a_plus_left_right"],
        reference_fidelities=fidelities, singlet_and_reference_lifted_effect=lifted_mass,
        promised_AB_only_detector_record_order=observer["record_order"],
        promised_AB_only_detector_joint_click=record_click,
        promised_AB_only_detector_joint_miss=record_miss,
        alternative_STR_input_fidelities=alternative_str_fidelities,
        observer_fixture_sha256=OBSERVER_FIXTURE_SHA256,
    ), indent=2, default=str))


if __name__ == "__main__":
    main()
