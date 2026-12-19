"""Replay reference settings that distinguish the two pair lifts and the AB-only detector."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import runpy
import subprocess
import sys


HERE = Path(__file__).resolve().parent
DETECTOR_FIXTURE_SHA256 = "5c7101d6f90c7108313eb05ad3e0a2709984312e1eca0814c70c7096bdb1e25c"


def verify_placement():
    fixture = (HERE / "detector-placement.replay.json").read_bytes()
    assert sha256(fixture).hexdigest() == DETECTOR_FIXTURE_SHA256
    verifier = HERE / "verify_detector_placement.py"
    run = subprocess.run([sys.executable, "-IBS", str(verifier)], capture_output=True, check=True)
    assert not run.stderr and run.stdout == fixture
    return json.loads(fixture), runpy.run_path(str(verifier))


def reference_weights(lab, overlap, pair):
    r = "R"
    sites = (overlap.S, overlap.T, r)
    left = overlap.embed(pair, (overlap.S, r), sites)
    right = overlap.embed(pair, (overlap.T, r), sites)
    promised = lab.projector((2, 0, 0, 1, 0, 1, 0, 0))
    z = overlap.embed(lab.Z, (r,), sites)
    states = {
        "promised": promised,
        "product_011": lab.unit(8, 3, 3),
        "phase_at_R": lab.branch(z, promised),
    }
    return {name: (lab.pairing(left, state), lab.pairing(right, state))
            for name, state in states.items()}


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    placement, clocks = verify_placement()
    observers = runpy.run_path(str(HERE / "verify_shared_observers.py"))
    _, experiment = observers["verify_input"]()
    _, lab, overlap = experiment.accepted_inputs(HERE)
    bell, _ = lab.pair_and_records()
    fidelities = reference_weights(lab, overlap, bell["phi_plus"])
    assert list(fidelities.values()) == [(F(3, 4), F(3, 4)), (0, F(1, 2)), (F(1, 12), F(1, 12))]

    input_ab = lab.projector((1, 1, 0, 0))
    detector_ab = lab.projector((0, 18, 1, 0))
    ab_weights = []
    record_weights = []
    for order, weights in zip((overlap.LEFT, overlap.RIGHT), experiment.WEIGHTS, strict=True):
        branches = observers["aligned_ab_branches"](lab, overlap, experiment, bell, order, weights)
        outputs = [lab.branch(kraus, input_ab) for kraus in branches.values()]
        record_weights.append([lab.pairing(lab.identity(4), output) for output in outputs])
        ab_weights.append([lab.pairing(detector_ab, output) for output in outputs])
    assert record_weights == [[F(1, 4)] * 4] * 2
    assert list(bell) == placement["promised_AB_only_detector_record_order"]

    clicks = {}
    for name, (left, right) in fidelities.items():
        pair_clicks = [[mass * fidelity for mass in row]
                       for row, fidelity in zip(ab_weights, (left, right), strict=True)]
        surrogate_clicks = [[mass * F(3, 4) for mass in row] for row in ab_weights]
        clicks[name] = dict(pair_lifts=pair_clicks, fixed_ab_only=surrogate_clicks)
        assert all(0 <= click <= mass for table in (pair_clicks, surrogate_clicks)
                   for row, record in zip(table, record_weights, strict=True)
                   for click, mass in zip(row, record, strict=True))

    promised = clicks["promised"]
    assert promised["pair_lifts"] == promised["fixed_ab_only"]
    expected = [list(map(F, row)) for row in placement["promised_AB_only_detector_joint_click"]]
    assert promised["pair_lifts"] == expected
    plus_index = list(bell).index("psi_plus")
    product = clicks["product_011"]
    alternative = [product["pair_lifts"][0][plus_index], product["pair_lifts"][1][plus_index],
                   product["fixed_ab_only"][0][plus_index]]
    assert alternative == [0, F(361, 5200), F(1083, 10400)]
    phase = clicks["phase_at_R"]
    phase_gaps = [initial[plus_index] - changed[plus_index]
                  for initial, changed in zip(promised["pair_lifts"], phase["pair_lifts"], strict=True)]
    assert phase_gaps == [F(361, 3900)] * 2
    assert phase["fixed_ab_only"] == promised["fixed_ab_only"]

    slot, margin = clocks["Slot"], clocks["leg_margin"]
    local_setting = slot(24, 5, 6)
    routing = (margin(slot(24, -42, -41), local_setting), margin(local_setting, slot(24, 7, 7)),
               margin(local_setting, slot(16, 64, 65)))
    assert routing == (46, 1, 50)
    print(json.dumps(dict(
        record_order=list(bell), record_masses_per_accepted_trial=record_weights,
        fidelities=fidelities, joint_click_per_accepted_trial=clicks,
        product_011_psi_plus_click_sr_tr_ab_only=alternative,
        phase_psi_plus_click_decrease_left_right=phase_gaps,
        local_R_setting=dict(site=local_setting.site, ticks=(local_setting.start, local_setting.finish),
                             margins_delivery_cut_and_matcher=routing),
        detector_fixture_sha256=DETECTOR_FIXTURE_SHA256,
    ), default=str, indent=2))


if __name__ == "__main__":
    main()
