"""Replay reference-only transport controls and a joint-memory counterexample."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import runpy
import subprocess
import sys
from types import SimpleNamespace


CALIBRATION_SHA256 = "6389cbcb8794b2bae5736a1ac9b06fcc16b1217e2232f3374dde01c45bc090c5"


def reference_marginal(lab, state):
    return lab.matrix(2, lambda i, j: sum(state[2*k+i][2*k+j] for k in range(4)))


def replay(directory):
    fixture = (directory / "detector-calibration.replay.json").read_bytes()
    assert sha256(fixture).hexdigest() == CALIBRATION_SHA256
    accepted = subprocess.run(
        [sys.executable, "-IBS", str(directory / "verify_detector_calibration.py")],
        capture_output=True, check=True,
    )
    assert not accepted.stderr and accepted.stdout == fixture

    observers = runpy.run_path(str(directory / "verify_shared_observers.py"))
    experiment = SimpleNamespace(**runpy.run_path(str(directory / "verify_approximate_corner.py")))
    _, lab, overlap = experiment.accepted_inputs(directory)
    bell, _ = lab.pair_and_records()
    analyzer = observers["aligned_ab_branches"](
        lab, overlap, experiment, bell, overlap.LEFT, experiment.WEIGHTS[0],
    )
    assert list(analyzer) == json.loads(fixture)["record_order"]
    ab_input = lab.projector((1, 1, 0, 0))
    ab_detector = lab.projector((0, 18, 1, 0))
    ab_outputs = {label: lab.branch(kraus, ab_input) for label, kraus in analyzer.items()}
    label_masses = {label: lab.pairing(lab.identity(4), rho) for label, rho in ab_outputs.items()}
    assert list(label_masses.values()) == [F(1, 4)] * 4
    assert ab_outputs["psi_plus"] == lab.scale(F(1, 4), bell["psi_plus"])
    ab_overlap = lab.pairing(ab_detector, bell["psi_plus"])
    ab_joint = lab.pairing(ab_detector, ab_outputs["psi_plus"])
    assert ab_overlap == F(361, 650) and ab_joint == F(361, 2600)

    s, t, r = overlap.S, overlap.T, "R"
    sites = (s, t, r)
    cz_tr = overlap.embed(lab.matrix(4, lambda i, j: (1, 1, 1, -1)[i] * (i == j)),
                          (t, r), sites)
    assert lab.multiply(cz_tr, cz_tr) == lab.identity(8)
    transports = {"identity": lab.identity(8), "CZ_TR": cz_tr}
    p_sr = overlap.embed(bell["phi_plus"], (s, r), sites)
    st_zero = lab.unit(4, 0, 0)
    probes = {"Z+": (lab.Z, 1), "Z-": (lab.Z, -1),
              "X+": (lab.X, 1), "X-": (lab.X, -1)}
    calibration_records = {}
    for name, (observable, sign) in probes.items():
        rho_r = lab.sign_effect(observable, sign)
        calibration = lab.tensor(st_zero, rho_r)
        for transport in transports.values():
            output = lab.branch(transport, calibration)
            assert output == calibration
            marginal = reference_marginal(lab, output)
            correct = lab.pairing(lab.sign_effect(observable, sign), marginal)
            wrong = lab.pairing(lab.sign_effect(observable, -sign), marginal)
            assert (correct, wrong) == (1, 0)
        calibration_records[name] = {
            label: {"correct": mass * correct, "wrong": mass * wrong}
            for label, mass in label_masses.items()
        }

    # The non-calibration spectator T=1 exposes a phase flip on R's +X ray.
    st_one = lab.unit(4, 1, 1)
    x_plus = lab.sign_effect(lab.X, 1)
    x_minus = lab.sign_effect(lab.X, -1)
    assert lab.branch(cz_tr, lab.tensor(st_one, x_plus)) == lab.tensor(st_one, x_minus)

    production = lab.projector((0, 0, 1, 0, 0, 0, 0, 1))
    production_records = {}
    for name, transport in transports.items():
        output = lab.branch(transport, production)
        marginal = reference_marginal(lab, output)
        assert marginal == lab.scale(F(1, 2), lab.I2)
        fidelity = lab.pairing(p_sr, output)
        click = ab_joint * fidelity
        production_records[name] = {
            "R_marginal": marginal, "SR_phi_plus_fidelity": fidelity,
            "psi_plus_click": click, "psi_plus_fail": label_masses["psi_plus"] - click,
        }
    identity, phase = production_records.values()
    assert (identity["SR_phi_plus_fidelity"], phase["SR_phi_plus_fidelity"]) == (1, 0)
    assert (identity["psi_plus_click"], phase["psi_plus_click"]) == (F(361, 2600), 0)
    memory_replay = {
        "calibration_sha256": CALIBRATION_SHA256,
        "bell_label_masses_per_accepted_trial": label_masses,
        "calibration_sign_records_per_accepted_trial_in_both_models": calibration_records,
        "psi_plus_AB_detector_overlap": ab_overlap,
        "production_per_accepted_trial": production_records,
        "absolute_joint_click_gap": identity["psi_plus_click"] - phase["psi_plus_click"],
    }

    return dict(isolated_reference=reference_controls(lab), joint_memory=memory_replay)


def reference_controls(lab):
    probes = {
        "zero": (lab.Z, 1),
        "one": (lab.Z, -1),
        "plus": (lab.X, 1),
    }
    def weights(kraus):
        readouts = {}
        for name, (axis, sign) in probes.items():
            hit = lab.sign_effect(axis, sign)
            miss = lab.sign_effect(axis, -sign)
            output = lab.branch(kraus, hit)
            correct = lab.pairing(hit, output)
            wrong = lab.pairing(miss, output)
            lost = 1 - correct - wrong
            assert min(correct, wrong, lost) >= 0
            readouts[name] = dict(correct=correct, wrong=wrong, complementary=lost)
        return readouts

    q = F(29, 70)
    k = lab.scale(F(1, 2), ((1, -q), (q, -1)))
    observed = weights(k)
    loss = sum(row["wrong"] for row in observed.values())
    residual = sum(entry**2 for row in k for entry in row)
    assert k[0][0] + k[1][1] == 0
    assert loss == (2*q*q + (1-q)**2)/4
    assert residual == (1+q*q)/2
    ratio = residual/loss
    assert ratio == F(11482, 3363)
    assert ratio > 2
    assert (ratio-2)**2 < 2 < (ratio-2+F(1, 10**7))**2

    effect = lab.multiply(lab.transpose(k), k)
    selected_eigenvalues = [lab.pairing(lab.sign_effect(lab.X, sign), effect) for sign in (1, -1)]
    assert selected_eigenvalues == [(1-q)**2/4, (1+q)**2/4]
    assert 0 < min(selected_eigenvalues) < max(selected_eigenvalues) < 1

    # Scalar branches agree after conditioning and have distinct absolute rates.
    branches = {str(weight**2): weights(lab.scale(weight, lab.I2))
                for weight in (F(3, 5), F(4, 5))}
    for rate, rows in branches.items():
        assert all(row == dict(correct=F(rate), wrong=0, complementary=1-F(rate))
                   for row in rows.values())
    return dict(q=q, probe_weights=observed, selected_effect_eigenvalues=selected_eigenvalues,
                opposite_weight_sum=loss, scalar_residual_square=residual, ratio=ratio,
                sharp_ratio="2 + sqrt(2)", perfect_conditional_signs=branches)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    print(json.dumps(replay(Path(__file__).resolve().parent), default=str, indent=2))
