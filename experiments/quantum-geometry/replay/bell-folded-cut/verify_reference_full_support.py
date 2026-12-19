"""Replay mixed-spectator calibration of the three reference probes."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import runpy
from types import SimpleNamespace


TRANSPORT_SHA256 = "79a3c70d691e79aa666a92458d0af4c3f7bbe3c6c6bf1c299c429817cc8a47a1"


def sharpness_controls(lab, probes):
    sector = lab.unit(4, 3, 3)
    other = lab.identity(4)
    other = lab.matrix(4, lambda i, j: other[i][j] - sector[i][j])
    spectator = lab.scale(F(1, 4), lab.identity(4))
    generator = ((2, -1), (1, -2))
    minus = lab.sign_effect(lab.X, -1)
    witness_input = lab.tensor(sector, minus)
    witness = lab.tensor(sector, lab.Z)
    rows = {}
    for step in (F(1, 30), F(1, 300), F(1, 3000)):
        contraction = lab.matrix(2, lambda i, j: (1-3*step)*lab.I2[i][j] + step*generator[i][j])
        effect = lab.multiply(lab.transpose(contraction), contraction)
        defect = lab.matrix(2, lambda i, j: lab.I2[i][j] - effect[i][j])
        assert defect[0][0] >= 0 and defect[1][1] >= 0
        assert defect[0][0]*defect[1][1] >= defect[0][1]**2
        operator = lab.add(lab.tensor(other, lab.I2), lab.tensor(sector, contraction))
        wrong = sum(
            lab.pairing(lab.tensor(lab.identity(4), lab.sign_effect(axis, -sign)),
                        lab.branch(operator, lab.tensor(spectator, lab.sign_effect(axis, sign))))
            for axis, sign in probes.values()
        )
        separation = lab.pairing(witness, lab.branch(operator, witness_input))
        assert wrong == 3*step**2/4
        assert separation == 6*step*(1-3*step)
        rows[str(step)] = {"sum_of_wrong_weights": wrong, "diamond_lower_bound": separation}
    return rows


def replay(directory):
    transport = runpy.run_path(str(directory / "verify_reference_transport.py"))
    source = (directory / "reference-transport.replay.json").read_bytes()
    assert sha256(source).hexdigest() == TRANSPORT_SHA256
    regenerated = json.dumps(transport["replay"](directory), default=str, indent=2) + "\n"
    assert regenerated.encode() == source
    memory = json.loads(source)["joint_memory"]
    label_mass = F(memory["bell_label_masses_per_accepted_trial"]["psi_plus"])
    joint_mass = label_mass * F(memory["psi_plus_AB_detector_overlap"])
    assert (label_mass, joint_mass) == (F(1, 4), F(361, 2600))

    experiment = SimpleNamespace(**runpy.run_path(str(directory / "verify_approximate_corner.py")))
    _, lab, overlap = experiment.accepted_inputs(directory)
    s, t, r = overlap.S, overlap.T, "R"
    sites = (s, t, r)
    z_on_tr = lab.matrix(4, lambda i, j: (1, 1, 1, -1)[i] * (i == j))
    transports = {
        "identity": lab.identity(8),
        "CZ_TR": overlap.embed(z_on_tr, (t, r), sites),
        "X_S": overlap.embed(lab.X, (s,), sites),
    }
    probes = {"Z+": (lab.Z, 1), "Z-": (lab.Z, -1), "X+": (lab.X, 1)}
    preparations = {"fixed_00": lab.unit(4, 0, 0), "uniform_mixture": lab.scale(F(1, 4), lab.identity(4))}
    calibration = {}
    for preparation, spectator in preparations.items():
        calibration[preparation] = {}
        for name, gate in transports.items():
            assert lab.multiply(lab.transpose(gate), gate) == lab.identity(8)
            records = {}
            for setting, (axis, sign) in probes.items():
                state = lab.tensor(spectator, lab.sign_effect(axis, sign))
                output = lab.branch(gate, state)
                expected = F(1, 2) if (preparation, name, setting) == ("uniform_mixture", "CZ_TR", "X+") else F(0)
                marginal = transport["reference_marginal"](lab, output)
                wrong = lab.pairing(lab.sign_effect(axis, -sign), marginal)
                assert wrong == expected
                assert lab.pairing(lab.sign_effect(axis, sign), marginal) == 1 - wrong
                records[setting] = {
                    "wrong_with_psi_plus": label_mass * wrong,
                    "wrong_with_psi_plus_and_AB_click": joint_mass * wrong,
                }
            calibration[preparation][name] = records

    bell, _ = lab.pair_and_records()
    sr_detector = overlap.embed(bell["phi_plus"], (s, r), sites)
    correlated_state = lab.projector((0, 0, 1, 0, 0, 0, 0, 1))
    fidelities = {
        name: lab.pairing(sr_detector, lab.branch(gate, correlated_state))
        for name, gate in transports.items()
    }
    assert fidelities == {"identity": 1, "CZ_TR": 0, "X_S": 0}
    return {
        "transport_source_sha256": TRANSPORT_SHA256,
        "psi_plus_mass": label_mass,
        "psi_plus_AB_click_mass": joint_mass,
        "wrong_weights_per_accepted_trial": calibration,
        "production_SR_phi_plus_fidelity": fidelities,
        "sharp_coefficient_controls": sharpness_controls(lab, probes),
        "production_psi_plus_AB_and_SR_clicks": {
            name: joint_mass * mass for name, mass in fidelities.items()
        },
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    root = Path(__file__).resolve().parent
    print(json.dumps(replay(root), default=str, indent=2))
