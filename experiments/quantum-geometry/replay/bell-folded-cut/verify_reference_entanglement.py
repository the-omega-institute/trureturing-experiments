"""Replay the sharp spectator-reference click contrast and its entanglement threshold."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import subprocess
import sys
from types import SimpleNamespace


HERE = Path(__file__).resolve().parent
CALIBRATION_SHA256 = "6389cbcb8794b2bae5736a1ac9b06fcc16b1217e2232f3374dde01c45bc090c5"


def calibration():
    reference = (HERE / "detector-calibration.replay.json").read_bytes()
    assert sha256(reference).hexdigest() == CALIBRATION_SHA256
    run = subprocess.run(
        [sys.executable, "-IBS", str(HERE / "verify_detector_calibration.py")],
        capture_output=True,
        check=True,
    )
    assert not run.stderr and run.stdout == reference
    return json.loads(reference)


def singleton_zero(lab, contrast, site):
    mask = 1 << (2 - site)
    indices = [i for i in range(8) if i & mask == 0]
    return lab.matrix(4, lambda i, j: contrast[indices[i]][indices[j]])


def verify_compressions(lab, contrast):
    zero = F(0)
    half = F(1, 2)
    spectator = (
        (zero, zero, zero, half),
        (zero, zero, zero, zero),
        (zero, zero, -half, zero),
        (half, zero, zero, half),
    )
    reference = (
        (zero, zero, zero, zero),
        (zero, half, zero, zero),
        (zero, zero, -half, zero),
        (zero, zero, zero, zero),
    )
    s_fixed, t_fixed, r_fixed = [singleton_zero(lab, contrast, site) for site in range(3)]
    assert t_fixed == spectator and s_fixed == lab.scale(-1, spectator)
    assert r_fixed == reference
    return dict(S=s_fixed, T=t_fixed, R=r_fixed)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    accepted = calibration()
    experiment = SimpleNamespace(**run_path(str(HERE / "verify_approximate_corner.py")))
    _, lab, overlap = experiment.accepted_inputs(HERE)
    bell, _ = lab.pair_and_records()
    basis = (overlap.S, overlap.T, "R")
    left = overlap.embed(bell["phi_plus"], (overlap.S, "R"), basis)
    right = overlap.embed(bell["phi_plus"], (overlap.T, "R"), basis)
    contrast = lab.add(left, lab.scale(-1, right))
    square = lab.multiply(contrast, contrast)
    assert contrast == lab.transpose(contrast)
    assert lab.multiply(square, contrast) == lab.scale(F(3, 4), contrast)
    assert sum(contrast[i][i] for i in range(8)) == 0
    assert sum(square[i][i] for i in range(8)) == 3
    reduced = verify_compressions(lab, contrast)

    # The accepted product control has pair fidelities 0 and 1/2.
    previous = list(map(F, accepted["product_011_psi_plus_click_sr_tr_ab_only"]))
    ab_weight = 2 * previous[1]
    assert ab_weight == F(361, 2600) and previous[0] == 0
    product = lab.unit(8, 3, 3)
    assert lab.pairing(contrast, product) == -F(1, 2)

    witnesses = []
    probes = (
        ((2, 0, 0, -1, 0, 2, 0, 0), F(8, 9), F(1, 18)),
        ((6, 0, 0, -2, 0, 9, 0, 0), F(225, 242), F(8, 121)),
    )
    for amplitudes, expected_left, expected_right in probes:
        state = lab.projector(amplitudes)
        left_weight = lab.pairing(left, state)
        right_weight = lab.pairing(right, state)
        assert (left_weight, right_weight) == (expected_left, expected_right)
        gap = left_weight - right_weight
        # Exactly equivalent to gap > (1 + sqrt(5))/4 for gap > 1/4.
        assert 4 * gap > 1 and (4 * gap - 1)**2 > 5
        assert gap**2 < F(3, 4)
        witnesses.append(dict(
            unnormalized_amplitudes=amplitudes,
            norm_squared=sum(value**2 for value in amplitudes),
            fidelity_SR=left_weight,
            fidelity_TR=right_weight,
            fidelity_gap=gap,
            joint_click_SR=ab_weight * left_weight,
            joint_click_TR=ab_weight * right_weight,
            signed_joint_gap=ab_weight * gap,
        ))

    print(json.dumps(dict(
        source_calibration_sha256=CALIBRATION_SHA256,
        reference_basis_order=basis,
        contrast_nonzero_spectrum=dict(eigenvalue_square=F(3, 4), multiplicity_each_sign=2),
        singleton_zero_compressions=reduced,
        fully_separable_max_abs_fidelity_gap=F(1, 2),
        biseparable_max_abs_fidelity_gap="(1 + sqrt(5))/4",
        ab_joint_weight_factor=ab_weight,
        biseparable_max_abs_joint_gap="361*(1 + sqrt(5))/10400",
        unrestricted_max_abs_joint_gap="361*sqrt(3)/5200",
        witnesses=witnesses,
    ), default=str, indent=2))


if __name__ == "__main__":
    main()
