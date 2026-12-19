"""Replay the shared site effect and common-reference fidelity in the finite Bell model."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy
import subprocess
import sys
from types import SimpleNamespace


HERE = Path(__file__).resolve().parent
REFERENCE = "R"
ROTATED_FIXTURE_SHA256 = "dbc43d8fd3b4a78bd845c501b586a983415c458541020e2b4200f8c0a2cbeeae"


def verify_input():
    fixture = (HERE / "approximate-corner.replay.json").read_bytes()
    assert sha256(fixture).hexdigest() == ROTATED_FIXTURE_SHA256
    verifier = HERE / "verify_approximate_corner.py"
    replay = subprocess.run([sys.executable, "-IBS", str(verifier), str(HERE)],
                            capture_output=True, check=True)
    assert not replay.stderr and replay.stdout == fixture
    return json.loads(fixture), SimpleNamespace(**runpy.run_path(str(verifier)))


def aligned_ab_branches(lab, overlap, experiment, bell, order, weights):
    chart = dict(experiment.chart_records(lab, overlap, bell, order, weights))
    assert tuple(chart) == tuple(bell)
    ab = {}
    for label, kraus in chart.items():
        # After alignment, a root branch acts on AB and is identity on the spectator.
        ab[label] = lab.matrix(4, lambda i, j: kraus[2*i][2*j])
        assert kraus == lab.tensor(ab[label], lab.I2)
        assert lab.multiply(lab.transpose(ab[label]), ab[label]) == bell[label]
    return ab


def check_shared_observables(lab, overlap, shared_events):
    a, b, s, t = overlap.A, overlap.B, overlap.S, overlap.T
    common = (a, b)
    union = (*overlap.UNION, REFERENCE)
    charts = ((*overlap.LEFT, REFERENCE), (*overlap.RIGHT, REFERENCE))
    matrix_units = ((lab.unit(4, i, j), common) for i, j in product(range(4), repeat=2))
    for effect, support in (*shared_events, *matrix_units):
        direct = overlap.embed(effect, support, union)
        for chart in charts:
            lifted = overlap.embed(overlap.embed(effect, support, chart), chart, union)
            assert lifted == direct
    return [list(chart) for chart in charts]


def reference_bound(lab, overlap, bell_pair, shared_ab_effect):
    s, t = overlap.S, overlap.T
    spectators = (s, t, REFERENCE)
    left = overlap.embed(bell_pair, (s, REFERENCE), spectators)
    right = overlap.embed(bell_pair, (t, REFERENCE), spectators)
    identity = lab.identity(8)
    for projector, other in ((left, right), (right, left)):
        assert lab.transpose(projector) == projector
        assert lab.multiply(projector, projector) == projector
        assert lab.multiply(lab.multiply(projector, other), projector) == lab.scale(F(1, 4), projector)

    total = lab.add(left, right)
    half_factor = lab.add(total, lab.scale(F(-1, 2), identity))
    three_halves_factor = lab.add(total, lab.scale(F(-3, 2), identity))
    squared = lab.multiply(total, total)
    assert lab.multiply(lab.multiply(total, half_factor), three_halves_factor) == lab.scale(0, identity)
    assert lab.pairing(total, identity) == 4 and lab.pairing(squared, identity) == 5
    # The two traces fix the multiplicities among the three possible eigenvalues.
    spectrum = [0] * 4 + [F(1, 2)] * 2 + [F(3, 2)] * 2

    attain = lab.projector((2, 0, 0, 1, 0, 1, 0, 0))
    optimum = [lab.pairing(effect, attain) for effect in (left, right)]
    assert optimum == [F(3, 4)] * 2
    perfect_left = lab.scale(F(1, 2), left)
    perfect = [lab.pairing(effect, perfect_left) for effect in (left, right)]
    assert perfect == [1, F(1, 4)]
    # Both reference-conditioned events act on the same union, in ABSTR order.
    assert lab.tensor(shared_ab_effect, left) != lab.tensor(shared_ab_effect, right)
    return spectrum, optimum, perfect


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    accepted, experiment = verify_input()
    _, lab, overlap = experiment.accepted_inputs(HERE)
    bell, _ = lab.pair_and_records()
    a, b = overlap.OVERLAP
    prepared_ab = lab.projector((1, 1, 0, 0))
    readout_a = lab.sign_effect(lab.SETTINGS_A[0], 1)
    readout_ab = lab.projector((0, 18, 1, 0))
    charts = check_shared_observables(lab, overlap, ((readout_a, (a,)), (readout_ab, (a, b))))
    effect_a_on_ab = overlap.embed(readout_a, (a,), (a, b))

    record_masses, local_masses, shared_masses = [], [], []
    for order, weights in zip((overlap.LEFT, overlap.RIGHT), experiment.WEIGHTS, strict=True):
        branches = aligned_ab_branches(lab, overlap, experiment, bell, order, weights)
        outputs = {label: lab.branch(kraus, prepared_ab) for label, kraus in branches.items()}
        record_masses.append([lab.pairing(lab.identity(4), state) for state in outputs.values()])
        singlet = outputs[experiment.SINGLET]
        local_masses.append(lab.pairing(effect_a_on_ab, singlet))
        shared_masses.append(lab.pairing(readout_ab, singlet))
    assert list(bell) == accepted["record_order"]
    assert [[str(value) for value in row] for row in record_masses] == accepted["record_masses_left_right"]
    assert list(map(str, shared_masses)) == accepted["common_effect_joint_probabilities_left_right"]
    assert local_masses == [F(289, 1352), F(289, 5000)]

    spectrum, optimum, perfect = reference_bound(lab, overlap, bell["phi_plus"], readout_ab)
    retained = [mass * fidelity for mass, fidelity in zip(shared_masses, optimum, strict=True)]
    print(json.dumps(dict(
        chart_site_orders=charts,
        record_order=list(bell),
        record_masses_left_right=record_masses,
        singlet_and_site_a_plus_left_right=local_masses,
        singlet_and_site_a_plus_gap=local_masses[0] - local_masses[1],
        singlet_and_shared_ab_event_left_right=shared_masses,
        singlet_and_shared_ab_event_gap=shared_masses[0] - shared_masses[1],
        reference_sum_spectrum=spectrum,
        attained_equal_reference_fidelities=optimum,
        reference_fidelities_with_perfect_left=perfect,
        singlet_and_reference_conditioned_event_at_equal_optimum=retained,
        rotated_fixture_sha256=ROTATED_FIXTURE_SHA256,
    ), default=str, indent=2))


if __name__ == "__main__":
    main()
