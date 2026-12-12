"""Replay one coherent perturbation of the accepted finite composed-root model.

Run python3 -IBS verify_approximate_corner.py <accepted bell-folded-cut directory>.
The directory contains the #3467 receipt and its two inherited Python sources.

Prepare AB in |0+> and the local chart spectator in a Bell pair with a retained
idle qubit R. The right chart's BA order is permuted to AB. The spectator bases
S and T are identified by coordinate in the common carrier AB,L,R. Each of the
four records has its own full carrier and keeps its original probability.
The declared corner for record c is the Bell line c times the spectator.

Use the accepted root Kraus maps. In the singlet record, apply the rotation
with columns (a,b),(-b,a) on the ordered Psi-minus,Psi-plus plane. Since Z_A
sends Psi-minus to Psi-plus, the changed Kraus map is (a I + b Z_A) K_singlet.
The phase between these terms survives within one Kraus operator. The realized
operation here is a finite receiver-side laboratory rotation and readout with
coherent access to both AB ports, the spectator and R. The physical Chapter 39
application would require the actual complete path instruments, faithful
regional embeddings, fixed matcher and coherent delivery into these frames.

The unnormalized output-input Choi matrix is twice the compressed density
on the Bell probe. All other recorded full differences vanish. In the singlet
record, the Hermitian traceless full difference squares to lambda^2 times the
two-dimensional active support. Its norm is 2 lambda and the positive spectral
projector gives the optimal unconditional binary event gap lambda.
"""

import json
import runpy
import sys
from fractions import Fraction
from hashlib import sha1, sha256
from math import isqrt
from pathlib import Path
from types import SimpleNamespace


PINS = {
    "full-corner.replay.json": (
        "d8bd44989aa2627b6fdb4d01d885ca2678fdb973c8b52fb4491d9dc7fd12481e",
        "1c8a7a8bd17112e2b2e24e6140780429f0cd5fa3",
    ),
    "verify_bell_cut.py": (
        "51e061dd243c919e8e62ff3bdc26e5b97c95ad254dee7a60cd0a5775bc2c4a63",
        "3471d40fad8cd2be419b4eaedcc3daddc4120465",
    ),
    "verify_overlap_instruments.py": (
        "eea8752dbe5b94a88d62f4e784e0ee0f7696dda6ad0c4afd04185797bee579c6",
        "799732be04d2b9546f480fdd904780aeeecb3af8",
    ),
}
SINGLET = "psi_minus"
WEIGHTS = ((Fraction(12, 13), Fraction(5, 13)), (Fraction(24, 25), Fraction(-7, 25)))


def accepted_inputs(directory):
    for name, (digest, blob) in PINS.items():
        content = (directory / name).read_bytes()
        if sha256(content).hexdigest() != digest:
            raise ValueError(f"SHA-256 mismatch for {name}")
        if sha1(f"blob {len(content)}\0".encode() + content).hexdigest() != blob:
            raise ValueError(f"Git blob mismatch for {name}")
    receipt = json.loads((directory / "full-corner.replay.json").read_bytes())
    lab = SimpleNamespace(**runpy.run_path(str(directory / "verify_bell_cut.py")))
    overlap = SimpleNamespace(**runpy.run_path(str(directory / "verify_overlap_instruments.py")))
    return receipt, lab, overlap


def aligned_operators(lab, records, projectors):
    labels = [label for label, _ in records]
    if len(labels) != len(set(labels)) or set(labels) != projectors.keys():
        raise ValueError("expected a complete bijection of Bell record IDs")

    operators = dict(records)
    grams = {
        label: lab.multiply(lab.transpose(operators[label]), operators[label])
        for label in projectors
    }
    if grams != projectors:
        raise ValueError("Bell record semantics disagree with the pinned ambient label effects")
    assert lab.add(*grams.values()) == lab.identity(8)
    return {label: operators[label] for label in projectors}


def chart_records(lab, overlap, bell, sites, weights):
    _, _, root = overlap.stages(lab, sites, bell)
    singlet = root[SINGLET]
    a, b = weights
    assert a**2 + b**2 == 1
    za = overlap.embed(lab.Z, (overlap.A,), sites)
    root[SINGLET] = lab.add(lab.scale(a, singlet), lab.scale(b, lab.multiply(za, singlet)))
    common_order = (*overlap.OVERLAP, sites[-1])
    return [(label, overlap.embed(k, sites, common_order)) for label, k in root.items()]


def exact_root(value):
    root = Fraction(isqrt(value.numerator), isqrt(value.denominator))
    assert root**2 == value
    return root


def main(directory):
    receipt, lab, overlap = accepted_inputs(directory)
    bell, _ = lab.pair_and_records()
    assert tuple(bell) == lab.OUTCOMES
    assert receipt["output_rank_per_label"] == 2
    sites = [tuple(receipt["site_orders"][chart]) for chart in ("left", "right")]
    assert sites == [overlap.LEFT, overlap.RIGHT]
    projectors = {label: lab.tensor(p, lab.I2) for label, p in bell.items()}
    left_records, right_records = [
        chart_records(lab, overlap, bell, order, weights)
        for order, weights in zip(sites, WEIGHTS, strict=True)
    ]
    left = aligned_operators(lab, left_records, projectors)
    right = aligned_operators(lab, list(reversed(right_records)), projectors)

    first, second = right_records[:2]
    invalid = {
        "missing": right_records[1:],
        "duplicate": [first, first, *right_records[2:]],
        "extra": [*right_records, ("unmatched", first[1])],
        "swapped_semantics": [(first[0], second[1]), (second[0], first[1]), *right_records[2:]],
    }
    for name, records in invalid.items():
        try:
            aligned_operators(lab, records, projectors)
        except ValueError:
            continue
        raise AssertionError(f"accepted invalid record alignment: {name}")

    reference_pair = bell["phi_plus"]
    probe = lab.tensor(lab.projector((1, 1, 0, 0)), reference_pair)
    actual = [
        {
            label: lab.branch(lab.tensor(k, lab.I2), probe)
            for label, k in operators.items()
        }
        for operators in (left, right)
    ]
    masses = [[lab.pairing(lab.identity(16), blocks[c]) for c in bell] for blocks in actual]
    assert masses == [[Fraction(1, 4)] * 4] * 2

    # Contract the Bell line of each declared corner and recover unnormalized Choi.
    choi = [
        {
            c: lab.matrix(4, lambda i, j: 2 * lab.pairing(
                lab.tensor(bell[c], lab.unit(4, j, i)), outputs[c]
            ))
            for c in bell
        }
        for outputs in actual
    ]
    for outputs, projected in zip(actual, choi, strict=True):
        for c in bell:
            kept = lab.tensor(projectors[c], lab.I2)
            assert lab.branch(kept, outputs[c]) == lab.tensor(
                bell[c], lab.scale(Fraction(1, 2), projected[c])
            )

    retained = [sum(lab.pairing(lab.identity(4), block) for block in blocks.values()) for blocks in choi]
    deficits = [2 - mass for mass in retained]
    losses = [amount / 2 for amount in deficits]
    assert losses == [Fraction(25, 676), Fraction(49, 2500)]
    choi_error = Fraction(0)
    full_difference = None
    for c in bell:
        error = lab.add(choi[0][c], lab.scale(-1, choi[1][c]))
        difference = lab.add(actual[0][c], lab.scale(-1, actual[1][c]))
        if c == SINGLET:
            # Only one rank-one Choi term differs and both share its support.
            coefficient = lab.pairing(lab.identity(4), error)
            assert error == lab.scale(coefficient, reference_pair)
            choi_error = abs(coefficient)
            full_difference = difference
        else:
            assert error == lab.scale(0, lab.identity(4))
            assert difference == lab.scale(0, lab.identity(16))

    projected_norm = choi_error / 2
    assert choi_error == Fraction(3672, 105625)
    assert projected_norm == abs(losses[0] - losses[1])
    active = lab.tensor(lab.add(bell[SINGLET], bell["psi_plus"]), reference_pair)
    squared = lab.multiply(full_difference, full_difference)
    eigenvalue = exact_root(lab.pairing(lab.identity(16), squared) / 2)
    assert lab.pairing(lab.identity(16), active) == 2
    assert lab.pairing(lab.identity(16), full_difference) == 0
    assert squared == lab.scale(eigenvalue**2, active)
    effect = lab.scale(Fraction(1, 2), lab.add(active, lab.scale(1 / eigenvalue, full_difference)))
    assert effect == lab.transpose(effect) == lab.multiply(effect, effect)
    assert lab.multiply(effect, full_difference) == lab.scale(eigenvalue, effect)
    probabilities = [lab.pairing(effect, blocks[SINGLET]) for blocks in actual]
    assert probabilities == [Fraction(529, 2600), Fraction(121, 2600)]
    assert probabilities[0] - probabilities[1] == eigenvalue == Fraction(51, 325)

    # Bound the R269 radicals by rational squaring on the unconditional losses.
    squares = [4 * p - 3 * p**2 for p in losses]
    lower = [Fraction(379, 1000), Fraction(277, 1000)]
    upper = [Fraction(380, 1000), Fraction(278, 1000)]
    assert all(lo**2 < value < hi**2 for lo, value, hi in zip(lower, squares, upper, strict=True))
    bound_interval = [projected_norm + sum(lower), projected_norm + sum(upper)]
    assert projected_norm < 2 - sum(losses)
    assert 2 * eigenvalue < bound_interval[0] < bound_interval[1] < 2

    print(json.dumps({
        "cut": "composed root",
        "record_order": list(bell),
        "record_masses_left_right": masses,
        "invalid_alignments_rejected": list(invalid),
        "ambient_record_effects_matched": len(bell),
        "choi_discrepancy_record": SINGLET,
        "unnormalized_choi_deficits_left_right": deficits,
        "probe_losses_left_right": losses,
        "unnormalized_choi_error_sum": choi_error,
        "projected_trace_norm": projected_norm,
        "full_recorded_trace_norm": 2 * eigenvalue,
        "common_effect_joint_probabilities_left_right": probabilities,
        "common_effect_gap": eigenvalue,
        "r269_leakage_bound_terms_squared": squares,
        "r269_full_norm_bound_open_interval": bound_interval,
        "r269_event_gap_bound_open_interval": [b / 2 for b in bound_interval],
    }, default=str, indent=2))


if __name__ == "__main__":
    if sys.flags.optimize or len(sys.argv) != 2:
        raise SystemExit("Run python3 -IBS verify_approximate_corner.py <accepted bell-folded-cut directory>.")
    main(Path(sys.argv[1]).resolve())
