"""Compare classical and coherent readout of the same Walsh pinching record."""

from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path


LABELS = range(8)


def character(mask, label):
    return (-1) ** ((mask & label).bit_count() % 2)


def affine_span_size(support):
    directions = {0}
    for label in support[1:]:
        direction = label ^ support[0]
        directions |= {existing ^ direction for existing in directions}
    return len(directions)


def branch_comparison(support, retention, weights):
    identity, other = weights(retention)
    probability = [identity] + [other] * 7
    phases = [[character(mask, label) for label in LABELS] for mask in LABELS]
    span_size = affine_span_size(support)
    accepted = [
        mask for mask in LABELS if len({phases[mask][label] for label in support}) == 1
    ]
    assert len(accepted) * span_size == len(LABELS)
    classical = sum(probability[mask] for mask in accepted)
    assert classical == retention + (1 - retention) / span_size

    average = [Fraction(sum(row[label] for label in support), len(support)) for row in phases]
    coherent = sum(p * value**2 for p, value in zip(probability, average))
    assert coherent == retention + (1 - retention) / len(support)
    projection = [
        sum(p * value * row[label] for p, value, row in zip(probability, average, phases))
        for label in LABELS
    ]
    assert all(projection[i] == (coherent if i in support else retention) for i in LABELS)
    residual_features = [
        [row[i] - value * projection[i] / coherent for i in LABELS]
        for value, row in zip(average, phases)
    ]
    for i, j in product(LABELS, repeat=2):
        residual = sum(
            p * row[i] * row[j] for p, row in zip(probability, residual_features)
        )
        mask_entry = Fraction(1) if i == j else retention
        assert residual + projection[i] * projection[j] / coherent == mask_entry
    assert coherent >= classical
    assert (coherent == classical) == (span_size == len(support) or retention == 1)
    return classical, coherent


def beat(amplitudes, retention):
    norm_squared = sum(x**2 for x in amplitudes)
    size = len(amplitudes)
    labels = range(size)
    pure = [[Fraction(x * y, norm_squared) for y in amplitudes] for x in amplitudes]
    filt = [[Fraction(1) if i == j else retention for j in labels] for i in labels]
    pinched = [[pure[i][j] * filt[i][j] for j in labels] for i in labels]
    target = [[sum(pinched[i][j] * pinched[j][k] for j in labels) for k in labels] for i in labels]
    actual = [
        [
            pure[i][k] * sum(pinched[j][j] * filt[i][j] * filt[k][j] for j in labels)
            for k in labels
        ]
        for i in labels
    ]
    assert actual == target
    return sum(target[i][i] for i in labels)


def main():
    walsh = (
        Path(__file__).resolve().parents[2]
        / "quantum-geometry/world-operator-walsh-copies/world_operator_walsh_copies.py"
    )
    weights = run_path(str(walsh))["weights"]
    retention = Fraction(1, 2)
    supports = [support for size in range(1, 9) for support in combinations(LABELS, size)]
    checked = {support: branch_comparison(support, retention, weights) for support in supports}
    assert len(checked) == 255
    classical, coherent = checked[(0, 1, 2)]
    conditional = beat((1, 2, 3), retention)
    assert (classical, coherent, conditional) == (Fraction(5, 8), Fraction(2, 3), Fraction(5, 8))
    report = {
        "checked_nonempty_supports": len(checked),
        "example_support": [0, 1, 2],
        "affine_rank": 2,
        "retention": retention,
        "classical_flag": classical,
        "coherent_flag": coherent,
        "beat_success_given_flag": conditional,
        "classical_joint_success": classical * conditional,
        "coherent_joint_success": coherent * conditional,
    }
    print(json.dumps(report, default=str, indent=2))


if __name__ == "__main__":
    main()
