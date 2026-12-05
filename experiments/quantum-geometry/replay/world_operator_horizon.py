"""Exact single-copy phase discrimination for chapter 39's 8×8 world operator."""

from fractions import Fraction

SIZE = 8
LABELS = range(SIZE)
SIGNS = tuple(tuple((-1) ** ((label & x).bit_count() % 2) for x in LABELS) for label in LABELS)


def replay(eta: Fraction) -> tuple[Fraction, Fraction]:
    """Return the optimal success probability and the output purity."""
    projectors = [
        [[Fraction(signs[x] * signs[y], SIZE) for y in LABELS] for x in LABELS]
        for signs in SIGNS
    ]
    outputs = [
        [[p[x][y] * (1 if x == y else 1 - eta) for y in LABELS] for x in LABELS]
        for p in projectors
    ]

    # Diagonalize each output by computing every entry in the Walsh basis.
    # Both sign vectors have normalization 1/sqrt(SIZE), so the result is rational.
    rows = []
    for label, output in enumerate(outputs):
        measured = [
            [
                sum(SIGNS[left][x] * output[x][y] * SIGNS[right][y] for x in LABELS for y in LABELS)
                / SIZE
                for right in LABELS
            ]
            for left in LABELS
        ]
        assert all(measured[x][y] == 0 for x in LABELS for y in LABELS if x != y)
        probabilities = [measured[guess][guess] for guess in LABELS]
        assert sum(probabilities) == 1 and min(probabilities) >= 0
        assert probabilities == [eta / SIZE + (1 - eta) * (label == guess) for guess in LABELS]
        rows.append(probabilities)

    # Commuting outputs reduce all POVMs to stochastic processing of these
    # outcomes. Choose the maximum-likelihood input for each outcome.
    optimum = sum(max(row[guess] for row in rows) for guess in LABELS) / SIZE
    assert optimum == sum(rows[label][label] for label in LABELS) / SIZE == 1 - 7 * eta / 8
    purity = sum(rows[0][guess] ** 2 for guess in LABELS)
    assert all(sum(p**2 for p in row) == purity for row in rows)
    assert purity == (1 + 7 * (1 - eta)**2) / SIZE

    # Verify the phase-record construction on all input projectors. Each
    # branch is reversible with its record and reproduces the output when
    # averaged over the records.
    for label, projector in enumerate(projectors):
        for x in LABELS:
            for y in LABELS:
                mixed_entry = 0
                for record, weight in enumerate(rows[0]):
                    phase = SIGNS[record][x] * SIGNS[record][y]
                    branch_entry = phase * projector[x][y]
                    assert phase * branch_entry == projector[x][y]
                    mixed_entry += weight * branch_entry
                assert mixed_entry == outputs[label][x][y]

    return optimum, purity


if __name__ == "__main__":
    print("eta\toptimal single-copy success\toutput purity")
    for eta in map(Fraction, ("0", "1/3", "4/7", "9/10", "1")):
        optimum, purity = replay(eta)
        print(f"{eta}\t{optimum}\t{purity}")
