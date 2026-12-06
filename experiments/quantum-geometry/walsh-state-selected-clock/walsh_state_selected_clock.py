"""Check the one-copy Walsh guessing scores after spin-marginal whitening."""

from fractions import Fraction
from itertools import product

SPIN = range(2)
SPECTATOR = range(4)
LABELS = tuple(product(SPIN, SPECTATOR))


def sign(label, coordinate):
    spin, spectator = label
    spin_coordinate, spectator_coordinate = coordinate
    parity = spin * spin_coordinate + (spectator & spectator_coordinate).bit_count()
    return (-1) ** parity


def pinched_walsh_row(label, eta):
    # Form the original matrix in computational coordinates.
    amplitudes = [sign(label, index) for index in LABELS]
    matrix = [
        [
            Fraction(left * right, 8) * (1 if i == j else 1 - eta)
            for j, right in enumerate(amplitudes)
        ]
        for i, left in enumerate(amplitudes)
    ]

    # Conjugate by the normalized real product Walsh matrix.
    columns = [[sign(guess, index) for index in LABELS] for guess in LABELS]
    transformed = [
        [
            sum(
                left[i] * matrix[i][j] * right[j]
                for i, j in product(range(len(LABELS)), repeat=2)
            ) / 8
            for right in columns
        ]
        for left in columns
    ]
    assert all(
        transformed[i][j] == 0
        for i, j in product(range(len(LABELS)), repeat=2)
        if i != j
    )
    return tuple(transformed[i][i] for i in range(len(LABELS)))


def spin_marginal(row):
    return tuple(
        sum(mass for (spin, _), mass in zip(LABELS, row) if spin == spin_value)
        for spin_value in SPIN
    )


def whiten(row):
    marginal = spin_marginal(row)
    if any(value <= 0 for value in marginal):
        raise ValueError("whitening requires a full-rank spin marginal")
    # The determinant factor of h cancels against the normalizing trace.
    return tuple(mass / (2 * marginal[spin]) for (spin, _), mass in zip(LABELS, row))


def maximum_likelihood(rows, groups):
    return sum(
        max(rows[label][outcome] for label in group)
        for group in groups
        for outcome in range(len(LABELS))
    ) / len(LABELS)


def verify(eta):
    original = tuple(pinched_walsh_row(label, eta) for label in LABELS)
    assert maximum_likelihood(original, [range(len(LABELS))]) == 1 - 7 * eta / 8
    effective = tuple(whiten(row) for row in original)
    hit = (8 - 7 * eta) / (8 * (2 - eta))
    spin_only = eta / (8 * (2 - eta))
    opposite = Fraction(1, 8)

    for label_index, (spin, spectator) in enumerate(LABELS):
        row = effective[label_index]
        for guess, (observed_spin, observed_spectator) in enumerate(LABELS):
            if spin != observed_spin:
                expected = opposite
            elif spectator != observed_spectator:
                expected = spin_only
            else:
                expected = hit
            assert row[guess] == expected
        assert spin_marginal(row) == (Fraction(1, 2), Fraction(1, 2))

    hidden = maximum_likelihood(effective, [range(len(LABELS))])
    assert hidden == hit
    # Guess the full observed label when the mark is hidden.
    assert all(row[i] == hidden for i, row in enumerate(effective))

    # The ordered marginal eigenvalues in the fixed Walsh frame identify the metric,
    # since in that frame the metric is the determinant-normalized inverse.
    groups_by_mark = {}
    for i, row in enumerate(original):
        mark = spin_marginal(row)
        groups_by_mark.setdefault(mark, []).append(i)
    marked = maximum_likelihood(effective, groups_by_mark.values())
    assert len(groups_by_mark) == (1 if eta == 1 else 2)
    if eta < 1:
        assert marked == hit + opposite
        # Guess the observed spectator if spin matches the mark, and a uniform spectator otherwise.
        assert all(
            row[i]
            + sum(mass / len(SPECTATOR) for (s, _), mass in zip(LABELS, row) if s != spin)
            == marked
            for i, ((spin, _), row) in enumerate(zip(LABELS, effective))
        )
    else:
        assert marked == hidden == opposite

    assert all(sum(column) / len(LABELS) == opposite for column in zip(*original))
    assert all(sum(column) / len(LABELS) == opposite for column in zip(*effective))
    assert min(original[0]) == eta / 8
    assert min(effective[0]) == spin_only
    assert (spin_only < eta / 8) == (eta < 1)

    # Mix two opposite spin labels with identical spectator label.
    pair = (0, len(SPECTATOR))
    mixture = tuple(sum(original[i][j] for i in pair) / 2 for j in range(len(LABELS)))
    whitened_mixture = whiten(mixture)
    readout_gap = sum(
        whitened_mixture[j] - sum(effective[i][j] for i in pair) / 2
        for j in pair
    )
    assert readout_gap == 3 * (1 - eta) ** 2 / (4 * (2 - eta))
    return hidden, marked, readout_gap


if __name__ == "__main__":
    for label in LABELS:
        try:
            whiten(pinched_walsh_row(label, Fraction(0)))
        except ValueError:
            continue
        raise AssertionError(f"accepted singular spin marginal for {label}")
    print("eta\thidden clock\tresolved clock\tmixing gap")
    for eta in map(Fraction, ("1/1000000", "1/4", "4/7", "3/4", "999999/1000000", "1")):
        print(eta, *verify(eta), sep="\t")
