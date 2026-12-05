"""Certify the first-order external-reference bounds for the two prime clocks."""
from itertools import product

from flint import arb

from landau_quantum_advantage import spectrum


def opposite_pair_weights(coefficients, shift):
    """For a fixed nonidentity shift its opposite-sign pairs are disjoint."""
    dx, dy = shift
    for (x, y), positive in coefficients.items():
        negative = -coefficients[x ^ dx, y ^ dy]
        if positive > 0 and negative > 0:
            yield 2 * positive * negative / (positive + negative)


def enclose(label, value, lower, upper):
    assert arb(lower) < value < arb(upper), (label, value)
    print(f"{label} in ({lower}, {upper})")


def qutrit_construction(left, right):
    """Delete the joint positive eigenstate of the two index-one Paulis."""
    advantage = arb(0)
    for i, j in product((0, 2), repeat=2):
        center = (left[i] + left[i + 1] + right[j] + right[j + 1]) / 32
        radius = ((left[i] - left[i + 1]) ** 2
                  + (right[j] - right[j + 1]) ** 2).sqrt() / 32
        advantage += (abs(center) + abs(center - radius) + abs(center + radius)) / 3
    return advantage


def main():
    left = spectrum(2)
    right = spectrum(3)
    labels = list(product(range(4), repeat=2))
    weights = {(i, j): (left[i] + right[j]) / 16 for i, j in labels}
    sign_rows = []
    for i in range(4):
        row = ""
        for j in range(4):
            value = weights[i, j]
            assert value == 0 or value > 0 or value < 0
            row += "+" if value > 0 else "-" if value < 0 else "0"
        sign_rows.append(row)
    assert sign_rows == ["0-++", "----", "+-++", "+-++"]
    print("Pauli weight signs", *sign_rows)

    shifts = labels[1:]
    pairs = [sum(opposite_pair_weights(weights, shift)) for shift in shifts]
    assert len(pairs) == 15 and all(total > 0 for total in pairs)
    loss = 1 / (4 * sum(1 / total for total in pairs))
    full = sum(abs(value) for value in weights.values()) / 4
    no_reference = max(abs(value) for value in left + right) / 8
    left_radius = max(abs(value) for value in left) / 2
    right_entangled = sum(max(left_radius, abs(value)) for value in right) / 16

    enclose("one-dimensional optimum", no_reference,
            "0.02259854933511964", "0.02259854933511966")
    enclose("two-dimensional construction", right_entangled,
            "0.02784147550007779", "0.02784147550007780")
    enclose("three-dimensional construction", qutrit_construction(left, right),
            "0.02828552000566847", "0.02828552000566848")
    enclose("four-dimensional optimum", full,
            "0.03077705753728091", "0.03077705753728092")
    enclose("rank loss factor", loss,
            "0.00034311725556923", "0.00034311725556924")
    enclose("two-dimensional upper bound", full - loss,
            "0.03043394028171168", "0.03043394028171169")
    enclose("three-dimensional upper bound", full - loss / 3,
            "0.03066268511875783", "0.03066268511875784")


if __name__ == "__main__":
    main()
