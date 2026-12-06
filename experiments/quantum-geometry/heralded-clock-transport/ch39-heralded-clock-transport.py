"""Verify a coherent transport instrument on a fixed mixed clock."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

EXPERIMENTS = Path(__file__).resolve().parent.parent
SIDE = run_path(str(EXPERIMENTS / "walsh-quantum-side-clock" / "walsh_quantum_side_clock.py"))
WALSH = run_path(str(EXPERIMENTS / "walsh-state-selected-clock" / "walsh_state_selected_clock.py"))
I = SIDE["IDENTITY"]
scale = SIDE["scale"]
difference = SIDE["difference"]
determinant = SIDE["determinant"]
positive = SIDE["positive_semidefinite"]
trace_product = SIDE["trace_product"]
SIGN = (1, -1)
ETA = Q(2, 5)
BASE = ((Q(5, 4), Q(0)), (Q(0), Q(4, 5)))
CLOCK = scale(Q(20, 41), BASE)


def multiply(left, right):
    return tuple(
        tuple(sum(a * b for a, b in zip(row, col)) for col in zip(*right))
        for row in left
    )


def transpose(matrix):
    return tuple(zip(*matrix))


def trace(matrix):
    return trace_product(I, matrix)


def inverse_det_one(matrix):
    assert determinant(matrix) == 1
    (a, b), (c, d) = matrix
    return ((d, -b), (-c, a))


def sandwich(left, middle, right):
    return multiply(left, multiply(middle, transpose(right)))


def transport(observer):
    # O^(-1/2) = (O^(-1) + I)/sqrt(Tr(O)+2).
    root_weight = trace(observer) + 2
    inverse_root_numerator = difference(inverse_det_one(observer), scale(-1, I))
    assert multiply(inverse_root_numerator, inverse_root_numerator) == scale(
        root_weight, inverse_det_one(observer)
    )
    shears = tuple(((1, 0), (sign * Q(3, 5), 1)) for sign in SIGN)
    for sign, shear in zip(SIGN, shears):
        assert sandwich(shear, BASE, shear) == (
            (Q(5, 4), sign * Q(3, 4)), (sign * Q(3, 4), Q(5, 4))
        )
    numerators = tuple(multiply(inverse_root_numerator, shear) for shear in shears)
    return numerators, root_weight


def check_completion(gram, weight, rate):
    effect = scale(rate / weight, gram)
    remainder = difference(I, effect)
    assert positive(remainder) and remainder[0][0] > 0

    # LDL^T decomposes the failure Gram matrix. Each row of the associated
    # failure operator carries the square root of its rational weight.
    first = remainder[0][0]
    tilt = remainder[0][1] / first
    second = remainder[1][1] - first * tilt**2
    assert second >= 0
    failure_gram = ((first, first * tilt), (first * tilt, first * tilt**2 + second))
    assert failure_gram == remainder
    assert difference(I, failure_gram) == effect
    assert trace_product(CLOCK, effect) == rate
    assert trace_product(CLOCK, failure_gram) == 1 - rate


def verify_whitening(observer, records, paired_scale, expected):
    root_numerator = difference(observer, scale(-1, I))
    scale_value = paired_scale / (trace(observer) + 2)
    projectors = tuple(
        ((Q(1, 2), Q(-sign, 2)), (Q(-sign, 2), Q(1, 2))) for sign in SIGN
    )
    effects = tuple(
        scale(scale_value, sandwich(root_numerator, projector, root_numerator))
        for projector in projectors
    )
    assert all(positive(effect) for effect in effects)
    remainder = difference(difference(I, effects[0]), effects[1])
    assert positive(remainder) and determinant(remainder) == 0
    side_expectations = tuple(tuple(trace_product(record, effect) for effect in effects)
                              for record in records)
    for label in WALSH["LABELS"]:
        row = WALSH["pinched_walsh_row"](label, ETA)
        output = tuple(
            mass * side_expectations[label[0]][measured_spin]
            for (measured_spin, _), mass in zip(WALSH["LABELS"], row)
        )
        success = sum(output)
        assert success == expected[label[0]] > 0
        assert tuple(mass / success for mass in output) == WALSH["whiten"](row)


def verify_observer(name, observer, brackets, weight_control, gram_traces, versus, paired_scale, target_success):
    numerators, root_weight = transport(observer)
    success_blocks = tuple(tuple(scale(Q(1, root_weight), sandwich(left, CLOCK, right))
                                 for right in numerators) for left in numerators)
    branch_outputs = tuple(success_blocks[s][s] for s in (0, 1))
    weights = tuple(trace(output) for output in branch_outputs)
    assert weights == weight_control
    grams = tuple(scale(Q(1, root_weight), multiply(transpose(numerator), numerator))
                  for numerator in numerators)
    assert all(determinant(gram) == 1 for gram in grams)
    assert tuple(map(trace, grams)) == gram_traces
    assert tuple(trace_product(CLOCK, gram) for gram in grams) == weights

    lower, upper = brackets
    for gram, weight in zip(grams, weights):
        check_completion(gram, weight, lower)
    assert any(not positive(difference(I, scale(upper / weight, gram)))
               for gram, weight in zip(grams, weights))

    records = tuple(scale(1 / weight, output) for output, weight in zip(branch_outputs, weights))
    assert all(positive(record) and determinant(record) > 0 and trace(record) == 1 for record in records)
    assert (determinant(records[0]) == determinant(records[1])) == (observer == I)
    # Check the full branch block matrices for each of the eight Walsh labels.
    for true_spin, spectator in WALSH["LABELS"]:
        for spin in (0, 1):
            for other in (0, 1):
                block = success_blocks[spin][other]
                for spectator_left in range(4):
                    for spectator_right in range(4):
                        active = spin == other == true_spin and spectator_left == spectator_right == spectator
                        weight = lower / weights[spin] if active else 0
                        expected = scale(lower if active else 0, records[true_spin])
                        assert scale(weight, block) == expected

    # For a balanced probe, each normalized diagonal block is sigma_s/2.
    # Represent its off-diagonal block by its numerator and squared denominator.
    diagonal = tuple(scale(Q(1, 2) / weight, block)
                     for weight, block in zip(weights, branch_outputs))
    assert sum(map(trace, diagonal)) == 1
    assert diagonal == tuple(scale(Q(1, 2), record) for record in records)
    cross_numerator = scale(Q(1, 2), success_blocks[0][1])
    assert transpose(cross_numerator) == scale(Q(1, 2), success_blocks[1][0])
    assert (2 * trace(cross_numerator))**2 / (weights[0] * weights[1]) == versus
    verify_whitening(observer, records, paired_scale, target_success)
    print(f"{name} observer has optimal uniform heralding in [{lower}, {upper}) and squared visibility {versus}.")


def verify():
    assert positive(CLOCK) and determinant(CLOCK) > 0 and trace(CLOCK) == 1
    oblique = ((Q(41, 15), Q(4, 5)), (Q(4, 5), Q(3, 5)))
    assert positive(oblique) and determinant(oblique) == 1
    verify_observer("Midpoint", I, (Q(2, 3), Q(7, 10)), (Q(50, 41),)*2,
                    (Q(59, 25),)*2, Q(256, 625), Q(1), (Q(8, 25),)*2)
    verify_observer("Oblique", oblique, (Q(9, 20), Q(1, 2)), (Q(178, 123), Q(322, 123)),
                    (Q(1259, 375), Q(1979, 375)), Q(65536, 358225), Q(1, 3), (Q(8, 89), Q(8, 161)))
    print("The failure completion and all eight successful Walsh label outputs pass.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    verify()
