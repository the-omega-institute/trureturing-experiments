#!/usr/bin/env python3
"""Verify exact deterministic measure-and-prepare examples over rationals."""

from fractions import Fraction as Q
import json


def classify(plus_count, copies, means):
    observed = Q(plus_count, copies)
    return min(range(len(means)), key=lambda label: abs(means[label] - observed))


def probabilities(means, copies):
    labels = [classify(count, copies, means) for count in range(copies + 1)]
    rows = []
    for probability in means:
        plus = probability.numerator
        minus = probability.denominator - plus
        weight = minus**copies
        counts = [0] * len(means)
        for count, label in enumerate(labels):
            counts[label] += weight
            if count != copies:
                weight, remainder = divmod(weight * (copies - count) * plus, (count + 1) * minus)
                assert not remainder
        total = probability.denominator**copies
        assert sum(counts) == total
        rows.append([Q(count, total) for count in counts])
    return rows


def target(t, retention):
    diagonal = 1 + retention**2 * t**2
    shear = retention * t * (1 + t**2) / diagonal
    residual = ((1 - retention**2) * t**2 / diagonal)**2
    trace = 1 + shear**2 + residual
    return [1 / trace, shear / trace, (shear**2 + residual) / trace]


def solve(rows, outputs):
    size = len(rows)
    reduced = [row + output for row, output in zip(rows, outputs, strict=True)]
    for i in range(size):
        pivot = next(j for j in range(i, size) if reduced[j][i])
        reduced[pivot], reduced[i] = reduced[i], reduced[pivot]
        divisor = reduced[i][i]
        reduced[i] = [entry / divisor for entry in reduced[i]]
        for j in range(size):
            if j != i:
                factor = reduced[j][i]
                reduced[j] = [entry - factor * base for entry, base
                              in zip(reduced[j], reduced[i], strict=True)]
    return [row[size:] for row in reduced]


def accepts(x, retention, slopes, copies):
    t_values = [slope * x for slope in slopes]
    plus = [Q(1, 2) + retention * t / (1 + t*t) for t in t_values]
    rows = probabilities(plus, copies)
    outputs = [target(t, retention) for t in t_values]
    prepared = solve(rows, outputs)
    for row, output in zip(rows, outputs, strict=True):
        assert [sum(prob * q[j] for prob, q in zip(row, prepared, strict=True))
                for j in range(3)] == output
    for q in prepared:
        assert q[0] + q[2] == 1
    min_det = min(q[0] * q[2] - q[1]**2 for q in prepared)
    largest_error = max(1 - row[i] for i, row in enumerate(rows))
    return {
        "copies": copies,
        "x": str(x),
        "retention": str(retention),
        "slopes": slopes,
        "max_error_upper": f"{largest_error * 10**8 // 1 + 1}/100000000",
        "min_determinant_lower": f"{min_det * 10**8 // 1}/100000000",
        "all_preparations_positive": min_det > 0 and all(q[0] > 0 for q in prepared),
    }


def main():
    examples = [
        accepts(Q(1, 12), Q(3, 4), [1, 3], 1536),
        accepts(Q(1, 12), Q(3, 4), [1, 3], 768),
        accepts(Q(1, 8), Q(3, 4), [1, 2, 3], 2048),
        accepts(Q(1, 8), Q(3, 4), [1, 2, 3], 64),
    ]
    assert [case["all_preparations_positive"] for case in examples] == [True, False, True, False]
    print(json.dumps(examples, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
