"""Replay the full two-reader table at 64 cells and the five-atom cutoffs."""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


def certify(directory):
    source = run_path(str(directory / "ch39-three-common-readers.py"))
    ctx.prec, ctx.cap = 192, 3
    weights, five, dyadic_lower = source["ordinal_inputs"](directory)
    cells = 64
    rate = arb(2) / 5
    uniform = arb(1) / cells
    target = rate / cells
    pure = arb(".00275")
    positive = arb(".0054")
    negative = sum(weights[:4])
    reserve = positive + negative
    ordinary = (1 - sum(weights[:22]) - pure - positive) / 46
    slots = [ordinary for _ in range(46)] + [pure, positive]
    for weight in weights[22:]:
        index = max(range(len(slots)), key=lambda j: float(slots[j]))
        assert slots[index] > weight
        slots[index] -= weight
    assert dyadic_lower > 4 * len(slots)

    # Each signal group contributes weight * alpha^2 to its output cell.
    signals = [(weights[4], 0, ((target - pure) / weights[4]).sqrt()), (pure, 0, arb(1))]
    signals.extend((weights[i], i - 4, (target / weights[i]).sqrt()) for i in range(5, 22))
    signals.extend((ordinary, i, (target / ordinary).sqrt()) for i in range(18, cells))
    assert ordinary > target
    assert all(0 < alpha <= 1 for _, _, alpha in signals)
    first = [arb(0) for _ in range(cells)]
    second = [arb(0) for _ in range(cells)]
    for weight, cell, alpha in signals:
        first[cell] += weight * alpha
        second[cell] += weight * alpha**2
    assert all((value - target).contains(0) for value in second)
    total = sum(first)
    assert total < 1
    shift = [v - total * uniform for v in first]
    background = [(uniform - v) / (1 - total) for v in first]
    coefficient = (1 - rate) / (1 - total)**2
    up = (coefficient * negative / (reserve * positive)).sqrt()
    down = (coefficient * positive / (reserve * negative)).sqrt()
    plus = [b + up * v for b, v in zip(background, shift, strict=True)]
    minus = [b - down * v for b, v in zip(background, shift, strict=True)]
    assert min(background) > arb(".00194105")
    assert min(plus) > arb(".00064780")
    assert min(minus) > arb(".00014304")
    kernels = [(positive, plus), (negative, minus)]
    for weight, cell, alpha in signals:
        kernel = [(1 - alpha) * b + alpha * (i == cell) for i, b in enumerate(background)]
        kernels.append((weight, kernel))
    assert all(sum(p).contains(1) for _, p in kernels)
    for i in range(cells):
        assert (sum(w * p[i] for w, p in kernels) - uniform).contains(0)
        for j in range(cells):
            actual = sum(w * p[i] * p[j] for w, p in kernels)
            expected = (1 - rate) * uniform**2 + rate * uniform * (i == j)
            assert (actual - expected).contains(0)
    print("64-cell common kernel: minimum background and reserve probabilities",
          *(min(p).str(14) for p in (background, plus, minus)))

    # Labels are in the original clock preparation order (1,34,37,164,238).
    groups = [five[0] + five[1] + five[3], five[2], five[4]]
    smaller_rate = 4 - (arb(66) / 5).sqrt()
    attainable = min(groups) / max(groups)
    assert attainable > arb(".389") > smaller_rate
    ranked = sorted(five, key=float, reverse=True)
    assert ranked[0] > arb(84) / 150 and ranked[1] > arb(33) / 150
    assert 4 * sum(ranked[3:]) < arb(".350") < smaller_rate
    assert 5 * ranked[4] < arb(".000002")
    boxes = run_path(str(directory / "ch39-five-atom-cell-boxes.py"))
    visited = boxes["exclude_three_cells"]()
    assert visited == 1927
    print("five atoms: three-cell constructive rate", attainable.str(15),
          "and integer boxes excluding rate 2/5", visited)


if __name__ == "__main__":
    certify(Path(__file__).resolve().parent)
