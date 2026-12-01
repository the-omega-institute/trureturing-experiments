"""Lower bounds on the three-reader distinct-label gap with one common zeta ordinal."""
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


def scalar_bound(weights, cells, rate, pair_error):
    # pair_error bounds the measured probability of a distinct pair in absolute value.
    mean_error = pair_error * cells / (cells - 1)
    tail = arb(1)
    best = arb(0)
    for weight in weights:
        tail -= weight
        excess = weight - (rate + mean_error) / cells
        shortage = rate - mean_error - tail
        if excess > 0 and shortage > 0:
            coefficient = 1 + arb(1) / cells
            root = 2 * excess / (1 + (1 + 4 * coefficient * excess).sqrt())
            best = best.max((root**2 / 2).min(shortage / 2))
    return best * (cells - 1) * (cells - 2) / cells**2


def table_bound(weights, cells, rate, operator_error):
    # Uniform one-head marginals and operator error of the two-head probability table.
    lower_mean = rate - cells * operator_error
    budget = (rate + cells * operator_error) / (cells - 1)
    rows = []
    tail = arb(1)
    for weight in weights:
        upper = budget * (1 / weight - 1)
        if upper >= 1:
            break
        assert upper < 1
        tail -= weight
        rows.append((weight * upper, 1 - upper.sqrt()))
    # Each multiplier gives a rigorous dual lower bound; the max preserves it.
    best = arb(0)
    for _, multiplier in rows:
        lower = multiplier * (lower_mean - tail)
        for capacity, cost in rows:
            lower -= capacity * (multiplier - cost).max(arb(0))
        best = best.max(lower)
    return 2 * best * (cells - 1) * (cells - 2) / cells**2


def certify(directory):
    source = run_path(str(directory / "ch39-three-common-readers.py"))
    ctx.prec, ctx.cap = 192, 3
    weights, _, _ = source["ordinal_inputs"](directory)
    for rate, first, at_first, at_64, exact, noisy in (
        (arb(2)/5, 26, "7.28e-10", "3.94e-5", ".05132", ".04302"),
        (4 - (arb(66)/5).sqrt(), 32, "2.45e-8", "1.67e-5", ".03001", ".02365"),
    ):
        for cells in (first, 64):
            scalar = scalar_bound(weights, cells, rate, arb(0))
            full = table_bound(weights, cells, rate, arb(0))
            assert scalar > arb(at_first if cells == first else at_64)
            if cells == 64:
                assert full > arb(exact)
            print("cells", cells, "rate", rate.str(8), "scalar", scalar.str(12),
                  "full", full.str(12))
        for error in ("0.00001", "0.0001", "0.0005", "0.001"):
            full = table_bound(weights, 64, rate, arb(error))
            if error == "0.0001":
                assert full > arb(noisy)
            print("64-cell operator error", error, "full", full.str(12))


if __name__ == "__main__":
    certify(Path(__file__).resolve().parent)
