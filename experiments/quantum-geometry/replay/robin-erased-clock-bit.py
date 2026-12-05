"""A Robin ray threshold bit on two clock-conditioned blueprint experiments."""

from pathlib import Path
from runpy import run_path

from flint import arb, ctx

directory = Path(__file__).parent
reader = run_path(str(directory / "octant-raw-divisibility-readout.py"))
frame, effect, root = (reader[key] for key in ("frame", "effect", "root"))
ray_minimum = run_path(str(directory / "robin-hurwitz-products.py"))["ray_minimum"]


def clock_rows(parents):
    # Reflection in the last two coordinates preserves each parent triangle,
    # so the two conditional distributions have the same normalizer.
    normalizer = sum(effect(triangle)[0] for _, triangle in parents)
    for prefix, triangle in parents:
        for digit in range(64):
            address = 64 * prefix + digit
            first, k = address, 0
            while first <= 5040:
                first *= 64
                k += 1
            minimum, more = ray_minimum(first)
            area, moment = effect(frame(triangle, digit))
            yield (address, k + more, minimum, area / normalizer,
                   (moment[1] - moment[2]) / (2 * normalizer))


def clock(parents):
    hit_area = arb(0)
    hit_contrast = arb(0)
    hits = []
    for address, k, minimum, area, contrast in clock_rows(parents):
        if minimum < 1:
            hits.append((address, k))
            hit_area += area
            hit_contrast += contrast
        elif not minimum > 1:
            raise ArithmeticError(f"unresolved threshold for address {address}")
    return hits, hit_area, hit_contrast


def main():
    ctx.prec = 192
    early = [(1, root)]
    late = [(64 + digit, frame(root, digit)) for digit in (0, 21)]
    hits0, mean0, delta0 = clock(early)
    hits1, mean1, delta1 = clock(late)
    assert len(hits0) == 9 and len(hits1) == 6
    assert delta0 < 0 < delta1 and mean1 < mean0
    w = delta1 / (delta1 - delta0)
    assert 0 < w < 1
    print("clock 0 hits", hits0)
    print("clock 1 hits", hits1)
    print("clock 0 (mean, half-difference)", mean0.str(18), delta0.str(18))
    print("clock 1 (mean, half-difference)", mean1.str(18), delta1.str(18))
    print("early-clock weight", w.str(18))
    print("common single-bit probability", (w * mean0 + (1 - w) * mean1).str(18))
    # With the clock shared, the two bits are independent conditional on it.
    # Marginal differences vanish. The joint probability differences in bit
    # order 00,01,10,11 are gap,-gap,-gap,gap.
    gap = 4 * w * delta0 * (mean0 - mean1)
    success = arb(1) / 2 + abs(gap)
    assert arb("0.50037252699088114") < success < arb("0.50037252699088116")
    print("equal-prior two-bit success", success.str(19))


if __name__ == "__main__":
    main()
