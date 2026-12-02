"""Recompute the two first detunings of the fixed Wilson windows below height 10**6."""

import json
from dataclasses import dataclass
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

SOURCE = run_path(str(Path(__file__).with_name("ch39-two-gauge-angle-zero-prefix.py")))
HEIGHT = 10**6
CAP = arb(2) ** -37


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def integer(value):
    n = value.unique_fmpz()
    require(value.is_exact() and n is not None, f"expected an exact integer, got {value}")
    return int(n)


@dataclass
class Hit:
    k: int
    n: int
    branch: str
    lo: int
    hi: int
    nearest: arb


def enclosing_counts(v, radius):
    # Every possible hit with |delta| <= CAP is inside one of these height intervals.
    require(v > CAP and radius / (v - CAP) < 1 and integer(arb(1).zeta_nzeros()) == 0,
            "unexpected zero or winding near the origin")
    last = integer(((v + CAP) * HEIGHT + radius).floor())
    require((last + radius) / (v - CAP) < HEIGHT, "last height interval crosses cutoff")
    for k in range(1, last + 1):
        left = (k - radius) / (v + CAP)
        right = (k + radius) / (v - CAP)
        # Exact dyadic guards strictly outside the closed interval include both endpoints.
        margin = arb(2) ** -72
        low = (left - margin).lower()
        high = (right + margin).upper()
        require(0 < low < left < right < high < HEIGHT, f"invalid guards at {k}")
        yield k, integer(low.zeta_nzeros()), integer(high.zeta_nzeros())


def smallest_dyadic(k, gamma, lo, hi, denominator):
    # The intervals at coarser dyadic depths are nested grids. Check each floor/ceil exactly.
    low_speed = (k - arb(hi) / denominator) / gamma
    high_speed = (k - arb(lo) / denominator) / gamma
    for bits in range(129):
        scale = 1 << bits
        first = integer((low_speed * scale).ceil())
        last = integer((high_speed * scale).floor())
        if first <= last:
            speed = arb(first) / scale
            phase = k - speed * gamma
            require(arb(lo) / denominator < phase < arb(hi) / denominator,
                    "dyadic witness not strictly inside angle window")
            return [first, bits]
    raise ArithmeticError("no dyadic witness below the chosen depth cap")


def certify():
    ctx.prec, ctx.threads = 192, 1
    v = SOURCE["clock"]()
    denominator = SOURCE["DENOMINATOR"]
    windows = SOURCE["ABSOLUTE_WINDOWS"]
    radius = arb(max(b for _, b in windows.values())) / denominator
    candidates = {"slower": [], "faster": []}
    pairs = []
    for k, below, above in enclosing_counts(v, radius):
        require(below <= above, f"reversed counts at {k}")
        for n in range(below + 1, above + 1):
            gamma = acb.zeta_zero(n).imag
            pairs.append([k, n])
            for branch, (a, b) in windows.items():
                for lo, hi in ((-b, -a), (a, b)):
                    lower = (k - arb(hi) / denominator) / gamma - v
                    upper = (k - arb(lo) / denominator) / gamma - v
                    require(lower < upper, "indeterminate detuning interval")
                    if upper < 0:
                        candidates["slower"].append(Hit(k, n, branch, lo, hi, -upper))
                    else:
                        require(lower > 0, "zero hit or indeterminate at original speed")
                        candidates["faster"].append(Hit(k, n, branch, lo, hi, lower))

    winners = {}
    for direction, group in candidates.items():
        # Midpoints select a candidate only. Strict ball comparisons certify its rank.
        best = min(group, key=lambda hit: hit.nearest.mid())
        require(0 < best.nearest < CAP and
                all(best.nearest < other.nearest for other in group if other is not best),
                f"uncertified minimum for {direction}")
        gamma = acb.zeta_zero(best.n).imag
        winners[direction] = {
            "winding": best.k, "ordinal": best.n, "height": gamma.str(23),
            "temperature": best.branch, "window_numerators": [best.lo, best.hi],
            "detuning_magnitude": best.nearest.str(23),
            "relative_magnitude": (best.nearest / v).str(23),
            "dyadic_speed_numerator_and_bits": smallest_dyadic(
                best.k, gamma, best.lo, best.hi, denominator),
        }
        require(arb(2) ** -40 < best.nearest < arb(2) ** -39,
                "unexpected dyadic error threshold")
    return {"height_cap": HEIGHT, "positive_zero_count": integer(arb(HEIGHT).zeta_nzeros()),
            "detuning_cap_exponent": -37, "last_positive_winding": k,
            "candidate_windings_and_ordinals": pairs, "first_contacts": winners}


if __name__ == "__main__":
    print(json.dumps(certify(), indent=2))
