"""Recompute the two first detunings of the fixed Wilson windows below height 10**6."""

import argparse
import json
from dataclasses import dataclass
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

SOURCE = run_path(str(Path(__file__).with_name("ch39-two-gauge-angle-zero-prefix.py")))
HEIGHT = 10**6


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


def enclosing_counts(v, radius, cap, winding_numbers):
    # Every possible hit with |delta| <= cap is inside one of these height intervals.
    require(v > cap and radius / (v - cap) < 1 and integer(arb(1).zeta_nzeros()) == 0,
            "unexpected zero or winding near the origin")
    for k in winding_numbers:
        left = (k - radius) / (v + cap)
        right = (k + radius) / (v - cap)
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


def near_wall_windings(last, ratio, radius):
    eligible = []
    tolerance = arb(1) / 1024
    for k in range(1, last + 1):
        center = ratio * k
        nearest = integer((center + arb(1) / 2).floor())
        distance = abs(center - nearest)
        if distance - ratio * radius > tolerance:
            continue
        require(distance + ratio * radius < tolerance, f"partial first-clock window at {k}")
        eligible.append(k)
    return eligible


def certify(common_clock=False):
    ctx.prec, ctx.threads = 192, 1
    v = SOURCE["clock"]()
    denominator = SOURCE["DENOMINATOR"]
    windows = SOURCE["ABSOLUTE_WINDOWS"]
    radius = arb(max(b for _, b in windows.values())) / denominator
    candidates = {"slower": [], "faster": []}
    pairs = []
    cap_exponent = -28 if common_clock else -37
    cap = arb(2) ** cap_exponent
    last = integer(((v + cap) * HEIGHT + radius).floor())
    require((last + radius) / (v - cap) < HEIGHT, "last height interval crosses cutoff")
    windings = range(1, last + 1)
    if common_clock:
        alpha = ((1 - arb(724) / 1734).acos() - (1 - arb(244) / 1734).acos()) / (2 * arb.pi())
        ratio = alpha / v
        windings = near_wall_windings(last, ratio, radius)
    for k, below, above in enclosing_counts(v, radius, cap, windings):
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

    guard_bits = 30 if common_clock else 40
    winners = {}
    for direction, group in candidates.items():
        # Midpoints select a candidate only. Strict ball comparisons certify its rank.
        best = min(group, key=lambda hit: hit.nearest.mid())
        require(0 < best.nearest < cap and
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
        if common_clock:
            signed_delta = -best.nearest if direction == "slower" else best.nearest
            wall_phase = alpha * (1 + signed_delta / v) * gamma
            wall_integer = integer((wall_phase + arb(1) / 2).floor())
            distance = abs(wall_phase - wall_integer)
            require(distance < arb(1) / 1024, "first contact misses the wall")
            numerator, bits = winners[direction]["dyadic_speed_numerator_and_bits"]
            witness_phase = ratio * arb(numerator) / (1 << bits) * gamma
            require(abs(witness_phase - wall_integer) < arb(1) / 1024, "dyadic speed misses wall")
            winners[direction]["wall_integer"] = wall_integer
            winners[direction]["distance_to_wall"] = distance.str(23)
        require(arb(2) ** -guard_bits < best.nearest < arb(2) ** (1 - guard_bits),
                "unexpected dyadic error threshold")
    result = {"height_cap": HEIGHT, "positive_zero_count": integer(arb(HEIGHT).zeta_nzeros()),
            "detuning_cap_exponent": cap_exponent, "last_positive_winding": last,
            "candidate_windings_and_ordinals": pairs, "first_contacts": winners}
    if common_clock:
        result["near_wall_windings"] = windings
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--common-clock", action="store_true",
                        help="rescale both clocks and require first phase within 1/1024 turn of an integer")
    print(json.dumps(certify(parser.parse_args().common_clock), indent=2))
