#!/usr/bin/env python3
"""Certify sharp two-force block thresholds for the fixed finite 609 trace."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


SOURCE = Path(__file__).with_name("ch39-finite-routed-wilson-trace.py")
SOURCE_SHA256 = "172df6849f70abccbaf823113bfd0e31db5d6df22e68b6914c7eeaf5e3f218d9"
MARKS = 609
N = 21 * MARKS


def ball(text):
    value = Fraction(text)
    return arb(value.numerator) / value.denominator


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def enclosure(label, value, lower, upper):
    require(ball(lower) < value < ball(upper), f"{label} outside ({lower}, {upper}): {value}")
    print(f"{label} in ({lower}, {upper})")


def midpoint_probabilities(n, gap):
    """Probabilities of the single high state at the lower and upper tilts."""
    decay = (-gap).exp()
    return 1 / (1 + n * decay), 1 / (1 + n * decay**2)


def width(n, gap):
    decay = (-gap).exp()
    weighted_decay = n * decay
    return gap * (1 - decay) * (weighted_decay / (1 + weighted_decay)) / (1 + n * decay**2)


def log_width_derivative(n, gap):
    decay = (-gap).exp()
    return 1 / gap + decay / (1 - decay) - 1 / (1 + n * decay) + 2 * n * decay**2 / (1 + n * decay**2)


def certify_maximum(n, gap_lo, gap_hi, value_lo, value_hi):
    lo, hi = ball(gap_lo), ball(gap_hi)
    slope = log_width_derivative(n, lo)
    require(slope > 0 and log_width_derivative(n, hi) < 0, f"strict derivative bracket for q={n + 1}")
    lower = width(n, lo)
    upper = lower * (slope * (hi - lo)).exp()
    require(ball(value_lo) < lower and upper < ball(value_hi), f"strict maximum enclosure for q={n + 1}")
    print(f"a{n + 1} in ({gap_lo}, {gap_hi}), M{n + 1} in ({value_lo}, {value_hi})")
    return ball(value_lo).union(ball(value_hi))


def check_witness(label, blocks, y, ry, rx, epsilon, w, v):
    """Each block type gives a copy count, dimension minus one, and gap at y."""
    low_force, high_force, total_width = arb(0), arb(0), arb(0)
    for count, n, gap in blocks:
        low, high = midpoint_probabilities(n, gap)
        low_force += count * gap * low / (N * y)
        high_force += count * gap * high / (N * y)
        total_width += count * width(n, gap)
    require(w < total_width < v, f"{label} lies inside the allowed width interval")
    shift = N * (ry + rx - low_force - high_force) / 2
    require(abs(low_force + shift / N - ry) < epsilon, f"{label} low force")
    require(abs(high_force + shift / N - rx) < epsilon, f"{label} high force")
    print(f"{label}: both force errors < 0.001, certified width {total_width.str(22)}")


def main():
    ctx.prec, ctx.threads = 160, 1
    require(sha256(SOURCE.read_bytes()).hexdigest() == SOURCE_SHA256, "fixed bf4922b2 trace digest")
    source = run_path(str(SOURCE))
    require(source["SENDERS"] == 21 and source["RECEIVERS"] == 29, "fixed routing roles")
    require(source["LAMBDA"] == Fraction("5e-8"), "fixed tilt scale")
    x = source["tilt"]("6.899")
    y = x / 2
    trace = source["trace"]
    rx = trace(MARKS, x)[1]
    ry = trace(MARKS, y)[1]
    epsilon = ball("0.001")
    w = N * y * (rx - ry - 2 * epsilon)
    v = N * y * (rx - ry + 2 * epsilon)
    enclosure("x", x, "0.86695390868463927421006465", "0.86695390868463927421006467")
    enclosure("y", y, "0.43347695434231963710503232", "0.43347695434231963710503234")
    enclosure("R(x)", rx, "0.39995447705136362187429666", "0.39995447705136362187429669")
    enclosure("R(y)", ry, "0.22487469059982158347567833", "0.22487469059982158347567835")
    enclosure("w", w, "959.50877613660750130048447", "959.50877613660750130048448")
    enclosure("v", v, "981.68372321294320465622950", "981.68372321294320465622951")

    m19 = certify_maximum(18, "2.90641163833089972855757", "2.90641163833089972855758",
                          "1.29316518489870237734559", "1.29316518489870237734560")
    m361 = certify_maximum(360, "4.83584821153305573415299", "4.83584821153305573415300",
                           "3.47519651783072351641163", "3.47519651783072351641164")
    enclosure("w/M19", w / m19, "741.98469564564", "741.98469564565")
    require(741 * m19 < w < 742 * m19, "sharp independent factor count")
    require(m361 > 2 * m19, "pairing raises capacity monotonically")

    def capacity(pairs):
        return (MARKS - 2 * pairs) * m19 + pairs * m361

    require(capacity(193) < w < capacity(194), "sharp disjoint pair count")
    enclosure("193-pair capacity", capacity(193), "959.08876417374", "959.08876417375")
    enclosure("194-pair capacity", capacity(194), "959.97763032177", "959.97763032178")
    a19, a361 = ball("2.9064116"), ball("4.8358482")
    check_witness("742 independent sites", [(742, 18, a19)], y, ry, rx, epsilon, w, v)
    check_witness("221 single sites and 194 pairs", [(221, 18, a19), (194, 360, a361)],
                  y, ry, rx, epsilon, w, v)
    check_witness("609-site collective projector", [(1, 19**MARKS - 1, arb(960))],
                  y, ry, rx, epsilon, w, v)


if __name__ == "__main__":
    main()
