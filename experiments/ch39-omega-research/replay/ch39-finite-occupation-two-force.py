#!/usr/bin/env python3
"""Replay the fixed 609 window and certify sharp finite occupation counts."""

from argparse import ArgumentParser
from hashlib import sha256
from math import sinh
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


SOURCE = Path(__file__).with_name("ch39-finite-routed-wilson-trace.py")
SOURCE_SHA256 = "172df6849f70abccbaf823113bfd0e31db5d6df22e68b6914c7eeaf5e3f218d9"
MARKS, N = 609, 12789
CASES = (
    # Levels, excluded count, global per-mode upper bound, trial spacing
    (2, 4617, "0.20781", "1.73602"),
    (19, 1986, "0.48312", "0.39873"),
    (29, 1953, "0.49120", "0.29033"),
    (248, 1920, "0.499743", "0.051361"),
)
WITNESS_GAP = "0.051187"


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def enclosure(label, value, lower, upper):
    require(arb(lower) < value < arb(upper),
            f"{label} outside ({lower}, {upper}): {value}")
    print(f"{label} in ({lower}, {upper})")


def f(a):
    return arb(1) if a.is_zero() else a / a.sinh()


def width(q, a):
    return (f(a) - f(q * a)) / 2


def certify_upper(q, bound):
    # f is decreasing, so f(lo)/2 bounds the tail and
    # (f(lo) - f(q*hi))/2 bounds the entire closed cell [lo, hi].
    end = arb(4)
    require(f(end) / 2 < arb("0.074") < bound, f"q={q} tail")
    pending = [(arb(0), end, 0)]
    leaves = 0
    max_depth = 0
    while pending:
        lo, hi, depth = pending.pop()
        if (f(lo) - f(q * hi)) / 2 < bound:
            leaves += 1
            max_depth = max(max_depth, depth)
            continue
        require(depth < 22, f"q={q} unresolved cell [{lo}, {hi}]")
        mid = (lo + hi) / 2
        pending.extend(((mid, hi, depth + 1), (lo, mid, depth + 1)))
    print(f"q={q}: sup W_q < {bound.mid().str(12, radius=False)}, "
          f"{leaves} cells, depth {max_depth}, tail [4, infinity)")


def mean(q, a, tilt_ratio):
    # Direct finite Gibbs sum, independent of the hyperbolic width formula.
    dimensionless_energies = [j * a for j in range(q)]
    weights = [(-tilt_ratio * energy).exp() for energy in dimensionless_energies]
    return sum(energy * weight for energy, weight in zip(dimensionless_energies, weights)) / sum(weights)


def witness(q, count, spacing, y, ry, rx, w, v):
    a = arb(spacing)
    my, mx = mean(q, a, 1), mean(q, a, 2)
    total = count * (my - mx)
    require((total - count * width(q, a)).contains(0), f"q={q} direct sum and formula")
    require(w < total < v, f"q={q} outside the width window")
    raw_y, raw_x = -count * my / (N * y), -count * mx / (N * y)
    offset = (raw_y + raw_x - ry - rx) / 2
    error_y, error_x = abs(raw_y - offset - ry), abs(raw_x - offset - rx)
    require(error_y < arb("0.001") and error_x < arb("0.001"),
            f"q={q} recentered force errors")
    print(f"q={q}, m={count}, a={spacing}: W={total.str(22)}, "
          f"energy offset={offset.str(18)}, error={error_y.str(18)}")
    return total, offset


def compare_two_level(y, ry, rx, occupation_offset):
    # This is the previously published fixed two-level witness, in force units.
    lower, upper = arb("0.2257"), arb("0.399")
    gap = upper - lower
    n = 10**421

    def force(u):
        log_odds = N * u * gap - arb(n).log()
        return lower + gap / (1 + (-log_odds).exp())

    epsilon = arb("0.001")
    require(abs(force(y) - ry) < epsilon and abs(force(2 * y) - rx) < epsilon,
            "published fixed two-level spectrum")
    require(249**1920 > n + 1, "the witnesses have distinct ordinary trace dimensions")
    occupation_zero = -occupation_offset - 1920 * arb(WITNESS_GAP) * 248 / (2 * N * y)
    enclosure("R_249(0)", occupation_zero, "-1.63485463", "-1.63485443")
    enclosure("R_two_level(0)", force(arb(0)), "0.22569999", "0.22570001")
    require(force(arb(0)) - occupation_zero > 2 * epsilon,
            "a zero-tilt holdout with the same tolerance separates the witnesses")
    occupation_y = -occupation_offset - 1920 * mean(249, arb(WITNESS_GAP), 1) / (N * y)
    increment_gap = (occupation_y - occupation_zero) - (force(y) - force(arb(0)))
    require(increment_gap > 4 * epsilon, "the shift-invariant increments separate the witnesses")


def plot(path, w):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    points = [0.046 + i * (0.012 / 400) for i in range(401)]
    colors = {248: "#a84d19", 249: "#105b94"}
    with plt.rc_context({"svg.hashsalt": "ch39-occupation-two-force", "font.size": 10}):
        fig, ax = plt.subplots(figsize=(7.0, 3.8), layout="constrained")
        ax.set_title("609 two-force window for 1,920 identical modes", loc="left", pad=10)
        ax.axhline(0, color="#30343b", linewidth=1.15, linestyle=":", label="Lower edge of width window")
        for q, color in colors.items():
            margins = [960 * (a / sinh(a) - (q * a) / sinh(q * a)) - w for a in points]
            ax.plot(points, margins, color=color, linewidth=2, label=f"q = {q}")
        a = float(WITNESS_GAP)
        observed = 960 * (a / sinh(a) - (249 * a) / sinh(249 * a)) - w
        ax.scatter([a], [observed], color=colors[249], s=28, zorder=4)
        ax.annotate("Certified witness", xy=(a, observed), xytext=(0.0537, 0.0027),
                    color=colors[249], arrowprops={"arrowstyle": "-", "color": colors[249]})
        ax.set(xlabel="Dimensionless spacing a = Ny |ΔE|", ylabel="1,920 W_q(a) − w",
               xlim=(points[0], points[-1]), ylim=(-0.0145, 0.0048))
        ax.grid(axis="y", alpha=0.22)
        ax.legend(loc="lower right", frameon=False)
        fig.savefig(path, metadata={"Date": None})
        plt.close(fig)
    if path.suffix.lower() == ".svg":
        # Matplotlib writes trailing space on each multiline SVG path segment.
        path.write_bytes(b"\n".join(line.rstrip() for line in path.read_bytes().splitlines()) + b"\n")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--plot", type=Path, help="also render the indicated SVG or PNG via Matplotlib")
    args = parser.parse_args()

    ctx.prec, ctx.threads = 160, 1
    require(sha256(SOURCE.read_bytes()).hexdigest() == SOURCE_SHA256, "fixed original trace digest")
    source = run_path(str(SOURCE))
    require(source["SENDERS"] * MARKS == N and source["RECEIVERS"] == 29, "fixed routing roles")
    x = source["tilt"]("6.899")
    y = x / 2
    ry = source["trace"](MARKS, y)[1]
    rx = source["trace"](MARKS, x)[1]
    epsilon = arb("0.001")
    w = N * y * (rx - ry - 2 * epsilon)
    v = N * y * (rx - ry + 2 * epsilon)
    enclosure("w", w, "959.50877613660750130048447", "959.50877613660750130048448")
    enclosure("v", v, "981.68372321294320465622950", "981.68372321294320465622951")
    enclosure("w/1920", w / 1920, "0.49974415423781640692733", "0.49974415423781640692734")
    require(arb(1919) / 2 < w, "universal count floor")

    for q, excluded, threshold, spacing in CASES:
        bound = arb(threshold)
        certify_upper(q, bound)
        require(excluded * bound < w, f"q={q} exclusion")
        if q == 248:
            enclosure("W_248(0.051361)", width(q, arb(spacing)),
                      "0.4997428059", "0.4997428060")
        else:
            witness(q, excluded + 1, spacing, y, ry, rx, w, v)

    total, offset = witness(249, 1920, WITNESS_GAP, y, ry, rx, w, v)
    enclosure("1920 W_249(0.051187)", total, "959.50957076307495", "959.50957076307497")
    compare_two_level(y, ry, rx, offset)
    if args.plot:
        plot(args.plot, float(w.mid()))


if __name__ == "__main__":
    main()
