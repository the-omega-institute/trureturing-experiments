#!/usr/bin/env python3
"""Enclose the relative scalar vacuum and Newton terms on four finite A4 grids."""

from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from math import factorial, prod
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

SOURCE = Path(__file__).with_name("ch39-two-actual-zeros-uv-finite-newton-and-vacuum-split.py")

# Published Ewald enclosures from 16cb3767. The companion script checks both.
CONTINUUM_V = ("1.0159715924356e49", "1.0159715924360e49")
CONTINUUM_H = ("-9.907278950874e18", "-9.907278950872e18")
FINITE = {
    3: (("5.98983e49", "5.98985e49"), ("-1.038942e19", "-1.038940e19")),
    4: (("2.60577e49", "2.60579e49"), ("-1.011424e19", "-1.011422e19")),
    6: (("1.35140e49", "1.35142e49"), ("-9.96721e18", "-9.96719e18")),
    12: (("1.0710e49", "1.0712e49"), ("-9.91907e18", "-9.91904e18")),
}


def spectator_levels(size, step):
    """Group the three unshifted phases by their sum modulo the grid size."""
    unshifted = [(step * n).sin()**2 / step**2 for n in range(size)]
    levels = defaultdict(list)
    for triple in combinations_with_replacement(range(size), 3):
        copies = 6 // prod(factorial(n) for n in Counter(triple).values())
        levels[-sum(triple) % size].append((sum(unshifted[n] for n in triple), copies))
    return levels


def finite_difference(size, pi, angles, fields, kk, require):
    step = pi / size
    levels = spectator_levels(size, step)
    require(size * sum(copies for group in levels.values() for _, copies in group)
            == size**4, f"L={size}: finite spectrum counts")
    vacuum, newton = arb(0), arb(0)
    for charge, dim_weak, dim_color, count, mass in fields:
        # Momentum reversal makes the spectrum even in each scalar angle.
        a, b = (step * abs(charge * angle) for angle in angles)
        mass_squared = (arb(mass) / kk)**2
        plus = [(step * i + a).sin()**2 / step**2 for i in range(size)]
        minus = [(step * i - a).sin()**2 / step**2 for i in range(size)]
        sine_plus = [(2 * step * i + b + a).sin() for i in range(size)]
        sine_minus = [(2 * step * i - b - a).sin() for i in range(size)]
        sine_difference = (b - a).sin() / step**2
        xlogx, x2logx = arb(0), arb(0)
        first_moment, second_moment = arb(0), arb(0)
        for residue, group in levels.items():
            for i in range(size):
                j = (residue - i) % size
                base = mass_squared + plus[i] + minus[j]
                # sin^2(u) - sin^2(v) = sin(u+v) sin(u-v).
                change = sine_difference * (sine_plus[i] - sine_minus[j])
                for energy, copies in group:
                    x = base + energy
                    y = x + change
                    require(x > 0 and y > 0, f"L={size}, q={charge}: positive squared mass")
                    log_x, log_ratio = x.log(), (change / x).log1p()
                    square_change = change * (x + y)
                    first_moment += copies * change
                    second_moment += copies * square_change
                    xlogx += copies * (change * log_x + y * log_ratio)
                    x2logx += copies * (square_change * log_x + y**2 * log_ratio)
        # The finite Fourier argument proves exact cancellation for every L >= 3.
        require(first_moment.contains(0) and second_moment.contains(0),
                f"L={size}, q={charge}: cancelled spectral moments")
        weight = dim_weak * dim_color * count
        newton += weight * xlogx
        vacuum += weight * x2logx
    return vacuum * kk**4 / (32 * pi**2), newton * kk**2 / (6 * pi)


def main():
    ctx.prec, ctx.threads = 192, 1
    reference = run_path(str(SOURCE))
    kk = reference["KK"]
    pi = arb.pi()
    fields = reference["FIELDS"]
    angles = reference["zero_angles"](pi)
    require = reference["require"]
    report = reference["report_interval"]
    require(sum(weak * color * count for _, weak, color, count, _ in fields) == 168,
            "168 complex scalar components")

    continuum_v = arb(CONTINUUM_V[0]).union(arb(CONTINUUM_V[1]))
    continuum_h = arb(CONTINUUM_H[0]).union(arb(CONTINUUM_H[1]))
    previous_v_error, previous_h_error = None, None
    for size, (v_bounds, h_bounds) in FINITE.items():
        vacuum, newton = finite_difference(size, pi, angles, fields, kk, require)
        report(f"L={size}: Delta V (GeV^4)", vacuum, *v_bounds)
        report(f"L={size}: Delta H (GeV^2)", newton, *h_bounds)
        v_error, h_error = vacuum - continuum_v, continuum_h - newton
        require(v_error > 0 and h_error > 0, f"L={size}: directions of both errors")
        if previous_v_error is not None:
            require(v_error < previous_v_error and h_error < previous_h_error,
                    f"L={size}: both errors decrease across the stated samples")
        previous_v_error, previous_h_error = v_error, h_error
        print(f"L={size}: errors from Ewald reference: "
              f"V-V_inf={v_error.str(10)}, H_inf-H={h_error.str(10)}")


if __name__ == "__main__":
    main()
