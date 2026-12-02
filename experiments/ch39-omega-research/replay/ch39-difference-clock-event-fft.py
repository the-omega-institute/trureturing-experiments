#!/usr/bin/env python3
"""Heuristic event-grid FFT discovery and independent four-zero Arb certificate."""

import argparse
import json
from fractions import Fraction

from flint import arb, arb_series, ctx

# These are event numbers, expected total zero ordinals, decimal height seeds,
# and target families. The certificate obtains each ordinal from N(t).
WITNESSES = (
    ("gauge", 3269801, 991831665, "369001755.9451173214339918"),
    ("gauge", 6164177, 1939980794, "695636259.50221535010957864"),
    ("top", 5336817, 1665780304, "602267490.94450792419074513"),
    ("top", 8877903, 2852211511, "1001884150.17014259946751592"),
)
# Inclusive start, exclusive stop, absolute native d targets, screening radius.
SCANS = {
    "gauge": (3000000, 6500000, (9.187e-8,), 1.5e-9),
    "top": (5000000, 13000000, (2.23545286e-9, 6.82515237e-9, 9.34127332e-8), 6e-10),
}
# The narrow bands below identify the four certified finite examples.
# They are arithmetic bands in turns; the gauge-flow inputs live separately.
CERTIFIED_BANDS = {
    "gauge": ("9.18e-8", "9.20e-8"),
    "top": ("9.33e-8", "9.35e-8"),
}
DENOMINATOR = 2**80
BLOCK = 8192
TAYLOR_TERMS = 12


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def clock_rates():
    """Original two clocks x,y and their positive difference slope."""
    a, b, c = ((1 - arb(chord) / 1734).acos() / (2 * arb.pi())
               for chord in (244, 724, 804))
    return b - a, c - a, c - b


def integer(ball):
    value = ball.unique_fmpz()
    require(value is not None, f"unresolved integer: {ball}")
    return int(value)


def hardy_sign(t):
    # Constant term only. FLINT evaluates real Hardy Z with rigorous errors.
    value = arb_series([t], prec=1).riemann_siegel_z()[0]
    require(value > 0 or value < 0, f"unresolved Hardy sign at {t}")
    return (1 if value > 0 else -1), value


def endpoint(word):
    height = arb(word) / DENOMINATOR
    require(height.is_exact(), "height endpoint must be an exact dyadic")
    return height


def total_count(height):
    value = height.zeta_nzeros()
    count = integer(value)
    require(value == count, f"unresolved exact total count at {height}")
    return count


def scaled_bounds(value, scale):
    scaled = value * scale
    return [integer(scaled.lower().floor()), integer(scaled.upper().ceil())]


def fractional(value):
    turn = integer(value.floor())
    phase = value - turn
    require(0 < phase < 1, "clock phase touches an integer")
    return turn, phase


def certify():
    x_rate, y_rate, difference = clock_rates()
    records = []
    for family, k, expected, seed in WITNESSES:
        center = int(Fraction(seed) * DENOMINATOR)
        radius = DENOMINATOR // 10**6
        lo, hi = center - radius, center + radius
        left, right = endpoint(lo), endpoint(hi)
        sign_l, z_l = hardy_sign(left)
        sign_r, z_r = hardy_sign(right)
        require(sign_l != sign_r, "initial endpoints have equal Hardy signs")
        counts = [total_count(left), total_count(right)]
        require(counts == [expected - 1, expected], f"unexpected ordinal: {counts}")
        initial = [lo, hi]
        initial_z = [scaled_bounds(z, 10**18) for z in (z_l, z_r)]
        # Since N(right)-N(left)=1, the sign change isolates one simple
        # critical-line zero and there is no room for any other zero in the window.
        # Refine using integers only. Every branch has a certified Hardy sign.
        while hi - lo > 1:
            mid = (lo + hi) // 2
            sign, _ = hardy_sign(endpoint(mid))
            if sign == sign_l:
                lo = mid
            else:
                hi = mid
        height = endpoint(lo).union(endpoint(hi))
        tx, x = fractional(x_rate * height)
        ty, y = fractional(y_rate * height)
        d = k - difference * height
        require(-arb(1)/2 < d < arb(1)/2 and ty - tx == k,
                "inconsistent native clock lifts")
        require((x - y - d).contains(0), "clock difference mismatch")
        require(x < arb(1)/2 or x > arb(1)/2, "unstable first clock")
        band_lo, band_hi = map(arb, CERTIFIED_BANDS[family])
        require(band_lo < abs(d) < band_hi, f"candidate outside {family} band")
        records.append({
            "family": family,
            "event_k": k,
            "ordinal_n": counts[1],
            "initial_height_words": initial,
            "initial_hardy_scaled_1e18": initial_z,
            "endpoint_counts": counts,
            "height_words": [lo, hi],
            "height_scale": DENOMINATOR,
            "clock_integer_parts": [tx, ty],
            "x_scaled_1e18": scaled_bounds(x, 10**18),
            "y_scaled_1e18": scaled_bounds(y, 10**18),
            "d_scaled_1e18": scaled_bounds(d, 10**18),
            "stable_first_clock": True,
        })
    print(json.dumps({"certificate": records}, indent=2, sort_keys=True))


def discover(family, begin, end):
    """Search k/v on a uniform event grid using an approximate RS expansion."""
    import numpy as np

    _, _, difference = clock_rates()
    v = float(difference)
    pi = arb.pi()
    two_pi = 2 * np.pi
    transform_size = 2 * BLOCK
    _, _, centers, screening_radius = SCANS[family]
    targets = np.array(centers)
    max_n = int(np.sqrt((end + BLOCK) / (two_pi * v)))
    ns = np.arange(1, max_n + 2)
    # Reduce the log frequencies with Arb before converting to binary64.
    frequencies = []
    for n in ns:
        f = arb(int(n)).log() / (2 * pi * difference)
        frequencies.append(float(f - f.floor()))
    frequencies = np.array(frequencies)
    grid_index = np.rint(frequencies * transform_size).astype(int)
    residual = (frequencies - grid_index / transform_size) * BLOCK
    indices = np.arange(BLOCK)
    offsets = indices - BLOCK // 2
    fft_offsets = offsets % transform_size
    taylor_factor = -1j * two_pi * offsets / BLOCK
    logs = np.log(ns)
    roots = np.sqrt(ns)
    candidates = 0
    print(f"heuristic {family} events [{begin},{end})", flush=True)
    for base in range(begin, end, BLOCK):
        event = base + indices
        middle = base + BLOCK // 2
        center = arb(middle) / difference
        height = event / v
        cutoff = np.floor(np.sqrt(height / two_pi)).astype(int)
        common_n, max_cutoff = cutoff.min(), cutoff.max()
        cycle = np.remainder(middle * frequencies[:common_n], 1.0)
        wave = np.exp(-1j * two_pi * cycle) / roots[:common_n]
        grid = grid_index[:common_n] % transform_size

        def transform(weights):
            real = np.bincount(grid, weights.real, minlength=transform_size)
            imag = np.bincount(grid, weights.imag, minlength=transform_size)
            return np.fft.fft(real + 1j * imag)[fft_offsets]

        # Main Dirichlet sum and its log-weighted companion.
        series = transform(wave)
        log_series = transform(wave * logs[:common_n])
        coefficient = np.ones(BLOCK, dtype=complex)
        for order in range(1, TAYLOR_TERMS):
            wave *= residual[:common_n]
            coefficient *= taylor_factor / order
            series += transform(wave) * coefficient
            log_series += transform(wave * logs[:common_n]) * coefficient
        # Terms crossing the Riemann–Siegel cutoff are added directly.
        for n in range(common_n + 1, max_cutoff + 1):
            mask = cutoff >= n
            cycle = np.remainder(event[mask] * frequencies[n - 1], 1.0)
            term = np.exp(-1j * two_pi * cycle) / roots[n - 1]
            series[mask] += term
            log_series[mask] += logs[n - 1] * term

        # Continuous theta expansion around the block center. Reduce the center
        # at high precision before evaluating the within-block phase in binary64.
        theta_center = center / 2 * ((center / (2 * pi)).log() - 1) - pi / 8 + 1 / (48 * center)
        turns = theta_center / (2 * pi)
        phase = float(2 * pi * (turns - turns.floor()))
        tc = float(center)
        dt = offsets / v
        theta = phase + 0.5 * np.log(tc / two_pi) * dt
        theta += 0.5 * ((tc + dt) * np.log1p(dt / tc) - dt)
        rotation = np.exp(1j * theta)
        p = np.sqrt(height / two_pi) - cutoff
        p = np.minimum(p, 1 - p)
        correction = ((-1.0)**(cutoff - 1) * (height / two_pi)**(-0.25)
                      * (0.75 - p) * np.sinc(2 * (p - 0.25) * (p - 0.75))
                      / np.sinc(2 * (p - 0.25)))
        z = 2 * (rotation * series).real + correction
        theta_prime = 0.5 * np.log(height / two_pi)
        derivative = -2 * (rotation * (theta_prime * series - log_series)).imag
        # Newton predicts gamma = k/v - Z/Z'. Native d = k-v*gamma.
        with np.errstate(divide="ignore", invalid="ignore"):
            predicted_d = v * z / derivative
        distances = np.abs(np.abs(predicted_d[:, None]) - targets[None, :])
        selected = (distances.min(axis=1) < screening_radius) & (event < end)
        for k, d in zip(event[selected], predicted_d[selected]):
            print(f"candidate {k} {d:+.12g}", flush=True)
            candidates += 1
    print(f"finished {begin} {end} {candidates}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command")
    sub.add_parser("certify", help="independently verify the four supplied seeds (default)")
    scan = sub.add_parser("discover", help="optional floating-point screening")
    scan.add_argument("family", choices=SCANS)
    scan.add_argument("--begin", type=int)
    scan.add_argument("--end", type=int, help="exclusive event-index upper bound")
    args = parser.parse_args()
    ctx.prec = 160
    ctx.cap = 1
    ctx.threads = 1
    if args.command == "discover":
        start, stop, _, _ = SCANS[args.family]
        begin = start if args.begin is None else args.begin
        end = stop if args.end is None else args.end
        if not start <= begin < end <= stop:
            parser.error(f"require {start} <= begin < end <= {stop} for {args.family}")
        discover(args.family, begin, end)
    else:
        certify()


if __name__ == "__main__":
    main()
