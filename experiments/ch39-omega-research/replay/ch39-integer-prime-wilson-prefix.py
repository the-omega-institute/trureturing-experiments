#!/usr/bin/env python3
"""Replay the fixed integer two-prime Wilson/CKM search through height 10^10."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

from flint import acb, arb, ctx
import numpy as np


A = (10, 50, 342)
B = (11, 107, 2483)
BOX = {
    "theta12": ("0.22622", "0.22786"),
    "theta23": ("0.04233", "0.04317"),
    "theta13": ("0.00369", "0.00385"),
    "delta": ("1.116", "1.162"),
    "rho": ("0.000396", "0.000404"),
}
ANGLE = ("6.718", "6.900")
CALIBRATION = 8_533_062_591
CALIBRATION_K = 25_101_755
HEIGHT_LIMIT = 10**10
WORD = 2**64
HEIGHT_BITS = 80
TICKS = 2**HEIGHT_BITS
PAIRS = ((-1, -1), (-1, 1), (1, -1), (1, 1))
SCALE = 10**21


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def configure():
    ctx.prec = 192
    ctx.threads = 1


def integer(value):
    rounded = value.unique_fmpz()
    require(rounded is not None, f"ambiguous integer {value}")
    return int(rounded)


def ticks(value, scale=SCALE):
    return [integer((value * scale).lower().floor()),
            integer((value * scale).upper().ceil())]


def height_of(tick):
    return arb((tick, -HEIGHT_BITS))


def geometry():
    tau = 2 * arb.pi()
    gap = (1 - arb(804)/1734).acos() - (1 - arb(724)/1734).acos()
    log_ratio = (arb(3)/2).log()
    speed = gap / tau
    rate = log_ratio / gap
    positive = tuple(arb(value)/10**9 for value in ANGLE)
    angles = {-1: (-positive[1], -positive[0]), 1: positive}
    last = integer((HEIGHT_LIMIT * speed + positive[1]).floor())
    require(0 < speed and 0 < rate and 0 < last < 90_000_000, "height cutoff")
    require((last + 1 - positive[1])/speed > HEIGHT_LIMIT, "next winding above cutoff")
    require((-1 + positive[1])/speed < 0, "negative winding below height zero")
    require((angles[-1][0]*-1)/speed > 0 and -angles[1][0]/speed < 0, "zero winding signs")
    return speed, rate, log_ratio, angles, last


def spectrum_constants():
    norm_a = sum(a*a for a in A)
    norm_b = sum(b*b for b in B)
    x, y, z = (a*b for a, b in zip(A, B, strict=True))
    return norm_a + norm_b, (norm_a*norm_b-x*x-y*y-z*z+2*x*z, -2*y*(x+z), -4*x*z)


TRACE, COEFF = spectrum_constants()


def phase_windows(rate, angles, last):
    constant, linear, quadratic = COEFF
    minimum_slope_magnitude = -linear + 2*quadratic
    require(quadratic < 0 and minimum_slope_magnitude > 0, "strictly decreasing product on [-1,1]")

    def inverse_product(rho):
        rho = arb(rho)
        target = TRACE**2 * rho / (1 + rho)**2
        change = constant - target
        return 2 * change / (-linear + (linear**2 - 4*quadratic*change).sqrt())

    cosine_min, cosine_max = map(inverse_product, reversed(BOX["rho"]))
    require(-1 < cosine_min and cosine_min < cosine_max and cosine_max < 1, "single cosine band")
    tau = 2 * arb.pi()
    phase_min, phase_max = cosine_max.acos()/tau, cosine_min.acos()/tau
    phase = {-1: (1-phase_max, 1-phase_min), 1: (phase_min, phase_max)}
    word = integer((WORD * rate + arb("0.5")).floor())
    drift = (last * abs(WORD * rate - word)).upper()
    bounds = []
    for sign_d, sign_sine in PAIRS:
        angle_lo, angle_hi = angles[sign_d]
        phase_lo, phase_hi = phase[sign_sine]
        lower = integer(((phase_lo + rate*angle_lo)*WORD - drift).lower().floor())
        upper = integer(((phase_hi + rate*angle_hi)*WORD + drift).upper().ceil())
        require(0 < lower <= upper < WORD, "directed word interval is inside one turn")
        bounds.append([lower, upper])
    require(bounds[0][0] > bounds[1][1] and bounds[2][0] > bounds[3][1], "disjoint residues per angle sign")
    proof = {
        "trace": TRACE, "determinant_coefficients_ascending": COEFF,
        "minus_derivative_lower_bound": minimum_slope_magnitude,
        "cosine_edge_enclosures": [ticks(edge) for edge in (cosine_min, cosine_max)],
        "phase_edge_enclosures": {str(sign): [ticks(edge) for edge in interval]
                                  for sign, interval in phase.items()},
        "word_modulus": WORD, "full_rate_word": word,
        "word_drift_upper_integer": integer(drift.ceil()),
        "angle_sine_signs": PAIRS, "inclusive_residue_windows": bounds,
    }
    return word % WORD, bounds, proof


def floor_sum(n, m, a, b):
    """Sum floor((a*k+b)/m) over 0 <= k < n by Euclidean reciprocity."""
    total = 0
    while True:
        rate, a = divmod(a, m)
        offset, b = divmod(b, m)
        total += rate * n * (n-1)//2 + offset*n
        height = a*n+b
        if height < m:
            return total
        n, b = divmod(height, m)
        m, a = a, m


def prefix_count(n, word, lo, hi):
    return floor_sum(n, WORD, word, WORD-lo) - floor_sum(n, WORD, word, WORD-hi-1)


def zeta(height):
    return acb(arb("0.5"), height).zeta()


def hardy(height):
    theta = acb(arb("0.25"), height/2).lgamma().imag - height/2 * arb.pi().log()
    return (acb(0, theta).exp() * zeta(height)).real


def sign(value):
    if value > 0:
        return 1
    if value < 0:
        return -1
    return 0


def nonzero_cover(left, right, depth):
    if not zeta(left.union(right)).contains(0):
        return True
    if depth == 0:
        return False
    mid = (left + right)/2
    return nonzero_cover(left, mid, depth-1) and nonzero_cover(mid, right, depth-1)


def count_at(height):
    require(height.is_exact() and not zeta(height).contains(0), f"nonzero endpoint {height}")
    return integer(height.zeta_nzeros())


def height_window(k, speed, angle):
    d_lo, d_hi = angle
    low = (k-d_hi)/speed
    high = (k-d_lo)/speed
    lo = ticks(low, TICKS)[0]
    hi = ticks(high, TICKS)[1]
    if hi <= 0 or lo > HEIGHT_LIMIT*TICKS:
        return None
    require(0 < lo < hi, "angle window lies above zero")
    return [lo, min(hi, HEIGHT_LIMIT*TICKS)]


def readout(height, speed, log_ratio, k):
    """Use sums of squared minors for eigenvalues and the Gram spectral projectors."""
    phase = log_ratio*height
    eta = acb(0, phase).exp()
    col = [b * eta**i for i, b in enumerate(B)]
    product = sum(abs(a*col[j] - A[j]*col[i])**2
                  for i, a in enumerate(A) for j in range(i+1, 3))
    gap = (TRACE**2 - 4*product).sqrt()
    major = (TRACE+gap)/2
    minor = product/major
    require(0 < minor and minor < major and 0 < gap, "ordered rank-two Gram spectrum")
    gram = [[a*b + x*y.conjugate() for b, y in zip(A, col, strict=True)]
            for a, x in zip(A, col, strict=True)]
    diagonal = [a*a+b*b for a, b in zip(A, B, strict=True)]
    gram_square = [sum(abs(term)**2 for term in row) for row in gram]
    p_major = [(g-minor*d)/(major*gap) for g, d in zip(gram_square, diagonal, strict=True)]
    p_minor = [(major*d-g)/(minor*gap) for g, d in zip(gram_square, diagonal, strict=True)]
    s13 = p_major[0].sqrt()
    s12 = (p_minor[0]/(1-p_major[0])).sqrt()
    s23 = (p_major[1]/(1-p_major[0])).sqrt()
    c12 = (1-s12**2).sqrt()
    c23 = (1-s23**2).sqrt()
    j = (gram[0][1]*gram[1][2]*gram[2][0]).imag/(product*gap)
    cd_square = 1-p_major[1]-p_minor[1]
    cos_delta_scaled = (cd_square - (s12*c23)**2 - (c12*s23*s13)**2)/2
    sin_delta_scaled = j/(1-p_major[0])
    delta = acb(cos_delta_scaled, sin_delta_scaled).arg()
    phase_turns = phase/(2*arb.pi())
    phase_mod = phase_turns - integer(phase_turns.floor())
    angle = (k-speed*height)*10**9
    readings = dict(zip(BOX, (s12.asin(), s23.asin(), s13.asin(), delta, minor/major), strict=True))
    readings.update({"angle_nanoturns": angle, "phase_turns": phase_mod, "J": j})
    return readings


def classify(readings, sign_d):
    angle_box = ANGLE if sign_d > 0 else ("-" + ANGLE[1], "-" + ANGLE[0])
    box = {**BOX, "angle_nanoturns": angle_box}
    failures = {}
    margins = {}
    for name, (lo, hi) in box.items():
        value = readings[name]
        lower_margin, upper_margin = value-arb(lo), arb(hi)-value
        margins[name] = [ticks(lower_margin), ticks(upper_margin)]
        if lower_margin < 0:
            failures[name] = "below"
        elif upper_margin < 0:
            failures[name] = "above"
    if failures:
        return "outside", failures, margins
    inside = all(arb(lo) < readings[name] < arb(hi) for name, (lo, hi) in box.items())
    return ("inside" if inside else "unresolved"), failures, margins


def inspect_zero(left, right, ns, k, sign_d, sine_sign, speed, log_ratio):
    # The indexed oracle supplies a tight ball. The independent sign check and
    # full count increment identify the original ordinal and prove simplicity.
    require(ns[1]-ns[0] == 1, "one zero with multiplicity in the candidate")
    ordinal = ns[1]
    isolated = acb.zeta_zero(ordinal).imag
    inner = ticks(isolated, 2**120)
    endpoints = [arb((tick, -120)) for tick in inner]
    require(left < endpoints[0] < endpoints[1] < right, "isolated height inside counted window")
    signs = [sign(hardy(t)) for t in endpoints]
    require(signs[0]*signs[1] == -1, "strict Hardy sign change")
    readings = readout(endpoints[0].union(endpoints[1]), speed, log_ratio, k)
    require(sign(readings["phase_turns"] - arb("0.5")) == -sine_sign, "relative phase branch")
    outcome, failures, margins = classify(readings, sign_d)
    return {
        "ordinal": ordinal, "calibration": ordinal == CALIBRATION,
        "k": k, "sign_d": sign_d, "sign_sine": sine_sign,
        "counted_height_ticks_2p80": [integer(t*TICKS) for t in (left, right)],
        "counts": ns, "isolating_ticks_2p120": inner, "hardy_signs": signs,
        "readings_ticks_1e21": {name: ticks(value) for name, value in readings.items()},
        "lower_and_upper_margin_ticks_1e21": margins,
        "verdict": outcome, "strict_failures": failures,
    }


def scan_segment(task):
    start, end, reverse = task
    configure()
    speed, rate, log_ratio, angles, last = geometry()
    word, bounds, _ = phase_windows(rate, angles, last)
    words = np.arange(start, end+1, dtype=np.uint64) * np.uint64(word)
    windows = []
    roots = []
    unresolved = []
    for (sign_d, sine_sign), (lo, hi) in zip(PAIRS, bounds, strict=True):
        candidates = np.flatnonzero((words >= np.uint64(lo)) & (words <= np.uint64(hi)))
        expected = prefix_count(end+1, word, lo, hi) - prefix_count(start, word, lo, hi)
        require(len(candidates) == expected, f"exact floor-sum agreement on {task}")
        counts = dict(candidates=expected, outside_height=0, zeta_nonzero=0, equal_N=0,
                      zero_boxes=0, unresolved=0)
        windows.append(counts)
        for index in candidates[::-1] if reverse else candidates:
            k = start + int(index)
            endpoints = height_window(k, speed, angles[sign_d])
            if endpoints is None:
                counts["outside_height"] += 1
                continue
            left, right = map(height_of, endpoints)
            # Always cover the closed dyadic interval, including split points.
            with ctx.workprec(96 if not reverse else 112):
                empty = k != CALIBRATION_K and nonzero_cover(left, right, 3 if not reverse else 2)
            if empty:
                counts["zeta_nonzero"] += 1
                continue
            try:
                ns = [count_at(t) for t in (left, right)]
                if ns[0] == ns[1]:
                    counts["equal_N"] += 1
                    continue
                row = inspect_zero(left, right, ns, k, sign_d, sine_sign, speed, log_ratio)
                require(row["verdict"] != "unresolved", "readout touches a box boundary")
                counts["zero_boxes"] += 1
                roots.append(row)
            except ArithmeticError as error:
                counts["unresolved"] += 1
                unresolved.append({"k": k, "sign_d": sign_d, "sign_sine": sine_sign,
                                   "height_ticks": endpoints, "reason": str(error)})
        require(sum(value for key, value in counts.items() if key != "candidates") == expected,
                "all word candidates accounted for")
    return {"k": [start, end], "windows": windows,
            "zeros": sorted(roots, key=lambda row: row["ordinal"]), "unresolved": unresolved}


def certificate(jobs, segment=None, reverse=False):
    configure()
    speed, rate, _, angles, last = geometry()
    _, _, proof = phase_windows(rate, angles, last)
    # Original disjoint 3,000,000-winding partition, clipped at the proven cutoff.
    cuts = list(range(0, last+1, 3_000_000)) + [last+1]
    tasks = [(lo, hi-1, reverse) for lo, hi in zip(cuts, cuts[1:])]
    if segment is not None:
        require(1 <= segment <= len(tasks), "segment outside covered partition")
        return scan_segment(tasks[segment-1])
    if jobs == 1:
        segments = list(map(scan_segment, tasks))
    else:
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            segments = list(pool.map(scan_segment, tasks))
    edges = [row["k"] for row in segments]
    require(edges[0][0] == 0 and edges[-1][1] == last and
            all(a[1]+1 == b[0] for a, b in zip(edges, edges[1:])), "gapless winding partition")
    ordinal_limit = count_at(arb(HEIGHT_LIMIT))
    roots = sorted((root for row in segments for root in row["zeros"]), key=lambda row: row["ordinal"])
    require(len({root["ordinal"] for root in roots}) == len(roots)
            and all(0 < root["ordinal"] <= ordinal_limit for root in roots), "distinct prefix ordinals")
    require(sum(root["calibration"] and root["verdict"] == "inside" for root in roots) == 1,
            "calibration recovered")
    totals = [{key: sum(row["windows"][i][key] for row in segments)
               for key in segments[0]["windows"][i]} for i in range(len(PAIRS))]
    zeros = [root for root in roots if root["verdict"] == "inside"]
    unresolved = sum(len(row["unresolved"]) for row in segments)
    return {
        "amplitudes": [A, B], "height_limit": HEIGHT_LIMIT, "last_ordinal": ordinal_limit,
        "inclusive_windings": [0, last], "speed_times_cutoff_ticks_1e21": ticks(speed*HEIGHT_LIMIT),
        "first_positive_window_ticks_2p80": height_window(0, speed, angles[-1]),
        "last_signed_windows_ticks_2p80": [height_window(last, speed, angles[s]) for s in (-1, 1)],
        "first_window_above_cutoff_lower_ticks_2p80": ticks((last+1-angles[1][1])/speed, TICKS),
        "angle_abs_nanoturns": ANGLE, "flavor_box": BOX, "sieve": proof,
        "totals": totals, "segments": segments, "unresolved": unresolved,
        "calibration_hits": [root["ordinal"] for root in zeros if root["calibration"]],
        "later_hits": [root["ordinal"] for root in zeros if not root["calibration"]],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--segment", type=int, help="replay one 1-based winding segment")
    parser.add_argument("--reverse", action="store_true", help="reverse within each window and change subdivision")
    parser.add_argument("--compare", type=Path, help="compare full output to a published certificate")
    args = parser.parse_args()
    require(args.jobs > 0, "positive number of arithmetic processes")
    result = certificate(args.jobs, args.segment, args.reverse)
    output = json.dumps(result, ensure_ascii=False, indent=2)
    if args.compare:
        require(json.loads(output) == json.loads(args.compare.read_text()), "certificate differs")
    print(output)
    require(not result["unresolved"], "unresolved zero boxes or readouts")


if __name__ == "__main__":
    main()
