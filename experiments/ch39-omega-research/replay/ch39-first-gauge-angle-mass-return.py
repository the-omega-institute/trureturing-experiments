#!/usr/bin/env python3
"""Replay the first middle-branch Wilson-angle and frozen mass-ratio hit."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import product
import json

from flint import acb, arb, arb_mat, ctx


ORDINAL = 8_533_062_591
LAST_K = 25_101_755
OUTER = (49834603375751943190948, 49834603375751943595951)
INNER = (919286174487318177514880508036996436907071,
         919286174487318177514880508036996437312074)
PAIRS = tuple(product((-1, 1), repeat=2))
WORD = 2**64
TICKS = 2**80
HALF = arb((1, -1))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def dyad(n, bits):
    return arb((n, -bits))


def integer(ball):
    value = ball.unique_fmpz()
    require(value is not None, f"unique integer required: {ball}")
    return int(value)


def zeta(height):
    return acb(HALF, height).zeta()


def hardy_sign(height):
    theta = acb(arb((1, -2)), height / 2).lgamma().imag - height / 2 * arb.pi().log()
    value = (acb(0, theta).exp() * zeta(height)).real
    require(value > 0 or value < 0, f"strict Hardy sign at {height}")
    return 1 if value > 0 else -1


def count_at(height):
    require(height.is_exact() and not zeta(height).contains(0), f"nonzero endpoint at {height}")
    value = height.zeta_nzeros()
    require(value.is_exact(), f"exact full-strip count at {height}")
    return integer(value)


def geometry():
    a, b, c = ((1 - arb(n) / 1734).acos() for n in (244, 724, 804))
    tau = 2 * arb.pi()
    return (b - a) / tau, (c - b) / tau, (arb(3) / 2).log() / (c - b)


def calibration_height():
    lo, hi = (dyad(n, 44) for n in OUTER)
    left, right = (dyad(n, 108) for n in INNER)
    require(lo < left < right < hi, "nested calibration brackets")
    counts = [count_at(t) for t in (lo, hi)]
    require(counts == [ORDINAL - 1, ORDINAL], "calibration ordinal and multiplicity")
    require([hardy_sign(t) for t in (left, right)] == [-1, 1], "calibration Hardy signs")
    return left.union(right), counts


def ckm_columns():
    s12, c12 = arb("0.22704").sin_cos()
    s23, c23 = arb("0.04275").sin_cos()
    s13, c13 = arb("0.00377").sin_cos()
    phase = acb(0, arb("1.139")).exp()
    x = (s12 * c13, c12 * c23 - s12 * s23 * s13 * phase,
         -c12 * s23 - s12 * c23 * s13 * phase)
    y = (s13 * phase.conjugate(), s23 * c13, c23 * c13)
    return tuple(acb(value) / 50 for value in x), tuple(map(acb, y))


def equations(z, x, y, eta):
    q, derivative = [], []
    for a, b in zip(x, y):
        left, right = a * z + b, a.conjugate() - b.conjugate() * z
        q.append(left * right)
        derivative.append(a * right - b.conjugate() * left)
    channels, jacobian = [], []
    for j in (1, 2):
        phase = eta.conjugate()**j
        channels.append(phase * q[j] * q[0].conjugate())
        dz = phase * derivative[j] * q[0].conjugate()
        dbar = phase * q[j] * derivative[0].conjugate()
        jacobian.extend(((dz + dbar).imag, (dz - dbar).real))
    return channels, arb_mat(2, 2, jacobian)


def amplitudes(eta):
    x, y = ckm_columns()
    center = (dyad(2203616736344311341666209056544055339226392047280300930447, 199),
              dyad(-3358098289213899868652521202132676945137318743295830764705, 194))
    radius = arb("1e-24")
    # Use an exact radius for the contraction box and outward evaluations.
    radius = radius.upper()
    error = arb(0, radius)
    box = tuple(value + error for value in center)
    for value, published_center in zip(box, ("0.00274262366", "-0.13374397195")):
        require(abs(value - arb(published_center)) < arb("0.000002"), "published root box")
    at_center, jacobian = equations(acb(*center), x, y, eta)
    inverse = jacobian.inv()
    point = arb_mat(2, 2, [inverse[i, j].mid() for i in range(2) for j in range(2)])
    require(not point.det().contains(0), "invertible preconditioner")
    channels, jacobian = equations(acb(*box), x, y, eta)
    defect = arb_mat(2, 2, [1, 0, 0, 1]) - point * jacobian
    contraction = max(sum(abs(defect[i, j]).upper() for j in range(2)).upper() for i in range(2))
    offset = -point * arb_mat(2, 1, [value.imag for value in at_center])
    offset += defect * arb_mat(2, 1, [error, error])
    require(contraction < 1 and all(abs(offset[i, 0]) < radius for i in range(2)),
            "strict self-map and contraction")
    require(all(channel.real > 0 for channel in channels), "positive calibration channels")
    z = acb(*box)
    denominator = (1 + (z * z.conjugate()).real).sqrt()
    A = tuple(abs(a - z.conjugate() * b) / denominator for a, b in zip(x, y))
    B = tuple(abs(b + z * a) / denominator for a, b in zip(x, y))
    require(all(value > 0 for value in A + B), "six positive amplitudes")
    return A, B


def spectrum(A, B):
    c0, c1, c2 = (a * b for a, b in zip(A, B))
    aa, bb = (sum(x*x for x in column) for column in (A, B))
    trace = 1 + arb(1) / 2500

    def determinant(c):
        return aa * bb - c0*c0 - c1*c1 - c2*c2 - 2*c1*(c0+c2)*c - 2*c0*c2*(2*c*c-1)

    def product_at_ratio(ratio):
        return trace**2 * ratio / (1 + ratio)**2

    derivative_bound = 2*c1*(c0+c2) - 8*c0*c2
    c_lo, c_hi = map(arb, ("0.178", "0.219"))
    p_lo, p_hi = (product_at_ratio(arb(r)) for r in ("0.000396", "0.000404"))
    require(derivative_bound > arb("0.000204"), "strict mass monotonicity on the entire circle")
    require(determinant(c_lo) > p_hi > p_lo > determinant(c_hi), "necessary closed cosine window")
    return determinant, trace


def windows(rate):
    positive = tuple(arb(c).acos() / (2 * arb.pi()) for c in ("0.219", "0.178"))
    phase = {-1: (1 - positive[1], 1 - positive[0]), 1: positive}
    d = arb("6.718e-9"), arb("6.900e-9")
    angles = {-1: (-d[1], -d[0]), 1: d}
    lifted_word = integer((rate * WORD + HALF).floor())
    drift = (LAST_K * abs(rate * WORD - lifted_word)).upper()
    bounds = []
    for angle_sign, sine_sign in PAIRS:
        d_lo, d_hi = angles[angle_sign]
        phase_lo, phase_hi = phase[sine_sign]
        lo = integer(((phase_lo + rate * d_lo) * WORD - drift).lower().floor())
        hi = integer(((phase_hi + rate * d_hi) * WORD + drift).upper().ceil())
        require(0 < lo <= hi < WORD, "phase residue interval stays within one turn")
        bounds.append((lo, hi))
    require(bounds[0][1] < bounds[1][0] or bounds[1][1] < bounds[0][0], "negative angle windows disjoint")
    require(bounds[2][1] < bounds[3][0] or bounds[3][1] < bounds[2][0], "positive angle windows disjoint")
    return angles, lifted_word % WORD, tuple(bounds)


def floor_sum(n, m, a, b):
    """Sum floor((a*k+b)/m) for 0 <= k < n using Euclidean reciprocity."""
    total = 0
    while True:
        q, a = divmod(a, m)
        total += q * n * (n - 1) // 2
        q, b = divmod(b, m)
        total += q * n
        high = a * n + b
        if high < m:
            return total
        n, b = divmod(high, m)
        m, a = a, m


def prefix_count(n, word, lo, hi):
    return floor_sum(n, WORD, word, WORD - lo) - floor_sum(n, WORD, word, WORD - hi - 1)


def height_ticks(k, speed, angle):
    d_lo, d_hi = angle
    lo = integer(((k - d_hi) / speed * TICKS).lower().floor())
    hi = integer(((k - d_lo) / speed * TICKS).upper().ceil())
    return lo, hi


def nonzero_cover(lo, hi, depth=2):
    if not zeta(lo.union(hi)).contains(0):
        return True
    if depth == 0:
        return False
    midpoint = (lo + hi) / 2
    return nonzero_cover(lo, midpoint, depth - 1) and nonzero_cover(midpoint, hi, depth - 1)


def scan_segment(task):
    start, end, word, bounds = task
    ctx.prec = 192
    ctx.threads = 1
    _, speed, rate = geometry()
    angles, _, _ = windows(rate)
    counts = [Counter() for _ in PAIRS]
    hits, unresolved = [], []
    residue = start * word % WORD
    for k in range(start, end + 1):
        for i, (lower, upper) in enumerate(bounds):
            if not lower <= residue <= upper:
                continue
            sign_d, sign_sine = PAIRS[i]
            left, right = (dyad(n, 80) for n in height_ticks(k, speed, angles[sign_d]))
            require(0 < left < right, "candidate is a positive closed height box")
            coord = (k, sign_d, sign_sine)
            if coord == (LAST_K, 1, 1):
                inner = tuple(dyad(n, 108) for n in INNER)
                require(left < inner[0] < inner[1] < right, "isolating bracket inside candidate")
                ns = [count_at(t) for t in (left, right)]
                require(ns == [ORDINAL - 1, ORDINAL], "calibration candidate endpoint counts")
                counts[i]["calibration"] += 1
                hits.append({"coordinate": coord, "counts": ns})
                continue
            with ctx.workprec(96):
                nonzero = nonzero_cover(left, right)
            if nonzero:
                counts[i]["zeta_nonzero"] += 1
                continue
            ns = [count_at(t) for t in (left, right)]
            if ns[0] == ns[1]:
                counts[i]["equal_N"] += 1
            else:
                counts[i]["unresolved"] += 1
                unresolved.append({"coordinate": coord, "counts": ns})
        residue = (residue + word) % WORD
    for i, (lo, hi) in enumerate(bounds):
        subtotal = prefix_count(end + 1, word, lo, hi) - prefix_count(start, word, lo, hi)
        require(sum(counts[i].values()) == subtotal, f"floor-sum agreement at {(start, end, i)}")
    return {"k": [start, end], "windows": counts, "hits": hits, "unresolved": unresolved}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1, help="local arithmetic processes")
    args = parser.parse_args()
    ctx.prec = 192
    ctx.threads = 1
    first_speed, speed, rate = geometry()
    height, ordinal_counts = calibration_height()
    alpha = height * (arb(3) / 2).log()
    eta = acb(0, alpha).exp()
    A, B = amplitudes(eta)
    determinant, trace = spectrum(A, B)
    gap = (trace**2 - 4 * determinant(eta.real)).sqrt()
    mass = 4 * determinant(eta.real) / (trace + gap)**2
    d = LAST_K - speed * height
    require(arb("6.718e-9") < d < arb("6.900e-9"), "calibration angle inside window")
    require(arb("0.000396") < mass < arb("0.000404"), "calibration mass ratio inside window")
    angles, word, bounds = windows(rate)
    require(0 < speed and -1 < angles[-1][0] and angles[1][1] < 1, "no negative winding at positive height")
    require((LAST_K + 1 - angles[1][1]) / speed > dyad(OUTER[1], 44), "next winding beyond calibration")
    first_ticks = height_ticks(0, speed, angles[-1])
    last_ticks = height_ticks(LAST_K, speed, angles[-1])
    require(height_ticks(0, speed, angles[1])[1] < 0 and first_ticks[0] > 0, "zero winding height signs")
    require(height_ticks(LAST_K - 1, speed, angles[-1])[1] < dyad(OUTER[0], 44) * TICKS,
            "all lower windings before calibration")
    count_edges = [count_at(dyad(first_ticks[0], 80)), count_at(dyad(first_ticks[1], 80)),
                   count_at(dyad(last_ticks[1], 80))]
    require(count_edges == [0, 0, ORDINAL], "first positive box and upper cover counts")
    cuts = [i * (LAST_K + 1) // 30 for i in range(31)]
    tasks = [(lo, hi - 1, word, bounds) for lo, hi in zip(cuts, cuts[1:])]
    if args.jobs == 1:
        segments = list(map(scan_segment, tasks))
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            segments = list(pool.map(scan_segment, tasks))

    totals = [sum((row["windows"][i] for row in segments), Counter()) for i in range(len(PAIRS))]
    hits = [hit for segment in segments for hit in segment["hits"]]
    unresolved = [item for segment in segments for item in segment["unresolved"]]
    print(json.dumps({
        "coverage": {"k": [0, LAST_K], "windings": LAST_K + 1,
                     "positive_signed_angle_boxes": 2 * (LAST_K + 1) - 1,
                     "dyadic_denominator_power": 80, "first_positive_box": first_ticks,
                     "last_height_upper_tick": last_ticks[1], "edge_counts": count_edges},
        "word": word, "residue_bounds": bounds, "signs": PAIRS,
        "windows": totals, "segments": segments, "hits": hits, "unresolved": unresolved,
        "calibration": {"ordinal": ORDINAL, "height": height.str(37), "outer_counts": ordinal_counts,
                        "inner_Hardy_signs": [-1, 1], "angle_nanoturns": (d * 10**9).str(24),
                        "first_clock_turns_mod_1": (first_speed * height - (first_speed * height).floor()).str(24),
                        "phase_turns_mod_1": (rate * (LAST_K - d) - (rate * (LAST_K - d)).floor()).str(24),
                        "mass_ratio": mass.str(25), "amplitudes": [[x.str(26) for x in col] for col in (A, B)]},
    }, indent=2))
    require(not unresolved and hits == [{"coordinate": (LAST_K, 1, 1), "counts": ordinal_counts}],
            "one resolved calibration hit and no unresolved coordinates")


if __name__ == "__main__":
    main()
