#!/usr/bin/env python3
"""Replay the Wilson angle and relative prime-clock exclusion for a mass/CP box."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

from flint import acb, arb, ctx
import numpy as np


HERE = Path(__file__).resolve().parent
EXACT = "ch39-two-prime-mass-cp-routing.py"
EXACT_SHA = "f126e8f2044199bbc62aa2d0d60f7c69a8af9436605c71b1edc26a2595ccb4e4"
RHO = tuple(map(F, (".000396", ".000404")))
J = tuple(map(F, (".0000297", ".0000303")))
COSINE_BOXES = (("-2", "-1.5"), ("-.999999985", "-.999999982"), (".998788", ".998813"))
ANGLE_BOXES = {"low": (".00007", ".000095"), "high": ("6.85", "6.95")}
LIMITS = (10**9, 10**10)
WORD = HEIGHT_DEN = 2**64
PHASE_DEN = 10**18
MODULUS_DEN = 10**15
BLOCK = 2**19
MAX_SPLIT_DEPTH = 6


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def exact_source():
    path = HERE / EXACT
    require(sha256(path.read_bytes()).hexdigest() == EXACT_SHA, "fixed coefficient/counting source")
    return run_path(str(path))


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def integer(value):
    result = value.unique_fmpz()
    require(result is not None, f"ambiguous integer: {value}")
    return int(result)


def endpoint(value):
    ratio = value.fmpq()
    return F(int(ratio.p), int(ratio.q))


def outward(left, right, denominator):
    return [
        (endpoint(left.lower()) * denominator).__floor__(),
        (endpoint(right.upper()) * denominator).__ceil__(),
    ]


def polynomial(c, h, j):
    return (1 + c) * (9*h**2 - (1 + 2*c)**2) - 144*h**2*j**2*(2 + c)**3


def spectrum():
    boxes = [tuple(map(F, bounds)) for bounds in COSINE_BOXES]
    require(all(a < b for a, b in boxes)
            and all(a[1] < b[0] for a, b in zip(boxes, boxes[1:])), "disjoint cosine boxes")
    corners = []
    for rho, j in product(RHO, J):
        h = (1 - rho) / (1 + rho)
        values = [[polynomial(c, h, j) for c in row] for row in boxes]
        signs = [[int(v > 0) - int(v < 0) for v in row] for row in values]
        require(signs == [[1, -1], [-1, 1], [1, -1]], "fixed sign pattern at every corner")
        corners.append({"rho": str(rho), "J": str(j),
                        "endpoint_values": [[str(v) for v in row] for row in values]})
    require(boxes[0][1] < -1, "first root outside the real cosine domain")
    phase_ticks = {}
    for name, (low, high) in zip(("negative", "positive"), boxes[1:], strict=True):
        # At a root with c > -1, P=0 and J>0 imply |1+2c| < 3h.
        require(-1 < low < high < 1, f"cosine domain for {name} cosine")
        phase_left = ball(high).acos() / (2 * arb.pi())
        phase_right = ball(low).acos() / (2 * arb.pi())
        phase_ticks[name] = outward(phase_left, phase_right, PHASE_DEN)
    return {"rho": list(map(str, RHO)), "J": list(map(str, J)),
            "model_input_only": True, "cosine_boxes": COSINE_BOXES, "corners": corners,
            "phase_ticks_denominator": PHASE_DEN, "absolute_phase_ticks": phase_ticks}


def projections(limit, spectrum_data, fixed_word):
    delta = (1 - arb(804)/1734).acos() - (1 - arb(724)/1734).acos()
    speed = delta / (2 * arb.pi())
    rate = ball("1.5").log() / delta
    require(0 < speed and 0 < rate, "positive difference clock and positive relative rate")
    rate_word = fixed_word(rate)
    rows = []
    branches = (("low", "negative"), ("high", "positive"))
    for (angle, phase), sign_d, sign_r in product(branches, (-1, 1), (-1, 1)):
        bounds = ANGLE_BOXES[angle]
        ticks = spectrum_data["absolute_phase_ticks"][phase]
        angle_left, angle_right = [F(v) / 10**9 for v in bounds]
        phase_left, phase_right = [F(v, PHASE_DEN) for v in ticks]
        require(0 < angle_left < angle_right < F(1, 2), "short-line angle box")
        require(0 < phase_left < phase_right < F(1, 2), "relative phase box")
        d = tuple(sorted((sign_d * angle_left, sign_d * angle_right)))
        winding_min = max(0, integer((ball(d[0])).lower().ceil()))
        winding_max = integer((speed * limit + ball(d[1])).upper().floor())
        require(0 <= winding_min <= winding_max < WORD, "winding bounds")
        d_mid, d_rad = (d[0] + d[1]) / 2, (d[1] - d[0]) / 2
        r_mid, r_rad = (phase_left + phase_right) / 2, (phase_right - phase_left) / 2
        shift = fixed_word(-rate * ball(d_mid) - sign_r * ball(r_mid))
        error = WORD * (rate * ball(d_rad) + ball(r_rad)) + ball(F(winding_max + 1, 2))
        radius = integer(error.upper().ceil())
        require(error <= radius and 0 < radius < WORD//2, "closed outward residue radius")
        rows.append({"angle": angle, "cosine": phase, "angle_sign": sign_d, "phase_sign": sign_r,
                     "d_turns": list(map(str, d)), "windings_inclusive": [winding_min, winding_max],
                     "offset_word": shift, "radius_word": radius})
    return speed, rate_word, rows


def screen(rate_word, rows, circle_count):
    matched = [[] for _ in rows]
    start = min(row["windings_inclusive"][0] for row in rows)
    stop = 1 + max(row["windings_inclusive"][1] for row in rows)
    for low in range(start, stop, BLOCK):
        windings = np.arange(low, min(stop, low + BLOCK), dtype=np.uint64)
        word_products = windings * np.uint64(rate_word)
        for kept, row in zip(matched, rows, strict=True):
            left, right = row["windings_inclusive"]
            residue = word_products + np.uint64(row["offset_word"])
            # NumPy unsigned arithmetic is modulo 2**64.
            mask = (np.minimum(residue, -residue) <= np.uint64(row["radius_word"]))
            mask &= (left <= windings) & (windings <= right)
            kept.extend(windings[mask].tolist())

    for kept, row in zip(matched, rows, strict=True):
        left, right = row["windings_inclusive"]
        count = circle_count(right - left + 1, rate_word, row["offset_word"] + left*rate_word,
                             row["radius_word"])
        require(len(kept) == count and kept == sorted(set(kept)), "independent floor_sum agreement")
        row["floor_sum_count"] = count
        row["candidate_k_sha256"] = digest(kept)
        row["first_k"] = kept[:4]
        row["last_k"] = kept[-4:]
    return matched


def digest(rows):
    hashed = sha256()
    for row in rows:
        hashed.update((json.dumps(row, separators=(",", ":"), ensure_ascii=True) + "\n").encode("ascii"))
    return hashed.hexdigest()


def count_zeros(t):
    count = t.zeta_nzeros()
    if count.is_finite() and count.is_exact():
        return integer(count)
    return None


def line_lower(left, right):
    modulus = abs(acb(arb(1)/2, left.union(right)).zeta())
    return (endpoint(modulus.lower()) * MODULUS_DEN).__floor__() if modulus > 0 else 0


def certify_line(left_tick, right_tick, depth):
    left, right = (arb(tick) / HEIGHT_DEN for tick in (left_tick, right_tick))
    minimum = line_lower(left, right)
    if minimum > 0:
        return 1, minimum
    if depth == 0:
        return None
    middle = (left_tick + right_tick) // 2
    a = certify_line(left_tick, middle, depth - 1)
    if a is None:
        return None
    b = certify_line(middle, right_tick, depth - 1)
    if b is None:
        return None
    return a[0] + b[0], min(a[1], b[1])


def certify_height(limit, k, d_strings, speed):
    d_lo, d_hi = map(F, d_strings)
    left = (k - ball(d_hi)) / speed
    right = (k - ball(d_lo)) / speed
    if right < 0 or left > limit:
        return {"method": "outside_height"}
    lower, upper = outward(left, right, HEIGHT_DEN)
    # The inner clamping uses the target height range. Both evaluated endpoints
    # are then moved strictly out, including when 0 or H clips the interval.
    lower = max(0, lower) - 1
    upper = min(limit * HEIGHT_DEN, upper) + 1
    require(lower < upper, f"nonempty outer height interval for winding {k}")
    info = {"height_ticks": [lower, upper]}
    zeta = certify_line(lower, upper, 1)
    if zeta is not None:
        return {"method": "zeta" if zeta[0] == 1 else "zeta_bisect", **info,
                "zeta_leaves": zeta[0], "modulus_lower_tick": zeta[1]}

    a, b = (arb(tick) / HEIGHT_DEN for tick in (lower, upper))
    na, nb = count_zeros(a), count_zeros(b)
    info["N_endpoints"] = [na, nb]
    require(na is None or nb is None or na <= nb, f"nonmonotone counts for winding {k}")
    if na is not None and na == nb:
        return {"method": "equal_counts", **info}
    zeta = certify_line(lower, upper, MAX_SPLIT_DEPTH)
    if zeta is not None:
        return {"method": "zeta_refined", **info,
                "zeta_leaves": zeta[0], "modulus_lower_tick": zeta[1]}
    return {"method": "unresolved", **info}


def resolve_zeros(limit, k, row, speed, phase_ticks, height_proof):
    """Check a proved ordinal range against the original d and signed phase."""
    na, nb = height_proof["N_endpoints"]
    if na is None or nb is None or na >= nb:
        return {"method": "unresolved", "zeros": []}
    d_lo, d_hi = map(ball, row["d_turns"])
    r_lo, r_hi = sorted(row["phase_sign"] * F(v, PHASE_DEN) for v in phase_ticks)
    outcomes = []
    for ordinal in range(na + 1, nb + 1):
        line_zero = acb.zeta_zero(ordinal)
        t = line_zero.imag
        if not (t.is_finite() and line_zero.real == arb(1)/2
                and t > arb(height_proof["height_ticks"][0])/HEIGHT_DEN
                and t < arb(height_proof["height_ticks"][1])/HEIGHT_DEN):
            outcomes.append({"ordinal": ordinal, "outcome": "unresolved_ordinate"})
            continue
        d = k - speed * t
        relative = t * ball("1.5").log() / (2 * arb.pi())
        lift = (relative - ball((r_lo + r_hi)/2) + ball(F(1, 2))).floor().unique_fmpz()
        outcome = "unresolved_phase"
        comparison = {"ordinal": ordinal, "height_ticks": outward(t, t, HEIGHT_DEN),
                      "d_ticks_1e24": outward(d, d, 10**24)}
        if t < 0 or t > limit or d < d_lo or d > d_hi:
            outcome = "outside_height_or_angle"
        elif lift is not None:
            reduced = relative - int(lift)
            comparison["phase_ticks_1e18"] = outward(reduced, reduced, PHASE_DEN)
            if reduced < ball(r_lo) or reduced > ball(r_hi):
                outcome = "outside_signed_phase_box"
            elif 0 < t and t < limit and d_lo < d and d < d_hi and ball(r_lo) < reduced < ball(r_hi):
                outcome = "in_angle_and_outer_phase_boxes"
        outcomes.append({**comparison, "outcome": outcome})
    outside = {"outside_height_or_angle", "outside_signed_phase_box"}
    resolved = all(item["outcome"] in outside for item in outcomes)
    return {"method": "zeros_outside_gate" if resolved else "unresolved", "zeros": outcomes}


def certify(limit, spectrum_data, old):
    speed, rate_word, rows = projections(limit, spectrum_data, old["nearest_word"])
    matched = screen(rate_word, rows, old["circle_count"])
    cache = {}
    unresolved = []
    stream = []
    for row, kept in zip(rows, matched, strict=True):
        label = [row[name] for name in ("angle", "cosine", "angle_sign", "phase_sign")]
        methods = Counter()
        for k in kept:
            key = (k, *row["d_turns"])
            if key not in cache:
                cache[key] = certify_height(limit, k, row["d_turns"], speed)
            height_proof = cache[key]
            proof = height_proof
            if height_proof["method"] == "unresolved":
                zeros = resolve_zeros(limit, k, row, speed,
                                      spectrum_data["absolute_phase_ticks"][row["cosine"]], height_proof)
                proof = {**height_proof, **zeros}
            methods[proof["method"]] += 1
            evidence = {"branch": label, "k": k, **proof}
            stream.append(evidence)
            if proof["method"] == "unresolved":
                unresolved.append(evidence)
        row["certification_methods"] = dict(methods)
        row["first_evidence"] = stream[-len(kept)] if kept else None
        row["last_evidence"] = stream[-1] if kept else None

    # The two +/- phase row predicates may refer to the same closed height image.
    methods = Counter(proof["method"] for proof in stream)
    physical_count = count_zeros(arb(limit))
    require(physical_count is not None, f"exact N({limit})")
    nonzero_ticks = [proof["modulus_lower_tick"] for proof in stream if "modulus_lower_tick" in proof]
    return {"H_inclusive": limit, "N_H": physical_count, "word_modulus": WORD,
            "rate_word": rate_word, "height_tick_denominator": HEIGHT_DEN,
            "modulus_lower_tick_denominator": MODULUS_DEN, "rows": rows,
            "candidate_projections": len(stream), "distinct_signed_angle_winding_boxes": len(cache),
            "certification_methods": dict(methods), "evidence_sha256": digest(stream),
            "minimum_positive_modulus_tick": min(nonzero_ticks, default=None),
            "zeros_in_outer_height_boxes": [row for row in stream if row.get("zeros")],
            "unresolved": unresolved}, stream



def dynamics(data):
    """Uniform stationary windows after optimizing a common phase rotation."""
    name = "ch39-finite-routed-wilson-trace.py"
    expected = "172df6849f70abccbaf823113bfd0e31db5d6df22e68b6914c7eeaf5e3f218d9"
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == expected, "fixed 609 trace and matter source")
    model = run_path(str(path))
    with redirect_stdout(sys.stderr):
        stiffness = model["matter_bounds"]()
    low_k, high_k = model["STIFFNESS"]
    coupling = ball(model["LAMBDA"])
    marks = model["SENDERS"] * model["RECEIVERS"]
    n = marks * model["SENDERS"]
    require((marks, n, model["LAMBDA"]) == (609, 12789, F("5e-8")), "fixed 609 model")
    tilt = model["tilt"]
    trace = model["trace"]
    pi = arb.pi()
    popoviciu = F(9*n, 16)
    scale = 10**18
    result = {}

    for angle, cosine in (("low", "negative"), ("high", "positive")):
        c_lo, c_hi = (ball(value) for value in data["cosine_boxes"][1 if angle == "low" else 2])
        r_lo, r_hi = (((1 + c) / 2).sqrt() for c in (c_lo, c_hi))
        left, right = map(F, ANGLE_BOXES[angle])
        derivatives = []
        for face, r in ((left, r_lo), (right, r_hi)):
            if angle == "low":
                # K'(0)=1/19 and 0 <= K'' <= N*(3/2)^2/4.
                lower = arb(1) / 19
                upper = lower + ball(popoviciu) * r * tilt(face)
                response = lower.union(upper)
            else:
                response = trace(marks, r * tilt(face))[1]
            t = ball(face / 10**9)
            derivative = stiffness*t - 2*pi*coupling*(pi*t).cos()*r*response
            derivatives.append(derivative)
        # r K'(r x) increases with r because K'(r x)>0 and K''(r x)>=0.
        require(derivatives[0] < 0 < derivatives[1], f"uniform {angle} inward slopes")
        result[angle] = {
            "r_amplitude_ticks_1e18": outward(r_lo, r_hi, scale),
            "angle_nanoturns": [str(left), str(right)],
            "left_face_upper_derivative_tick_1e18": outward(derivatives[0], derivatives[0], scale)[1],
            "right_face_lower_derivative_tick_1e18": outward(derivatives[1], derivatives[1], scale)[0],
        }

        if angle == "low":
            curvature = ball(low_k) - (2*pi*r_hi)**2 * ball(popoviciu)
            require(curvature > 0, "uniform low-amplitude curvature through the near zone")
            require(ball("4.2566196")*ball(model["INNER"]) > 2*pi*coupling*r_hi,
                    "right-end restoration survives throughout the intermediate zone")
            require(ball(".0081858")*ball(model["OUTER"]) > 2*pi*coupling*r_hi,
                    "far-zone lower energy bound is nonnegative")
            result[angle]["near_zone_curvature_lower_tick_1e9"] = outward(
                curvature, curvature, 10**9)[0]
            result[angle]["global_minimum"] = True
            continue

        # Enclose all r*x in a slightly wider ideal-tilt interval.
        padded_left = F("6.8475")
        require(tilt(padded_left) < r_lo*tilt(left) and r_hi < 1, "uniform high-tilt cover")
        edges = [padded_left, F("6.875"), F("6.90"), F("6.925"), right]
        points = {a: model["at_609"](a, curvature=True) for a in edges}
        floors = []
        for a, b in zip(edges[:-1], edges[1:], strict=True):
            _, response_a, variance_a = points[a]
            _, response_b, variance_b = points[b]
            half_change = (response_b - response_a) / 2
            variance = (max(variance_a.upper(), variance_b.upper()) + n*half_change**2) * (
                n*(tilt(b) - tilt(a))*half_change/2).exp()
            curvature = ball(low_k) - (2*pi)**2 * variance
            require(curvature > 0, f"uniform high-amplitude curvature on {a} to {b}")
            floors.append(outward(curvature, curvature, 10**9)[0])
        result[angle]["ideal_tilt_cover_nanoturns"] = list(map(str, edges))
        result[angle]["curvature_lower_ticks_1e9"] = floors

        # For r>=r_lo, H_r-H_(r_lo) decreases in t, while for r<=1,
        # H_r-H_1 increases in t. Compare the two exteriors at these
        # two reference amplitudes to separate interior trial points.
        thermal_scale = ball(model["LAMBDA"]**2 * scale)
        chord_error = F("1e-14")
        top = F("17.25")
        require(2/coupling * (pi*ball(top/10**9))**3/6 < ball(chord_error),
                "uniform sine-chord error")
        region_edges = (
            ("0", "3", "5", "6", "6.5", "6.72", "6.81", "6.85"),
            ("6.95", "7", "7.09", "7.25", "7.6", "8.25", "9.5", "12", "17.25"),
        )
        exteriors = []
        for r, trial_x, cuts in zip((r_lo, arb(1)), (F("6.89"), F("6.89925")),
                                    region_edges, strict=True):
            logs = {}

            def thermal(a):
                if a not in logs:
                    logs[a] = (arb(0) if a == 0 else
                               thermal_scale * trace(marks, r*tilt(a))[0])
                return logs[a]

            trial = (ball(high_k * trial_x**2 / 2) - thermal(trial_x)).upper()
            require(trial < 0, "negative trial relative energy")
            upper_trial = endpoint(trial)
            cells = []

            def exclude(a, b, depth=0):
                ka, kb = (endpoint(thermal(x).upper()) for x in (a, b))
                slope = (kb - ka) / (b - a)
                vertex = max(a, min(b, slope/low_k))
                margin = (low_k*vertex**2/2 - ka - slope*(vertex-a)
                          - model["LAMBDA"]**2 * scale * chord_error - upper_trial)
                if margin > 0:
                    cells.append([str(a), str(b), (margin * 10**15).__floor__()])
                    return
                require(depth < 12, f"reference exterior unresolved on [{a},{b}]")
                mid = (a+b)/2
                exclude(a, mid, depth+1)
                exclude(mid, b, depth+1)

            cuts = list(map(F, cuts))
            for a, b in zip(cuts[:-1], cuts[1:], strict=True):
                exclude(a, b)
            exteriors.append({"trial_angle_nanoturns": str(trial_x),
                              "trial_scaled_energy_upper_ticks_1e15": (upper_trial * 10**15).__ceil__(),
                              "closed_cells_scaled_margin_lower_ticks_1e15": cells})
        # For t>=top the published r=1 restoration and far-zone bounds apply.
        result[angle]["exteriors_at_lower_r_and_one"] = exteriors
        result[angle]["global_minimum"] = True
    return {"fixed_trace_source_sha256": expected, "scope": "common_rotation_relaxation",
            "arb_bits": ctx.prec, "dynamics": result}



def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--height", type=int, choices=LIMITS, default=LIMITS[-1])
    parser.add_argument("--compare", type=Path)
    parser.add_argument("--dynamics", action="store_true", help="verify the relaxed 609 model minima")
    parser.add_argument("--evidence", type=Path, help="write every candidate and its predicate as JSONL")
    options = parser.parse_args()
    ctx.prec, ctx.threads = 128, 1
    data = spectrum()
    if options.dynamics:
        require(options.evidence is None, "candidate evidence applies to the arithmetic replay")
        certificate = dynamics(data)
    else:
        result, stream = certify(options.height, data, exact_source())
        certificate = {"arb_bits": ctx.prec, "exact_replay_dependency_sha256": EXACT_SHA, "spectrum": data,
                       "angle_abs_nanoturns": ANGLE_BOXES, "finite_screen": result}
    # Round-trip normalizes tuples for comparison to the persistent JSON object.
    output = json.dumps(certificate, indent=2, ensure_ascii=False) + "\n"
    if options.compare:
        require(json.loads(output) == json.loads(options.compare.read_text(encoding="utf-8")),
                "published certificate differs from replay")
    if options.evidence:
        with options.evidence.open("w", encoding="ascii") as dest:
            for row in stream:
                dest.write(json.dumps(row, separators=(",", ":"), ensure_ascii=True) + "\n")
    print(output, end="")


if __name__ == "__main__":
    main()
