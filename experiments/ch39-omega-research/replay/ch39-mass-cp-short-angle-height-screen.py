"""Replay the eight signed mass/CP screens and certify the remaining zeta boxes."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
ROUTING_STEM = "ch39-two-prime-mass-cp-routing"
SOURCE_SHA256 = "7cfa4b8f7477cb0299b4f7c1c2cf0f503a5da1d147ad658672aa992dc04b86b5"
routing = run_path(str(HERE / (ROUTING_STEM + ".py")))
floor_sum = routing["floor_sum"]
integer = routing["integer"]
require = routing["require"]
real = routing["real"]

WORD = 2**128
HEIGHT_SCALE = 2**104
ANGLE_SCALE = 10**35
VALUE_SCALE = 10**24
GEOMETRY_BITS = 288
ZETA_BITS = 80
FIRST_SEARCH_HEIGHT = 10**17
WINDOWS = {"positive_cos": ("6.85", "6.95"), "negative_cos": ("0.00007", "0.000095")}


def ticks(value, scale):
    return [integer((value.lower() * scale).lower().floor()),
            integer((value.upper() * scale).upper().ceil())]


def root_phases():
    raw = (HERE / (ROUTING_STEM + ".json")).read_bytes()
    require(sha256(raw).hexdigest() == SOURCE_SHA256, "pinned input digest")
    source = json.loads(raw)
    h = Fraction(2499, 2501)
    require(routing["RHO"] == Fraction(source["rho"]) == Fraction(1, 2500)
            and routing["J"] == Fraction(source["signed_J"]) == Fraction(3, 100000)
            and Fraction(source["h"]) == h, "model input")
    coefficients = routing["polynomial"](h)
    require(coefficients == source["polynomial_ascending"], "published polynomial")
    denominator = source["root_denominator"]
    result = {}
    for name, root_row in (("positive_cos", 2), ("negative_cos", 1)):
        lower, upper = (Fraction(k, denominator) for k in source["all_roots"][root_row])
        left_sign = routing["evaluate"](coefficients, lower)
        right_sign = routing["evaluate"](coefficients, upper)
        require(left_sign * right_sign < 0 and -1 < lower < upper < (3*h-1)/2,
                "isolated admissible root")
        while upper - lower > Fraction(1, 2**220):
            middle = (lower + upper) / 2
            value = routing["evaluate"](coefficients, middle)
            require(value != 0, "unexpected rational midpoint root")
            if value * left_sign > 0:
                lower = middle
            else:
                upper = middle
        r = real(lower).union(real(upper)).acos() / (2 * arb.pi())
        phase_ticks = source["positive_imaginary_reconstructions"][root_row-1][
            "absolute_phase_turns_ticks_1e21"]
        require(real(Fraction(phase_ticks[0], 10**21)) < r
                and r < real(Fraction(phase_ticks[1], 10**21)), "phase inside published interval")
        result[name] = r
    return result


def directed_count(n, slope_word, lo, hi):
    """Count k in [0,n) admitting m with lo <= slope_word*k - WORD*m <= hi."""
    return (floor_sum(n, WORD, slope_word, -lo)
            - floor_sum(n, WORD, slope_word, -hi-1))


def word_band(slope, lower, upper, kmax):
    slope_word = integer((WORD * slope + arb(1) / 2).floor())
    error = WORD * slope - slope_word
    require(abs(error) < arb(1) / 2, "unique nearest slope word")
    # For nonnegative k, bound k*error with directed endpoints, including k=0.
    error_low = min(arb(0), (kmax * error.lower()).lower())
    error_high = max(arb(0), (kmax * error.upper()).upper())
    intercept_low = (WORD * lower).lower()
    intercept_high = (WORD * upper).upper()
    lo = integer((intercept_low - error_high).lower().ceil())
    hi = integer((intercept_high - error_low).upper().floor())
    require(0 <= hi - lo < WORD, "one possible integer m per k")
    return slope_word, lo, hi, {
        "slope_error_word_ticks_2pow64": ticks(error, 2**64),
        "k_slope_error_word_ticks_2pow64": [ticks(error_low, 2**64)[0],
                                           ticks(error_high, 2**64)[1]],
        "intercept_word_ticks_2pow64_outer": [ticks(intercept_low, 2**64)[0],
                                              ticks(intercept_high, 2**64)[1]],
    }


def candidates(n, rate, lo, hi, *, first_only=False):
    """Find changes of the monotone integer prefix count by binary search."""
    full = directed_count(n, rate, lo, hi)
    previous = 0
    for index in range(min(full, 1) if first_only else full):
        low, high = previous, n
        while high - low > 1:
            middle = (low + high) // 2
            if directed_count(middle, rate, lo, hi) > index:
                high = middle
            else:
                low = middle
        k = high - 1
        before = directed_count(k, rate, lo, hi)
        through = directed_count(k+1, rate, lo, hi)
        require((before, through) == (index, index+1), "adjacent prefix counts")
        m = (rate*k - lo) // WORD
        require(lo <= rate*k - WORD*m <= hi, "reconstructed winding")
        previous = high
        yield k, m, before, through


def hardy(height):
    theta = acb(arb(1) / 4, height / 2).lgamma().imag - height * arb.pi().log() / 2
    return (acb(0, theta).exp() * acb(arb(1) / 2, height).zeta()).real


def line_modulus(left, right):
    with ctx.workprec(ZETA_BITS):
        return abs(acb(arb(1) / 2, left.union(right)).zeta())


def exact_zero_count(height):
    count = height.zeta_nzeros()
    return integer(count) if count.is_finite() and count.is_exact() else None


def zero_evidence(outer, inner):
    left, right = (arb(k) / HEIGHT_SCALE for k in outer)
    modulus = line_modulus(left, right)
    if modulus > 0:
        return {"method": "zeta", "lower_modulus_tick": ticks(modulus, VALUE_SCALE)[0]}
    middle = (left + right) / 2
    moduli = [line_modulus(lo, hi) for lo, hi in ((left, middle), (middle, right))]
    if all(value > 0 for value in moduli):
        return {"method": "zeta_bisect",
                "lower_modulus_tick": min(ticks(value, VALUE_SCALE)[0] for value in moduli)}
    with ctx.workprec(ZETA_BITS):
        signs = [hardy(arb(k) / HEIGHT_SCALE) for k in inner] if inner else []
    exact_counts = [exact_zero_count(value) for value in (left, right)]
    if exact_counts[0] is not None and exact_counts[0] == exact_counts[1]:
        return {"method": "equal_counts", "counts": exact_counts}
    if signs and (signs[0] < 0 < signs[1] or signs[1] < 0 < signs[0]):
        return {"method": "hardy_sign_change", "counts": exact_counts,
                "inner_hardy_value_ticks": [ticks(value, VALUE_SCALE) for value in signs]}
    return {"method": "unresolved", "counts": exact_counts}


def assess(k, m, r, epsilon, d_lo, d_hi, v, u, limit):
    phase = m + r
    target = phase / u
    if epsilon == 0:
        angle = k - v * target
        if angle < d_lo or angle > d_hi or target <= 0 or target > limit:
            return {"status": "outside_exact_constraints"}
        require(d_lo < angle < d_hi and 0 < target < limit, "strict exact membership")
        outer = [ticks(target, HEIGHT_SCALE)[0]-1, ticks(target, HEIGHT_SCALE)[1]+1]
        return {"status": "continuous", "height_outer_ticks": outer,
                "d_turn_ticks_1e35": ticks(angle, ANGLE_SCALE),
                "zero": zero_evidence(outer, None)}

    # The exact endpoint of the intersection is a max/min of enclosed quantities.
    lower_bounds = [(phase - epsilon) / u, (k - d_hi) / v, arb(0)]
    upper_bounds = [(phase + epsilon) / u, (k - d_lo) / v, arb(limit)]
    lo_lower = max(value.lower() for value in lower_bounds)
    lo_upper = max(value.upper() for value in lower_bounds)
    hi_lower = min(value.lower() for value in upper_bounds)
    hi_upper = min(value.upper() for value in upper_bounds)
    if lo_lower > hi_upper:
        return {"status": "outside_perturbed_constraints"}
    require(0 < lo_lower and lo_upper < hi_lower, "nonempty positive perturbed interval")
    outer = [ticks(lo_lower, HEIGHT_SCALE)[0]-1, ticks(hi_upper, HEIGHT_SCALE)[1]+1]
    inner = [ticks(lo_upper, HEIGHT_SCALE)[1]+1, ticks(hi_lower, HEIGHT_SCALE)[0]-1]
    require(inner[0] < inner[1], "positive inner interval")
    return {"status": "continuous", "height_outer_ticks": outer,
            "height_inner_ticks": inner, "zero": zero_evidence(outer, inner)}


def screen(v, u, phases, height, epsilon, first_only=False, arithmetic_only=False):
    branches = []
    tallies = Counter()
    for branch, (left, right) in WINDOWS.items():
        d_abs_lo, d_abs_hi = (real(value) / 10**9 for value in (left, right))
        kmax = integer((v*height + d_abs_hi).floor())
        for sign_d in (-1, 1):
            d_lo, d_hi = (d_abs_lo, d_abs_hi) if sign_d == 1 else (-d_abs_hi, -d_abs_lo)
            for sign_r in (-1, 1):
                r = sign_r * phases[branch]
                slope = u / v
                rate, lo, hi, rounding = word_band(
                    slope, r + slope*d_lo - epsilon, r + slope*d_hi + epsilon, kmax)
                branch_row = {
                    "branch": branch, "sign_d": sign_d, "sign_alpha": sign_r,
                    "k_range": [0, kmax], "slope_word": rate,
                    "word_interval": [lo, hi], "rounding": rounding,
                    "integer_count": directed_count(kmax+1, rate, lo, hi), "candidates": [],
                }
                for k, m, before, through in candidates(
                        kmax+1, rate, lo, hi, first_only=first_only):
                    candidate = {"k": k, "m": m, "prefix_counts_before_through": [before, through]}
                    if arithmetic_only:
                        target = (m + r) / u
                        candidate["height_outer_ticks"] = ticks(target, HEIGHT_SCALE)
                        candidate["d_turn_ticks_1e35"] = ticks(k-v*target, ANGLE_SCALE)
                    else:
                        outcome = assess(k, m, r, epsilon, d_lo, d_hi, v, u, height)
                        candidate.update(outcome)
                        if first_only:
                            require(outcome["status"] == "continuous", "first word is a genuine first")
                            target = (m + r) / u
                            for prime in (2, 3):
                                turns = target * arb(prime).log() / (2 * arb.pi())
                                candidate[f"p{prime}_unrotated_turn_ticks_1e35"] = ticks(
                                    turns - integer(turns.floor()), ANGLE_SCALE)
                        if "zero" in outcome:
                            outcome = outcome["zero"]
                            tallies[outcome["method"]] += 1
                            if "lower_modulus_tick" in outcome:
                                require(outcome["lower_modulus_tick"] > 0, "positive stored bound")
                        else:
                            tallies[outcome["status"]] += 1
                    branch_row["candidates"].append(candidate)
                if first_only:
                    require(len(branch_row["candidates"]) == 1, f"first winding missing for {branch}")
                branches.append(branch_row)
    return {"height_limit": height, "methods": dict(tallies), "branches": branches}


def certificate(mode):
    ctx.prec = GEOMETRY_BITS
    ctx.threads = 1
    delta = (1 - arb(804) / 1734).acos() - (1 - arb(724) / 1734).acos()
    v = delta / (2 * arb.pi())
    u = (arb(3) / 2).log() / (2 * arb.pi())
    phases = root_phases()
    common = {
        "source_sha256": SOURCE_SHA256, "rho": "1/2500", "J": "3/100000",
        "angle_abs_nanoturns": WINDOWS, "word_modulus": WORD,
        "height_tick_denominator": HEIGHT_SCALE, "modulus_tick_denominator": VALUE_SCALE,
        "angle_tick_denominator": ANGLE_SCALE, "geometry_bits": GEOMETRY_BITS,
        "zeta_bits": ZETA_BITS, "flint_threads": ctx.threads,
        "absolute_phase_turn_ticks_1e35": {key: ticks(r, ANGLE_SCALE) for key, r in phases.items()},
    }
    if mode == "arithmetic":
        return common | {
            "first": screen(v, u, phases, FIRST_SEARCH_HEIGHT, 0, True, True),
            "exact_1e10": screen(v, u, phases, 10**10, 0, arithmetic_only=True),
            "exact_1e12": screen(v, u, phases, 10**12, 0, arithmetic_only=True),
        }
    if mode == "perturbed":
        return common | {"epsilon_turns": "1e-6",
                         "perturbed_1e10": screen(v, u, phases, 10**10, real("1e-6"))}
    first_cutoff = screen(v, u, phases, 10**10, 0)
    for branch in first_cutoff["branches"]:
        for candidate in branch["candidates"]:
            if candidate["status"] == "continuous":
                counts = [exact_zero_count(arb(k) / HEIGHT_SCALE)
                          for k in candidate["height_outer_ticks"]]
                require(counts[0] is not None and counts[0] == counts[1],
                        "independent equal endpoint counts in the first screen")
                candidate["all_strip_endpoint_counts_with_multiplicity"] = counts
    first_cutoff["zeros_at_cutoff_with_multiplicity"] = exact_zero_count(arb(10**10))
    require(first_cutoff["zeros_at_cutoff_with_multiplicity"] is not None,
            "exact count at the first cutoff")
    return common | {
        "exact_1e10": first_cutoff,
        "exact_1e12": screen(v, u, phases, 10**12, 0),
        "first": screen(v, u, phases, FIRST_SEARCH_HEIGHT, 0, True),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("exact", "perturbed", "arithmetic"), default="exact")
    parser.add_argument("--compare", type=Path, help="verify the recomputed certificate")
    args = parser.parse_args()
    result = certificate(args.mode)
    encoded = json.dumps(result, indent=2)
    if args.compare:
        require(json.loads(encoded) == json.loads(args.compare.read_text()), "certificate mismatch")
        print(f"Verified {args.compare.name} ({args.mode})")
    else:
        print(encoded)


if __name__ == "__main__":
    main()
