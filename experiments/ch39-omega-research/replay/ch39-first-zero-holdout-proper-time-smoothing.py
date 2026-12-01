#!/usr/bin/env python3
"""Arb replay of the first-zero calibrated finite proper-time holdout."""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

import flint
from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
SCORE = "ch39-first-zero-winding-holdout-score.py"
COMPLETION = "ch39-first-zero-traceless-flat-completion.py"
SHARP_COMMIT = "27910297215c74dc243528c5c6d6a79da0f8caeb"
SOURCE_HASHES = {
    SCORE: "409d8a607ecdddb1030d5b3874b404fe82d61d3b96230fd58e5e32e999bb22a7",
    SCORE.replace(".py", ".md"): "4748d11674bd01f3ed02daf31761eb534bdc3ba7b9848a09f8d1838bd90f3909",
    COMPLETION: "b81f76e35c397060d32f85b84d83303aa745e4184205cf90d5864b99510e18e8",
    COMPLETION.replace(".py", ".md"): "69c66f58977e32d7cdc712e69a2845e4c184653935613eb9d1d5fd84d0b4c302",
    "ch39-global-finite-energy-dirac-threshold-window.md":
        "a681820d4bd909a3f8caa3cf914bc4f9c0253ddd229e1dfff3503941dd0de9f1",
}
MU0 = 1000
MU_LO, MU_HI = 49 * 10**12, 51 * 10**12
KK_LO, KK_HI = 1450 * 10**13, 1451 * 10**13
A_MIN = 80000
HEAT_AT_ONE = 3000
DIGITS = 30


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def verify_sources(sources):
    for name, expected in sources.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == expected, name)


def as_arb(value):
    return arb(value.numerator) / value.denominator


def symmetric(bound):
    return (-bound).lower().union(bound.upper())


def first_zero_box(completion, helpers, pi):
    denom = completion["HEIGHT_DENOMINATOR"]
    tick = completion["HEIGHT_TICK"]
    old_cut = [arb(k) / denom for k in (tick, tick + 1)]
    require([int(h.zeta_nzeros().unique_fmpz()) for h in old_cut] == [0, 1],
            "first-zero source cut has wrong counts")
    bits = 240
    proposal = acb.zeta_zero(1).imag
    ticks = helpers["outward"](proposal, 2**bits)
    left, right = (arb(k) / 2**bits for k in (ticks[0] - 1, ticks[1] + 1))
    require(old_cut[0] < left < right < old_cut[1], "refined first-zero cut outside source")
    signs = [helpers["hardy_sign"](h, pi) for h in (left, right)]
    require(signs == [-1, 1], "refined first-zero signs disagree")
    return left.union(right), {"n": 1, "height_bits": bits,
                              "height_ticks": [ticks[0] - 1, ticks[1] + 1],
                              "hardy_signs": signs}


def nearest(phases, is_long, gap, centered, short_square):
    p, r = map(centered, phases)
    # With |p|, |r| < 1/2, the centered values are at most 5/6 and 7/6.
    # The smallest possible omitted coordinate outside the search is 3/2
    # or 7/2 respectively. Use the form bounds G_u >= I and G_v >= I/8.
    radius = 3 if is_long else 1
    energies = {}
    for i, j in product(range(-radius, radius + 1), repeat=2):
        a, b = p + i, r + j
        energies[i, j] = (2 * (a - b/2)**2 + b**2/6
                          if is_long else short_square(a, b))
    outside = arb((2 * radius + 1)**2) / (32 if is_long else 4)
    require(outside > energies[0, 0] and outside > gap, "lattice search too small")
    least_upper = min(energy.upper() for energy in energies.values())
    kept = [(ij, energy) for ij, energy in energies.items() if energy.lower() <= least_upper]
    kept_indices = {ij for ij, _ in kept}
    require(all(energy > gap for ij, energy in energies.items() if ij not in kept_indices),
            "an omitted ground momentum falls below the tail gap")
    require(all(energy > 0 for _, energy in kept), "ground candidate may be massless")
    return kept


def spectrum(x, y, eta, score, is_calibration):
    d = x-y
    gap = arb(3)/100 if is_calibration else arb(1)/32
    levels = []
    for field, _, _, q, eps in score["FIELDS"]:
        shift = (3*eps+q)*d
        for line, phase, copies in (
            ("u", (eps*x+q*d, eps*y-q*d), 1),
            ("added+/-", (shift+eps*eta, -shift+eps*eta), 2),
        ):
            for momentum, square in nearest(phase, False, gap, score["centered"],
                                             score["short_square"]):
                levels.append((line, field, momentum, square, copies))
    for momentum, square in nearest((x, y+arb(1)/2), True, gap, score["centered"],
                                     score["short_square"]):
        levels.append(("v", "family", momentum, square, 1))
    return levels, gap


def e1(x):
    require(x > 0, "nonpositive E1 argument")
    if x > 100:
        # 0 < E1(x) < exp(-x)/x. This also covers the finite 1 TeV endpoint
        # for masses whose E1 value is too small to evaluate usefully.
        return arb(0).union(((-x).exp()/x).upper())
    return x.expint(1)


def single_weight(mass, mu):
    return (e1((mass/mu)**2) - e1((mass/MU0)**2))/2


def weight(mass, mu_lo, mu_hi):
    # The finite integral decreases in mass and increases in energy.
    lower = single_weight(mass.upper(), mu_lo.lower()).lower()
    upper = single_weight(mass.lower(), mu_hi.upper()).upper()
    return max(arb(0), lower).union(upper)


def tails(gap):
    heat = HEAT_AT_ONE * (-(A_MIN-1)*gap).exp()
    # For tau >= A_MIN, the omitted heat trace is at most
    # heat * exp(-gap * (tau - A_MIN)).
    return heat / (A_MIN*gap), heat


def calibrate(levels, gap, ai, b, pi, pack):
    light = [square for line, field, momentum, square, copies in levels
             if (line, field, momentum, copies) == ("added+/-", "L", (0, 0), 2)]
    require(len(light) == 1, "first-zero pair must be the two added L at centered momentum")
    rho = light[0].sqrt()
    require(all(square > gap for line, field, _, square, _ in levels
                if field != "N" and (line, field) != ("added+/-", "L"))
            and sum(line == "added+/-" and field == "L" for line, field, *_ in levels) == 1,
            "first-zero heavy spectrum below certified gap")

    b12, b23 = b[0]-b[1], b[1]-b[2]
    j0 = b23*(ai[0]-ai[1]) - b12*(ai[1]-ai[2])
    j_weight = 44/(15*pi)
    w_star = -j0/j_weight
    t_star = (2*pi*(ai[1]-ai[2]) - 2*w_star/3)/b23
    mu_star = MU0*t_star.exp()
    radius = arb("1e-8")
    mu_left, mu_right = (MU0*t.exp() for t in (t_star-radius, t_star+radius))
    require(MU_LO < mu_left < mu_star < mu_right < MU_HI, "calibration energy box")

    integral_tail, _ = tails(gap)
    ai_error = 2*integral_tail/(3*pi)
    j_error = 2*(b12+b23)*ai_error
    f_error = 2*ai_error + 5*j_error/44
    t_error = 2*pi*f_error/b23
    require(t_error < arb("1e-1040") and t_error < radius, "F face or root error")
    j_left = j0 + 2*j_weight*weight(rho*KK_LO, mu_left, mu_left) - j_error
    j_right = j0 + 2*j_weight*weight(rho*KK_HI, mu_right, mu_right) + j_error
    require(j_left > 0 and j_right < 0, "J face signs")
    a_common = ai[2] - b[2]*t_star/(2*pi) + symmetric(ai_error + 7*t_error/(2*pi))
    require(a_common > 0, "first-zero crossing must have positive inverse coupling")

    # At any common root, F controls |t-t_star|. The total light weight
    # at fixed mass moves at speed at most 2 in t, so J bounds the residual
    # of the light-only equation evaluated at t_star.
    w_error = j_error/j_weight + 2*t_error
    lo, hi = arb(13000), arb(14000)
    require(lo < rho*KK_LO and rho*KK_HI < hi, "first-zero light mass bracket")

    def residual(mass):
        return 2*weight(mass, mu_star, mu_star) - w_star

    require(residual(lo) > w_error and residual(hi) < -w_error, "light weight bracket")
    for _ in range(150):
        mid = (lo+hi)/2
        test = residual(mid)
        if test > w_error:
            lo = mid
        elif test < -w_error:
            hi = mid
        else:
            raise ArithmeticError("bisection needs more precision for this depth")
    mass = lo.union(hi)
    kk = mass/rho
    require(KK_LO < kk < KK_HI, "tight scale escaped source box")
    sharp_kk = MU0*(t_star-w_star/2).exp()/rho
    return kk, sharp_kk, {
        "light_mass_GeV_ticks": pack(mass), "M_KK_GeV_ticks": pack(kk),
        "sharp_M_KK_GeV_ticks": pack(sharp_kk), "crossing_GeV_ticks":
            pack(mu_star * symmetric(t_error).exp()),
        "common_inverse_coupling_ticks": pack(a_common),
        "J_faces": {"lower_M_face_lower_bound_ticks": pack(j_left)[0],
                    "upper_M_face_upper_bound_ticks": pack(j_right)[1]},
        "log_energy_error_bound": "1e-1040",
    }


def holdout(levels, gap, kk, sharp_kk, ai, b, betas, pi, pairs, pack):
    mu_lo, mu_hi = arb(MU_LO), arb(MU_HI)
    t_window, t_hi = (mu_lo/MU0).log().union((mu_hi/MU0).log()), (mu_hi/MU0).log()
    integral_tail, heat_tail = tails(gap)
    require(integral_tail < arb("1e-1085") and heat_tail < arb("1e-1081"),
            "uniform holdout tails")
    per_field = {field: arb(0) for field in betas}
    common_weight = arb(0)
    corrections = {(i, j): [arb(0), arb(0), arb(0)] for i, j in pairs}
    rows = []
    for line, field, momentum, square, copies in levels:
        mass = kk*square.sqrt()
        require(mass > MU0, f"{line}/{field} intersects the boundary scale")
        full = weight(mass, mu_lo, mu_hi)
        endpoint = weight(mass, mu_hi, mu_hi)
        slope = (-(mass/mu_lo)**2).exp().lower().union(
            (-(mass/mu_hi)**2).exp().upper())
        if line == "v":
            common_weight += full
        else:
            per_field[field] += copies*full
            for i, j in pairs:
                difference = copies * as_arb(betas[field][i] - betas[field][j])
                for k, value in enumerate((full, endpoint, slope)):
                    corrections[i, j][k] += difference*value
        sharp_mass = sharp_kk*square.sqrt()
        require(sharp_mass < mu_lo or sharp_mass > mu_hi, "unexpected sharp-window threshold")
        full_ticks, endpoint_ticks = pack(full), pack(endpoint)
        full_ticks[0], endpoint_ticks[0] = max(0, full_ticks[0]), max(0, endpoint_ticks[0])
        rows.append({
            "line": line, "field": field, "momentum_from_center": momentum, "copies": copies,
            "mass_GeV_ticks": pack(mass), "sharp_mass_GeV_ticks": pack(sharp_mass),
            "above_sharp_window": sharp_mass > mu_hi, "above_smooth_window": mass > mu_hi,
            "W_window_ticks": full_ticks, "W_at_upper_energy_ticks": endpoint_ticks,
        })

    ai_error = 2*integral_tail/(3*pi)
    slope_error = 4*heat_tail/(3*pi)
    values, endpoints, slopes = {}, {}, {}
    for i, j in pairs:
        full, endpoint, slope = corrections[i, j]
        db = b[i]-b[j]
        d0 = ai[i]-ai[j]
        pair = f"{i+1}{j+1}"
        values[pair] = d0 - (db*t_window+full)/(2*pi) + symmetric(2*ai_error)
        endpoints[pair] = d0 - (db*t_hi+endpoint)/(2*pi) + symmetric(2*ai_error)
        slopes[pair] = -(db+slope)/(2*pi) + symmetric(2*slope_error)
    require(values["12"] < 0 and values["13"] > 0 and values["23"] > 0,
            "pair signs did not fix the spread for the full energy/scale box")
    require(slopes["23"] < 0, "spread may minimize away from the upper endpoint")
    heat_integrals = {}
    for field, total in per_field.items():
        finite_part = 2*(total + common_weight)
        enclosure = finite_part + arb(0).union(integral_tail.upper())
        heat_integrals[field] = pack(enclosure)
        heat_integrals[field][0] = max(0, heat_integrals[field][0])
    return {
        "levels": rows, "full_heat_S_by_field_window_ticks": heat_integrals,
        "pair_differences_window_ticks": {p: pack(v) for p, v in values.items()},
        "D23_log_energy_derivative_window_ticks": pack(slopes["23"]),
        "minimum_spread_ticks": pack(endpoints["23"]), "decision": "excluded",
    }


def emit(record):
    raw = json.dumps(record, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    print(raw)
    return (raw+"\n").encode("ascii")


def main():
    ctx.prec, ctx.threads = 320, 1
    verify_sources(SOURCE_HASHES)
    score = run_path(str(HERE / SCORE))
    verify_sources(score["SOURCE_HASHES"])
    completion = run_path(str(HERE / COMPLETION))
    helpers = run_path(str(HERE / score["ZERO_HELPER"]))
    pi = arb.pi()

    def pack(value):
        return helpers["outward"](value, 10**DIGITS)

    require(arb(3).sqrt()/pi > arb(1)/2, "Landau gap bound")
    require(1+(32*pi).sqrt() < 12 and 1+2/((arb(1)/2).exp()-1) < 5,
            "rank-two heat trace bounds")
    require(12/(1-(-arb(1)/2).exp())**2 < 80
            and 4*144*5+80 < HEAT_AT_ONE, "whole-tower heat trace bound")
    require((arb(KK_LO)/MU_HI)**2 > A_MIN, "lower proper time bound")
    require(score["WINDING"] == (905759, -726773)
            and score["WINDING"] == tuple(-w for w in completion["WORD"]), "routing mismatch")
    require(score["N"] == 257 and (MU0, MU_LO, MU_HI) ==
            (score["MU0"], score["MU_LO"], score["MU_HI"]), "frozen score inputs differ")
    boxes = score["zero_boxes"](helpers, pi)
    first_height, first = first_zero_box(completion, helpers, pi)
    require(boxes[0][0].contains(first_height), "first-zero certificates disagree")
    ai = tuple(4*pi/arb(g)**2 for g in ("0.467453", "0.63811", "1.0583"))
    b = tuple(map(as_arb, score["B"]))
    betas = {field: score["coefficient"](color, weak, q)
             for field, color, weak, q, _ in score["FIELDS"]}
    require(tuple(sum(beta[i] for beta in betas.values()) for i in range(3)) ==
            (score["F"](8, 3),)*3 and betas["L"] == (score["F"](2, 5), score["F"](2, 3), 0),
            "universal family coefficient or L normalization")

    def at_height(height, record, is_calibration=False):
        x, y = helpers["raw_clocks"](height, pi)
        require(0 < x < 1 and 0 < y < 1, "clock representative touches its cut")
        a, b = score["WINDING"]
        eta = score["centered"](a*x + b*y)
        if is_calibration:
            require(arb("-5.16251166500e-13") < eta < arb("-5.16251166498e-13"),
                    "first-zero winding sign or magnitude")
        record.update(x_ticks=pack(x), y_ticks=pack(y), eta_ticks=pack(eta))
        return spectrum(x, y, eta, score, is_calibration)

    levels, gap = at_height(first_height, first, True)
    kk, sharp_kk, calibration = calibrate(levels, gap, ai, b, pi, pack)
    emit({"type": "metadata", "sharp_commit": SHARP_COMMIT,
          "rank_five_source_commit": "b4268aef0620204f39eb346a5c4f4520d944cd6e",
          "boundary_source_commit": "c93ba23686a3890d7ccfe5c81ff18b636f90c038",
          "source_sha256": {**score["SOURCE_HASHES"], **SOURCE_HASHES},
          "clock_winding": score["WINDING"], "mu0_GeV": MU0, "window_GeV": [MU_LO, MU_HI],
          "source_M_KK_box_GeV": [KK_LO, KK_HI], "count_cut": "3855/8", "height_count": 257,
          "height_bits_on_holdout": score["HEIGHT_BITS"], "decimal_tick_digits": DIGITS,
          "python_flint": flint.__version__, "flint": flint.__FLINT_VERSION__,
          "threads": ctx.threads, "precision_bits": ctx.prec, "proper_time_lower_bound": A_MIN})
    emit(dict(first, type="calibration", **calibration))
    digest = sha256()
    records, dormant = [], []
    for height, record in boxes[1:]:
        levels, gap = at_height(height, record)
        record.update(holdout(levels, gap, kk, sharp_kk, ai, b, betas, pi, score["PAIRS"], pack))
        record["type"] = "holdout"
        digest.update(emit(record))
        records.append(record)
        for level in record["levels"]:
            weight_lo, weight_hi = level["W_at_upper_energy_ticks"]
            if (level["field"] != "N" and level["above_sharp_window"]
                    and weight_hi >= 10**(DIGITS-6)):
                require(weight_lo >= 10**(DIGITS-6), "dormant weight crosses reporting cutoff")
                dormant.append({"n": record["n"], **level})
    ranked = sorted(records, key=lambda row: row["minimum_spread_ticks"][0])
    best, second, third = ranked[:3]
    require(best["minimum_spread_ticks"][0] > 0, "no uniform positive spread")
    require(best["minimum_spread_ticks"][1] < second["minimum_spread_ticks"][0],
            "best ordinal unresolved")
    require([row["n"] for row in records] == list(range(2, 258)), "holdout ordinals incomplete")
    emit({"type": "summary", "excluded": len(records), "intersections": 0, "unresolved": 0,
          "best_ordinal": best["n"], "global_minimum_spread_ticks": best["minimum_spread_ticks"],
          "three_smallest_lower_bounds": [[row["n"], row["minimum_spread_ticks"]]
                                           for row in (best, second, third)],
          "max_D12_upper_ticks": max(r["pair_differences_window_ticks"]["12"][1] for r in records),
          "min_D13_lower_ticks": min(r["pair_differences_window_ticks"]["13"][0] for r in records),
          "max_D23_derivative_upper_ticks": max(r["D23_log_energy_derivative_window_ticks"][1]
                                                for r in records),
          "holdout_sha256": digest.hexdigest(), "dormant_sharp_levels_W_at_least_1e-6": dormant})


if __name__ == "__main__":
    main()
