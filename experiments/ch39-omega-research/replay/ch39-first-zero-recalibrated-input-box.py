#!/usr/bin/env python3
"""Replay the sharp-threshold holdout with first-zero calibration at every input."""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

import flint
from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SCORE = "ch39-first-zero-winding-holdout-score"
INPUT_BOX = "ch39-rank-five-input-box-two-doublets"
HEIGHT_DIGEST = "2e1a2d4c123f7c0684fbe0a47931fa02d4d7e6ca2fc6b58f0852b0ec4783c58e"
ADDED_L = "added+/-/L"
SOURCE_HASHES = {
    SCORE + ".md": "4748d11674bd01f3ed02daf31761eb534bdc3ba7b9848a09f8d1838bd90f3909",
    SCORE + ".py": "409d8a607ecdddb1030d5b3874b404fe82d61d3b96230fd58e5e32e999bb22a7",
    INPUT_BOX + ".md": "fc0866350117fde45e936c1f9ed54957b8c25c12d39e70507b1a61530b32bb4e",
    INPUT_BOX + ".py": "a6740e7dbf88897d21442e00e5025972bf1b53f5708dffa24fed1756c91c85b6",
}


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def verify_sources(hashes):
    for name, expected in hashes.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == expected,
                f"source hash mismatch for {name}")


def verified_heights(score, helpers, pi):
    """Replay the source Hardy signs and count, then identify the dyadic cuts."""
    boxes = score["zero_boxes"](helpers, pi)
    cuts = "".join("{} {}\n".format(*record["height_ticks"]) for _, record in boxes)
    require(sha256(cuts.encode("ascii")).hexdigest() == HEIGHT_DIGEST,
            "height interval digest differs from the scored height cuts")
    return boxes


def corner(box, coefficients, maximize=False):
    # A_i=4*pi/g_i**2 decreases strictly in g_i. Choose either end for a zero coefficient.
    direction = -1 if maximize else 1
    signs = tuple(direction*(1 if c > 0 else -1) for c in coefficients)
    return box["box_couplings"](signs)


def affine_ends(box, coefficients, factor):
    return tuple(box["affine"](coefficients, factor, corner(box, coefficients, maximize))
                 for maximize in (False, True))


def gap_bounds(score, box, times, log_ratio, extra_beta, pi):
    result = {}
    rational = box["as_arb"]
    for i, j in score["PAIRS"]:
        label = f"D{i+1}{j+1}"
        delta = extra_beta[i] - extra_beta[j]
        slope_beta = score["B"][i] - score["B"][j] + delta
        require(slope_beta > 0, f"{label} must strictly decrease with energy")
        coefficients = tuple(F(int(k == i) - int(k == j)) + delta*c/2
                             for k, c in enumerate(box["M_COEFF"]))
        if any(extra_beta):
            require(coefficients == tuple(slope_beta*c/2 for c in box["T_COEFF"]),
                    f"{label} does not reduce to the two-doublet identity")
        lower, upper = affine_ends(box, coefficients, arb(1))
        offset = rational(delta)*log_ratio/(2*pi)
        slope = rational(slope_beta)/(2*pi)
        result[label] = (lower + offset - slope*times[1], upper + offset - slope*times[0])
    require(result["D12"][1] < 0 < result["D13"][0] and result["D23"][0] > 0,
            "A2 > A1 > A3 not certified throughout the box and window")
    return result


def decimal_bounds(outward, lower, upper, digits):
    denominator = 10**digits
    ticks = (outward(lower, denominator)[0], outward(upper, denominator)[1])
    return [decimal_ticks(tick, digits) for tick in ticks]


def decimal_ticks(tick, digits):
    integer, fraction = divmod(abs(tick), 10**digits)
    sign = "-" if tick < 0 else ""
    return f"{sign}{integer}.{fraction:0{digits}d}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rows", action="store_true", help="emit the calibration and all 256 records")
    args = parser.parse_args()

    ctx.threads, ctx.prec = 1, 192
    verify_sources(SOURCE_HASHES)
    score = run_path(str(HERE / (SCORE + ".py")))
    verify_sources(score["SOURCE_HASHES"])
    helpers = run_path(str(HERE / score["ZERO_HELPER"]))
    box = run_path(str(HERE / (INPUT_BOX + ".py")))
    pi = arb.pi()
    mu0, low, high = (score[name] for name in ("MU0", "MU_LO", "MU_HI"))
    calibration_cap = 513 * 10**11
    require(score["N"] == 257 and score["B"] == box["SM_B"],
            "source score and input box disagree")

    t_min, t_max = affine_ends(box, box["T_COEFF"], pi)
    log_mass_min, log_mass_max = affine_ends(box, box["M_COEFF"], pi)
    w_min, w_max = affine_ends(box, box["W_COEFF"], pi)
    c_min, c_max = affine_ends(box, box["A_COEFF"], arb(1))
    first_crossing = (mu0*t_min.exp(), mu0*t_max.exp())
    require(0 < log_mass_min and 0 < w_min < w_max and c_min > 0
            and first_crossing[0] < low < high < first_crossing[1] < calibration_cap,
            "first-zero calibration range unresolved")
    log_mass_center = box["affine"](box["M_COEFF"], pi, box["GC"])
    m_star_center = mu0*log_mass_center.exp()
    scale_factors = ((log_mass_min-log_mass_center).exp(), (log_mass_max-log_mass_center).exp())
    m_star = (mu0*log_mass_min.exp(), mu0*log_mass_max.exp())
    times = tuple((arb(mu)/mu0).log() for mu in (low, high))

    heights = verified_heights(score, helpers, pi)
    phases = []
    for height, record in heights:
        x, y = helpers["raw_clocks"](height, pi)
        eta = score["centered"](score["WINDING"][0]*x + score["WINDING"][1]*y)
        require(abs(eta) > 0, "zero winding distance")
        phases.append((x, y, eta, record["hardy_signs"]))
    eta1 = abs(phases[0][2])
    normalizer = (arb(10)/3).sqrt()*eta1
    scale_center = m_star_center/normalizer
    scale_ends = tuple(m/normalizer for m in m_star)
    cut2 = (high/scale_center)**2
    whole_box_cut2 = (calibration_cap/scale_ends[0])**2
    require(whole_box_cut2 < arb(1)/32 < arb(3).sqrt()/pi, "missing omitted-mode bound")

    field_beta = {name: score["coefficient"](color, weak, q)
                  for name, color, weak, q, _ in score["FIELDS"]}
    family_beta = tuple(map(sum, zip(*field_beta.values())))
    require(family_beta == (F(8, 3),)*3 and field_beta["L"] == box["L_B"],
            "family and doublet beta coefficients disagree")
    doublet_beta = tuple(2*b for b in field_beta["L"])
    sm_gaps = gap_bounds(score, box, times, arb(0), score["ZERO_B"], pi)

    def pack(endpoints, digits=24):
        return decimal_bounds(helpers["outward"], *endpoints, digits)

    counts = Counter()
    above = []
    heldout_minima = {}
    digest = sha256()
    for n, (x, y, eta, signs) in enumerate(phases, 1):
        levels, _ = score["spectrum"](x, y, eta, scale_center, field_beta, family_beta, cut2)
        require(len(levels) == 2*len(field_beta)+1, "incomplete ground spectrum")
        row = {"n": n, "hardy_signs": signs, "levels": []}
        active = []
        for name, mass, copies, center_position in levels:
            mass_lo, mass_hi = (mass*factor for factor in scale_factors)
            require(mass_lo > mu0, f"boundary threshold at {n} {name}")
            if mass_hi < low:
                position = "below-window"
                active.append((name, copies))
            else:
                require(mass_lo > high, f"window threshold migration at {n} {name}")
                position = "above-window"
                if n == 1:
                    require(mass_lo > calibration_cap, f"additional calibration level {name}")
                else:
                    above.append((n, name, mass, mass_lo, mass_hi))
            require(position == center_position, f"central classification changed at {n} {name}")
            if n == 160 and name == ADDED_L:
                active_mass_range = (mass_lo, mass_hi)
            row["levels"].append([name, copies, position, pack((mass_lo, mass_hi), 6)])
        require(active == ([(ADDED_L, 2)] if n in (1, 160) else []),
                f"unexpected active spectrum at {n}")
        if n != 1:
            counts[sum(copies for _, copies in active)] += 1
            log_ratio = (abs(eta)/eta1).log()
            gaps = gap_bounds(score, box, times, log_ratio, doublet_beta, pi) if active else sm_gaps
            heldout_minima[n] = gaps["D23"][0]
            row.update(spread_minimum=pack((gaps["D23"][0],)*2),
                       gap_ranges={name: pack(ends) for name, ends in gaps.items()})
            if active:
                active_gaps = gaps
                active_eta_ratio = abs(eta)/eta1
        raw = json.dumps(row, sort_keys=True, separators=(",", ":"))
        if n != 1:
            digest.update((raw+"\n").encode("ascii"))
        if args.rows:
            print(raw)

    closest = min(above, key=lambda level: level[2].lower())
    require(closest[:2] == (227, ADDED_L) and all(closest[2] < level[2]
            for level in above if level[:2] != closest[:2]), "least inactive level unresolved")
    require(counts == {0: 255, 2: 1} and len(heldout_minima) == 256,
            "incorrect number of holdouts or active doublets")
    best = heldout_minima[160]
    require(all(best < value for n, value in heldout_minima.items() if n != 160),
            "global minimizer not isolated")
    best_corner = corner(box, box["T_COEFF"])
    best_direct = gap_at_witness(box, score, pi, times[1], best_corner, active_eta_ratio)
    require(best_corner == tuple(map(F, ("0.467480", "0.63808", "1.0553")))
            and best.overlaps(best_direct) and best < sm_gaps["D23"][0],
            "sharp lower bound and direct witness disagree")
    print(json.dumps({
        "python_flint": flint.__version__, "flint": flint.__FLINT_VERSION__,
        "precision_bits": ctx.prec, "threads": ctx.threads,
        "height_boxes_checked": len(heights), "height_boxes_sha256": HEIGHT_DIGEST,
        "height_count_cut": "3855/8",
        "window_GeV": [low, high], "excluded": len(heldout_minima),
        "heldout_active_doublet_copies": dict(counts),
        "heldout_above_window_ground_candidates": len(above), "threshold_migrations": 0,
        "holdout_rows_sha256": digest.hexdigest(),
        "first_zero_crossing_GeV": pack(first_crossing, 3),
        "first_zero_mass_GeV": pack(m_star, 6),
        "first_zero_common_inverse_coupling": pack((c_min, c_max), 12),
        "scale_GeV": pack(scale_ends, 3), "scale_relative_to_center": pack(scale_factors, 12),
        "omitted_cut2_upper_bound": pack((whole_box_cut2,)*2, 15)[1],
        "least_inactive": {"ordinal": closest[0], "level": closest[1],
                           "center_GeV": pack((closest[2],)*2, 3),
                           "box_GeV": pack(closest[3:], 3)},
        "n160_doublet_mass_GeV": pack(active_mass_range, 3),
        "n160_eta_ratio": pack((active_eta_ratio,)*2, 9),
        "n160_gap_ranges": {name: pack(ends, 12) for name, ends in active_gaps.items()},
        "sm_gap_ranges": {name: pack(ends, 12) for name, ends in sm_gaps.items()},
        "spread_minimum": pack((best,)*2),
        "spread_at_witness_direct": pack((best_direct,)*2),
        "spread_minimum_other_255": pack((sm_gaps["D23"][0],)*2),
        "minimizer": {"ordinal": 160, "energy_GeV": high,
                      "g": [decimal_ticks(int(g*10**6), 6) for g in best_corner]},
    }, sort_keys=True))


def gap_at_witness(box, score, pi, time, g, eta_ratio):
    # Evaluate D23 directly with the physical threshold at the witness.
    ai = box["inverse_couplings"](g)
    log_mass = box["affine"](box["M_COEFF"], pi, g) + eta_ratio.log()
    require(0 < log_mass < time, "witness threshold not active")
    b23 = box["as_arb"](score["B"][1] - score["B"][2])
    return ai[1]-ai[2] - (b23*time + 2*box["as_arb"](box["L_B"][1])*(time-log_mass))/(2*pi)


if __name__ == "__main__":
    main()
