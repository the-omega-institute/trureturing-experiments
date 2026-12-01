#!/usr/bin/env python3
"""Arb certificates for the retrospective twelve-decade sharp-threshold window."""

import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

import flint
from flint import arb, ctx


HERE = Path(__file__).resolve().parent
SCORE = "ch39-first-zero-winding-holdout-score.py"
SCORE_SHA256 = "409d8a607ecdddb1030d5b3874b404fe82d61d3b96230fd58e5e32e999bb22a7"
HEIGHT_SHA256 = "2e1a2d4c123f7c0684fbe0a47931fa02d4d7e6ca2fc6b58f0852b0ec4783c58e"
CENTER = ("0.467453", "0.63811", "1.0583")
UPPER = 10**15
DIGITS = 24
ZERO_BETA = (F(0),)*3
PAIRS = ((0, 1), (0, 2), (1, 2))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def check_source(name, expected):
    require(sha256((HERE / name).read_bytes()).hexdigest() == expected,
            f"source hash mismatch: {name}")


def fraction_ball(value):
    return arb(value.numerator) / value.denominator


def decimal_bounds(value, digits, outward):
    result = []
    for tick in outward(value, 10**digits):
        integer, fraction = divmod(abs(tick), 10**digits)
        sign = "-" if tick < 0 else ""
        result.append(f"{sign}{integer}.{fraction:0{digits}d}")
    return result


@dataclass
class Threshold:
    name: str
    mass: arb
    beta: tuple
    copies: dict
    position: str

    def certificate(self, outward):
        return {
            "level": self.name,
            "mass_GeV": decimal_bounds(self.mass, 6, outward),
            "dirac_pairs_by_field": self.copies,
            "delta_b": list(map(str, self.beta)),
            "position": self.position,
        }


@dataclass
class Vertex:
    name: str
    time: arb
    spread: arb

    def certificate(self, outward):
        return {
            "at": self.name,
            "log_mu_mu0": decimal_bounds(self.time, DIGITS, outward),
            "spread": decimal_bounds(self.spread, DIGITS, outward),
        }


def spectrum(n, levels, field_b):
    # The inherited spectrum lists one row per representation on a short
    # line, with multiplicity two on the added lines. A long row is a family.
    # The old replay also checks that each mass strictly exceeds 1 TeV.
    by_name = {name: (mass, copies, "above-window" if position == "above-window" else "in-window")
               for name, mass, copies, position in levels}
    groups = (
        ("u/Q+D", ("u/Q", "u/D")),
        ("added+/-/E+N", ("added+/-/E", "added+/-/N")),
    )
    thresholds = []
    for label, (first, second) in groups:
        mass, copies_first, position = by_name.pop(first)
        other, copies_second, other_position = by_name.pop(second)
        # The exact equalities follow from the lattice isometries in the report.
        require(mass.overlaps(other) and position == other_position,
                f"inconsistent simultaneous threshold at {n} {label}")
        first_field, second_field = first.split("/")[-1], second.split("/")[-1]
        copies = {first_field: copies_first, second_field: copies_second}
        beta = tuple(copies_first*a + copies_second*b
                     for a, b in zip(field_b[first_field], field_b[second_field]))
        thresholds.append(Threshold(label, mass, beta, copies, position))

    for name, (mass, count, position) in by_name.items():
        fields = field_b if name == "v/family" else (name.split("/")[-1],)
        copies = dict.fromkeys(fields, count)
        beta = tuple(count*sum(field_b[field][i] for field in fields) for i in range(3))
        thresholds.append(Threshold(name, mass, beta, copies, position))

    thresholds.sort(key=lambda level: level.mass.mid())
    for left, right in zip(thresholds, thresholds[1:]):
        require(left.mass < right.mass,
                f"distinct mass order unresolved at {n} {left.name} {right.name}")
    return thresholds


def range_ball(differences, two_pi):
    absolute = [abs(value) for value in differences]
    lo = max(value.lower() for value in absolute)
    hi = max(value.upper() for value in absolute)
    return lo.union(hi) / two_pi


def minimize(n, thresholds, initial_b, scaled_ai, two_pi, mu0):
    cuts = [("window-low", arb(0), ZERO_BETA)]
    cuts.extend((level.name, (level.mass/mu0).log(), level.beta)
                for level in thresholds if level.position != "above-window")
    cuts.append(("window-high", arb(UPPER//mu0).log(), ZERO_BETA))
    total_b = initial_b
    intercepts = tuple(scaled_ai[i]-scaled_ai[j] for i, j in PAIRS)
    vertices, segments = [], []
    for (left, start, beta), (right, end, _) in zip(cuts, cuts[1:]):
        require(start < end, f"log threshold order unresolved at {n} {left} {right}")
        total_b = tuple(b+delta for b, delta in zip(total_b, beta))
        # Subtract the exact coefficients before forming the interval.
        # Universal and neutral multiplets then contribute identically zero.
        intercepts = tuple(c+fraction_ball(beta[i]-beta[j])*start
                           for c, (i, j) in zip(intercepts, PAIRS))
        lines = tuple((c, fraction_ball(total_b[i]-total_b[j]))
                      for c, (i, j) in zip(intercepts, PAIRS))
        first = [c-b*start for c, b in lines]
        last = [c-b*end for c, b in lines]
        vertices.append(Vertex(left, start, range_ball(first, two_pi)))
        roots, pair_checks = [], []
        for index, ((i, j), (constant, coefficient)) in enumerate(zip(PAIRS, lines)):
            pair = f"{i+1}{j+1}"
            a, b = first[index], last[index]
            require(not a.contains(0) and not b.contains(0),
                    f"endpoint signs unresolved at {n} {left} {right} {pair}")
            left_sign, right_sign = (1 if value > 0 else -1 for value in (a, b))
            pair_checks.append([pair, left_sign, right_sign])
            if left_sign != right_sign:
                require(not coefficient.contains(0), f"zero slope at sign change at {n} {pair}")
                root = constant / coefficient
                require(start < root < end, f"root outside segment at {n} {pair}")
                values = [c-d*root for c, d in lines]
                values[index] = arb(0)
                roots.append(Vertex(f"A{pair[0]}=A{pair[1]}@{left}", root,
                                    range_ball(values, two_pi)))
        roots.sort(key=lambda vertex: vertex.time.mid())
        vertices.extend(roots)
        segments.append({
            "left": left,
            "right": right,
            "b_total": list(map(str, total_b)),
            "pair_signs": pair_checks,
            "interior_roots": [vertex.name for vertex in roots],
        })
    vertices.append(Vertex("window-high", cuts[-1][1], range_ball(last, two_pi)))
    for left, right in zip(vertices, vertices[1:]):
        require(left.time < right.time, f"vertex order unresolved at {n}")
    bounds = (min(v.spread.lower() for v in vertices), min(v.spread.upper() for v in vertices))
    require(bounds[0] > 0, f"strictly positive minimum unresolved at {n}")
    return bounds, vertices, segments


def winner_branches(winner, segments):
    segment, = [s for s in segments if winner.name in s["interior_roots"]]
    signs = {pair: [left, right] for pair, left, right in segment["pair_signs"]}
    # With one crossing in the containing segment, the endpoint orders
    # also hold on the corresponding open sides of the crossing.
    require(segment["interior_roots"] == [winner.name], "winner branch needs adjacent root signs")
    branches = []
    beta = list(map(F, segment["b_total"]))
    for side in (0, 1):
        ranks = [0, 0, 0]
        for i, j in PAIRS:
            greater = i if signs[f"{i+1}{j+1}"][side] > 0 else j
            ranks[greater] += 1
        require(sorted(ranks) == [0, 1, 2], "inconsistent inverse-coupling order")
        high, middle, low = sorted(range(3), key=lambda i: -ranks[i])
        branches.append({
            "order_descending": [i+1 for i in (high, middle, low)],
            "spread_branch": f"A{high+1}-A{low+1}",
            "two_pi_times_spread_slope": str(beta[low]-beta[high]),
        })
    require(F(branches[0]["two_pi_times_spread_slope"]) < 0
            < F(branches[1]["two_pi_times_spread_slope"]), "winner slopes are not strict")
    return {"segment": segment, "before": branches[0], "after": branches[1]}


def json_line(data):
    return json.dumps(data, sort_keys=True, separators=(",", ":"), ensure_ascii=True)


def replay(emit_rows):
    ctx.threads, ctx.prec = 1, 192
    check_source(SCORE, SCORE_SHA256)
    source = run_path(str(HERE / SCORE))
    for name, expected in source["SOURCE_HASHES"].items():
        check_source(name, expected)
    helpers = run_path(str(HERE / source["ZERO_HELPER"]))
    outward = helpers["outward"]

    pi = arb.pi()
    two_pi = 2*pi
    mu0 = source["MU0"]
    ai = tuple(4*pi/fraction_ball(F(g))**2 for g in CENTER)
    field_b = {name: source["coefficient"](color, weak, q)
               for name, color, weak, q, _ in source["FIELDS"]}
    family = tuple(map(sum, zip(*field_b.values())))
    require(family == (F(8, 3),)*3 and field_b["N"] == ZERO_BETA
            and field_b["L"] == (F(2, 5), F(2, 3), F(0)), "incorrect representation traces")
    boxes = source["zero_boxes"](helpers, pi)
    height_data = "".join(f"{lo} {hi}\n" for _, row in boxes for lo, hi in [row["height_ticks"]])
    require(sha256(height_data.encode("ascii")).hexdigest() == HEIGHT_SHA256,
            "height boxes differ from original score")

    def phase(height):
        x, y = helpers["raw_clocks"](height, pi)
        k, l = source["WINDING"]
        return x, y, source["centered"](k*x+l*y)

    b1, b2, b3 = source["B"]
    b12, b23 = fraction_ball(b1-b2), fraction_ball(b2-b3)
    j0 = b23*(ai[0]-ai[1])-b12*(ai[1]-ai[2])
    w_star = -(15*pi/44)*j0
    t_star = (two_pi*(ai[1]-ai[2])-2*w_star/3)/b23
    mu_star = mu0*t_star.exp()
    m_star = mu0*(t_star-w_star/2).exp()
    first = phase(boxes[0][0])
    scale = m_star/((arb(10)/3).sqrt()*abs(first[2]))
    require(source["MU_LO"] < mu_star < source["MU_HI"] and mu0 < m_star < mu_star
            and ai[2]+7*t_star/two_pi > 0, "original calibration failed")
    original_cut2 = (source["MU_HI"]/scale)**2
    _, calibration = source["spectrum"](*first, scale, field_b, family, original_cut2)
    require([name for name, *_ in calibration] == ["added+/-/L"], "unexpected calibration spectrum")
    cut2 = (UPPER/scale)**2
    magnetic_floor = arb(3).sqrt() / pi
    require(cut2 < arb(1)/32 < magnetic_floor, "omitted spectral levels not excluded")

    scaled_ai = tuple(two_pi*a for a in ai)
    digest, counts, threshold_totals, root_totals = sha256(), Counter(), Counter(), Counter()
    minima = {}
    for height, height_record in boxes[1:]:
        n = height_record["n"]
        levels, _ = source["spectrum"](*phase(height), scale, field_b, family, cut2)
        thresholds = spectrum(n, levels, field_b)
        active = [level for level in thresholds if level.position == "in-window"]
        bounds, vertices, segments = minimize(n, thresholds, source["B"], scaled_ai, two_pi, mu0)
        minima[n] = bounds, vertices, segments
        counts[len(active)] += 1
        threshold_totals.update(level.name for level in active)
        root_totals.update(v.name.split("@")[0] for v in vertices if v.name.startswith("A"))
        raw = json_line({
            "type": "holdout",
            **height_record,
            "spectrum": [level.certificate(outward) for level in thresholds],
            "segments": segments,
            "vertices": [vertex.certificate(outward) for vertex in vertices],
            "minimum_spread": decimal_bounds(bounds[0].union(bounds[1]), DIGITS, outward),
            "decision": "excluded",
        })
        digest.update((raw+"\n").encode("ascii"))
        if emit_rows:
            print(raw)

    ordinal = min(minima, key=lambda n: minima[n][0][0])
    (best_lo, best_hi), vertices, segments = minima[ordinal]
    other_lower, other_ordinal = min((entry[0][0], n)
                                    for n, entry in minima.items() if n != ordinal)
    require(best_hi < other_lower, "global minimizing ordinal unresolved")
    possible = [v for v in vertices if v.spread.lower() <= best_hi]
    require(len(possible) == 1, "minimizing energy unresolved")
    winner = possible[0]
    return {
        "type": "summary",
        "analysis": "post-hoc",
        "window_GeV": [mu0, UPPER],
        "python_flint": flint.__version__,
        "flint": flint.__FLINT_VERSION__,
        "precision_bits": ctx.prec,
        "threads": ctx.threads,
        "frozen_center": CENTER,
        "winding": source["WINDING"],
        "design_commit": source["DESIGN_COMMIT"],
        "score_replay_sha256": SCORE_SHA256,
        "height_box_count": len(boxes),
        "height_box_sha256": HEIGHT_SHA256,
        "height_ticks_denominator": 2**source["HEIGHT_BITS"],
        "calibration_mass_GeV": decimal_bounds(m_star, 8, outward),
        "scale_GeV": decimal_bounds(scale, 6, outward),
        "normalized_upper_mass_squared": decimal_bounds(cut2, DIGITS, outward),
        "normalized_omitted_lattice_floors": {"short": "1/4", "long": "1/32"},
        "normalized_magnetic_floor": decimal_bounds(magnetic_floor, DIGITS, outward),
        "holdouts_excluded": len(minima),
        "holdout_sha256": digest.hexdigest(),
        "holdouts_by_in_window_threshold_count": dict(sorted(counts.items())),
        "in_window_threshold_totals_by_level": dict(sorted(threshold_totals.items())),
        "interior_roots_by_pair": dict(sorted(root_totals.items())),
        "global_minimum_spread": decimal_bounds(best_lo.union(best_hi), DIGITS, outward),
        "least_other_ordinal": other_ordinal,
        "lower_bound_other_ordinals": decimal_bounds(other_lower, DIGITS, outward)[0],
        "minimizer": {
            "ordinal": ordinal,
            "energy_GeV": decimal_bounds(mu0*winner.time.exp(), 12, outward),
            **winner.certificate(outward),
            **winner_branches(winner, segments),
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rows", action="store_true", help="emit 256 JSONL certificates before summary")
    args = parser.parse_args()
    print(json_line(replay(args.rows)))


if __name__ == "__main__":
    main()
