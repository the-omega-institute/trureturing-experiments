#!/usr/bin/env python3
"""Outward bounds for fixed-energy inverse-coupling residuals at actual zeros."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from io import StringIO
from itertools import combinations
from pathlib import Path
from runpy import run_path
from sys import version

import flint
from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
MASS = "ch39-fixed-scale-crossing-predicts-four-light-dirac-masses"
GRAM = "ch39-equivariant-low-spectrum-spin-gauge-obstruction"
COVER = "ch39-actual-ordinal-cover-of-unknown-fixed-scale-phase"
INPUTS = {
    MASS + ".md": "7a7694eaf8102367156ae71a6333667d2ff992c93427ba429a7a32387259a6d6",
    MASS + ".py": "227d026a2e0e02a5aaa51a8610a805561ce258a398da1b54c03d2612068f4dac",
    GRAM + ".md": "53d4b53234c5c851bcf2c6b5b442be15d6e637b2f028d3abd8e56c146b407b3c",
    COVER + ".md": "90c4b6298690ec037ad9e2c1d62095525972503e83607afe883f635a9c139706",
    COVER + ".py": "54a1d10d0a8cae1504b68dfe2555c950f2e03a3ec14bf48196814b87a80b155d",
}
COVER_23 = (
    1091, 1390, 895, 3596, 3020, 3021, 2460, 3597, 1916, 3022, 1917, 1702,
    3599, 2239, 3948, 3365, 3366, 2240, 3950, 991, 3367, 992, 527,
)
COVER_ROWS = {
    "bytes": 1227150,
    "sha256": "008fbe15575e383aa5fd2452c70dff19e3daffef2073589b28d4ff6439cb9a3e",
}
RESIDUAL_GRID = 10**12
TOLERANCES = ("0", "0.001", "0.005", "0.01", "0.1", "1", "2", "3")


def ball(value):
    rational = Fraction(value)
    return arb(rational.numerator) / rational.denominator


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def normalize(projector):
    scale = max(map(abs, projector))
    return tuple(Fraction(x) / scale for x in projector)


def dual_directions(weights):
    edges = {(0, 0, 0)}
    for i, j in combinations(range(3), 2):
        edges.add(tuple(int(k == i) - int(k == j) for k in range(3)))
    for b1, b2, b3 in weights.values():
        difference = (b2 - b3, b3 - b1, b1 - b2)
        if any(difference):
            edges.add(normalize(difference))
    return tuple(sorted(edges | {tuple(-x for x in edge) for edge in edges}))


def dual_function(projector, baseline, weights):
    constant = dot(tuple(map(ball, projector)), baseline)
    coefficients = tuple(ball(max(0, dot(projector, beta))) / (2 * arb.pi())
                         for beta in weights.values())

    def lower_bound(exposures):
        return (constant - dot(coefficients, exposures)).lower()

    return lower_bound


class SpectralBounds:
    def __init__(self, window, a, b):
        _, momentum = window["lattice_shells"]()
        self.theta = {}
        for time in (3, 7, 8):
            finite = sum(count * (-arb(time) * q).exp()
                         for q, count in momentum.items())
            self.theta[time] = finite + window["gaussian_cube_tail"](arb(time))
        self.a, self.b = a, b
        self.trace = 2 * self.theta[8]
        self.cap = ball("0.12")
        self.secant = ((3 * self.cap).exp() - 1) / self.cap
        self.small_radius = ball("0.003")
        self.small_factor = ball("0.9999")
        self.low_test_gap = ball("1e-5")
        self.check_constants()
        self.heavy_tail = self.heat_exposure(ball("0.5"))
        self.high_ground_exposure = self.heat_exposure(self.low_test_gap)

    def check_constants(self):
        assert 8 < self.a < self.b
        assert 1 < self.theta[3] < 2
        assert (3 * self.cap).exp() * self.theta[3] < 2
        assert (8 * self.low_test_gap).exp() * self.theta[8] + self.small_factor < 2
        assert self.small_factor * self.small_radius**2 < self.low_test_gap

        # If the first twisted eigenvalue is small, compare to the untwisted pair.
        center_cap = ball("1e-4")
        displacement = arb(2).sqrt() * self.small_radius
        assert (self.low_test_gap.sqrt() + displacement)**2 < center_cap
        assert (-7 * center_cap).exp() + (-arb(7)).exp() > self.theta[7]
        assert (1 - displacement)**2 > ball("0.99")
        assert 8 * center_cap / ball("0.49") < ball("0.002")
        assert (center_cap.sqrt() + displacement)**2 < ball("0.5")

    def gram_floor(self, radius):
        squared = radius**2
        theta = self.theta[3]
        global_floor = (2 - theta) * squared / (1 + self.secant * theta * squared)
        local_floor = self.small_factor * min(radius, self.small_radius.lower())**2
        return max(arb(0), min(self.cap.lower(), global_floor.lower()), local_floor.lower())

    def heat_exposure(self, gap):
        if gap == 0:
            return (self.trace * (self.b / self.a).log()).upper()
        assert gap > 0
        # Dropping the upper-end E1 term gives a one-sided bound.
        return (self.trace * (8 * gap).exp() * (self.a * gap).expint(1)).upper()

    def pair_exposure(self, radius):
        assert 0 < radius < self.small_radius
        squared = radius**2
        low = (self.small_factor * squared).lower()
        high = (ball("3.996") * squared - low).lower()
        assert 0 < low < high
        first_two = (self.a * low).expint(1) + (self.a * high).expint(1)
        return max(self.high_ground_exposure, (first_two + self.heavy_tail).upper())

    def exposure(self, radius):
        lower = radius.lower()
        upper = self.heat_exposure(self.gram_floor(lower))
        if 0 < lower and radius < self.small_radius:
            upper = min(upper, self.pair_exposure(lower))
        return upper


def check_band(spectrum, star):
    tolerance = ball("0.001")
    outer_radius = ball("0.00072")
    radius = ball("0.00018")
    three = 3 * radius
    even_radius = arb(1) / 2 - 6 * outer_radius
    q_upper = spectrum.heat_exposure(spectrum.gram_floor(outer_radius.lower()))
    l_upper = spectrum.pair_exposure(three.lower())
    e_upper = spectrum.heat_exposure(spectrum.gram_floor(even_radius.lower()))
    assert 3 * outer_radius < spectrum.small_radius
    assert e_upper < ball("1.733e-48")
    assert 4 * (star - q_upper) / (5 * arb.pi()) > tolerance
    assert 4 * (star - l_upper - e_upper / 2) / (14 * arb.pi()) > tolerance
    return {
        "necessary_h_lt": "0.00018",
        "outer_q_floor_ticks": lower_ticks(4 * (star - q_upper) / (5 * arb.pi())),
        "inner_l_floor_ticks": lower_ticks(4 * (star - l_upper - e_upper / 2)
                                           / (14 * arb.pi())),
        "e_exposure_lt": "1.733e-48",
    }


def lower_ticks(value):
    return int((value * RESIDUAL_GRID).lower().floor().unique_fmpz())


def ordinal_rows(cover):
    verify = cover["verify_sources"]
    verify(cover["SOURCES"])
    prefix = run_path(str(HERE / (cover["PREFIX"] + ".py")))
    zeros = acb.zeta_zeros(1, cover["LAST"])
    assert len(zeros) == cover["LAST"] == 4096
    rows, _, _ = cover["read_sites"](prefix, zeros)
    assert cover["digest_rows"](rows) == COVER_ROWS
    sites = [cover["site"](row["n"], row) for row in rows]
    for inner in (False, True):
        arcs = cover["arcs"](sites, 1393 * (cover["SCALE"] // 10**5), inner)
        assert tuple(arc.ordinal for arc in cover["greedy"](arcs)) == COVER_23

    height = prefix["height"]
    nzeros = prefix["integer"]
    left_count = nzeros(height(rows[0]["height"][0]).zeta_nzeros())
    right_count = nzeros(height(rows[-1]["height"][1]).zeta_nzeros())
    assert (left_count, right_count) == (0, 4096)
    short_rate = ((1 - arb(724) / 1734).acos() - (1 - arb(804) / 1734).acos()) / (2 * arb.pi())
    first_rate = ((1 - arb(724) / 1734).acos() - (1 - arb(244) / 1734).acos()) / (2 * arb.pi())
    for row in rows:
        lo, hi = row["height"]
        assert hi == lo + 1
        left, right = height(lo), height(hi)
        if row["n"] > 257:
            z_left, z_right = (prefix["hardy_z"](t) for t in (left, right))
            assert z_left < 0 < z_right or z_right < 0 < z_left, row["n"]
        altitude = left.union(right)
        x_winding, x = cover["coordinate"](first_rate * altitude)
        d_winding, d = cover["coordinate"](short_rate * altitude)
        assert (x_winding, d_winding) == (row["x_winding"], row["d_winding"])
        assert x[0] <= row["x"][1] and row["x"][0] <= x[1]
        assert d[0] <= row["d"][1] and row["d"][0] <= d[1]
        yield {"n": row["n"], "height": [lo, hi], "x": x, "d": d}


def fixed_model(mass):
    source = run_path(str(HERE / (mass["MOVING"] + ".py")))
    with redirect_stdout(StringIO()):
        weights, mu, a, star = mass["crossing_inputs"](source)
        mass["check_gram_gaps"]()
    charges = {name: q for name, q, _, _ in source["FIELDS"]}
    assert tuple(charges.items()) == (("Q", 1), ("U", -4), ("D", 2), ("L", -3), ("E", 6))
    b = arb((mass["KK"] // source["MU0"])**2)
    log_ratio = (mu / source["MU0"]).log()
    baseline = tuple(4 * arb.pi() / arb(g)**2 - ball(beta) * log_ratio / (2 * arb.pi())
                     for g, beta in zip(source["GAUGE_INPUT"], source["SM"], strict=True))
    q_projection = (5, -3, -2)
    l_projection = (-5, -9, 14)
    for projector, coefficients in ((q_projection, (-8, 4, 0, 0, 4)),
                                    (l_projection, (0, 4, 8, -8, -4))):
        assert tuple(dot(projector, beta) for beta in weights.values()) == coefficients
        assert (dot(projector, baseline) + 4 * star / arb.pi()).contains(0)
    return weights, charges, baseline, a, b, star


def compute_residual(row, scale, charges, spectrum, duals):
    d = (arb(row["d"][0]) / scale).union(arb(row["d"][1]) / scale)
    h = abs(d - arb(1) / 2)
    exposures = []
    for charge in charges.values():
        twist = arb(1) / 2 + charge * d
        nearest = int((twist + arb(1) / 2).floor().unique_fmpz())
        radius = abs(twist - nearest)
        assert 0 < radius < arb(1) / 2
        exposures.append(spectrum.exposure(radius))
    best = max((bound(exposures), projector) for projector, bound in duals)
    row.update(h_ticks=[int((h.lower()*scale).lower().floor().unique_fmpz()),
                        int((h.upper()*scale).upper().ceil().unique_fmpz())],
               residual_lower_ticks=lower_ticks(best[0]),
               dual=list(map(str, best[1])))
    return row


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--rows", action="store_true", help="emit all 4096 rows as JSONL")
    args = parser.parse_args()
    ctx.threads, ctx.prec = 1, 256
    for name, digest in INPUTS.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    mass = run_path(str(HERE / (MASS + ".py")))
    cover = run_path(str(HERE / (COVER + ".py")))
    cover["verify_sources"](mass["SOURCES"])
    window = run_path(str(HERE / (mass["WINDOW"] + ".py")))
    weights, charges, baseline, a, b, star = fixed_model(mass)
    assert tuple(weights) == tuple(charges)
    spectrum = SpectralBounds(window, a, b)
    band = check_band(spectrum, star)
    directions = dual_directions(weights)
    assert normalize((5, -3, -2)) in directions and normalize((-5, -9, 14)) in directions
    duals = [(p, dual_function(p, baseline, weights)) for p in directions]
    rows = [compute_residual(row, cover["SCALE"], charges, spectrum, duals)
            for row in ordinal_rows(cover)]
    if args.rows:
        for row in rows:
            print(cover["encode"](row))
    counts = {}
    for tolerance in TOLERANCES:
        ticks = Fraction(tolerance) * RESIDUAL_GRID
        unresolved = [row["n"] for row in rows if row["residual_lower_ticks"] <= ticks]
        counts[tolerance] = {
            "excluded": len(rows) - len(unresolved),
            "cover_unresolved": [n for n in COVER_23 if n in unresolved],
            "first_not_excluded": min(unresolved, default=None),
            "not_excluded": unresolved,
        }
    at_tolerance = counts["0.001"]
    assert at_tolerance["not_excluded"] == [1090] and not at_tolerance["cover_unresolved"]
    min_excluded = min((row for row in rows if row["n"] != 1090),
                       key=lambda row: row["residual_lower_ticks"])
    min_cover = min((rows[n - 1] for n in COVER_23),
                    key=lambda row: row["residual_lower_ticks"])
    h_gate = Fraction(band["necessary_h_lt"]) * cover["SCALE"]
    assert rows[1089]["h_ticks"][1] < h_gate
    assert all(row["h_ticks"][0] > h_gate for row in rows if row["n"] != 1090)
    sites = [cover["site"](row["n"], row) for row in rows]
    cover_radius = 1393 * (cover["SCALE"] // 10**5)
    inner = {arc.ordinal for arc in cover["arcs"](sites, cover_radius, True)}
    outer = {arc.ordinal for arc in cover["arcs"](sites, cover_radius, False)}
    assert inner == outer and len(outer) == 65 and 1090 not in outer
    stability = cover["stable_sites"](rows, [1090])[0]
    print(cover["encode"]({
        "python": version.split()[0], "python_flint": flint.__version__,
        "flint": flint.__FLINT_VERSION__, "precision": ctx.prec, "threads": ctx.threads,
        "height_grid": cover["HEIGHT_SCALE"], "phase_grid": cover["SCALE"],
        "residual_grid": RESIDUAL_GRID, "band": band, "source_rows": COVER_ROWS,
        "endpoint_full_strip_counts": [0, 4096], "hardy_sign_change_intervals": 4096,
        "dual_directions": len(directions), "rows": cover["digest_rows"](rows),
        "cover": [rows[n - 1] for n in COVER_23],
        "geometric_candidates_at_0.01393": len(outer),
        "geometric_candidates_not_excluded_at_0.001": sorted(outer.intersection(
            at_tolerance["not_excluded"])),
        "survivor_adjacent_family_stability": stability,
        "first_not_excluded_at_0.001": rows[1089], "weakest_exclusion_at_0.001": min_excluded,
        "weakest_cover_exclusion": min_cover, "thresholds": counts,
    }))


if __name__ == "__main__":
    main()
