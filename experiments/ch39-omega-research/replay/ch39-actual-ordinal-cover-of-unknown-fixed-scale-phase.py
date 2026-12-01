#!/usr/bin/env python3
"""Certify the minimax circular cover of [0, 1/2] at fixed d=1/2."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys
from typing import NamedTuple

import flint
from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
CROSSING = "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test"
PREFIX = "ch39-native-first-257-spin-gauge-arc-audit"
PERIOD = "ch39-cyclic-serre-explicit-first-zero-theta"
SOURCES = {
    CROSSING + ".md": "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
    CROSSING + ".py": "57206dc38c2cb87320a221101c19550680a1054c374e827ef1b48709434d4957",
    PREFIX + ".md": "6b9091d4a995b7c20ae2ff65be8ef0406e29015200ec6fc45f45bc7c8daa1ecf",
    PREFIX + ".py": "de88609277a020d84cdff8690852e232da6823150fd5284250a2158364fcbf66",
    PERIOD + ".py": "7c3fba537e7f62611e1856f140e26d468abd225ae99fb8810063c48392c41852",
    "ch39-cyclic-serre-phase-exception-set.md":
        "cbb8022c53f5b4b7473b87b2d6752fea58cfd3f0440b1d4b5fc324f4254e9c83",
}
PREFIX_DIGEST = "8cbfba3003abb65be8acc1796737f40649b1811fc2358e2008507b84166f2739"
SCALE = 10**36
HEIGHT_SCALE = 2**128
HALF = SCALE // 2
QUARTER = SCALE // 4
RESOLUTION = 10**6
RADIUS_STEP = SCALE // 100000
LAST = 4096
PREFIXES = (257, 1024, LAST)


class Site(NamedTuple):
    ordinal: int
    x_lo: int
    x_hi: int
    h_lo: int
    h_hi: int


class Arc(NamedTuple):
    left: int
    right: int
    ordinal: int
    winding: int


def verify_sources(hashes):
    for name, expected in hashes.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name


def digest_rows(rows):
    lines = "".join(encode(row) + "\n" for row in rows).encode("ascii")
    return {"bytes": len(lines), "sha256": sha256(lines).hexdigest()}


def encode(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True)


def ticks(value, scale):
    assert value.is_finite()
    scaled = value * scale
    return int(scaled.lower().floor().unique_fmpz()), int(scaled.upper().ceil().unique_fmpz())


def coordinate(value):
    winding = int(value.floor().unique_fmpz())
    lo, hi = ticks(value - winding, SCALE)
    assert 0 < lo <= hi < SCALE
    return winding, [lo, hi]


def site(ordinal, record):
    x_lo, x_hi = record["x"]
    d_lo, d_hi = record["d"]
    lower = max(0, d_lo - HALF, HALF - d_hi)
    upper = max(abs(d_lo - HALF), abs(d_hi - HALF))
    return Site(ordinal, x_lo, x_hi, lower, upper)


def read_sites(prefix, zeros):
    a244, a724, a804 = ((1 - arb(d) / 1734).acos() for d in (244, 724, 804))
    x_slope = (a724 - a244) / (2 * arb.pi())
    d_slope = (a724 - a804) / (2 * arb.pi())
    assert x_slope > 0 > d_slope
    assert acb(arb(1) / 4, 7).digamma().real > arb.pi().log()
    assert prefix["theta"](arb(14)) < -arb.pi() / 2
    assert prefix["theta"](arb(512)) > arb.pi() * (257 - arb(3) / 2)
    rows = [prefix["record"](n, z, d_slope, x_slope)
            for n, z in enumerate(zeros[:257], 1)]
    prefix_digest = digest_rows(rows)
    assert prefix_digest == {"bytes": 526251, "sha256": PREFIX_DIGEST}, prefix_digest

    actual = []
    for n, z in enumerate(zeros, 1):
        assert z.real.is_exact() and z.real == arb(1) / 2
        t = z.imag
        lo, hi = ticks(t, HEIGHT_SCALE)
        if n <= 257:
            certified = rows[n - 1]["actual"]
            assert [lo, hi] == [certified["height_lower_tick"], certified["height_lower_tick"] + 1]
        x_winding, x = coordinate(x_slope * t)
        d_winding, d = coordinate(d_slope * t)
        if n <= 257:
            # Use the original outward clock intervals for the initial rows.
            assert x_winding == certified["x_winding"] and d_winding == certified["d_winding"]
            assert certified["x"][0] <= x[0] <= x[1] <= certified["x"][1]
            assert certified["d"][0] <= d[0] <= d[1] <= certified["d"][1]
            x, d = certified["x"], certified["d"]
        actual.append({"n": n, "height": [lo, hi], "x": x, "d": d,
                       "x_winding": x_winding, "d_winding": d_winding})
    assert all(a["height"][1] < b["height"][0] for a, b in zip(actual, actual[1:]))
    smooth = [site(row["n"], row["smooth"]) for row in rows]
    return actual, smooth, prefix_digest


def arcs(sites, radius, inner):
    """Closed inner or outer interval unions on the target segment."""
    assert 0 <= radius < QUARTER
    result = []
    for n, x_lo, x_hi, h_lo, h_hi in sites:
        height = h_hi if inner else h_lo
        if height > radius:
            continue
        left, right = (x_hi - radius, x_lo + radius) if inner else (x_lo - radius, x_hi + radius)
        for winding in (-1, 0, 1):
            start = max(0, left + winding * SCALE)
            end = min(HALF, right + winding * SCALE)
            if start <= end:
                result.append(Arc(start, end, n, winding))
    return sorted(result)


def gaps(intervals):
    """Closures of the uncovered components of a closed interval union."""
    result = []
    front = 0
    for left, right, _, _ in intervals:
        if left > front:
            result.append([front, left])
        front = max(front, right)
    if front < HALF:
        result.append([front, HALF])
    return result


def greedy(intervals):
    selected = []
    front = 0
    index = 0
    while front < HALF:
        best = None
        while index < len(intervals) and intervals[index].left <= front:
            arc = intervals[index]
            if best is None or (arc.right, -arc.ordinal) > (best.right, -best.ordinal):
                best = arc
            index += 1
        if best is None or best.right <= front:
            return None
        selected.append(best)
        front = best.right
    assert len({arc.ordinal for arc in selected}) == len(selected)
    return selected


def bisect(sites, inner):
    lo, hi = 0, QUARTER - 1
    assert gaps(arcs(sites, lo, inner)) and not gaps(arcs(sites, hi, inner))
    while hi - lo > RESOLUTION:
        middle = (lo + hi) // 2
        if gaps(arcs(sites, middle, inner)):
            lo = middle
        else:
            hi = middle
    return lo, hi


def circular_bounds(x_lo, x_hi, target):
    delta = (target - x_lo) % SCALE
    distance = min(delta, SCALE - delta)
    width = x_hi - x_lo
    return max(0, distance - width), min(HALF, distance + width)


def cost_bounds(sites, u):
    distances = []
    for n, x_lo, x_hi, h_lo, h_hi in sites:
        x_min, x_max = circular_bounds(x_lo, x_hi, u)
        distances.append((max(h_lo, x_min), max(h_hi, x_max), n))
    minimum_upper = min(hi for _, hi, _ in distances)
    return {
        "distance": [min(lo for lo, _, _ in distances), minimum_upper],
        "nearest_possible": [n for lo, _, n in distances if lo <= minimum_upper],
    }


def lifts(sites):
    ordered = sorted((s.x_lo + k * SCALE, s.x_hi + k * SCALE, s.ordinal)
                     for s in sites for k in (-1, 0, 1))
    assert ordered[0][1] < 0 and HALF < ordered[-1][0]
    assert all(a[1] < b[0] for a, b in zip(ordered, ordered[1:]))
    return ordered


def floor_half(value):
    return value // 2


def ceil_half(value):
    return (value + 1) // 2


def horizontal_bottleneck(active):
    ordered = lifts(active)
    candidates = []
    for u in (0, HALF):
        nearest = cost_bounds([Site(s.ordinal, s.x_lo, s.x_hi, 0, 0) for s in active], u)
        candidates.append({"u": [u, u], "distance": nearest["distance"],
                           "ordinals": nearest["nearest_possible"]})
    for (a_lo, a_hi, a), (b_lo, b_hi, b) in zip(ordered, ordered[1:]):
        if a_hi + b_hi < 0 or a_lo + b_lo > SCALE:
            continue
        assert 0 < a_lo + b_lo <= a_hi + b_hi < SCALE
        candidates.append({
            "u": [floor_half(a_lo + b_lo), ceil_half(a_hi + b_hi)],
            "distance": [floor_half(b_lo - a_hi), ceil_half(b_hi - a_lo)],
            "ordinals": [a, b],
        })
    best_lower = max(c["distance"][0] for c in candidates)
    best = [c for c in candidates if c["distance"][1] >= best_lower]
    assert len(best) == 1, best
    return {"kind": "horizontal", **best[0]}


def vertical_bottleneck(active, gate):
    g_lo, g_hi = gate.h_lo, gate.h_hi
    horizontal = [Site(s.ordinal, s.x_lo, s.x_hi, 0, 0) for s in (*active, gate)]
    assert not gaps(arcs(horizontal, g_lo, inner=True))
    ordered = lifts(active)
    regions = []
    for (a_lo, a_hi, a), (b_lo, b_hi, b) in zip(ordered, ordered[1:]):
        outer = [max(0, a_lo + g_lo), min(HALF, b_hi - g_lo)]
        if outer[0] > outer[1]:
            continue
        inner = [max(0, a_hi + g_hi), min(HALF, b_lo - g_hi)]
        assert inner[0] < inner[1], (gate, a, b, inner, outer)
        regions.append({"outer_u": outer, "inner_u": inner, "ordinals": [a, b]})
    assert regions
    return {"kind": "vertical", "distance": [g_lo, g_hi],
            "gate": gate.ordinal, "regions": regions}


def check_wrap_and_endpoints():
    tiny_radius = 10
    wrapped = Site(1, SCALE - 7, SCALE - 5, 0, 0)
    assert arcs([wrapped], tiny_radius, inner=True) == [Arc(0, 3, 1, -1)]
    assert arcs([wrapped], tiny_radius, inner=False) == [Arc(0, 5, 1, -1)]
    intervals = [Arc(0, 20, 1, 0), Arc(20, HALF, 2, 0)]
    assert greedy(intervals) == intervals and gaps(intervals) == []
    intervals[1] = Arc(21, HALF, 2, 0)
    assert greedy(intervals) is None and gaps(intervals) == [[20, 21]]
    assert arcs([Site(1, 10, 10, 10, 10)], 10, inner=True) == [Arc(0, 20, 1, 0)]


def certify_cover(sites):
    lo = bisect(sites, inner=False)[0]
    hi = bisect(sites, inner=True)[1]
    assert 0 < hi - lo <= 3 * RESOLUTION
    active = [s for s in sites if s.h_hi <= lo]
    changing = [s for s in sites if s.h_hi > lo and s.h_lo <= hi]
    if changing:
        assert len(changing) == 1 and lo < changing[0].h_lo <= changing[0].h_hi <= hi
        worst = vertical_bottleneck(active, changing[0])
    else:
        worst = horizontal_bottleneck(active)
    assert lo < worst["distance"][0] <= worst["distance"][1] <= hi

    radius = (hi // RADIUS_STEP + 1) * RADIUS_STEP
    failed = radius - RADIUS_STEP
    assert failed < lo < hi < radius
    inner = arcs(sites, radius, inner=True)
    outer = arcs(sites, radius, inner=False)
    assert [(a.ordinal, a.winding) for a in inner] == [(a.ordinal, a.winding) for a in outer]
    upper_cover, lower_cover = greedy(inner), greedy(outer)
    assert lower_cover is not None and upper_cover is not None
    assert len(upper_cover) == len(lower_cover)
    failure_gaps = gaps(arcs(sites, failed, inner=False))
    left, right = max(failure_gaps, key=lambda gap: gap[1] - gap[0])
    target = (left + right) // 2
    assert left < target < right
    witness = cost_bounds(sites, target)
    assert witness["distance"][0] > failed
    return {
        "radius_bracket": [lo, hi], "worst": worst, "r": radius,
        "minimum_cover": upper_cover, "eligible_ordinals": [arc.ordinal for arc in inner],
        "failure": {"r": failed, "u": target, "outer_gap": [left, right], **witness},
    }


def check_ordinals(prefix, zeros, rows, ordinals):
    checks = []
    for n in sorted(ordinals):
        z = acb.zeta_zero(n)
        assert z.overlaps(zeros[n - 1]), n
        lo, guards = prefix["actual_guard"](n, z)
        assert rows[n - 1]["height"] == [lo, lo + 1], n
        checks.append({"n": n, "height_lower_tick": lo, **guards})
    return checks


def theta_lines():
    period = run_path(str(HERE / (PERIOD + ".py")))
    verify_sources(period["SOURCE_HASHES"])
    serre = run_path(str(HERE / period["SERRE"]))
    with redirect_stdout(StringIO()):
        x, y, steps, fixed = period["marked_geometry"](serre)
    assert tuple(a + b for a, b in zip(steps[0], steps[1])) == (1, 1, 0, 0)
    assert fixed == (4, 3, 2, 1)
    pi_i = acb(0, arb.pi())
    omega = [[acb(x[i, j], y[i, j]) for j in range(2)] for i in range(2)]
    assert arb.pi() > 3
    assert arb(10) / 9 * arb(-27).exp() < arb(1) / 2
    tail = 144 * (-arb(3) / 2 * (arb(17) / 2)**2).exp()
    assert tail < arb("1e-44")
    lines = []
    for j in range(5):
        alpha = arb(1) / 2 - arb(j) / 5
        beta = (arb(1) / 2 - arb(4*j) / 5, -arb(3*j) / 5)
        terms = []
        for n, m in product(range(-8, 9), repeat=2):
            v = (n + alpha, m + alpha)
            quadratic = sum(v[i] * omega[i][k] * v[k] for i, k in product(range(2), repeat=2))
            constant = pi_i * (quadratic + 2 * sum(v[i] * beta[i] for i in range(2)))
            slope = 2 * pi_i * sum(v)
            terms.append((constant, slope))
        lines.append(terms)
    error = arb(0, arb("1e-44").upper())
    return lines, acb(error, error)


def stable_sites(rows, ordinals):
    lines, error = theta_lines()
    result = []
    for n in sorted(ordinals):
        lo, hi = rows[n - 1]["x"]
        assert 0 < lo <= hi < SCALE
        u = (arb(lo) / SCALE).union(arb(hi) / SCALE)
        bounds = [ticks(abs(sum((a + b*u).exp() for a, b in line) + error), SCALE)
                  for line in lines]
        assert all(lower > 0 for lower, _ in bounds), (n, bounds)
        result.append({"n": n, "theta_absolute_bounds": bounds,
                       "smallest_lower_tick": min(lower for lower, _ in bounds)})
    return result


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--rows", action="store_true",
                        help="emit the actual clock rows as JSONL before the summary")
    args = parser.parse_args()
    ctx.threads, ctx.prec = 1, 256
    assert ctx.threads == 1
    verify_sources(SOURCES)
    check_wrap_and_endpoints()
    prefix = run_path(str(HERE / (PREFIX + ".py")))
    assert prefix["HEIGHT_SCALE"] == HEIGHT_SCALE and prefix["SCALE"] == SCALE
    zeros = acb.zeta_zeros(1, LAST)
    assert len(zeros) == LAST
    rows, smooth, prefix_digest = read_sites(prefix, zeros)
    actual = [site(row["n"], row) for row in rows]
    results = {n: certify_cover(actual[:n]) for n in PREFIXES}
    smooth_result = certify_cover(smooth)

    selected = {a.ordinal for result in results.values() for a in result["minimum_cover"]}
    stable_shortlist = set(results[LAST]["eligible_ordinals"])
    independent = selected | stable_shortlist | set(PREFIXES)
    for result in results.values():
        worst = result["worst"]
        if worst["kind"] == "vertical":
            independent.add(worst["gate"])
            for region in worst["regions"]:
                independent.update(region["ordinals"])
        else:
            independent.update(worst["ordinals"])
        independent.update(result["failure"]["nearest_possible"])

    independent_checks = check_ordinals(prefix, zeros, rows, independent)
    stability = stable_sites(rows, stable_shortlist | selected)
    if args.rows:
        for row in rows:
            print(encode(row))
    print(encode({
        "python": sys.version.split()[0], "python_flint": flint.__version__,
        "flint": flint.__FLINT_VERSION__, "arb_bits": ctx.prec, "threads": ctx.threads,
        "sources": SOURCES, "grid": SCALE, "height_grid": HEIGHT_SCALE,
        "prefix_original_rows": prefix_digest,
        "actual_rows": {n: digest_rows(rows[:n]) for n in PREFIXES},
        "actual_covers": results, "smooth_257": smooth_result,
        "independent_ordinal_checks": independent_checks,
        "adjacent_family_stability": stability,
    }))


if __name__ == "__main__":
    main()
