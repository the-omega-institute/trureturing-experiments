#!/usr/bin/env python3
"""Replay the fixed actual-versus-smooth Serre holdout with outward bounds."""

import argparse
import json
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
DESIGN = "ch39-cyclic-serre-zero-holdout-design.md"
BASE = "ch39-cyclic-serre-explicit-first-zero-theta.py"
SOURCE_HASHES = {
    DESIGN: "bf2ec75fa843bf1b92a9f457ec54c2c594ce29adb9812d741755a427a38b5c14",
    BASE: "7c3fba537e7f62611e1856f140e26d468abd225ae99fb8810063c48392c41852",
}
FIRST, LAST = 2, 257
HEIGHT_SCALE = 2**128
SCORE_SCALE = 10**36
THRESHOLD = SCORE_SCALE // 2**20


def source_modules():
    for name, digest in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    base = run_path(str(HERE / BASE))
    for name, digest in base["SOURCE_HASHES"].items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    hardy = run_path(str(HERE / base["HARDY"]))["hardy_z"]
    serre = run_path(str(HERE / base["SERRE"]))
    return base, hardy, serre


def height(tick):
    value = arb(tick) / HEIGHT_SCALE
    assert value.is_exact()
    return value


def actual_guards(hardy):
    # Candidate heights select dyadic endpoints. The all-strip count and
    # independent Hardy sign checks below certify the actual indexing.
    guesses = acb.zeta_zeros(FIRST, LAST - FIRST + 1)
    assert len(guesses) == LAST - FIRST + 1
    for index, guess in enumerate(guesses, FIRST):
        tick = int((guess.imag * HEIGHT_SCALE).floor().unique_fmpz())
        left, right = height(tick), height(tick + 1)
        assert left.zeta_nzeros() == index - 1, index
        assert right.zeta_nzeros() == index, index
        z_left, z_right = hardy(left), hardy(right)
        assert z_left < 0 < z_right or z_right < 0 < z_left, index
        yield tick


def smooth_guards(pi):
    quarter, log_pi = arb(1) / 4, pi.log()

    def theta(t):
        return acb(quarter, t / 2).lgamma().imag - t / 2 * log_pi

    # Re psi(1/4 + i t/2) is strictly increasing for t > 0 by its series.
    # Thus theta' stays positive above 14 and there is no earlier rising root.
    assert acb(quarter, 7).digamma().real > log_pi
    assert theta(arb(14)) < pi * (FIRST - arb(3) / 2)
    assert theta(arb(512)) > pi * (LAST - arb(3) / 2)
    for index in range(FIRST, LAST + 1):
        target = pi * (index - arb(3) / 2)
        left, right = 14 * HEIGHT_SCALE, 512 * HEIGHT_SCALE
        while left + 1 < right:
            mid = (left + right) // 2
            value = theta(height(mid))
            if value < target:
                left = mid
            elif value > target:
                right = mid
            else:
                raise ArithmeticError(f"undecided smooth bracket sign for index {index}")
        assert theta(height(left)) < target < theta(height(right)), index
        yield left


def theta_evaluator(base, x, y, steps, pi):
    cutoff = base["CUTOFF"]
    bits = base["BITS"]
    dot, action = base["dot"], base["action"]
    k_values = range(-2 * cutoff, 2 * cutoff + 2)
    plane = tuple(product(range(-cutoff, cutoff + 1), repeat=2))
    factor = 2 * pi
    coefficients = []
    for alpha in bits:
        terms = []
        for n in plane:
            k, l = (2 * ni + bit for ni, bit in zip(n, alpha, strict=True))
            w = (arb(k) / 2, arb(l) / 2)
            real = -factor * dot(w, action(y, w))
            imag = factor * dot(w, action(x, w))
            terms.append((k, l, acb(real, imag).exp()))
        coefficients.append(terms)

    directions = []
    for v in steps:
        p, q = v[:2], (v[2] - v[3], v[3])
        xq = action(x, q)
        yq = action(y, q)
        slopes = tuple(acb(-factor * b, factor * (a + c))
                       for a, b, c in zip(p, yq, xq, strict=True))
        directions.append((slopes, -factor * dot(q, yq)))

    tail = base["theta_tail"](2)
    assert tail < arb("5.92e-87")
    error = arb(0, tail.upper())
    remainder = acb(error, error)

    def rows(t):
        # All components of p_v and q_v are 0 or +/-1, so centering
        # c once gives the same lifts p=c p_v and q=c q_v as the base.
        c = base["centered"](t)
        table = []
        for (first, second), quadratic in directions:
            u = {k: (first * (c * k)).exp() for k in k_values}
            v = {k: (second * (c * k)).exp() for k in k_values}
            row_factor = (quadratic * c**2).exp()
            table.append([
                row_factor * sum(weight * u[k] * v[l] for k, l, weight in terms)
                + remainder
                for terms in coefficients
            ])
        return table

    # Check both centering branches against the published unfactored formula.
    for t in (arb(1) / 8, arb(7) / 8):
        for step, row in zip(steps, rows(t), strict=True):
            point = tuple(t * component for component in step)
            for alpha, value in zip(bits, row, strict=True):
                direct = base["normalized_theta"](x, y, point, 2, alpha, (0, 0), tail)
                assert value.overlaps(direct)
    return rows


def outward_ticks(value):
    assert value.is_finite()
    scaled = value * SCORE_SCALE
    return (
        max(0, int(scaled.lower().floor().unique_fmpz())),
        int(scaled.upper().ceil().unique_fmpz()),
    )


def score(tick, slope, evaluate, determinant, sign):
    lifted = height(tick).union(height(tick + 1)) * slope
    winding = int(lifted.floor().unique_fmpz())
    t = lifted - winding
    assert 0 < t < 1
    rows = evaluate(t)
    minors = [outward_ticks(abs(determinant(rows[:i] + rows[i + 1:], sign)))
              for i in range(len(rows))]
    bound = [min(ends) for ends in zip(*minors, strict=True)]
    return {"height_lower_tick": tick, "winding": winding, "minors": minors, "D": bound}


def zero_status(bound):
    lo, hi = bound
    if lo > 0:
        return "positive"
    return "zero" if hi == 0 else "unresolved"


def threshold_status(bound):
    lo, hi = bound
    if hi < THRESHOLD:
        return "lt"
    if lo > THRESHOLD:
        return "gt"
    return "eq" if lo == hi == THRESHOLD else "unresolved"


def totals(rows, arm):
    counts = dict.fromkeys(("positive", "zero", "unresolved"), 0)
    bounds = [(row["n"], row[arm]["D"]) for row in rows]
    for _, bound in bounds:
        counts[zero_status(bound)] += 1
    lower = min(bound[0] for _, bound in bounds)
    upper = min(bound[1] for _, bound in bounds)
    candidates = [index for index, (lo, _) in bounds if lo <= upper]
    return {"counts": counts, "min_D": [lower, upper], "min_candidates": candidates}


def encode(record):
    return json.dumps(record, sort_keys=True, separators=(",", ":"))


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rows", action="store_true", help="print the hashed JSONL rows")
    args = parser.parse_args()
    ctx.threads, ctx.prec = 1, 256
    assert SCORE_SCALE % 2**20 == 0
    base, hardy, serre = source_modules()
    x, y, steps, _ = base["marked_geometry"](serre)
    pi = arb.pi()
    slope = ((1 - arb(724) / 1734).acos() - (1 - arb(244) / 1734).acos()) / (2 * pi)
    evaluate = theta_evaluator(base, x, y, steps, pi)
    determinant, sign = base["complex_determinant"], serre["permutation_sign"]

    rows = []
    cross = {a: dict.fromkeys(("lt", "eq", "gt", "unresolved"), 0)
             for a in ("lt", "eq", "gt", "unresolved")}
    for n, actual, smooth in zip(range(FIRST, LAST + 1),
                                 actual_guards(hardy), smooth_guards(pi), strict=True):
        a = score(actual, slope, evaluate, determinant, sign)
        s = score(smooth, slope, evaluate, determinant, sign)
        rows.append({"n": n, "actual": a, "smooth": s})
        cross[threshold_status(a["D"])][threshold_status(s["D"])] += 1

    lines = "".join(encode(row) + "\n" for row in rows)
    if args.rows:
        print(lines, end="")
    print(encode({
        "height_scale": HEIGHT_SCALE,
        "score_scale": SCORE_SCALE,
        "range": [FIRST, LAST],
        "rows": len(rows),
        "rows_sha256": sha256(lines.encode("ascii")).hexdigest(),
        "actual": totals(rows, "actual"),
        "smooth": totals(rows, "smooth"),
        "cross_actual_then_smooth": cross,
        "threshold_tick": THRESHOLD,
    }))


if __name__ == "__main__":
    main()
