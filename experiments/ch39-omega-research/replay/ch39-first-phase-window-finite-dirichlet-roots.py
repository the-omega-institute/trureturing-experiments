#!/usr/bin/env python3
"""Certify both finite Riemann--Siegel root lists and score fixed phase windows."""

from hashlib import sha256
import json
from math import factorial
from pathlib import Path
from runpy import run_path
import sys

from flint import acb, arb, ctx

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
SOURCES = {
    "ch39-first-saddle-corrected-gram-heights.py":
        "7d40c23e7eb749d1987f160fbfba82508e0c1ac19dc0945731b306176037bf60",
    "ch39-ranked-saddle-8388609-forecast.py":
        "9a0abc5211f76150fb2ce67f577e1f84e0e14781a7894c238481946fade93894",
    "ch39-ranked-saddle-16777217-enriched-forecast.py":
        "e61825b519d68448412cafabc9fb6750d9c61e44c7290f3593a45f7a6a9299a0",
    "ch39-first-actual-references-near-gauge-triple.py":
        "6c324e69475cee2380e72130f31bac2b8288aac5bf3bc849df48f240ed893fe0",
    "ch39-first-phase-hit-prime-correction.py":
        "9e88bdd751dcab13b8b39eec7b468eac4b1f1e5a7037428007bf250c34b5cc58",
}
SAMPLES = (657482, 8950460, 191716669)
GUARD = 2**64
DEGREE = 32


def checked_source(name):
    path = HERE / name
    assert sha256(path.read_bytes()).hexdigest() == SOURCES[name]
    return run_path(str(path))


class MainSum:
    """Taylor enclosure of the same finite trigonometric sum on one Gram cell.

    Remove the common nonlinear theta shift before expanding individual
    exponentials. The Taylor remainder follows from the integral remainder
    for exp(i*b*x), whose derivatives have modulus |b|**j for real x.
    """

    def __init__(self, phase, cutoff, left, right):
        self.phase = phase
        self.center = (left + right) / 2
        self.theta = phase.theta(self.center)
        self.speed = phase.speed(self.center)
        self.coefficients = [acb(0) for _ in range(DEGREE + 1)]
        remainder = arb(0)
        for k in range(1, cutoff + 1):
            log_k, weight = arb(k).log(), 2 / arb(k).sqrt()
            frequency = self.speed - log_k
            term = weight * acb(0, self.theta - self.center * log_k).exp()
            step = acb(0, frequency)
            self.coefficients[0] += term
            for j in range(1, DEGREE + 1):
                term *= step / j
                self.coefficients[j] += term
            remainder += weight * abs(frequency)**(DEGREE + 1)
        self.derivative_coefficients = [
            j * self.coefficients[j] for j in range(1, DEGREE + 1)
        ]
        self.remainder = remainder

    @staticmethod
    def evaluate_polynomial(coefficients, x):
        value = coefficients[-1]
        for coefficient in reversed(coefficients[:-1]):
            value = value * x + coefficient
        return value

    def enclosed(self, interval, derivative):
        x = interval - self.center
        # The interval union may round outward slightly relative to the
        # original cell. Use its own radius in the remainder bound.
        radius = abs(x).upper()
        error = self.remainder * radius**(DEGREE + 1) / factorial(DEGREE + 1)
        error = arb(0, error.upper())
        value = self.evaluate_polynomial(self.coefficients, x) + acb(error, error)

        # Exact phase at the midpoint plus a mean-value enclosure of the
        # residual common phase. This avoids cancellation over wide t balls.
        mid = interval.mid()
        residual = self.phase.theta(mid) - self.theta - self.speed * (mid - self.center)
        speed_delta = self.phase.speed(interval) - self.speed
        residual += (interval - mid) * speed_delta
        rotation = acb(0, residual).exp()
        if not derivative:
            return (rotation * value).real

        error = self.remainder * radius**DEGREE / factorial(DEGREE)
        error = arb(0, error.upper())
        slope = self.evaluate_polynomial(self.derivative_coefficients, x) + acb(error, error)
        return (rotation * (slope + acb(0, speed_delta) * value)).real


class Model:
    def __init__(self, main_sum, cutoff, correction, saddle):
        self.main_sum = main_sum
        self.cutoff = cutoff
        self.correction = correction
        self.saddle = saddle
        self.values = {}

    def evaluate(self, interval, derivative):
        value = self.main_sum.enclosed(interval, derivative)
        if self.correction:
            value += self.saddle(self.main_sum.phase, interval, self.cutoff, derivative)
        return value

    def value(self, point):
        if point not in self.values:
            self.values[point] = self.evaluate(point, False)
        return self.values[point]

    def slope(self, left, right):
        return self.evaluate(left.union(right), True)


def cell(phase, saddle, ranked, j):
    a, b = phase.gram_guard(j)
    c, d = phase.gram_guard(j + 1)
    assert a < b < c < d and phase.speed(a.union(d)) > 0
    cutoff = (a.union(d) / phase.two_pi).sqrt().floor().unique_fmpz()
    result = {"gram_left_index": j, "cutoff": None if cutoff is None else int(cutoff),
              "guards_2^-64": [[saddle["integer"](t * GUARD) for t in pair]
                                for pair in ((a, b), (c, d))]}
    if cutoff is None:
        for mode in ("main_sum", "corrected"):
            result[mode] = {"root_count": None, "issues": ["cutoff_change"]}
        return result
    cutoff = int(cutoff)
    common = MainSum(phase, cutoff, a, d)
    for mode in ("main_sum", "corrected"):
        model = Model(common, cutoff, mode == "corrected", saddle["saddle"])
        item = ranked["isolate_cell"](saddle, model, (a, d), (b, c))
        # Independently check every emitted bracket against the original
        # direct trigonometric evaluation and derivative (no Taylor model).
        direct = saddle["Model"](phase, cutoff, corrected=mode == "corrected")
        sign = saddle["sign"]
        for root in item["roots"]:
            lo, hi = (arb(t)/GUARD for t in root["bracket_ticks_2^-64"])
            direction = root["direction"]
            assert sign(direct.value(lo)) == -direction
            assert sign(direct.value(hi)) == direction
            assert sign(direct.slope(lo, hi)) == direction
        direct.value.cache_clear()
        item["direct_brackets_verified"] = len(item["roots"])
        result[mode] = item
    return result


def root_ranks(cells, j, mode):
    count = j + 1
    roots, first_break = {}, None
    for row in cells:
        item = row[mode]
        if item["root_count"] is None:
            first_break = row["gram_left_index"]
            break
        for ordinal, root in enumerate(item["roots"], 1):
            count += 1
            roots[count] = {"gram_left_index": row["gram_left_index"],
                            "ordinal_in_cell": ordinal, **root}
    return roots, first_break, count


def anchor_count(guard, integer):
    counts = [integer((arb(tick) / GUARD).zeta_nzeros()) for tick in guard]
    assert counts[0] == counts[1]
    return counts[0]


def root_ball(root):
    lo, hi = root["bracket_ticks_2^-64"]
    return (arb(lo)/GUARD).union(arb(hi)/GUARD)


def score_root(root, rates, phase_center, denominator, actual, ticks):
    if root is None:
        return None
    height = root_ball(root)
    winding = [int((rate * height - angle + arb(1)/2).floor().unique_fmpz())
               for rate, angle in zip(rates, phase_center, strict=True)]
    errors = [rate * height - turn - angle
              for rate, turn, angle in zip(rates, winding, phase_center, strict=True)]
    assert all(abs(error) < arb(1)/2 for error in errors)
    eps = arb(1)/denominator
    classification = ("hit" if all(abs(error) < eps for error in errors)
                      else "miss" if any(abs(error) > eps for error in errors)
                      else "unresolved")
    return {**root, "height_e12": ticks(height, 10**12),
            "height_minus_actual_e12": ticks(height - actual, 10**12),
            "windings": winding, "doubled_errors_e12": [ticks(e, 10**12) for e in errors],
            "classification": classification}


def main():
    assert __debug__
    ctx.prec, ctx.threads = 160, 1
    saddle = checked_source("ch39-first-saddle-corrected-gram-heights.py")
    ranked = checked_source("ch39-ranked-saddle-8388609-forecast.py")
    phase = saddle["Phase"]()
    # Produce every model root and nominal rank before reading reference
    # heights, phase boxes, or actual strip counts.
    models = {n: [cell(phase, saddle, ranked, j) for j in range(n-10, n+8)]
              for n in SAMPLES}
    for name, expected in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected
    certificate = checked_source("ch39-first-actual-references-near-gauge-triple.py")
    upstream = certificate["upstream"]
    rates = [(upstream["theta"](d) - upstream["theta"](244))/arb.pi() for d in (724, 804)]
    center = [2*x for x in upstream["phase_boxes"]()]
    integer, ticks = saddle["integer"], saddle["ticks"]
    rows = []
    for n, tol, truth_ticks, windings in zip(
        SAMPLES, (1000, 10000, 100000),
        ((409621047477581, 409621047477582),
         (4505169104989008, 4505169104989009),
         (78521043977384515, 78521043977384516)),
        ((53733, 60992), (590979, 670821), (10300237, 11691819)), strict=True
    ):
        # Fixed truth intervals from the prior same-index crosscheck,
        # verified by two exact strip counts and the isolated critical zero.
        left, right = (arb(t)/10**9 for t in truth_ticks)
        truth_counts = [integer(t.zeta_nzeros()) for t in (left, right)]
        assert truth_counts == [n-1, n]
        actual = acb.zeta_zero(n)
        assert actual.real == arb(1)/2 and left < actual.imag < right
        actual = actual.imag
        assert all(abs(rate*actual-k-angle) < arb(1)/tol
                   for rate, k, angle in zip(rates, windings, center, strict=True))
        cells = models[n]
        guards = [cells[0]["guards_2^-64"][0]] + [c["guards_2^-64"][1] for c in cells]
        actual_cell_candidates = [
            c["gram_left_index"] for c in cells
            if arb(c["guards_2^-64"][0][1])/GUARD < actual
            < arb(c["guards_2^-64"][1][0])/GUARD
        ]
        assert len(actual_cell_candidates) == 1
        row = {"n": n, "tolerance_denominator": tol, "actual_height_e12": ticks(actual, 10**12),
               "actual_gram_left_index": actual_cell_candidates[0],
               "actual_guard_counts": truth_counts,
               "actual_windings": windings,
               "actual_doubled_errors_e12": [ticks(rate*actual-k-angle, 10**12)
                                            for rate,k,angle in zip(rates,windings,center,strict=True)],
               "cells": cells, "rank_windows": []}
        for lower, upper in ((n-10, n+8), (n-5, n+3)):
            block = cells[lower-(n-10):upper-(n-10)]
            before = anchor_count(guards[lower-(n-10)], integer)
            after = anchor_count(guards[upper-(n-10)], integer)
            offset = before - (lower+1)
            window = {"lower_gram": lower, "upper_gram": upper, "nominal_anchor": lower+1,
                      "actual_anchor": before, "actual_upper_count": after, "offset": offset}
            for mode in ("main_sum", "corrected"):
                ranks, first_break, total = root_ranks(block, lower, mode)
                requested = ranks.get(n)
                shifted = ranks.get(n-offset)
                distances = [(abs(root_ball(root)-actual), rank, root) for rank, root in ranks.items()]
                closest = [item for item in distances
                           if all(item[0] < other[0] for other in distances if other[1] != item[1])]
                nearest = closest[0] if len(closest) == 1 and first_break is None else None
                window[mode] = {
                    "first_break": first_break, "nominal_upper_count": total if first_break is None else None,
                    "root_count": len(ranks) if first_break is None else None,
                    "nominal": score_root(requested, rates, center, tol, actual, ticks),
                    "truth_anchor_shifted_rank": n-offset,
                    "truth_anchor_shifted": score_root(shifted, rates, center, tol, actual, ticks),
                    "nearest_truth_rank": nearest[1] if nearest else None,
                    "nearest_truth": score_root(nearest[2], rates, center, tol, actual, ticks) if nearest else None,
                }
            row["rank_windows"].append(window)
        rows.append(row)
    print(json.dumps({"source_sha256": SOURCES, "precision": ctx.prec, "degree": DEGREE,
                      "rows": rows}, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
