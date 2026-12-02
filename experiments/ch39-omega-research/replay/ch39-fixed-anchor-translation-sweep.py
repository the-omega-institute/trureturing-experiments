#!/usr/bin/env python3
"""Exhaust the fixed-step common translation using directed zero enclosures."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

import flint
from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
CASES = ((9246927185, (29, 443)), (17407131733, (31, 389)))
WEIGHTS = (6, 7, 6)
H = "702.5938195"
X2 = "1/24"
RHO = "1/2500"
BOUNDS = (-2000, 2000)
ZERO_BITS = 76
ARITHMETIC_BITS = 192
COUNT_BITS = 32
SCALE = 10**30
ENCLOSURE_BITS = 80
BATCH_SIZE = 400


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def exact(value):
    fraction = Fraction(value)
    return arb(fraction.numerator) / fraction.denominator


def height_boxes(roots):
    require(all(root.real == arb(1) / 2 and root.imag.is_finite()
                and root.imag > 0 for root in roots), "positive critical-line zeros")
    return [root.imag for root in roots]


def pack_height(value):
    scaled = value * 2**ENCLOSURE_BITS
    return (int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz()))


def unpack_height(pair):
    a, b = pair
    return arb((a + b, -ENCLOSURE_BITS - 1), (b - a, -ENCLOSURE_BITS - 1))


def batch_zero_boxes(job):
    start, count = job
    ctx.prec, ctx.threads = ZERO_BITS, 1
    roots = acb.zeta_zeros(start, count)
    require(len(roots) == count, f"complete zero batch starting at {start}")
    return [pack_height(height) for height in height_boxes(roots)]


def counting_point(point):
    require(point.is_exact(), "exact full-strip count ordinate")
    value = point.zeta_nzeros()
    require(value.is_exact() and value.is_integer(), "exact full-strip count")
    return {"t_numerator": int((point * 2**COUNT_BITS).unique_fmpz()),
            "N_t": int(value.unique_fmpz())}


def anchor_plan(n, c_min, c_max):
    anchor, = height_boxes([acb.zeta_zero(n)])
    lower = counting_point(anchor.lower().floor() + c_min - 704)
    upper = counting_point(anchor.upper().ceil() + c_max + 704)
    return anchor, lower, upper


def acquire(plans, executor):
    bands = []
    for _, lower, upper in plans:
        # Include both exterior guards. Their boxes prove the count ordinates
        # lie between indexed zeros, and stay outside every target band.
        first, last = lower["N_t"], upper["N_t"] + 1
        jobs = [(start, min(BATCH_SIZE, last - start + 1))
                for start in range(first, last + 1, BATCH_SIZE)]
        bands.append([box for batch in executor.map(batch_zero_boxes, jobs)
                      for box in batch])
    return bands


def outward(value):
    require(value.is_finite(), "finite certificate interval")
    scaled = value * SCALE
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def compact_digest(rows):
    return sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest()


def directed_inputs():
    hashes = {
        "ch39-common-three-height-nearest.json": "418451f390f4dd519daa9489a0bdcc3e4697a97a70cbaea29c7b304c20896f42",
        "ch39-common-three-height-nearest.py": "0ed0dacc53a18eb022f1d582a3ca8a520deb29d90b90224d88278e3439486548",
        "ch39-common-three-height-shell.json": "2a9d1132c8f93ee661231fb513a84b2cea9076a3afb76538891bbc37208fa36f",
        "ch39-nineteen-state-zero-occupations.py": "5ced0306f1a4a25eceb1a3d7ce5587498b2a0f174cbd50b12a8436032c617ec8",
    }
    for name, digest in hashes.items():
        require(sha256((ROOT / name).read_bytes()).hexdigest() == digest, f"pinned input {name}")
    shell = json.loads((ROOT / "ch39-common-three-height-shell.json").read_bytes())
    previous = run_path(str(ROOT / "ch39-common-three-height-nearest.py"))
    spectral = run_path(str(ROOT / "ch39-nineteen-state-zero-occupations.py"))
    require(shell["angle_box_closed"] == list(map(list, spectral["ANGLES"]))
            and shell["tolerance_witness"]["half_width_exact"] == H
            and shell["path_counts"] == list(WEIGHTS) and shell["m"] == 1
            and shell["strength_squared_exact"] == X2 and shell["mass_ratio_target"] == RHO,
            "same fixed model")
    return shell, previous, spectral, hashes


class Anchor:
    def __init__(self, n, primes, plan, boxes):
        self.ordinal, self.primes = n, primes
        gamma, lower, upper = plan
        heights = [unpack_height(box) for box in boxes]
        self.first = lower["N_t"]
        last = upper["N_t"] + 1
        require(len(heights) == last - self.first + 1 and self.first < n < last,
                "number of boxes equals full-strip count plus both guards")
        require(all(a < b for a, b in zip(heights, heights[1:])), "disjoint indexed zeros")
        t0, t1 = (arb((row["t_numerator"], -COUNT_BITS)) for row in (lower, upper))
        require(heights[0] < t0 < heights[1] and heights[-2] < t1 < heights[-1],
                "count endpoints strictly between the guards and the complete band")
        require(heights[n - self.first].contains(gamma), "anchor overlaps whole band at its index")
        require(t0 < gamma + BOUNDS[0] - exact(H) and gamma + BOUNDS[1] + exact(H) < t1,
                "every target lies within guard heights")
        self.heights = heights
        self.gamma = gamma
        self.frequency = (arb(primes[1]) / primes[0]).log()
        alpha, beta = (acb(0, -gamma * arb(p).log()).exp() / arb(p).sqrt() for p in primes)
        self.source = acb_mat([[alpha**r, beta**r] for r in (2, 1, 0)])
        self.adjoint = self.source.conjugate().transpose()
        self.phases = [acb(0, (height - gamma) * self.frequency).exp() for height in heights]
        self.proof = {
            "index": n,
            "primes": primes,
            "height": outward(gamma),
            "full_strip_counts": [lower, upper],
            "complete_ordinals_interior": [self.first + 1, last - 1],
            "distinct_interior_heights": len(heights) - 2,
            "guard_ordinals": [self.first, last],
            "guard_and_interior_edge_heights": list(map(outward, (
                heights[0], heights[1], heights[-2], heights[-1]))),
            "minimum_adjacent_height_gap": outward(min(
                (b - a).lower() for a, b in zip(heights, heights[1:]))),
            "dyadic_height_boxes_sha256": compact_digest(boxes),
        }

    def stream(self, offset):
        lower, upper = map(arb, BOUNDS)
        start = self.first
        switches = []
        midpoints = ((a + b) / 2 - self.gamma - offset
                     for a, b in zip(self.heights, self.heights[1:]))
        for ordinal, switch in enumerate(midpoints, self.first):
            if switch < lower:
                start = ordinal + 1
            elif switch < upper:
                require(lower < switch, "switch separated from lower window endpoint")
                switches.append((switch, ordinal + 1))
            else:
                require(upper < switch, "switch separated from upper window endpoint")
        require(start > self.first and switches[-1][1] < self.first + len(self.heights) - 1,
                "selectors start and end within the complete indexed band")
        return start, switches

    def readout(self, ordinals, spectral_readout, helpers, angle_walls, mass_walls, x, rho):
        coherence = sum(w * self.phases[n - self.first]
                        for w, n in zip(WEIGHTS, ordinals, strict=True)) / sum(WEIGHTS)
        require(abs(coherence) < 1, "positive definite source kernel")
        ratio, row = spectral_readout(self, coherence, x, rho, helpers, exact)
        mass_ok = mass_walls[0] < ratio < mass_walls[1]
        require(mass_ok or ratio < mass_walls[0] or ratio > mass_walls[1],
                "decisive directed mass-window comparison")
        angle_ok = all(state == "inside" for state in row["angle_box_status"])
        if angle_ok:
            require(row["J"][0] > 0, "positive J follows from the accepted phase")
        values = [ratio, *(arb(lo).union(arb(hi)) / SCALE for lo, hi in row["angles"])]
        deviations = []
        for value, (lower, upper) in zip(values, [mass_walls, *angle_walls], strict=True):
            center, radius = (lower + upper) / 2, (upper - lower) / 2
            deviations.append(abs(value - center) / radius - 1)
        distance = max_interval([arb(0), *deviations])
        signed_margins = list(map(outward, deviations))
        return {
            "index": self.ordinal,
            "ordinals": ordinals,
            "mass_pass": mass_ok,
            "four_angles_and_positive_J_pass": angle_ok,
            "all_pass": mass_ok and angle_ok,
            "mass_ratio": row["squared_mass_ratio"],
            "relative_mass_ratio_error": row["relative_mass_ratio_error"],
            "angles": row["angles"],
            "J": row["J"],
            "normalized_window_excess": signed_margins,
            "largest_nonnegative_excess": outward(distance),
        }


def max_interval(values):
    return max(v.lower() for v in values).union(max(v.upper() for v in values))


def sample_between(left, right):
    # A rational interior witness on the 2^-32 lattice. All retained
    # witness intervals are verified to admit the displayed rational.
    numerator = int((((left.upper() + right.lower()) / 2) * 2**COUNT_BITS)
                    .floor().unique_fmpz())
    value = arb((numerator, -COUNT_BITS))
    if not left < value < right:
        return str(((left.upper() + right.lower()) / 2).mid().fmpq())
    return str(Fraction(numerator, 2**COUNT_BITS))


def cell_record(left, right, rows, first):
    c = sample_between(left, right)
    require(left < exact(c) < right, "strict rational interior witness")
    return {
        "interval_left": outward(left),
        "interval_right": outward(right),
        "left_closed": first,
        "right_closed": True,
        "rational_c": c,
        "anchors": rows,
    }


def sweep(anchors, shell, spectral, readout):
    h, x, rho = exact(H), exact(X2).sqrt(), exact(RHO)
    angle_walls = [tuple(map(exact, pair)) for pair in shell["angle_box_closed"]]
    mass_walls = (exact("0.99") * rho, exact("1.01") * rho)
    initial, events, stream_counts = [], [], []
    for anchor in anchors:
        for offset in (-h, arb(0), h):
            slot = len(initial)
            start, switches = anchor.stream(offset)
            initial.append(start)
            stream_counts.append(len(switches))
            events.extend((height, slot, n) for height, n in switches)

    events.sort(key=lambda event: event[0].mid())
    boundaries = [(arb(BOUNDS[0]), -1, 0), *events, (arb(BOUNDS[1]), -1, 0)]
    gaps = [(b[0] - a[0]).lower() for a, b in zip(boundaries, boundaries[1:])]
    require(min(gaps) > 0, "strict total order including both closed window endpoints")
    cache = [{}, {}]
    criteria = ("mass_pass", "four_angles_and_positive_J_pass", "all_pass")
    anchor_counts = [dict.fromkeys(criteria, 0) for _ in anchors]
    cell_counts = [dict.fromkeys(criteria, 0) for _ in anchors]
    joint_counts = dict.fromkeys(criteria, 0)
    joint_passes = []
    anchor_passes = [[], []]
    anchor_left = [arb(BOUNDS[0]), arb(BOUNDS[0])]
    closest = []
    best_upper = SCALE * 10**8
    control = None
    control_c = exact(shell["tolerance_witness"]["center_exact"])
    state = initial[:]
    for cell, ((left, _, _), (right, slot, ordinal)) in enumerate(
            zip(boundaries, boundaries[1:])):
        rows = []
        for i, anchor in enumerate(anchors):
            key = tuple(state[3*i:3*i+3])
            row = cache[i].get(key)
            if row is None:
                row = anchor.readout(key, readout, spectral, angle_walls, mass_walls, x, rho)
                cache[i][key] = row
                for test in criteria:
                    anchor_counts[i][test] += row[test]
            rows.append(row)
            for test in criteria:
                cell_counts[i][test] += row[test]
            if slot < 0 or slot // 3 == i:
                if row["all_pass"]:
                    anchor_passes[i].append(cell_record(
                        anchor_left[i], right, [row], anchor_left[i] == arb(BOUNDS[0])))
                anchor_left[i] = right
        for test in criteria:
            joint_counts[test] += all(row[test] for row in rows)
        if all(row["all_pass"] for row in rows):
            joint_passes.append(cell_record(left, right, rows, cell == 0))
        if left < control_c < right:
            require(control is None, "known continuous witness lies in a single cell")
            control = cell_record(left, right, rows, cell == 0)
        low, high = (max(row["largest_nonnegative_excess"][j] for row in rows) for j in (0, 1))
        if low <= best_upper:
            best_upper = min(best_upper, high)
            closest.append((low, high, left, right, rows, cell == 0))
        if slot >= 0:
            require(state[slot] + 1 == ordinal, "each switch advances exactly one ordinal")
            state[slot] = ordinal

    require(control is not None, "control translation found")
    contenders = [(lo, hi, l, r, rows, first)
                  for lo, hi, l, r, rows, first in closest if lo <= best_upper]
    require(all(len(c) == sum(stream_counts[3*i:3*i+3]) + 1
                for i, c in enumerate(cache)), "each single-anchor cell counted once")
    return {
        "stream_switch_counts": [stream_counts[:3], stream_counts[3:]],
        "total_switches": len(events),
        "common_cells": len(events) + 1,
        "minimum_distance_between_boundaries_lower": outward(min(gaps))[0],
        "lower_endpoint_ordinals": [initial[:3], initial[3:]],
        "upper_endpoint_ordinals": [state[:3], state[3:]],
        "switches_sha256": compact_digest([(outward(t), i, n) for t, i, n in events]),
        "single_anchor_cell_counts": [
            {"total": len(c), **counts} for c, counts in zip(cache, anchor_counts, strict=True)],
        "single_anchor_pass_cells": anchor_passes,
        "common_partition_per_anchor_counts": cell_counts,
        "joint_counts": joint_counts,
        "joint_pass_cells": joint_passes,
        "minimum_joint_window_excess": [min(row[0] for row in contenders), best_upper],
        "cells_possibly_attaining_minimum": [
            cell_record(l, r, rows, first) for _, _, l, r, rows, first in contenders],
        "published_rational_center_control": {
            "c": shell["tolerance_witness"]["center_exact"],
            "cell": control,
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    ctx.prec, ctx.threads = ARITHMETIC_BITS, 1
    shell, previous, spectral, inputs = directed_inputs()
    plans = [anchor_plan(n, *BOUNDS) for n, _ in CASES]
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        bands = acquire(plans, executor)
    report(plans, bands, shell, previous, spectral, inputs)


def report(plans, bands, shell, previous, spectral, inputs):
    anchors = [Anchor(n, primes, plan, band) for (n, primes), plan, band in
               zip(CASES, plans, bands, strict=True)]
    result = sweep(anchors, shell, spectral, previous["spectral_readout"])
    old = json.loads((ROOT / "ch39-common-three-height-nearest.json").read_bytes())
    old_rows = old["rounded"]["rational_witness"]["anchors"]
    new_rows = result["published_rational_center_control"]["cell"]["anchors"]
    for old_row, new_row in zip(old_rows, new_rows, strict=True):
        expected = tuple(old_row["samples"][key]["nearest_ordinal"]
                         for key in ("left", "middle", "right"))
        require(new_row["ordinals"] == expected, "previous pointwise nearest certification")
        old_error = old_row["fixed_strength"]["relative_mass_ratio_error"]
        new_error = new_row["relative_mass_ratio_error"]
        require(new_error[0] <= old_error[1] and old_error[0] <= new_error[1],
                "previous pointwise mass-ratio enclosure")
    print(json.dumps({
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "inputs_sha256": inputs,
        "python_flint": flint.__version__,
        "flint": flint.__FLINT_VERSION__,
        "zero_isolation_precision_bits": ZERO_BITS,
        "arithmetic_precision_bits": ARITHMETIC_BITS,
        "count_ordinate_denominator": 2**COUNT_BITS,
        "height_box_denominator": 2**ENCLOSURE_BITS,
        "output_denominator": SCALE,
        "closed_c_window": BOUNDS,
        "half_step_exact": H,
        "path_weights": WEIGHTS,
        "strength_squared_exact": X2,
        "mass_ratio_target": RHO,
        "relative_mass_window": ["-1/100", "1/100"],
        "closed_angle_box_radians": shell["angle_box_closed"],
        "tie_rule": "smaller index; the first cell is closed, later cells are left open and right closed",
        "distance": "max(0, abs(value - box midpoint) / box half-width - 1) over both ratios and all eight angles",
        "anchors": [anchor.proof for anchor in anchors],
        **result,
    }, indent=2))


if __name__ == "__main__":
    main()
