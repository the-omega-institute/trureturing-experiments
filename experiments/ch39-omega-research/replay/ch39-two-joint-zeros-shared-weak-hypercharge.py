"""Certify shared weak and hypercharge winding exclusions at two actual zeros."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
import os
from pathlib import Path
from runpy import run_path
import sys

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

import numpy as np
from flint import acb, arb, ctx


ROOT = Path(__file__).resolve().parent
BASELINE = "fb32863f4551bc4a7cced9e3885a425c87db47f4"
TARGETS = (99596, 4194321)
HEIGHT_SCALE = 2**24
TURN_SCALE = 2**48
GAP_SCALE = 10**12
SINGLET_FACTORS = (("d^c", 1), ("u^c", 2), ("e^c", 3))
ARRAY_SIZE = 1036
FREE_NEGATIVE = ARRAY_SIZE // 2
FULL_HALF_SIZE = 2 * 13**4
GEOMETRY = "ch39-newton-remainder-magnetic.py"
CLOCK = "ch39-free-reference-real-zero-candidates.py"
HIGH_LABELS = "ch39-raw-mirror-enriched-4194305-actual-labels.json"
INPUTS = {
    GEOMETRY: "c2c79b17f2c0aa5e5075a9ce63814624d9288a1bdfb5af3a6e20e3b40482765c",
    CLOCK: "4ec4bc044d4617e66412498c8dea3b44b04304764ae1656ef3b3114891319d34",
    HIGH_LABELS: "39bc6fe59d9adc89992068a7f9029fff8a8fe264a5ac05326810d84b841a5e68",
}


def read_input(name):
    path = ROOT / name
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == INPUTS[name], name
    return raw


def emit(kind, **fields):
    print(json.dumps(dict(kind=kind, **fields), sort_keys=True, separators=(",", ":"),
                     allow_nan=False), flush=True)


def floor_lower(value):
    return int(value.lower().fmpq().floor())


def ceil_upper(value):
    return int(value.upper().fmpq().ceil())


def zero_clock(number, slopes):
    with ctx.workprec(192):
        zero = acb.zeta_zero(number)
        assert zero.real == arb(1)/2
        low_tick = int((zero.imag * HEIGHT_SCALE).floor().unique_fmpz())
        left, right = arb(low_tick)/HEIGHT_SCALE, arb(low_tick + 1)/HEIGHT_SCALE
        assert left < zero.imag < right
        counts = [int(guard.zeta_nzeros().unique_fmpz()) for guard in (left, right)]
        assert counts == [number - 1, number]
        if number == TARGETS[0]:
            assert low_tick == 1252427438599
        lift = tuple(slope * left.union(right) for slope in slopes)
        box = power_box(lift, 1)
        emit("zero", zero=number, height_ticks=[low_tick, low_tick + 1],
             endpoint_counts=counts, phase_ticks=box)
        return lift


def power_box(lift, power):
    box = []
    for angle in lift:
        lifted = power * angle
        # Subtract one common integer; the interval may straddle a seam.
        turn = int(lifted.mid().fmpq().floor())
        ticks = (lifted - turn) * TURN_SCALE
        box.append((floor_lower(ticks), ceil_upper(ticks)))
    return tuple(box)


def lower_gap_ticks(bound):
    # Predictable decimal granularity independent of LAPACK's last few bits.
    ticks = floor_lower(bound * GAP_SCALE)
    quantum = 10**max(0, len(str(ticks)) - 3)
    ticks = (ticks // quantum - 1) * quantum
    assert ticks > 0 and bound > arb(ticks)/GAP_SCALE, bound
    return ticks


def certify(kernel, signed_gap, lift, number, power):
    box = power_box(lift, power)
    axis = [Fraction((lo + hi) * 1024, 2 * TURN_SCALE) for lo, hi in box]
    radius = [Fraction((hi - lo) * 1024, 2 * TURN_SCALE) for lo, hi in box]
    matrix = kernel.matrix(*axis)
    approximate = kernel.numeric_matrix(*axis)
    values, _, gram_error, residual = kernel.eigh_certificate(matrix, approximate)
    variation = kernel.variation(*radius)
    metric_upper = 1 + gram_error
    shift = arb(float(np.min(np.abs(values))))
    gap = (shift - residual) / metric_upper - variation
    if not gap > 0:
        # Re-evaluate the proposed signed spaces using Arb if the norm bound is too wide.
        values, vectors = np.linalg.eigh(np.array(matrix.tolist(), dtype=complex))
        negatives = int(np.count_nonzero(values < 0))
        gap = signed_gap(matrix, vectors, negatives) - arb(1)/10**9 - variation
        method = "arb_signed_subspaces"
    else:
        negatives = int(np.count_nonzero(values < 0))
        method = "norm_residual"
    schur_ticks = lower_gap_ticks(gap)
    schur = Fraction(schur_ticks, GAP_SCALE)
    wilson = 1 / (2010 + 40000 / schur)
    wilson_ticks = (wilson * GAP_SCALE).__floor__()
    assert wilson_ticks > 0
    index = negatives - FREE_NEGATIVE
    emit("certificate", zero=number, power=power, index=index, phase_ticks=box,
         schur_inertia=[negatives, ARRAY_SIZE-negatives],
         schur_gap_lower_ticks=schur_ticks, wilson_gap_lower_ticks=wilson_ticks,
         wilson_inertia=[FULL_HALF_SIZE+index, FULL_HALF_SIZE-index, 0], method=method)
    return index


def scan(kernel, signed_gap, lifts, bound):
    cache = {(number, 0): 0 for number in TARGETS}
    for number in TARGETS:
        cache[number, 1] = certify(kernel, signed_gap, lifts[number], number, 1)
        assert cache[number, 1] == 3

    exclusions, survivors = [], []
    for h in range(bound + 1):
        checks = [(number, singlet, factor * h)
                  for singlet, factor in SINGLET_FACTORS for number in TARGETS]
        # A certified failure already in the cache avoids a new matrix evaluation.
        known = next(((n, name, k) for n, name, k in checks
                      if (n, k) in cache and cache[n, k] != 3), None)
        ordered = [known] if known else checks
        for number, singlet, power in ordered:
            key = number, power
            if key not in cache:
                cache[key] = certify(kernel, signed_gap, lifts[number], number, power)
            if cache[key] != 3:
                witness = dict(abs_h=h, zero=number, singlet=singlet, power=power,
                               index=cache[key])
                exclusions.append(witness)
                emit("exclusion", **witness)
                break
        else:
            survivors.append(h)
            emit("shared_singlet_survivor", abs_h=h)

        if h == 8 or (h > 8 and (h & (h-1)) == 0) or h == bound:
            counts = Counter(row["zero"] for row in exclusions)
            by_singlet = Counter(row["singlet"] for row in exclusions)
            histograms = {n: dict(sorted(Counter(index for (number, k), index in cache.items()
                                                  if number == n and k > 0).items()))
                          for n in TARGETS}
            emit("summary", abs_h_bound=h, absolute_values=h+1, signed_values=2*h+1,
                 excluded_signed_values=sum(1 if row["abs_h"] == 0 else 2 for row in exclusions),
                 shared_singlet_survivors=survivors,
                 witnesses_by_zero=counts, witnesses_by_singlet=by_singlet,
                 certified_positive_power_indices=histograms,
                 remaining_s="arbitrary integer of the same parity as h",
                 doublet_solutions=(0 if not survivors else None))


def main():
    if not __debug__:
        raise SystemExit("Replay requires interval assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bound", type=int, default=64, help="largest |h| (at least 8)")
    bound = parser.parse_args().bound
    if bound < 8:
        parser.error("--bound must be at least 8")

    for name in INPUTS:
        read_input(name)
    labels = json.loads(read_input(HIGH_LABELS))["rows"]
    assert [row for row in labels if row["n"] == TARGETS[1]] == [
        dict(n=TARGETS[1], gauge=1, F1=3, joint=1)]
    emit("inputs", baseline=BASELINE, targets=TARGETS, height_scale=HEIGHT_SCALE,
         phase_scale=TURN_SCALE, gap_scale=GAP_SCALE, free_wilson_gap_lower="1/10",
         free_schur_inertia=[FREE_NEGATIVE, FREE_NEGATIVE],
         parity="h=s mod 2", q_doublet=["(h+s)/2", "(h-s)/2"],
         l_doublet=["(-3h+s)/2", "(-3h-s)/2"])
    ctx.prec, ctx.threads = 192, 1
    slopes = run_path(str(ROOT / CLOCK))["arb_slopes"]()
    lifts = {number: zero_clock(number, slopes) for number in TARGETS}
    ctx.prec = 128
    kernel_module = run_path(str(ROOT / GEOMETRY))
    kernel = kernel_module["Kernel"](kernel_module["prepare"]())
    assert kernel.n == ARRAY_SIZE
    scan(kernel, kernel_module["hermitian_gap"], lifts, bound)


if __name__ == "__main__":
    main()
