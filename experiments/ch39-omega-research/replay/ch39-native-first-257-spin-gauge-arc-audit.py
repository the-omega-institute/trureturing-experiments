#!/usr/bin/env python3
"""Outward-ball audit of the native short-line necessary arcs at ordinals 1..257."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


LAST = 257
HEIGHT_SCALE = 2**128
SCALE = 10**36
RADIUS = 27 * SCALE // 1000
MASKS = ("neither", "periodic", "half", "both")
SOURCE_HASHES = {
    "ch39-cyclic-serre-explicit-first-zero-theta.md": "fc99fffabae4789d2cc6f2aa11139da92e20da48d543b707a0fcce0adefe93b7",
    "ch39-cyclic-serre-explicit-first-zero-theta.py": "7c3fba537e7f62611e1856f140e26d468abd225ae99fb8810063c48392c41852",
    "ch39-cyclic-serre-zero-holdout-score.md": "04735dd74fcf552d6e4ba25f35edee57f8c3e8236ce12eebc75f6fa76fb08204",
    "ch39-cyclic-serre-zero-holdout-score.py": "67c0f09706c2cc2429c2590f5d271a10fceaf06a85191d0f2b3e775d732b7f6d",
    "ch39-four-high-magnetic-targets.py": "68184ea614fd173af112efbad3708a9ef9f1fb313cce4840e697d59b2b044045",
    "ch39-hypercharge-from-native-short-flavor-line.md": "b2bfcb9d5ac4953c386a2717c0fe680da7f23cc74011e59bb585ad45223e7435",
    "ch39-uniform-collision-gauge-window-on-interior.md": "c0fb8d8266de7a706451937fea380ec3ac4065c50f611620eaadb5fdd7322255",
    "ch39-uniform-collision-gauge-window-on-interior.py": "5a1d74f324d3fddf6e6261d8cd3449b4179d2f5c16ff64faecb3eb1a25eecb95",
    "ch39-instantonic-collision-twist-spectrum.md": "ba5272a7f605d3a4b24fd4f66a6f7e5adf28af8a1f0e8a91ad51b42bf669069f",
    "ch39-actual-zero-native-gauge-threshold-resonance-density.md": "ad397a0a0b8b2a3b679e1422fd3d63c9f601c2f388fc84d91c5c124aece4ead2",
    "ch39-cyclic-serre-phase-exception-set.md": "cbb8022c53f5b4b7473b87b2d6752fea58cfd3f0440b1d4b5fc324f4254e9c83",
    "ch39-cyclic-serre-family-characters-and-ckm.md": "4a47bd82621cadebc39eed0366cc82e3b7ce63766e333f4cd8bf872f9c5f0eee",
}


def integer(value):
    return int(value.unique_fmpz())


def height(tick):
    value = arb(tick) / HEIGHT_SCALE
    assert value.is_exact()
    return value


def bounds(value):
    """Signed enclosure as integer ticks on the 10^-36 grid."""
    assert value.is_finite()
    scaled = value * SCALE
    return [integer(scaled.lower().floor()), integer(scaled.upper().ceil())]


def theta(t):
    # Same log-Gamma branch as the published cyclic Serre ordinal certificate.
    return acb(arb(1)/4, t/2).lgamma().imag - t*arb.pi().log()/2


def hardy_z(t):
    z = acb(arb(1)/2, t).zeta() * acb(0, theta(t)).exp()
    assert z.imag.contains(0)
    return z.real


def actual_guard(n, guess):
    tick = integer((guess.imag * HEIGHT_SCALE).floor())
    left, right = height(tick), height(tick+1)
    assert left < right
    counts = [integer(t.zeta_nzeros()) for t in (left, right)]
    assert counts == [n-1, n], (n, counts)
    zs = [hardy_z(t) for t in (left, right)]
    assert zs[0] < 0 < zs[1] or zs[1] < 0 < zs[0], n
    signs = [1 if z > 0 else -1 for z in zs]
    return tick, {"full_strip_counts": counts, "hardy_signs": signs}


def smooth_guard(n):
    target = arb.pi() * (n-arb(3)/2)
    left, right = 14*HEIGHT_SCALE, 512*HEIGHT_SCALE
    assert theta(height(left)) < target < theta(height(right)), n
    while right-left > 1:
        middle = (left+right)//2
        value = theta(height(middle))
        if value < target:
            left = middle
        elif value > target:
            right = middle
        else:
            raise ArithmeticError(f"Unresolved smooth midpoint sign at {n}")
    assert theta(height(left)) < target < theta(height(right)), n
    return left, {"theta_target_signs": [-1, 1]}


def fractional(value):
    winding = integer(value.floor())
    phase = value-winding
    assert 0 < phase < 1
    return winding, phase


def distance(value):
    nearest = integer((value+arb(1)/2).floor())
    result = abs(value-nearest)
    assert result < arb(1)/2
    return nearest, result


def score(tick, guards, short_slope, first_slope):
    t = height(tick).union(height(tick+1))
    x_winding, x = fractional(first_slope*t)
    winding, d = fractional(short_slope*t)
    comparisons = {}
    passed = []
    for spin, a in (("periodic", arb(0)), ("half", arb(1)/2)):
        entries = {}
        for q in (1, 3):
            nearest, r = distance(q*d+a)
            interval = bounds(r)
            # Strict comparisons of the outward decimal endpoints to exact rho.
            assert interval[1] < RADIUS or interval[0] > RADIUS, (tick, spin, q)
            entries[str(q)] = {
                "nearest_integer": nearest, "distance": interval,
                "passes": interval[1] < RADIUS,
            }
        comparisons[spin] = entries
        if any(entry["passes"] for entry in entries.values()):
            passed.append(spin)
    mask = "neither" if not passed else passed[0] if len(passed) == 1 else "both"
    return {
        "height_lower_tick": tick, **guards,
        "x_winding": x_winding, "x": bounds(x),
        "d_winding": winding, "d": bounds(d),
        "comparisons": comparisons, "mask": mask,
    }


def record(n, guess, short_slope, first_slope):
    actual_tick, actual_guards = actual_guard(n, guess)
    smooth_tick, smooth_guards = smooth_guard(n)
    actual = score(actual_tick, actual_guards, short_slope, first_slope)
    smooth = score(smooth_tick, smooth_guards, short_slope, first_slope)
    # Subtract the two independent dyadic height intervals before multiplying.
    difference = height(actual_tick-smooth_tick-1).union(height(actual_tick-smooth_tick+1))
    lifted = short_slope*difference
    assert abs(lifted) < arb(1)/2
    # Thus lifted difference is already the signed shortest circular difference.
    return {"n": n, "actual": actual, "smooth": smooth,
            "height_actual_minus_smooth": bounds(difference),
            "d_actual_minus_smooth": bounds(lifted),
            "circular_difference_absolute": bounds(abs(lifted))}


def encode(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True)


def extrema(intervals, maximum=False):
    """Return outward extremum and all ordinal/label candidates."""
    ends = [interval for _, interval in intervals]
    operation = max if maximum else min
    lower = operation(interval[0] for interval in ends)
    upper = operation(interval[1] for interval in ends)
    candidates = [label for label, (lo, hi) in intervals
                  if (hi >= lower if maximum else lo <= upper)]
    return {"bounds": [lower, upper], "candidates": candidates}


def high_window_candidates(rows, arm):
    """Apply the sole surviving spin and its narrower, certified short-line arcs."""
    radius = 2097 * SCALE // 125000
    candidates = []
    for row in rows:
        distances = [entry["distance"] for entry in row[arm]["comparisons"]["half"].values()]
        lower = min(interval[0] for interval in distances)
        upper = min(interval[1] for interval in distances)
        assert upper < radius or lower > radius, (row["n"], arm)
        if upper < radius:
            candidates.append(row["n"])
    return candidates


def summary(rows, short_slope):
    cross = {a: dict.fromkeys(MASKS, 0) for a in MASKS}
    sections = {}
    for arm in ("actual", "smooth"):
        sets = {mask: [row["n"] for row in rows if row[arm]["mask"] == mask]
                for mask in MASKS}
        margins = []
        union_margins = []
        for row in rows:
            for spin, entries in row[arm]["comparisons"].items():
                for q, entry in entries.items():
                    lo, hi = entry["distance"]
                    margin = [RADIUS-hi, RADIUS-lo] if entry["passes"] else [lo-RADIUS, hi-RADIUS]
                    margins.append(([row["n"], spin, int(q)], margin))
                lo, hi = (min(entry["distance"][i] for entry in entries.values()) for i in (0, 1))
                margin = [RADIUS-hi, RADIUS-lo] if hi < RADIUS else [lo-RADIUS, hi-RADIUS]
                union_margins.append(([row["n"], spin], margin))
        sections[arm] = {
            "counts": {mask: len(indices) for mask, indices in sets.items()},
            "periodic_only": sets["periodic"], "half_only": sets["half"],
            "minimum_comparison_margin": extrema(margins),
            "minimum_union_margin": extrema(union_margins),
            "q_pass_counts": {
                spin: {str(q): sum(row[arm]["comparisons"][spin][str(q)]["passes"]
                                   for row in rows) for q in (1, 3)}
                for spin in ("periodic", "half")
            },
        }
    for row in rows:
        cross[row["actual"]["mask"]][row["smooth"]["mask"]] += 1
    lines = "".join(encode(row)+"\n" for row in rows)
    return {
        "height_scale": HEIGHT_SCALE, "decimal_scale": SCALE,
        "radius_tick": RADIUS, "range": [rows[0]["n"], rows[-1]["n"]],
        "short_slope": bounds(short_slope),
        "records_bytes": len(lines), "records_sha256": sha256(lines.encode("ascii")).hexdigest(),
        **sections, "cross_actual_then_smooth": cross,
        "high_window_candidates": {arm: high_window_candidates(rows, arm) for arm in ("actual", "smooth")},
        "mask_disagreements": [r["n"] for r in rows if r["actual"]["mask"] != r["smooth"]["mask"]],
        "maximum_absolute_circular_difference": extrema(
            [(r["n"], r["circular_difference_absolute"]) for r in rows], maximum=True),
        "first": rows[0],
    }


def verify_analytic_inputs():
    """Check the fixed local sources and published heat estimate independently of the new proof."""
    here = Path(__file__).resolve().parent
    for name, digest in SOURCE_HASHES.items():
        assert sha256((here/name).read_bytes()).hexdigest() == digest, name
    source = run_path(str(here/"ch39-uniform-collision-gauge-window-on-interior.py"))
    p, j0 = source["verify_sources_and_weights"]()
    wind, mom = source["lattice_shells"]()
    split, gap = Fraction(15, 4), Fraction(1, 3000)
    short, trace, tail_s, tail_k = source["trace_bounds"](split, wind, mom)
    ball = source["ball"]
    assert tail_s < ball("1e-15") and tail_k < ball("1e-15")
    bound = source["projected_bound"](p, short, trace, split, gap, jensen=False)
    assert j0+bound < ball("-0.99202")
    # Rank-free scalar heat estimate for normalized eigenfunctions at T=3.
    g = sum(count*(-arb(3)*q).exp() for q, count in mom.items())
    tail = source["gaussian_cube_tail"](arb(3))
    b2 = (3*ball(gap)).exp()*(g+tail)
    assert b2 < ball("1.053")
    assert 8*gap/(2-Fraction("1.053")) < Fraction("0.054")**2
    assert 2*gap/(2-Fraction("1.053")) < Fraction("0.027")**2
    print(encode({"analytic_input_check": "passed", "J_upper": "-0.99202", "B_squared_upper": "1.053"}))


def verify_prior_ticks(rows):
    source = run_path(str(Path(__file__).resolve().parent/"ch39-cyclic-serre-zero-holdout-score.py"))
    _, hardy, _ = source["source_modules"]()
    assert list(source["actual_guards"](hardy)) == [
        row["actual"]["height_lower_tick"] for row in rows[1:]]
    assert list(source["smooth_guards"](arb.pi())) == [
        row["smooth"]["height_lower_tick"] for row in rows[1:]]
    for row in rows:
        tick = integer((acb.zeta_zero(row["n"]).imag*HEIGHT_SCALE).floor())
        assert tick == row["actual"]["height_lower_tick"], row["n"]
    print(encode({"published_pairs_agree": 256, "individual_root_guesses_agree": 257}))


def verify_arc_widths():
    rho = Fraction(27, 1000)
    # Each q=1 arc contains a co-centered q=3 arc. The other two
    # q=3 arcs and all opposite-spin arcs have disjoint interiors.
    arcs = []
    for a in (Fraction(0), Fraction(1, 2)):
        centers = {(Fraction(j)-a)/3 % 1 for j in range(3)}
        assert a in centers
        group = [(center, rho if center == a else rho/3) for center in sorted(centers)]
        assert sum(2*width for _, width in group) == Fraction(9, 100)
        arcs.extend(group)
    for (c, h), (d, k) in product(arcs, repeat=2):
        if c != d:
            assert min((c-d) % 1, (d-c) % 1) > h+k
    assert sum(2*width for _, width in arcs) == Fraction(18, 100)


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rows", action="store_true", help="emit all canonical JSONL records")
    parser.add_argument("--ordinal", type=int, choices=range(1, LAST+1), help="replay one ordinal without local sources")
    parser.add_argument("--check-sources", action="store_true", help="check pinned input bytes and recompute analytic constants")
    args = parser.parse_args()
    ctx.threads, ctx.prec = 1, 256
    assert acb(arb(1)/4, 7).digamma().real > arb.pi().log()
    assert theta(arb(14)) < -arb.pi()/2
    assert theta(arb(512)) > arb.pi()*(LAST-arb(3)/2)
    theta_244, theta_724, theta_804 = ((1-arb(D)/1734).acos() for D in (244, 724, 804))
    short_slope = (theta_724-theta_804)/(2*arb.pi())
    first_slope = (theta_724-theta_244)/(2*arb.pi())
    assert short_slope < 0 < first_slope
    verify_arc_widths()
    if args.check_sources:
        verify_analytic_inputs()
    if args.ordinal is not None:
        n = args.ordinal
        guess = acb.zeta_zeros(n, 1)[0]
        print(encode(record(n, guess, short_slope, first_slope)))
        return
    guesses = acb.zeta_zeros(1, LAST)
    assert len(guesses) == LAST
    rows = [record(n, guess, short_slope, first_slope) for n, guess in enumerate(guesses, 1)]
    if args.check_sources:
        verify_prior_ticks(rows)
    for arm in ("actual", "smooth"):
        assert all(r[arm]["mask"] != "both" for r in rows)
    result = summary(rows, short_slope)
    assert result["actual"]["counts"] == {"neither": 209, "periodic": 24, "half": 24, "both": 0}
    assert rows[0]["actual"]["mask"] == "neither"
    if args.rows:
        for row in rows:
            print(encode(row))
    print(encode(result))


if __name__ == "__main__":
    main()
