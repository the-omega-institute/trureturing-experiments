"""Replay action bounds and a strict net-three point for the Wilson Gibbs ratio."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import factorial
import json
import os
from pathlib import Path
from runpy import run_path

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from flint import arb, acb, ctx

HERE = Path(__file__).resolve().parent
SOURCES = {
    "ch39-magnetic-action-low-energy-density.py":
        "c14dbaf694f8956f918d49e586b6cf0f6fb9968b862e40cf82bc4a43798b7024",
    "ch39-free-torus-magnetic-cover.py":
        "87e1eff9afe6c818519f0bec0bd58eb7bad1029a529b3e3eefb48404a68c44b5",
    "ch39-magnetic-area-union.py":
        "72eb23ec8c512b63c26126c66e4a42704597a63c224184c6952cd19916406231",
    "ch39-newton-remainder-magnetic.py":
        "c2c79b17f2c0aa5e5075a9ce63814624d9288a1bdfb5af3a6e20e3b40482765c",
}
COARSE = 512
GRID = 32768
MIN_ACTION = Q(80)
POINT = (Q(44, 125), Q(-3682, 25000))
POINT_GAP = Q(1, 50000)
POINT_RADIUS = Q(1, 10**7)
ACTUAL_INDEX = 20659


def load(name):
    path = HERE / name
    assert sha256(path.read_bytes()).hexdigest() == SOURCES[name], name
    return run_path(str(path))


def ball(value):
    return arb(value.numerator) / value.denominator


def rational_bounds(value, scale):
    lower = int((value.lower() * scale).floor().unique_fmpz()) - 1
    upper = int((value.upper() * scale).ceil().unique_fmpz()) + 1
    assert ball(Q(lower, scale)) < value < ball(Q(upper, scale))
    return Q(lower, scale), Q(upper, scale)


def action(faces, x, y):
    return sum(count * (1 - (2 * (a*x + b*y)).cos_pi())
               for a, b, count in faces)


def action_taylor(faces, box):
    """S(c) + gradient dot displacement, with outward quadratic remainder."""
    x0, x1, y0, y1 = box
    x, y = (x0+x1)/2, (y0+y1)/2
    rx, ry = (x1-x0)/2, (y1-y0)/2
    tau = 2 * arb.pi()
    at_center, dx, dy = arb(0), arb(0), arb(0)
    for a, b, count in faces:
        sine, cosine = (2 * ball(a*x+b*y)).sin_cos_pi()
        at_center += count * (1-cosine)
        dx += count * a * sine
        dy += count * b * sine
    error = tau * (abs(dx)*ball(rx) + abs(dy)*ball(ry))
    error += tau**2 * ball(sum(count * (abs(a)*rx + abs(b)*ry)**2
                               for a, b, count in faces)) / 2
    return at_center + arb(0, error.upper())


def partition_constants(faces, low, magnetic):
    coefficients = low["action_coefficients"](faces, magnetic)
    low["clock_arithmetic"]()
    c1 = 1 / (2 * arb.pi() * arb(9562668).sqrt())
    q2 = Q(coefficients["density_quadratic_over_leading"])
    cubic = Q(coefficients["density_cubic_error_over_leading_upper"])
    c1_lo, c1_hi = Q(514672, 10**10), Q(514673, 10**10)
    assert ball(c1_lo) < c1 < ball(c1_hi)
    cutoff = 36
    assert sum(Q(cutoff**k, factorial(k)) for k in range(101)) > 4 * 10**15
    assert 1 + c1_hi * (1+Q(1, cutoff)) + c1_hi*q2 * (
        1+Q(2, cutoff)+Q(2, cutoff**2)) < 2
    remainder = Q(22, 10**10)
    assert 6*c1_hi*cubic + Q(2*cutoff**3, 4*10**15) < remainder
    assert arb.pi()/(8*arb(185*119).sqrt()) < arb(1)/375
    assert 2 * 2780 * Q(4254, 9562668) < 9 < arb.pi()**2
    assert 2 * 2780 * Q(2248, 9562668) < 9
    assert 249*c1_lo*MIN_ACTION > 1-Q(225, 4096)
    return {
        "c1_ball": c1.str(22),
        "c2_ball": (c1*ball(q2)).str(22),
        "c1_rational_bounds": [str(c1_lo), str(c1_hi)],
        "c2_over_c1": str(q2),
        "area_cubic_over_c1": str(cubic),
        "beta_cutoff": cutoff,
        "partition_remainder_times_beta_cubed": str(remainder),
        "global_action_upper": 2780,
        "haar_mean_action": 1390,
    }


def old_prefix(cells, cover):
    assert len(cells) == 14400
    assert cover["digest"](sorted(cells)) == (
        "fb91c03c0c4cfe195827c48ad10ebd570212972da556ab0413c482c2b09557e3")
    grid = np.zeros((COARSE+1, COARSE+1), dtype=np.int64)
    for x, y in cells:
        grid[x+1, y+1] = 1
    return grid.cumsum(axis=0).cumsum(axis=1)


def inside_old(prefix, x0, x1, y0, y1, scale):
    step = scale // COARSE
    i0, i1 = x0//step, (x1+step-1)//step
    j0, j1 = y0//step, (y1+step-1)//step
    count = prefix[i1, j1] - prefix[i0, j1] - prefix[i1, j0] + prefix[i0, j0]
    return count == (i1-i0)*(j1-j0)


def sublevel_certificate(faces, prefix, rectangles, threshold):
    """Cover the entire torus by closed boxes eliminated by area or magnetic label."""
    scale = 1 << 22
    multiplier = scale // GRID
    magnetic = [(x0*multiplier, x1*multiplier, y0*multiplier, y1*multiplier)
                for x0, x1, y0, y1, label in rectangles if label != 3]
    pending = [(0, scale, 0, scale)]
    totals = {"old_zero": 0, "complete_cover_zero_or_two": 0, "action": 0}
    minimum_action_lower = None
    while pending:
        x0, x1, y0, y1 = pending.pop()
        if inside_old(prefix, x0, x1, y0, y1, scale):
            totals["old_zero"] += 1
            continue
        if any(a <= x0 < x1 <= b and c <= y0 < y1 <= d for a, b, c, d in magnetic):
            totals["complete_cover_zero_or_two"] += 1
            continue
        bounds = action_taylor(faces, tuple(Q(k, scale) for k in (x0, x1, y0, y1)))
        if bounds > ball(threshold):
            lower = bounds.lower()
            minimum_action_lower = lower if minimum_action_lower is None else min(
                lower, minimum_action_lower)
            totals["action"] += 1
            continue
        assert x1-x0 > 1, (x0, y0, str(bounds), str(threshold))
        xmid, ymid = (x0+x1)//2, (y0+y1)//2
        pending.extend((a, b, c, d) for (a, b), (c, d) in product(
            ((x0, xmid), (xmid, x1)), ((y0, ymid), (ymid, y1))))
    assert minimum_action_lower is not None
    return {**totals, "action_leaf_min_lower": str(rational_bounds(minimum_action_lower, 10**6)[0])}


def published_boxes(faces, rectangles):
    positive = [box for box in rectangles if box[-1] == 3]
    assert len(positive) == 6
    assert all(not (max(a, e) <= min(b, f) and max(c, g) <= min(d, h))
               for index, (a, b, c, d, _) in enumerate(positive)
               for e, f, g, h, _ in positive[index+1:])
    result = []
    for x0, x1, y0, y1, _ in positive:
        bounds = action_taylor(faces, tuple(Q(k, GRID) for k in (x0, x1, y0, y1)))
        result.append({"box": [x0, x1, y0, y1],
                       "mass": str(Q((x1-x0)*(y1-y0), GRID**2)),
                       "action_bounds": list(map(str, rational_bounds(bounds, 10**5)))})
    assert sum(Q(row["mass"]) for row in result) == Q(17, 67108864)
    return result


def certify_point(kernel, cover, center, gap):
    # kernel.matrix expects units of 1/1024 turns.
    matrix = kernel.matrix(*(coordinate * 1024 for coordinate in center))
    inertia = cover["fixed_inertia"](matrix, ball(gap))
    assert inertia == [521, 515]
    true_gap = gap-Q(1, 10**9)
    assert true_gap > 0
    return true_gap


def actual_witness(faces, kernel, cover, low, clocks):
    heights = low["load"]("ch39-four-high-magnetic-targets.py")
    tick_scale = 1 << 32
    z = acb.zeta_zero(ACTUAL_INDEX)
    tick = int((z.imag*tick_scale).floor().unique_fmpz())
    guards = [arb(k)/tick_scale for k in (tick, tick+1)]
    counts = [int(h.zeta_nzeros().unique_fmpz()) for h in guards]
    assert counts == [ACTUAL_INDEX-1, ACTUAL_INDEX]
    signs = [heights["hardy_z"](h) for h in guards]
    assert signs[0] * signs[1] < 0
    h = guards[0].union(guards[1])
    lifted = [s*h/(2*arb.pi()) for s in clocks]
    turns = [int((angle+arb(1)/2).floor().unique_fmpz()) for angle in lifted]
    angles = [angle-k for angle, k in zip(lifted, turns, strict=True)]
    center = tuple(Q(int((angle*10**10).mid().floor().unique_fmpz()), 10**10)
                   for angle in angles)
    radius = Q(1, 10**8)
    assert all(abs(angle-ball(v)) < ball(radius)
               for angle, v in zip(angles, center, strict=True))
    gap = certify_point(kernel, cover, center, Q(1, 1000))
    assert gap > Q(36*355, 113)*radius
    return {"index": ACTUAL_INDEX, "height_ticks_over_2_to_32": [tick, tick+1],
            "counts": counts, "phase_center_turns": list(map(str, center)),
            "schur_gap_on_phase_box": str(gap-Q(36*355, 113)*radius),
            "phase_radius": str(radius),
            "action_bounds": list(map(str, rational_bounds(action(faces, *angles), 10**6)))}


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("magnetic_cover", type=Path, help="Published full magnetic-cover JSONL")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 128, 1
    low = load("ch39-magnetic-action-low-energy-density.py")
    cover = load("ch39-free-torus-magnetic-cover.py")
    union = load("ch39-magnetic-area-union.py")
    magnetic = cover["load_magnetic"]()
    fourth = low["load"]("ch39-prime-response-magnetic-fourth-moment.py")
    square_data, _, _ = fourth["square_replay"](magnetic)
    all_faces = square_data["square_address_counts"]
    faces = [(a, b, count) for a, b, count in all_faces if a or b]
    assert sum(c for _, _, c in faces) == 1390
    constants = partition_constants(all_faces, low, magnetic)
    prefix = old_prefix(cover["old_zero_cover"](), cover)
    full, _, _ = union["read_free"](args.magnetic_cover)
    lower = sublevel_certificate(faces, prefix, full, MIN_ACTION)
    boxes = published_boxes(faces, full)

    newton = load("ch39-newton-remainder-magnetic.py")
    base, hops, links, _ = cover["prepare"](magnetic)
    kernel = newton["Kernel"]((base, [np.array(h.tolist(), dtype=complex) for h in hops],
                               hops, links))
    gap = certify_point(kernel, cover, POINT, POINT_GAP)
    variation = Q(36*355, 113)*POINT_RADIUS
    assert gap > variation and 2*abs(POINT[0]) + 2*POINT_RADIUS < 1
    assert abs(POINT[0]) > POINT_RADIUS
    x, y = POINT
    r = POINT_RADIUS
    at_point = rational_bounds(action(faces, ball(x), ball(y)), 10**7)
    dy = 2*arb.pi()*sum(c*b*(2*ball(a*x+b*y)).sin_pi() for a, b, c in faces)
    assert dy < -5000
    in_box = rational_bounds(action_taylor(faces, (x-r, x+r, y-r, y+r)), 10**6)
    lipschitz = Q(2*355, 113) * sum(c*(abs(a)+abs(b)) for a, b, c in faces)
    actual = actual_witness(faces, kernel, cover, low, fourth["clocks"]())
    assert at_point[1] < Q(actual["action_bounds"][0])
    print(json.dumps({
        **constants,
        "barrier_lower": str(MIN_ACTION),
        "sublevel_cover": lower,
        "published_net_three_boxes": boxes,
        "strict_net_three_point": {
            "turns": list(map(str, POINT)),
            "point_action_bounds": list(map(str, at_point)),
            "box_action_bounds": list(map(str, in_box)),
            "box_radius_turns": str(r),
            "point_schur_gap_lower": str(gap),
            "box_schur_gap_lower": str(gap-variation),
            "pair_mass": str(8*r*r),
            "dS_dy_bounds": list(map(str, rational_bounds(dy, 10**3))),
        },
        "action_lipschitz_per_turn_sup_norm": str(lipschitz),
        "probability_uniform_upper": "249/250",
        "published_haar_complement_lower": "225/4096",
        "published_haar_net_three_lower": "21843/67108864",
        "actual_net_three": actual,
    }, sort_keys=True))


if __name__ == "__main__":
    main()
