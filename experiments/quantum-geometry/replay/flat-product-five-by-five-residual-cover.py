"""Replay the R105 and R106 closed-cell exclusions at 19.0035."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import isqrt, prod
from pathlib import Path
import runpy

GRID = 50000 << 24
ETA = Q(7, 2000)
ROOT = (0, GRID//4, 0, GRID//2, 0, GRID)
SIDE = GRID // 2048
SCALE = 10**18
R105_CELL = (43827200000, 44236800000, 140902400000, 141312000000,
             175718400000, 176128000000)
DRIVER = Path(__file__).with_name("flat-product-five-by-five-rational-cover.py")
ROOT_FRONTIER_SHA = "2918f29bf935e863a0d0c4606f496cdd34df5e3a893a0a4477d7e36ea87de7c8"
R105_FRONTIER_SHA = "4c868d2ea4e6360ed689d598bb18d1042c90b22a57ea358f1f747eb6efb1af66"
EXCLUDED_SHA = "c2c76fe59d25c84fc5f87af4030e3f81608e67e6294065d029a741b1dcb220d9"
REMAINING_SHA = "cdad7ff2e4d64eb79c4a23eceba513b4fac99e78a5ab50a8ca1680ca6eeb65d1"


def roots(value):
    assert value >= 0
    squared = value * SCALE**2
    n = isqrt(squared.numerator // squared.denominator)
    lo = Q(n, SCALE)
    hi = lo if lo*lo == value else Q(n+1, SCALE)
    assert lo*lo <= value <= hi*hi
    return lo, hi


def sqrt_lo(value):
    return roots(value)[0]


def sqrt_hi(value):
    return roots(value)[1]


def energy(t, r):
    a, b = roots((1-t)*r)
    c, d = roots(t*(1-r))
    return a-d-(r-t), b-c-(r-t)


def polynomial_energy(t, r, h):
    a = h+r-t
    assert a > 0 and t*(1-r) > 0
    left = r-t-a*a
    return left < 0 or left*left < 4*a*a*t*(1-r)


def monotone_corner(tl, th, rl, rh):
    return (0 < tl <= th < rl <= rh < 1
            and 16*(1-th) >= 49*rh and 16*tl >= 1-rl and 1-rh >= 4*th)


def covariance_gap(box):
    sl, sh, tl, th, rl, rh = (Q(a, GRID) for a in box)
    assert 0 <= sl <= sh and 0 <= tl <= th and 0 <= rl <= rh <= 1
    if not monotone_corner(tl, th, rl, rh):
        return None
    hlo = ETA+3*sl*sl
    fhi = energy(tl, rh)[1]
    epsilon = fhi-hlo
    flo = max(hlo, energy(th, rl)[0])
    klo, khi = 2*tl-rh, min(th, 2*th-rl)
    qhi = khi-hlo-Q(43, 2000)
    if not (0 < qhi <= tl and 0 <= epsilon < min(flo, 2)
            and 1-khi-sh*sh >= qhi):
        return None
    assert 0 < flo <= fhi
    dlo, dhi = 1-th, 1-tl
    star_lo = sqrt_lo(dlo*rl)
    qt = sqrt_hi(qhi*dhi)
    m1 = sqrt_lo((1-qhi)*tl)-qt
    m2 = 1-sqrt_hi(th)-qt
    if min(m1,m2,star_lo) <= 0:
        return None
    mlo = m1*m2
    w = 1-sqrt_lo(tl)+qt/2
    c2lo = (rl+dlo+flo)/2
    e2hi = max(Q(0), (rh+dhi+fhi)/2-star_lo)
    center_j = (max(2*(1-sqrt_lo(1-rh)), 2*(1-sqrt_lo(1-qhi)))
                + sqrt_hi(rh*qhi))/2
    mixed = sqrt_hi(qhi*(1-klo-sl*sl))
    skew = sqrt_hi(epsilon/2)
    # t<r<=1-t makes the center coefficient nonnegative. The third
    # corner guard also puts t below 1/2.
    ptlo, pthi = sqrt_lo(tl*dhi), sqrt_hi(th*dlo)
    r_near_half = max(rl, min(rh, Q(1, 2)))
    center = max(Q(0), sqrt_hi(r_near_half*(1-r_near_half))-ptlo)
    sqrt_t = sqrt_lo(tl)
    j_coarse = sqrt_hi(2*qhi)
    # Each trial covers the closed interval [0, 1] for e_V/epsilon.
    # Its endpoints bound e_V and e_m even when epsilon is zero.
    for bins in (1, 8, 32):
        minimum = None
        for j in range(bins):
            ev = Q(j+1,bins)*epsilon
            em = (1-Q(j,bins))*epsilon
            m = em/flo
            wnorm = sqrt_lo(1-m)
            large_diag_sq = dlo-epsilon-2*w*ev/mlo-2*dhi*m
            if large_diag_sq <= 0:
                break
            large_diag = sqrt_lo(large_diag_sq)
            core_error = sqrt_hi((rh+2*dhi)*m+e2hi*em/star_lo)
            core_min = min(sqrt_lo(c2lo)*wnorm, large_diag)-core_error
            cross = sqrt_hi(w*ev/mlo+center_j*m)
            j_bound = j_coarse
            if core_min > cross+skew:
                leakage = (cross+skew)/core_min
                x_min = sqrt_lo(1-leakage*leakage)
                if x_min > 0:
                    j_bound = min(j_bound, 2*(cross*leakage+skew)/x_min)
            gap = (sqrt_t*large_diag - mixed - j_bound
                   - center*sqrt_hi(m) - 2*pthi*(1-wnorm))
            if gap <= 0:
                break
            minimum = gap if minimum is None else min(minimum, gap)
        else:
            assert minimum is not None
            return minimum
    return None


def volume(box):
    return prod(hi-lo for lo, hi in zip(box[::2], box[1::2]))


def encode(value):
    return (json.dumps(value, separators=(",", ":"))+"\n").encode()


def frontier(cells):
    return {"grid": GRID, "eta": str(ETA), "cells": cells}


def load_frontier(path):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == ROOT_FRONTIER_SHA, "unexpected depth-30 frontier"
    data = json.loads(raw)
    assert set(data) == {"grid", "eta", "cells"}
    assert data["grid"] == GRID and Q(data["eta"]) == ETA
    cells = list(map(tuple, data["cells"]))
    # These leaves lie on the same depth-30 grid, so distinct aligned
    # cells have disjoint interiors even when they share closed faces.
    assert len(cells) == 9895 and cells == sorted(set(cells))
    for box in cells:
        assert len(box) == 6 and all(type(v) is int for v in box)
        assert all(l <= lo < hi <= h and hi-lo == SIDE and (lo-l) % SIDE == 0
                   for l, lo, hi, h in zip(ROOT[::2], box[::2], box[1::2], ROOT[1::2]))
    assert SIDE**3 * 2**30 == volume(ROOT)
    return cells


def check_r105_cell(cells, driver):
    assert R105_CELL in cells
    assert driver["GRID"] == GRID and driver["split_axis"](R105_CELL) == 0
    lo, hi = driver["bisect_box"](R105_CELL, 0)
    assert volume(lo)+volume(hi) == volume(R105_CELL)
    exclusion = driver["exclusion"]
    eta = ETA*GRID
    assert eta.denominator == 1
    options = dict(inner_depth=8, refined=True, paired=True, weighted_trace=True,
                   combined=True, cross_frame=True, orthogonal_error=True,
                   stability=True, geometric=True, collision=True, lift=True)
    for reverse in (False, True):
        assert [exclusion(b, eta.numerator, reverse=reverse, **options)
                for b in (R105_CELL, lo, hi)] == [None, 131, 1]
    sl, _, tl, th, rl, rh = (Q(v, GRID) for v in hi)
    assert monotone_corner(tl, th, rl, rh)
    h = ETA+3*sl*sl
    gap = h-energy(tl, rh)[1]
    assert polynomial_energy(tl, rh, h) and gap > Q(7, 100000)
    cells.remove(R105_CELL)
    assert len(cells) == 9894 and sha256(encode(frontier(cells))).hexdigest() == R105_FRONTIER_SHA
    return gap, (lo, hi)


def replay_residual(cells, output, reverse, driver):
    cells = list(cells)
    named_gap, children = check_r105_cell(cells, driver)
    excluded, remaining = [], []
    for box in (reversed(cells) if reverse else cells):
        gap = covariance_gap(box)
        if gap is None:
            remaining.append(box)
        else:
            assert gap > 0
            excluded.append((box, gap))
    excluded.sort()
    remaining.sort()
    assert len(excluded) == 7396 and len(remaining) == 2498
    assert sorted(remaining + [box for box, _ in excluded]) == cells
    retained_volume = Q(sum(map(volume, remaining)), volume(ROOT))
    assert retained_volume == Q(1249, 536870912)
    min_gap = min(gap for _, gap in excluded)
    assert min_gap > Q(1, 10**9)

    output_files = {
        "excluded.json": encode([(box, "skew-plane-covariance", str(gap)) for box, gap in excluded]),
        "remaining.json": encode(frontier(remaining)),
    }
    assert sha256(output_files["excluded.json"]).hexdigest() == EXCLUDED_SHA
    assert sha256(output_files["remaining.json"]).hexdigest() == REMAINING_SHA
    report = {
        "grid": GRID, "eta": str(ETA), "source_count": len(cells),
        "r105_split": {"parent": R105_CELL, "high_child_energy_margin": str(named_gap)},
        "newly_excluded": len(excluded), "minimum_gap": str(min_gap),
        "remaining": len(remaining), "retained_volume_of_root": str(retained_volume),
        "excluded_sha256": EXCLUDED_SHA, "remaining_sha256": REMAINING_SHA,
        "global_upper_strict_inherited": "4751/250",
    }
    output_files["report.json"] = encode(report)
    output.mkdir(parents=True, exist_ok=True)
    for name, data in output_files.items():
        (output/name).write_bytes(data)
    return children, [box for box, _ in excluded], remaining, report


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="depth-30 --remaining output of the lift driver")
    parser.add_argument("output", type=Path, help="directory for regenerated cell lists and report")
    parser.add_argument("--reverse", action="store_true", help="evaluate residual boxes in reverse order")
    args = parser.parse_args()
    cells = load_frontier(args.input)
    driver = runpy.run_path(str(DRIVER))
    _, _, _, report = replay_residual(cells, args.output, args.reverse, driver)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
