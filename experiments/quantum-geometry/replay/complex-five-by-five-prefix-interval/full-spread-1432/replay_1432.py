"""Rational spread panels at trial 358/25."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

if not __debug__:
    raise RuntimeError("Replay requires assertions.")

ROOT = Path(__file__).resolve().parent
GUARDS = "verify_full_spread.py"
SECANTS = "verify_reference_secant.py"
EXPECTED = "trial-1432.exact.json"

PINS = {
    "r350_low.exact.json": "1fbd2c7e270e841ad02c3db9e43c4bf8bce6467cda06d1cabee647f19d660ea6",
    "r350_low.py": "b09f650d886ed39866c07da97183536f6ba8a5b602699d7ab099e3b132880e68",
    "r351_upper.exact.json": "5fd17bd0baa99ae6935d22e2d3218f495df3a7bc4d40a03369238624f26d1a8b",
    "r351_upper.py": "161ef4ed6a75f3decfa844f8829907bcaf10079183c1885421db0b91e7f9934a",
    "r353_seam.exact.json": "fffb9cf735bb17072ab571c6fd140406849bf4c5fecfc4177dba916a2327bede",
    "r353_seam.py": "0ff819d9a6061c2a445fe661df7f7db6085323a10c76bd58f7005ef18134b1bc",
    "schedule.txt": "11a0a1a90c0006c1e6b504862d40ccf84e4f525403bd9ebc7ff0c044c2cba53d",
    "trial-1432.exact.json": "78d3dbd872620755d3267dd2726ab2edd9b3de9d922b447dffc23ef159ca85fc",
    "verify_full_spread.py": "131811a02dd8b14839973dd8b1d7a6d1d7856f2a9380add61a3482737f611967",
    "verify_reference_secant.py": "dc1e121c94e8c83d7f6c002c2f6e91874725f9ae4c622da652a2c50474bddb19"
}

def input_path(name):
    directory = ROOT.parent if name in (GUARDS, SECANTS) else ROOT
    return directory / name


def checked_bytes(name):
    path = input_path(name)
    data = path.read_bytes()
    assert sha256(data).hexdigest() == PINS[name], ("SHA-256 mismatch", name)
    return data


def load(name, **bindings):
    path = str(input_path(name))
    namespace = {"__name__": "trial_1432_input", "__file__": path, **bindings}
    exec(compile(checked_bytes(name), path, "exec"), namespace)
    return namespace


phase_source = checked_bytes(GUARDS)
secants = load(SECANTS)
guards = secants["tools"]
assert secants["source"] == phase_source
minimum, extreme = guards["minimum"], secants["quadratic_extreme"]
closed_partition, split = guards["closed_partition"], guards["split"]
root_floor, root_ceiling = guards["root_floor"], guards["root_ceiling"]

TRIAL = Q(358, 25)
A = 3-TRIAL/5
LO, HI = Q(".263"), Q(".397")
MARGIN = Q(1, 100000)
SCALE = 10**12
GRID = 10000
OFFSET = Q(".00030")
TRACE_CUT = Q(".39")
WITNESS_TESTS = {"four", "pair", "four_cofactor", "pair_cofactor"}


def budget(y):
    return Q(25, 24)*((4*A)**2-y*y)


def grid_floor(x, size=GRID):
    return Q(x*size//1, size)


def floor_scaled(x):
    return x*SCALE//1


def deficit(rho):
    return grid_floor((Q(".501")+Q(".117")*rho)*rho, 100000)-OFFSET


@lru_cache(maxsize=None)
def phase(rho):
    D = deficit(rho)
    assert 0 < D < Q(1, 5)
    for n in range(8, 33):
        if (2*n+1)*rho > 1:
            result = guards["phase_with_ratio"](rho, D, n)
            if result is not None:
                ceiling, tiles = result
                assert ceiling < 0
                return n, -floor_scaled(-ceiling), tiles
    raise AssertionError(("phase", str(rho), str(D)))


def signed_pair(beta, slope, weight, upper, zl, zh):
    sign = min(beta+slope*zl, beta+slope*zh)
    if sign <= 0:
        return None
    radical = Q(5, 4)*weight**2
    gap = extreme(slope*slope+radical, 2*beta*slope-2*radical*upper,
                  beta*beta, zl, zh)
    return (sign, gap) if gap > 0 else None


def band(lo, hi, u, depth_limit=22):
    assert 0 < lo < hi < 4*A and 0 < u < Q(1, 2)
    counts = (1-A-A/u, 1+A-A/u)
    assert min(counts) > 0
    B = budget(lo)
    v = root_floor(B/6)+Q(1, SCALE)
    guards["reciprocal"](v, B)
    k = 1/(9*(3+2*v))
    c = Q(125, 7)*k
    P, J, G = (2+k)*u, 2+k*(1+2*u), 5*k*u

    def s(y):
        return 1-A-y

    def r0(y):
        return s(y)-u

    r, Rmax = r0(hi), B/P
    coarse = next(Q(i, 1000) for i in range(100, 201)
                  if 2*P*Q(i,1000)+J*Q(i,1000)**2 > B+MARGIN)
    assert 0 < coarse < min(u,r,Q(1,3)) and r <= Rmax < 1
    assert 2*(u+2*coarse-1)+k*(coarse**2*(1+u)+2*u*coarse) < 0
    assert s(hi) > coarse
    top_cap = Q(".05")
    Xmax = Rmax+top_cap
    assert Rmax+2*top_cap < 1 and P > 2*top_cap
    assert Xmax+u < 2
    top_reserve = minimum(
        lambda y: P*r0(y)+2*top_cap*(1-r0(y)-top_cap)-budget(y), lo, hi)
    assert top_reserve > MARGIN
    young = Q(".75")
    cross_factor = Xmax/(u+Xmax)
    cross_penalty = G**2*cross_factor**2/young
    delta_credit = 2*(1-Xmax)-young-G*s(lo)/(2*r)
    side_debit = G/(5*lo)
    assert delta_credit > 0 and side_debit < Q(5, 6)

    # For R >= u, retain the positive f-squared term with a directed R cap.
    large = P+G
    small = P+G*(1+s(hi)/(2*u))
    branches = [
        (large, J-G/(2*max(u,Rmax)),
         G*(Q(3,2)+s(lo)/(2*max(u,r)))+cross_penalty,
         MARGIN-minimum(lambda y: large*r0(y)+G*s(y)/2-budget(y), lo, hi),
         max(Q(0),u-r0(lo)), Rmax-r),
        (small, J-G/(2*u), G*(1+s(hi)/(2*u))+cross_penalty,
         MARGIN-minimum(lambda y: small*r0(y)-budget(y), lo, hi),
         Q(0), min(u-r,Rmax-r)),
    ]

    assert Q(4,5)**2+TRACE_CUT**2+(Q(4,5)+TRACE_CUT)**2/3 > Q(5,4)
    cut = min(Q(1,4), grid_floor((1-A-TRACE_CUT*hi)/3,1000)-Q(".001"))
    assert 0 < cut <= Q(1,4) and 3-A-TRACE_CUT*hi > 2+3*cut and B < Q(1,2)
    cut_reserve = min(minimum(lambda y: (2+k)*t*(1-A-t-TRACE_CUT*y)-budget(y),
                              lo, hi) for t in (cut, Q(1,2)))
    assert cut_reserve > 0

    used, counts_by_test = set(), Counter()
    reserves, gaps = [], []
    for rate, curvature, penalty, slack, branch_lo, branch_hi in branches:
        assert curvature > 0
        pack_slope = J if rate == large else curvature
        # f times (pack_slope*(r+z) - penalty - curvature*f).
        def packing(f):
            return f*(pack_slope*r-penalty-curvature*f)

        assert packing(coarse) > 0
        branch_hi = min(branch_hi, slack/rate)
        if branch_lo > branch_hi:
            continue
        assert 0 <= branch_lo <= branch_hi < lo/5

        def cofactor(zl, zh, fl, fh):
            Wlo, Whi = r+zl-fh, min(Rmax,r0(lo)+zh)-fl
            if Wlo > Whi:
                return None
            x = 2-A-hi-fh
            assert 1 < x < 2 and Wlo > 0
            p_lo = u*Wlo
            signal = p_lo*(x*x+(x-1)**2)/20
            mu = 3+hi
            trace = 5+Q(13,4)*hi+2*fh
            g = Q(3,160)*(2+u+Whi+root_ceiling(2*(u+Whi+top_cap)))
            signal_amp = root_floor(signal)
            residual_amp = root_ceiling(g*fh*trace*(trace+mu))
            if signal_amp <= residual_amp:
                return Q(0)
            assert mu < trace
            debit = p_lo*(4*x-2)/(50*lo)+2*root_ceiling(signal)*root_ceiling(g*fh)*Q(6,5)/lo
            assert side_debit+25*k*debit < Q(5,6)
            return 25*k*(signal_amp-residual_amp)**2

        def compare(zl, zh, fl, fh):
            # The secant lower bound uses z >= zl on the change in f.
            left = packing(fl)
            secant = pack_slope*(r+zl)-penalty-curvature*(fl+fh)
            left += min(Q(0),secant)*(fh-fl)
            z_rate = rate+pack_slope*fl
            delta_floor = max(Q(0),2*fl-r0(lo)-zh)
            left += delta_credit*delta_floor-slack
            mark_sign = left+z_rate*zl
            if mark_sign > 0:
                return "marked", mark_sign, None, None
            # A comparison may retain the orthogonal degree-two coefficient.
            for j2 in (Q(0), None):
                if j2 is None:
                    j2 = cofactor(zl, zh, fl, fh)
                    if j2 is None:
                        return "empty", None, None, None
                    if not j2:
                        break
                if mark_sign+j2 > 0:
                    return "cofactor", mark_sign+j2, None, None
                erased = min(u,r+zl-fh)
                rho = grid_floor(erased)
                assert 0 < rho <= erased < rho+Q(1,GRID)
                D = deficit(rho)
                assert 0 < D < Q(1,5)
                weight = c*(1-D)
                # Only the part with insufficient marked cost needs a witness.
                top = min(zh, -(left+j2)/z_rate)
                assert zl <= top <= zh
                sign4 = min(left+j2+weight*(-4*A+lo+2*D)+(z_rate-weight)*z
                            for z in (zl,top))
                if sign4 > 0:
                    return ("four_cofactor" if j2 else "four"), sign4, None, rho
                pair = signed_pair(left+j2+weight*(-2*A+lo/2+2*D),
                                   z_rate-weight/2, weight, hi, zl, top)
                if pair is not None:
                    return ("pair_cofactor" if j2 else "pair"), *pair, rho
            return None

        def cover(zl, zh, fl, fh, depth):
            outcome = compare(zl, zh, fl, fh)
            if outcome is not None:
                name, sign, gap, rho = outcome
                counts_by_test[name] += 1
                if sign is not None:
                    reserves.append(sign)
                if gap is not None:
                    gaps.append(gap)
                if name in WITNESS_TESTS:
                    erased = min(u,r+zl-fh)
                    assert rho is not None and 0 < rho <= erased < rho+Q(1,GRID), "terminal witness floor"
                    assert (rho*GRID).denominator == 1, "terminal witness floor grid"
                    used.add(rho)
                else:
                    assert rho is None
                return zl, zh, fl, fh
            if depth == depth_limit:
                raise ValueError(("unresolved cell", *(str(x) for x in (lo,hi,u,zl,zh,fl,fh))))
            if 2*(zh-zl) >= fh-fl:
                faces = split(zl,zh)
                completed = []
                for a,b in faces:
                    a_done, b_done, fl_done, fh_done = cover(a,b,fl,fh,depth+1)
                    assert (fl_done, fh_done) == (fl, fh)
                    completed.append((a_done,b_done))
                closed_partition(completed,zl,zh)
            else:
                faces = split(fl,fh)
                completed = []
                for a,b in faces:
                    zl_done, zh_done, a_done, b_done = cover(zl,zh,a,b,depth+1)
                    assert (zl_done, zh_done) == (zl, zh)
                    completed.append((a_done,b_done))
                closed_partition(completed,fl,fh)
            return zl, zh, fl, fh

        assert cover(branch_lo, branch_hi, Q(0), coarse, 0) == (branch_lo, branch_hi, Q(0), coarse)

    assert reserves
    return {
        "closed_y": list(map(str,(lo,hi))),
        "reference_mark": str(u),
        "coarse_f_cap": str(coarse),
        "cells": dict(counts_by_test),
        "affine_reserve_e12": floor_scaled(min(reserves)),
        "squared_gap_e12": floor_scaled(min(gaps)) if gaps else None,
        "phase_floors": list(map(str,sorted(used))),
    }, used


def encode(result):
    return (json.dumps(result, indent=2, sort_keys=True, allow_nan=False)+"\n").encode()


def inherited_replay():
    intervals, receipts, results = {}, {}, {}
    for name, field in (
        ("r350_low", "joined_closed_y"),
        ("r351_upper", "closed_y"),
        ("r353_seam", "closed_y"),
    ):
        verifier = name+".py"
        receipt = name+".exact.json"
        expected = checked_bytes(receipt)
        if name == "r350_low":
            result = load(verifier)["replay"](input_path(GUARDS), phase_source)
        elif name == "r351_upper":
            result = load(verifier, donor=guards, signed_test=secants["affine_radical_test"])["replay"]()
        else:
            scope = load(verifier, donor=guards, guarded_sha=PINS[GUARDS])
            result = scope["replay"](results["r350_low"], results["r351_upper"])
        assert encode(result) == expected, ("inherited receipt mismatch", name)
        assert Q(result["trial"]) == TRIAL and Q(result["A"]) == A
        assert result["original_mark"] == "5427/20000"
        assert Q(result["strict_budget_excess_lower"]) >= MARGIN
        results[name] = result
        intervals[name] = tuple(map(Q, result[field]))
        receipts[name] = {"verifier": verifier, "verifier_sha256": PINS[verifier],
                          "receipt": receipt, "receipt_sha256": PINS[receipt]}
    return intervals, receipts


def load_schedule():
    return [tuple(map(Q, line.split())) for line in checked_bytes("schedule.txt").decode().splitlines()]


def replay(schedule=None):
    assert A == Q(17,125) and 4*A == Q(68,125)
    schedule = load_schedule() if schedule is None else list(schedule)
    closed_partition([row[:2] for row in schedule], LO, HI)
    for n in range(5):
        for fifth in (0,1):
            squares = [Q(1)]*n+[Q(1,2)]*(4-n)+[Q(fifth)]
            assert (sum(squares)-2)**2+2-sum(x*x for x in squares) >= Q(1,2)
    for n, choose_four in enumerate((0,0,0,0,1,5)):
        assert choose_four-n+3 >= 0

    panels, points, totals = [], set(), Counter()
    for params in schedule:
        row, used = band(*params)
        panels.append(row)
        points.update(used)
        totals.update(row["cells"])
    completed_y = [tuple(map(Q, row["closed_y"])) for row in panels]
    closed_partition(completed_y, LO, HI)
    required_floors = {Q(rho) for row in panels for rho in row["phase_floors"]}
    assert points == required_floors
    phases = []
    for rho in sorted(points):
        n, ceiling, tiles = phase(rho)
        phases.append(dict(rho=str(rho), D=str(deficit(rho)), ratio=n, ceiling_e12=ceiling, tiles=tiles))
    assert [Q(row["rho"]) for row in phases] == sorted(required_floors), "completed phase floors"
    phase_ceiling = max(row["ceiling_e12"] for row in phases)
    assert phase_ceiling < 0
    affine = min(row["affine_reserve_e12"] for row in panels)
    squared = min(row["squared_gap_e12"] for row in panels if row["squared_gap_e12"] is not None)
    assert affine > 0 and squared > 0

    intervals, receipts = inherited_replay()
    chain = [intervals["r350_low"], (LO,HI), intervals["r353_seam"], intervals["r351_upper"]]
    closed_partition(chain, Q(0), 4*A)
    return {
        "trial": str(TRIAL),
        "A": str(A),
        "original_mark": "5427/20000",
        "physical_y": ["0", str(4*A)],
        "new_closed_y": list(map(str,(LO,HI))),
        "joined_closed_chain": [list(map(str,pair)) for pair in chain],
        "whole_spread_excluded": True,
        "unresolved_open_y": [],
        "strict_budget_excess_lower": str(MARGIN),
        "counts": {"panels": len(panels), "terminal_cells": sum(totals.values()), "by_comparison": dict(totals)},
        "reserves": {"affine_e12": affine, "signed_squared_e12": squared},
        "phase": {"directed_ceiling_e12": phase_ceiling, "distinct_floors": len(phases),
                  "floor_step": str(Q(1,GRID)), "maximum_ratio": max(row["ratio"] for row in phases),
                  "tiles": sum(row["tiles"] for row in phases),
                  "source_sha256": PINS[GUARDS]},
        "inherited_receipts": receipts,
        "bands": panels,
        "phase_floors": phases,
    }


if __name__ == "__main__":
    expected = checked_bytes(EXPECTED)
    actual = encode(replay())
    assert actual == expected, "Full-spread receipt mismatch"
    print(actual.decode(), end="")
