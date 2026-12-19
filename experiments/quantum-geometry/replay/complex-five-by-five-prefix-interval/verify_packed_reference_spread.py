"""Verify packed same-pencil reference exclusions down to spread 7/20."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Replay requires enabled assertions")

DONOR = Path(__file__).with_name("verify_first_order_reference_spread.py")
DONOR_SHA = "46e36cf3690899852b0ea672af76732230f0524211666ee2102edef05876be0c"
assert sha256(DONOR.read_bytes()).hexdigest() == DONOR_SHA
source = run_path(str(DONOR))
A, GAMMA, TRIAL, budget, guards, root_down, phase_floor, quadratic_min = (
    source[key] for key in (
        "A", "GAMMA", "TRIAL", "budget", "guards", "root_down", "phase_floor",
        "quadratic_min",
    )
)
SCALE = 10**12


def cover(lower, upper, u, v, fine_cap):
    """Keep the marked packing cost while using both witnesses on each f cell."""
    assert Q(0) < lower < upper <= Q(73, 200)
    k = 1/(9*(3+2*v))
    c = Q(125, 7)*k
    p, j, m = (2+k)*u, 2+k*(1+2*u), 5*k*u/2
    R0 = lambda y: 1-A-u-y
    h = lambda y: 3-A-y
    K = lambda y: p+m*h(y)
    S = lambda y: budget(y)-K(y)*R0(y)

    # R343 majorizers, with the f-dependent credit kept in the fine-cap guard.
    coarse = Q(13, 100)
    rmax = budget(lower)/p
    assert 0 < fine_cap <= coarse < min(u, Q(1, 3), R0(upper))
    values = guards(lower, u, v)
    values.update({
        "coarse_f_left_slope_negative": -(2*(u+2*coarse-1)+k*(coarse**2*(1+u)+2*coarse*u)),
        "coarse_f_right_slope_positive": p+j*coarse,
        "coarse_f_excess": 2*p*coarse+j*coarse**2-budget(lower),
        "two_f_cap_below_residual": R0(upper)-2*fine_cap,
        "first_order_principal_denominator": 8-(2+u+rmax+8*coarse),
        "delta_retained": Q(5, 6)-m*Q(2, 5)*rmax/lower,
        "packing_derivative": (j-m)*(R0(upper)-2*fine_cap)-m*h(lower),
        "minus_improved_slack_derivative": 2*GAMMA*lower-m*R0(lower)-K(lower),
        "improved_slack_positive": S(upper),
        "fine_f_upper_branch_derivative": 2*p-m*(R0(lower)+h(lower)),
    })

    def min_y_quadratic(fun):
        d0, d1, d2 = (fun(Q(i)) for i in range(3))
        a = (d2-2*d1+d0)/2
        return quadratic_min(a, d1-d0-a, d0, lower, upper)

    def fine_excess(y, f):
        R = R0(y)
        return p*R+j*f*(R-f)+m*(R-f)*(h(y)-f)-budget(y)

    values["fine_f_excess_at_cap"] = min_y_quadratic(lambda y: fine_excess(y, fine_cap))
    values["fine_f_excess_at_branch"] = min_y_quadratic(lambda y: fine_excess(y, R0(y)/2))
    assert min(values.values()) > 0, {key: str(val) for key, val in values.items() if val <= 0}

    def strip(yl, yh, zl, zh):
        sl, kl = S(yl), K(yh)
        R = R0(yh)+zl
        available = sl-kl*zl
        assert 0 < R < 1 and available >= 0 and 0 <= zl < zh <= sl/kl < yl
        coeff = (j-m)*R-m*h(yl)

        def packing(f):
            return f*(coeff-(j-m)*f)

        assert coeff-2*(j-m)*fine_cap > 0
        disc = coeff**2-4*(j-m)*available
        b = fine_cap
        if disc > 0:
            guess = (coeff-root_down(disc))/(2*(j-m))+Q(1, SCALE)
            if guess < b:
                assert 0 < guess and packing(guess) > available
                b = guess

        def cell(fl, fh):
            credit = packing(fl)
            if credit > available+Q(1, 10**10):
                return fl, fh, Q(0), Q(0), credit-available
            rho = Q(10000*min(u, R-fh)//1, 10000)
            D = Q(101, 200)*rho+Q(1, 4000)
            assert 0 < rho <= u and 0 < D < Q(1, 5)
            w = c*(1-D)
            const = w*(-2*A+yl/2+2*D)-sl+credit
            slope = kl-w/2
            assert slope > 0
            if const+slope*zl <= 0:
                return None
            gap = quadratic_min(
                slope*slope+Q(5, 4)*w*w,
                2*const*slope-Q(5, 2)*w*w*yh,
                const**2, zl, zh,
            )
            if gap <= Q(1, 10**10):
                return None
            assert const+slope*zh < Q(1, 2)
            assert Q(5, 4)*w*w*zh*(2*yh-zh) < Q(1, 4)
            return fl, fh, rho, D, gap

        if cell(Q(0), Q(0)) is None or cell(b, b) is None:
            return None
        stack, leaves = [(Q(0), b, 0)], []
        while stack:
            fl, fh, depth = stack.pop()
            row = cell(fl, fh)
            if row is not None:
                leaves.append(row)
            elif depth < 7:
                fm = (fl+fh)/2
                stack.extend([(fm, fh, depth+1), (fl, fm, depth+1)])
            else:
                return None
        assert leaves[0][0] == 0 and leaves[-1][1] == b
        assert all(left[1] == right[0] for left, right in zip(leaves, leaves[1:]))
        return leaves

    def band(yl, yh):
        cap = S(yl)/K(yh)
        stack, strips = [(Q(0), cap, 0)], []
        while stack:
            zl, zh, depth = stack.pop()
            leaves = strip(yl, yh, zl, zh)
            if leaves is not None:
                strips.append((zl, zh, leaves))
            elif depth < 10:
                zm = (zl+zh)/2
                stack.extend([(zm, zh, depth+1), (zl, zm, depth+1)])
            else:
                return None
        assert strips[0][0] == 0 and strips[-1][1] == cap
        assert all(left[1] == right[0] for left, right in zip(strips, strips[1:]))
        return strips

    stack, bands, rows = [(lower, upper, 0)], [], []
    while stack:
        yl, yh, depth = stack.pop()
        strips = band(yl, yh)
        if strips is not None:
            bands.append((yl, yh, len(strips)))
            rows.extend((yl, yh, zl, zh, *r) for zl, zh, leaves in strips for r in leaves)
        else:
            assert depth < 11, (lower, upper, u, yl, yh)
            ym = (yl+yh)/2
            stack.extend([(ym, yh, depth+1), (yl, ym, depth+1)])
    assert bands[0][0] == lower and bands[-1][1] == upper
    assert all(left[1] == right[0] for left, right in zip(bands, bands[1:]))

    phase_proofs = {}
    for rho in sorted({row[6] for row in rows} - {Q(0)}):
        proof = phase_floor(rho)
        assert proof is not None, (rho, u)
        D, n, ceiling, tiles = proof
        assert D == Q(101, 200)*rho+Q(1, 4000) and ceiling < 0
        phase_proofs[rho] = (D, n, ceiling, tiles)
    assert all(row[7] == phase_proofs[row[6]][0] for row in rows if row[6])
    phase_ceiling = 1+max(phase[2] for phase in phase_proofs.values())*SCALE//1
    min_row = min(rows, key=lambda row: row[-1])
    margin = min_row[-1]*SCALE//1
    assert phase_ceiling < 0 < margin
    encoded = json.dumps([list(map(str, row)) for row in rows])
    return {
        "closed_y": list(map(str, (lower, upper))),
        "reference_mark": str(u),
        "reciprocal_parameter": str(v),
        "fine_f_cap": str(fine_cap),
        "guards": {key: str(value) for key, value in values.items()},
        "closed_y_bands": [list(map(str, band)) for band in bands],
        "z_strips": sum(band[2] for band in bands),
        "f_cells": len(rows),
        "packing_only_cells": sum(row[6] == 0 for row in rows),
        "phase_proofs": len(phase_proofs),
        "phase_tiles": sum(proof[3] for proof in phase_proofs.values()),
        "phase_ratios": sorted({proof[1] for proof in phase_proofs.values()}),
        "phase_ceiling_e12": phase_ceiling,
        "paired_floor_e12": margin,
        "weakest_cell": list(map(str, min_row)),
        "cells_sha256": sha256(encoded.encode()).hexdigest(),
    }


PARAMETERS = (
    (".350", ".352", ".275", ".168265", ".085"),
    (".352", ".355", ".2735", ".167542", ".085"),
    (".355", ".359", ".272", ".166437", ".085"),
    (".359", ".362", ".270", ".165131", ".085"),
    (".362", ".365", ".268", ".164562", ".085"),
)


def scalar_control():
    """Compare the signed pair floor with and without marked packing at one point."""
    y, z, f, u, v = map(Q, (".350", ".020", ".02003", ".275", ".168265"))
    k = 1/(9*(3+2*v))
    c = Q(125, 7)*k
    p, j, m = (2+k)*u, 2+k*(1+2*u), 5*k*u/2
    R, h = 1-A-u-y+z, 3-A-y
    assert 0 < f < R-f < 1 and z < y
    rho = min(u, R-f)
    D, n, ceiling, _ = phase_floor(rho)
    assert ceiling < 0
    available = budget(y)-(p+m*h)*R
    packing = f*((j-m)*(R-f)-m*h)
    radical_sq = Q(5, 4)*z*(2*y-z)
    radical_lo = root_down(radical_sq)
    radical_hi = radical_lo+Q(1, SCALE)
    assert radical_lo**2 <= radical_sq < radical_hi**2
    signed_base = -2*A+(y-z)/2+2*D
    assert signed_base > radical_hi
    pair_lo = c*(1-D)*(signed_base-radical_hi)
    pair_hi = c*(1-D)*(signed_base-radical_lo)
    assert 0 < packing < available
    assert pair_hi-available < -Q(25, 10000)
    assert pair_lo+packing-available > Q(61, 10000)
    return {
        "y_z_f": list(map(str, (y, z, f))),
        "reference_mark": str(u),
        "rho": str(rho),
        "deficit": str(D),
        "phase_ratio": n,
        "pair_only_excess_upper": "-1/400",
        "pair_plus_packing_excess_lower": "61/10000",
    }


def replay():
    covers = [cover(*map(Q, row)) for row in PARAMETERS]
    assert all(left["closed_y"][1] == right["closed_y"][0]
               for left, right in zip(covers, covers[1:]))
    fixture = DONOR.with_name("first-order-reference-spread.exact.json").read_bytes()
    inherited_sha = "f87fe8f722193cc142afe3073487267c1453eee0932eed4707ada819e1a51a7c"
    assert sha256(fixture).hexdigest() == inherited_sha
    inherited = json.loads(fixture)
    lower, upper = covers[0]["closed_y"][0], covers[-1]["closed_y"][1]
    assert upper == inherited["closed_y"][0] and str(TRIAL) == inherited["trial"]
    assert inherited["original_mark"] == "5427/20000"
    assert Q(inherited["closed_y"][1]) == 4*A
    return {
        "trial": str(TRIAL),
        "original_mark": inherited["original_mark"],
        "closed_y": [lower, upper],
        "joined_closed_y": [lower, inherited["closed_y"][1]],
        "shared_face": upper,
        "old_to_new_delta": str(Q(upper)-Q(lower)),
        "covers": covers,
        "closed_y_bands": sum(len(row["closed_y_bands"]) for row in covers),
        "z_strips": sum(row["z_strips"] for row in covers),
        "f_cells": sum(row["f_cells"] for row in covers),
        "packing_only_cells": sum(row["packing_only_cells"] for row in covers),
        "phase_tiles": sum(row["phase_tiles"] for row in covers),
        "paired_floor_e12": min(row["paired_floor_e12"] for row in covers),
        "phase_ceiling_e12": max(row["phase_ceiling_e12"] for row in covers),
        "scalar_control": scalar_control(),
        "reference_source_sha256": DONOR_SHA,
        "reference_fixture_sha256": inherited_sha,
    }


if __name__ == "__main__":
    print(json.dumps(replay(), sort_keys=True, indent=2))
