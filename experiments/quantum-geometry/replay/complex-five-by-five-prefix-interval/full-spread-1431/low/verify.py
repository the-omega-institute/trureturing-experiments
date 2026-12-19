"""Replay the closed low-spread panels and the scalar obstructions at 14.31."""
from collections import Counter
from hashlib import sha256
import gzip
import json
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Replay requires enabled assertions.")

ROOT = Path(__file__).resolve().parent
adaptation = run_path(str(ROOT / "adapt.py"))
donor = adaptation["scope"]
Q = donor["Q"]
A = donor["A"]
floor = donor["root_floor"]
ceiling = donor["root_ceiling"]
budget = donor["budget"]
MARGIN = donor["MARGIN"]
END = Q(6183,25000)
R354_RECEIPT_SHA = "b39014d1ea7a4429e70a4ceb9465e6e7dac03512121d64d6b8f00a6c47373c35"


def verify_moments():
    uniform = (Q(1, 4),) * 4
    axes = [tuple(Q(i == j) for j in range(4)) for i in range(4)]
    equal = [(Q(1,20), row) for row in axes] + [(Q(4,5), uniform)]
    pair = [
        (Q(1,20), axes[0]), (Q(1,20), axes[1]),
        (Q(1,15), (Q(1,2), Q(1,2), Q(0), Q(0))),
        (Q(5,9), (Q(1,5), Q(1,5), Q(3,10), Q(3,10))),
        (Q(5,36), (Q(1,5), Q(1,5), Q(3,5), Q(0))),
        (Q(5,36), (Q(1,5), Q(1,5), Q(0), Q(3,5))),
    ]
    for rule, target in ((equal, (Q(17,320),)*4), (pair, (Q(111,2000),)*2)):
        assert sum(w for w, _ in rule) == 1
        assert all(w > 0 and sum(row) == 1 and min(row) >= 0 for w, row in rule)
        for i in range(4):
            assert sum(w*row[i] for w, row in rule) == Q(1,4)
            for j in range(4):
                assert sum(w*row[i]*row[j] for w, row in rule) == Q(1+(i==j),20)
        assert tuple(sum(w*row[i]**4 for w,row in rule) for i in range(len(target))) == target
    assert 625*Q(17,320) == Q(2125,64) and 625*Q(111,2000) == Q(555,16)


def bare_panel(hi):
    u = Q(".396")
    s = 1-A-hi
    assert Q(0) < hi < Q(24,25)*u and s > u
    assert min(1-A-A/u, 1+A-A/u) > 0
    assert min((i-2)*(i-3) for i in range(5)) == 0
    cost = 2*u*(s-u)-budget(hi)
    assert cost > MARGIN
    return dict(closed_y=["0", str(hi)], reference_mark=str(u), budget_excess=str(cost))


def scalar_obstruction(u, z, f, j2_upper, negative_excess, j2_needed):
    y = Q(1,4)
    assert min(1-A-A/u, 1+A-A/u) > 0
    s = 1-A-y
    R = s-u+z
    W = R-f
    B = budget(y)
    assert 0 <= z < y/5 and 0 < f <= W < 1 and f < u
    assert 3-A-Q(39,100)*y > Q(11,4)
    # Use a pointwise reciprocal coefficient, rounded both ways.
    v_lo, v_hi = floor(B/6), floor(B/6)+Q(1,10**12)
    k_lo, k_hi = (1/(9*(3+2*v)) for v in (v_hi, v_lo))
    assert all((2+k_lo)*t*(1-A-t-Q(39,100)*y)>B for t in (Q(1,4),Q(1,2)))
    # The marked cost and J1 charge at delta=Delta=0 before panel relaxation.
    bottom_row_charge = W*(1+(s-f)/(2*max(u,R)))
    F0 = 2*u*R+2*f*W
    e4 = u*R+(1+2*u)*f*W
    C_lo = F0+k_lo*(e4+5*u*bottom_row_charge)
    C_hi = F0+k_hi*(e4+5*u*bottom_row_charge)
    assert C_hi < B
    assert 0 < R < B/((2+k_hi)*u)
    rho = donor["grid_floor"](min(u,W))
    D = donor["deficit"](rho)
    n, phase_ceiling, tiles = donor["phase"](rho)
    x = 2-A-y-f
    mu = 3-A+y
    L_lo, L_hi = (5-A+(2+q)*y+2*f for q in (floor(Q(3,2)),ceiling(Q(3,2))))
    g_lo, g_hi = (Q(3,160)*(2+u+W+q)
                  for q in (floor(2*(u+W)),ceiling(2*(u+W))))
    signal = u*W*(x*x+(x-1)**2)/20
    j2_hi = max(Q(0),ceiling(signal)-floor(g_lo*f*L_lo*(L_lo+mu)))**2
    j2_lo = max(Q(0),floor(signal)-ceiling(g_hi*f*L_hi*(L_hi+mu)))**2
    pair_hi = -2*A+(y-z)/2+2*D-floor(Q(5,4)*z*(2*y-z))
    four = -4*A+y-z+2*D
    assert pair_hi < 0 and four < 0
    assert j2_lo <= j2_hi <= j2_upper
    assert C_hi+25*k_hi*j2_hi-B < negative_excess < 0
    assert (B-C_hi)/(25*k_hi) > j2_needed > j2_upper
    ep = donor["floor_scaled"]
    return {
        "y": str(y), "u": str(u), "z": str(z), "f": str(f), "R": str(R),
        "delta": "0", "Delta": "0", "a": str(A),
        "spectrum": list(map(str,(1,1,u,W,f))),
        "erased_floor": str(rho), "deficit_floor": str(D),
        "phase_ratio": n, "phase_ceiling_e12": phase_ceiling, "phase_tiles": tiles,
        "pair_bracket_ceiling_e12": -ep(-pair_hi),
        "four_slice_bracket": str(four),
        "cofactor_floor_lower_e12": ep(j2_lo),
        "cofactor_floor_ceiling_e12": -ep(-j2_hi),
        "budget_excess_upper_bound": str(negative_excess),
        "required_J2_strictly_above": str(j2_needed),
    }


def replay():
    verify_moments()
    assert donor["TRIAL"] == Q(1431,100) and A == Q(69,500)
    r354_bytes = gzip.decompress((ROOT / "r354-trial-1432.exact.json.gz").read_bytes())
    assert sha256(r354_bytes).hexdigest() == R354_RECEIPT_SHA
    r354 = json.loads(r354_bytes)
    assert Q(r354["trial"]) == Q(358,25) and r354["whole_spread_excluded"] is True
    for n in range(5):
        for fifth in (0,1):
            xs = [Q(1)]*n+[Q(1,2)]*(4-n)+[Q(fifth)]
            assert (sum(xs)-2)**2+2-sum(x*x for x in xs) >= Q(1,2)
    for n, choose_four in enumerate((0,0,0,0,1,5)):
        assert choose_four-n+3 >= 0

    path = ROOT / "schedule.txt"
    schedule = [tuple(map(Q, line.split())) for line in path.read_text().splitlines()]
    hi = END
    bare = bare_panel(Q(".070"))
    donor["closed_partition"]([row[:2] for row in schedule], Q(".070"), hi)
    bands, points, totals = [], set(), Counter()
    for params in schedule:
        row, used = donor["band"](*params)
        bands.append(row)
        points.update(used)
        totals.update(row["cells"])
    donor["closed_partition"]([tuple(map(Q,row["closed_y"])) for row in bands], Q(".070"), hi)
    assert points == {Q(rho) for row in bands for rho in row["phase_floors"]}
    floors = []
    for rho in sorted(points):
        n, bound, tiles = donor["phase"](rho)
        assert bound < 0
        floors.append(dict(rho=str(rho), D=str(donor["deficit"](rho)), ratio=n, ceiling_e12=bound, tiles=tiles))
    affine = min(row["affine_reserve_e12"] for row in bands if row["affine_reserve_e12"] is not None)
    gap = min(row["squared_gap_e12"] for row in bands if row["squared_gap_e12"] is not None)
    assert affine > 0 and gap > 0
    return {
        "trial": str(donor["TRIAL"]), "A": str(A), "original_mark": "5427/20000",
        "joined_closed_y": ["0", str(hi)], "physical_y": ["0", str(4*A)],
        "remaining_y_open_at_lower_face": [str(hi), str(4*A)],
        "strict_budget_excess_lower": str(MARGIN), "bare_panel": bare,
        "band_count_excluding_bare": len(bands), "by_comparison": dict(totals),
        "affine_reserve_e12": affine, "signed_squared_gap_e12": gap,
        "phase_floors": floors,
        "phase_guard_count": len(floors), "phase_tiles": sum(row["tiles"] for row in floors),
        "phase_ceiling_e12": max(row["ceiling_e12"] for row in floors),
        "r354_certificate_sha256": R354_RECEIPT_SHA,
        "schedule_sha256": sha256(path.read_bytes()).hexdigest(), "bands": bands,
        "scalar_obstacles": {
            "small_f": scalar_obstruction(Q(".305"), Q(".042"), Q(".003"),
                                         Q(".00050"), -Q(".0012"), Q(".0019")),
            "large_f": scalar_obstruction(Q(".308"), Q(".00025"), Q(".15"),
                                         Q(0), -Q(".00078"), Q(".0009")),
        },
    }


if __name__ == "__main__":
    print(json.dumps(replay(), allow_nan=False, indent=2, sort_keys=True))
