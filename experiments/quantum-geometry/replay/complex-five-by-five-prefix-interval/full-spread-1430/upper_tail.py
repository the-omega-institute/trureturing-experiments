"""Exact private upper-tail replay for the Chapter 39 trial 14.30 pencil."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256

START, END = Q(339, 1000), Q(14, 25)
HIGH_START, BARE_START = Q(96287, 200000), Q(251059, 500000)
MARGIN = Q(1, 100000)
HIGH_MARGIN = Q(1, 2000000)


def high_reserves(rows, reg):
    """R358 analytic comparisons with the pinned first-order premises."""
    assert [(lo, hi) for _, lo, hi, _, _ in rows] == [(HIGH_START, BARE_START), (BARE_START, END)]
    cap, budget = reg["A"], reg["budget"]
    reciprocal = reg["guards"]["reciprocal_value"]
    k_at = lambda v: 1 / (9 * (3 + 2*v))
    reserves = []
    for _, lo, hi, u, _ in rows:
        s_lo, s_hi = 1-cap-lo, 1-cap-hi
        r = s_hi-u
        assert u == s_lo/2 and r > 0 and 0 < u < Q(1, 2)
        assert min(1-cap-cap/u, 1+cap-cap/u) > 0
        if lo == BARE_START:
            cost_at_left = 2*u*u
            derivative_at_left = Q(25, 12)*lo-2*u
        else:
            v, w = Q(297961, 2500000), Q(19, 500)
            for cutoff in (v, w):
                assert 0 < cutoff < Q(9, 40)
                assert min(reciprocal(cutoff, i) for i in range(6)) == 6*cutoff**2
            B = budget(lo)
            assert B < 6*v*v
            k = k_at(v)
            p, j, g = (2+k)*u, 2+k*(1+2*u), 5*k*u
            m, r_max, f_max = g/(2*u), B/p, u/2
            loss = g*r_max*s_lo/(2*u*u)
            h_lo, h_hi = s_lo+2*u, s_hi+2*u
            assert 0 < r_max < 1
            assert min(
                s_hi-f_max, p+m*(h_hi-f_max)-loss,
                2*(1-r_max)/3-loss-g, (j-m)*r/2-m*h_lo-g,
                j-m, j*r/4-m*h_lo, Q(5, 6)-g*r_max/(5*lo*u),
            ) > 0
            good_mass = 1-(B-2*u*u)/(48*w*w)
            assert 0 < good_mass < 1 and k_at(w) > k and 2*u < Q(25, 12)*lo
            phase_credit = good_mass*(k_at(w)-k)
            cost_at_left = (p+m*h_lo+phase_credit*u)*u
            derivative_at_left = Q(25, 12)*lo-p-m*(h_lo+u)-phase_credit*u
        reserve = cost_at_left-budget(lo)
        assert derivative_at_left > 0 and reserve > HIGH_MARGIN
        reserves.append(reserve)
    return reserves


def tree_panel(bounds, depth, replay_panel, report, reg, west):
    lo, hi, mark = bounds
    panel, floors, leaves = replay_panel(lo, hi, mark, depth, 0, report, reg, west)
    assert tuple(map(Q, panel["closed_y"])) == (lo, hi)
    assert Q(panel["reference_mark"]) == mark
    assert set(panel["root_boxes"]) == {"R >= u", "R <= u"} and not panel["empty_branches"]
    assert all(Q(box[2]) == 0 for box in panel["root_boxes"].values())
    assert len(leaves) == panel["first_pass_unresolved"]
    face_counts = Counter()
    for leaf in leaves:
        assert leaf["comparison"] == "exchange" and Q(leaf["reserve_above_margin"]) > 0
        zl, _, fl, fh = map(Q, leaf["closed_zf"])
        rho, deficit = Q(leaf["rho"]), Q(leaf["D"])
        erasure = min(mark, 1-reg["A"]-hi-mark+zl-fh)
        assert 0 < rho <= erasure < rho+Q(1, reg["GRID"])
        compression = min(Q(19999, 100000), (rho+fl)/(2*(1-fl)+rho))
        assert deficit == max(reg["deficit"](rho), compression)
        face_counts[leaf["branch"]] += fl == 0
    return {
        "root_boxes": panel["root_boxes"], "inherited_counts": panel["inherited_counts"],
        "inherited_min_affine": panel["min_inherited_affine_reserve_above_margin"],
        "inherited_min_squared": panel["min_inherited_signed_square_reserve"],
        "exchange_count": len(leaves), "exchange_f_zero": dict(face_counts),
        "exchange_min_above_margin": panel["min_added_reserve_above_margin"],
        "exchange_sha256": panel["added_ledger_sha256"],
    }, floors


def replay(rows, draft, report, reg, west):
    partition = reg["closed_partition"]
    partition([(lo, hi) for _, lo, hi, _, _ in rows], START, END)
    assert len(rows) == 45 and reg["MARGIN"] == MARGIN
    assert all(0 < row[-1] <= 9 for row in rows[:-2])
    assert all(row[0] == "r358-high" and row[-1] == 0 for row in rows[-2:])
    inherited = Counter()
    replay_panel = draft["replay_panel"]
    used, output = set(), []
    for source, lo, hi, mark, depth in rows[:-2]:
        entry, floors = tree_panel((lo, hi, mark), depth, replay_panel, report, reg, west)
        inherited.update(entry["inherited_counts"])
        used.update(floors)
        output.append(dict(entry, source=source, closed_y=[str(lo), str(hi)], mark=str(mark), depth=depth))
    high = high_reserves(rows[-2:], reg)
    phase = []
    for rho in sorted(used):
        deficit = reg["deficit"](rho)
        ratio, upper_e12, tiles = reg["phase"](rho)
        assert 0 < deficit < Q(1, 5) and upper_e12 < 0 and tiles > 0
        phase.append([str(rho), str(deficit), ratio, upper_e12, tiles])
    return {
        "trial": str(reg["TRIAL"]), "cap_A": str(reg["A"]),
        "closed_y": [str(START), str(END)], "strict_budget_excess_lower": str(HIGH_MARGIN),
        "panel_count": len(rows), "unresolved_cells": 0, "inherited_counts": dict(inherited),
        "exchange_count": sum(row["exchange_count"] for row in output),
        "exchange_f_zero": {name: sum(row["exchange_f_zero"].get(name, 0) for row in output)
                            for name in ("R >= u", "R <= u")},
        "exchange_min_above_margin": str(min(Q(row["exchange_min_above_margin"])
                                             for row in output if row["exchange_count"])),
        "tree_panels": output,
        "analytic_panels": [{"source": source, "closed_y": [str(lo), str(hi)],
                             "mark": str(mark), "minimum_excess": str(reserve)}
                            for (source, lo, hi, mark, _), reserve in zip(rows[-2:], high, strict=True)],
        "phase": {"floors": len(phase), "ceiling_upper_e12": max(row[3] for row in phase),
                  "tiles": sum(row[4] for row in phase),
                  "sha256": sha256(draft["canonical"](phase)).hexdigest()},
    }
