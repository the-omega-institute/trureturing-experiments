"""Replay the full strict 14.30 complex five-mode Gram bound."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
TRIAL, CAP, MARGIN = Q(143, 10), Q(7, 50), Q(1, 100000)
PHYSICAL = Q(0), 4 * CAP
BRANCHES = {"R >= u", "R <= u"}


def require_closed_partition(intervals, limits):
    assert intervals and (intervals[0][0], intervals[-1][1]) == limits
    assert all(lo < hi for lo, hi in intervals)
    assert all(left[1] == right[0] for left, right in zip(intervals, intervals[1:]))


def phase_receipt(floors, solver):
    phase = [[str(rho), str(solver["deficit"](rho)), *solver["phase"](rho)]
             for rho in sorted(floors)]
    assert phase and all(0 < Q(d) < Q(1, 5) and (2*ratio+1)*Q(rho) > 1
                         and ceiling < 0 and tiles > 0
                         for rho, d, ratio, ceiling, tiles in phase)
    return {
        "floors": len(phase),
        "tiles": sum(row[4] for row in phase),
        "ceiling_upper_e12": max(row[3] for row in phase),
        "rows": phase,
    }


def replay_middle(groups, trace, report, solver, west):
    output = []
    for group in groups:
        used, panel_receipts = set(), []
        for row in group["panels"]:
            lo, hi = map(Q, row["closed_y"])
            mark = Q(row["reference_mark"])
            panel, floors, ledger = trace["replay_panel"](
                lo, hi, mark, row["inherited_depth"], row["extra_depth"],
                report, solver, west, allow_first_order=group["first_order"]
            )
            assert panel["root_boxes"] == row["root_boxes"]
            assert set(panel["root_boxes"]) == BRANCHES and not panel["empty_branches"]
            assert all(Q(box[2]) == 0 for box in panel["root_boxes"].values())
            assert panel["added_ledger_sha256"] == row["added_ledger_sha256"]
            assert panel["open_cells"] == 0
            faces = Counter(
                leaf["branch"] for leaf in ledger
                if leaf["comparison"] == "exchange" and Q(leaf["closed_zf"][2]) == 0
            )
            if "f_zero" in row:
                assert faces == row["f_zero"] and set(faces) == BRANCHES
            panel_receipts.append(panel)
            used.update(floors)

        intervals = [tuple(map(Q, row["closed_y"])) for row in panel_receipts]
        require_closed_partition(intervals, tuple(map(Q, group["closed_y"])))
        phase = phase_receipt(used, solver)
        legacy_format = "legacy_phase_sha256" in group
        payload = phase if legacy_format else phase["rows"]
        digest = sha256(trace["canonical"](payload)).hexdigest()
        assert digest == group["legacy_phase_sha256" if legacy_format else "phase_sha256"]
        output.append({
            "family": group["id"], "closed_y": group["closed_y"],
            "panel_count": len(panel_receipts), "phase_sha256": digest,
            "phase_floors": phase["floors"], "panels": panel_receipts,
        })
    return output


def replay(root=ROOT):
    schedule_bytes = (root / "panels.exact.json").read_bytes()
    schedule = json.loads(schedule_bytes)
    assert (Q(schedule["trial"]), Q(schedule["cap_A"])) == (TRIAL, CAP)
    assert CAP == 3-TRIAL/5
    low, east, middle, upper = (schedule[key] for key in ("low", "east", "middle", "upper"))
    intervals = (
        [tuple(map(Q, row["closed_y"])) for row in low]
        + [tuple(map(Q, panel[:2])) for group in east for panel in group["panels"]]
        + [tuple(map(Q, row["closed_y"])) for group in middle for row in group["panels"]]
        + [tuple(map(Q, row[1:3])) for row in upper]
    )
    require_closed_partition(intervals, PHYSICAL)

    low_module = run_path(str(root / "low.py"))
    east_module = run_path(str(root / "east.py"))
    trace = run_path(str(root / "trace_exchange.py"))
    tail_module = run_path(str(root / "upper_tail.py"))
    config = {"trial": schedule["trial"], "cap_A": schedule["cap_A"]}
    low_result = low_module["replay"](root.parent, dict(config, panels=low))
    east_result = east_module["replay"](root.parent, dict(
        config, bands=east, strict_budget_excess_lower=str(MARGIN)
    ))
    report, solver, west = trace["load_solver"](root.parent)
    middle_results = replay_middle(middle, trace, report, solver, west)
    upper_rows = [(name, Q(lo), Q(hi), Q(mark), depth) for name, lo, hi, mark, depth in upper]
    upper_result = tail_module["replay"](upper_rows, trace, report, solver, west)

    result_groups = [low_result, east_result, *middle_results, upper_result]
    result_intervals = [tuple(map(Q, part["closed_y"])) for part in result_groups]
    require_closed_partition(result_intervals, PHYSICAL)
    panel_count = sum(part["panel_count"] for part in result_groups)
    assert panel_count == len(intervals) == 198
    margin = Q(upper_result["strict_budget_excess_lower"])
    assert 0 < margin <= MARGIN
    return dict(
        config, classification="MODEL", closed_y=list(map(str, PHYSICAL)),
        strict_budget_excess_lower=str(margin), panel_count=panel_count,
        unresolved_cells=0, whole_spread_excluded=True,
        schedule_sha256=sha256(schedule_bytes).hexdigest(),
        result_groups=result_groups,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions.")
    print(json.dumps(replay(), default=str, sort_keys=True, allow_nan=False, separators=(",", ":")))
