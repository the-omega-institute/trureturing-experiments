"""Derive the pruning tree using exact stationary projective jets."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from pathlib import Path
import json
import runpy

HERE = Path(__file__).resolve().parent
PROJECTIVE = runpy.run_path(str(HERE / "inputs/exact_c46.py"))
DEPTH = 55
RADIUS = Q(1, 2**16)
CUTOFF = Q(1, 2**30 * (DEPTH-1)**2 * 124**(DEPTH-1))
REFLECT = str.maketrans("01", "10")


@cache
def critical(rows, degree):
    precision = degree // 2 + 1
    inlet, phase = PROJECTIVE["stationary"](rows, precision)
    loss = PROJECTIVE["propagate"](rows, inlet.resize(degree + 1))[1].values()
    return loss, phase


def separation(upper, lower):
    for degree, (a, b) in enumerate(zip(upper, lower, strict=True)):
        if a != b:
            return degree, a-b
    raise AssertionError("distinct branches should separate at the tested precision")


def common_tail(left, right):
    return next((i for i, (a, b) in enumerate(zip(reversed(left), reversed(right))) if a != b),
                min(len(left), len(right)))


def pruning():
    previous = ["1"]
    reference = "1"
    prefix = critical(reference, 2)[0]
    records = {}
    for depth in range(2, DEPTH+1):
        degree = depth + 1
        children = sorted(row + tail for row in "012" for tail in previous)
        branches = {rows: critical(rows, degree+1)[0] for rows in children}
        assert all(loss[:degree] == prefix for loss in branches.values())
        winner = min(children, key=branches.__getitem__)
        assert winner[1:] == reference
        top = branches[winner]
        gaps = {rows: jet[degree] - top[degree] for rows, jet in branches.items()}
        previous = [rows for rows in children if gaps[rows] == 0]
        if depth <= 4:
            all_rows = ("".join(lead) + "1" for lead in product("012", repeat=depth-1))
            exhaustive = {rows: critical(rows, degree)[0] for rows in all_rows}
            assert {rows for rows, jet in exhaustive.items() if jet == top[:degree+1]} == set(previous)
            assert all(jet >= top[:degree+1] for jet in exhaustive.values())
        records[depth] = {
            "winner": winner,
            "survivors": previous,
            "polynomial": top[:degree+1],
            "branches": [],
        }
        for rows, gap in gaps.items():
            if gap:
                tail = common_tail(rows, winner)
                assert tail >= depth-2
                coefficient_error = 128*31**(depth-2)/RADIUS**2
                extension_error = 64*31**depth if depth < DEPTH else 0
                ratio = (coefficient_error+extension_error)*CUTOFF/gap
                assert ratio < Q(1, 2)
            else:
                tail, ratio = common_tail(rows, winner), Q(0)
            records[depth]["branches"].append(dict(rows=rows, gap=gap, common_tail=tail,
                                                   error_over_gap=ratio))
        reference, prefix = winner, top[:degree+1]

    final = records[DEPTH]
    rows = [entry["rows"] for entry in final["branches"]]
    jets = {branch: critical(branch, 57)[0] for branch in rows}
    phases = {branch: critical(branch, 57)[1] for branch in rows}
    assert len(set(phases.values())) == 1
    for branch in rows:
        assert critical(branch.translate(REFLECT), 57) == (jets[branch], phases[branch])
    pairwise = []
    for lower, upper in combinations(sorted(rows, key=jets.__getitem__), 2):
        degree, gap = separation(jets[upper], jets[lower])
        tail = common_tail(lower, upper)
        assert degree in (56, 57) and gap > 0
        assert tail >= degree-3
        # Telescoping along the common tail uses at most two prepends
        # at degree 56 and one at degree 57.
        bound = (64*31**53 if degree == 56 else 32*31**54)
        ratio = 2*bound*CUTOFF/(RADIUS**2*gap)
        assert ratio < Q(1, 2)
        pairwise.append(dict(lower=lower, upper=upper, degree=degree, gap=gap,
                             common_tail=tail, error_over_gap=ratio))
    parents = records[54]["survivors"]
    s = records[54]["winner"]
    t, = set(parents) - {s}
    parent_degree, parent_gap = separation(critical(t, 57)[0], critical(s, 57)[0])
    assert parent_degree == 56
    increments = {}
    for branch in rows:
        parent_jet = critical(branch[1:], 57)[0]
        assert parent_jet[:56] == jets[branch][:56]
        increments[branch] = jets[branch][56] - parent_jet[56]
    return {
        "ranks": records,
        "P56_low_to_high": final["polynomial"],
        "Y28_low_to_high": phases[reference],
        "parent_comparison": dict(s=s, t=t, degree=parent_degree, gap=parent_gap),
        "prepend_increments": increments,
        "strict_reference": reference,
        "strict_reflection": reference.translate(REFLECT),
        "depth55_order_ending1": sorted(rows, key=jets.__getitem__),
        "depth55_jets_degree57": jets,
        "depth55_pairwise": pairwise,
    }


if __name__ == "__main__":
    print(json.dumps(pruning(), default=str, indent=2, allow_nan=False))
