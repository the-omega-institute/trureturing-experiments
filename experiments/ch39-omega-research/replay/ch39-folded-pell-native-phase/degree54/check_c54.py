"""Two exact critical-value recurrences and the depth-53 all-word certificate."""

from collections import defaultdict
from contextlib import chdir
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path
import runpy
import sys

from hashlib import sha256

TARGET = Path(__file__).resolve().parent
UNIFORM = TARGET / "inputs/uniform"
R648 = TARGET / "inputs/rank"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()
sys.path.insert(0, str(R648))
import exact as unit
import uniform as bounds

DEPTH = 53
DEGREE = DEPTH + 1
RADIUS = unit.RADIUS
CUTOFF = bounds.cutoff(DEPTH - 1)


def jet(rows):
    loss, phase = unit.critical(rows, DEGREE + 1)
    inlet, projective_phase = unit.arithmetic["stationary"](rows, 28)
    projective_loss = unit.arithmetic["propagate"](rows, inlet.resize(DEGREE + 2))[1].values()
    assert (loss, phase) == (projective_loss, projective_phase)
    return loss, phase


def extend(prior):
    p53 = tuple(map(Q, prior["P53_low_to_high"]))
    rank = prior["exact_rank"]
    parent = unit.strict_at(DEPTH - 1)
    tied, = (rows for rows in rank["free_first_side_rows"] if rows.endswith("1"))
    strict = unit.strict_at(DEPTH)
    assert strict == "0" + parent and tied == "0" + parent[1:]
    parents = {rows: jet(rows)[0] for rows in (parent, tied)}
    parent_gap = parents[tied][DEGREE] - parents[parent][DEGREE]
    assert parent_gap == Q(rank["degree54_winning_tie_gap"]) == Q(67108861, 2**104)
    assert parents[parent][DEGREE] == Q(rank["strict_degree54_coefficient"])

    children = {label + rows: jet(label + rows) for rows in parents for label in "012"}
    winner, phase = children[strict]
    assert jet(strict.translate(unit.REFLECT)) == (winner, phase)
    assert all(loss[:DEGREE] == p53 for loss in parents.values())
    assert all(loss[:DEGREE] == p53 and y == phase for loss, y in children.values())
    assert phase[:27] == tuple(map(Q, rank["stationary_phase_Y26_low_to_high"]))
    assert phase[27] == Q(9883341900212854715607706715, 3 * 2**75)
    side_cost = Q(1, 2**108)
    groups = defaultdict(list)
    for rows, (loss, _) in children.items():
        assert loss[DEGREE] - parents[rows[1:]][DEGREE] == (4 if rows[0] == "2" else 1) * side_cost
        groups[loss[DEGREE] - winner[DEGREE]].append(rows)
    gaps = sorted(groups)
    assert gaps == [0, 3 * side_cost, parent_gap, parent_gap + 3 * side_cost]
    assert [len(groups[gap]) for gap in gaps] == [2, 1, 2, 1]
    assert set(groups[0]) == {strict, "1" + parent}
    next_gap = children["1" + parent][0][-1] - winner[-1]
    assert next_gap == unit.alternate_gap(DEPTH - 3) == Q(83886077, 2**106)
    assert all(c.denominator.bit_count() == 1 for c in winner)

    order = sorted(children, key=lambda rows: children[rows][0])
    assert order[0] == strict
    pairs = []
    for lower, higher in combinations(order, 2):
        left, right = children[lower][0], children[higher][0]
        degree, gap = next((k, b - a) for k, (a, b) in enumerate(zip(left, right, strict=True)) if a != b)
        assert gap > 0 and degree in (DEGREE, DEGREE + 1)
        if degree == DEGREE + 1:
            assert lower[1:] == higher[1:]
            coefficient = 64 * 31**(DEPTH - 1) / RADIUS**2
        else:
            assert lower[2:] == higher[2:]
            coefficient = 128 * 31**(DEPTH - 2) / RADIUS**2
        ratio = coefficient * CUTOFF / gap
        assert ratio < Q(1, 2)
        pairs.append({"lower": lower, "higher": higher, "degree": degree, "gap": gap,
                      "error_over_gap_at_cutoff": ratio})

    classes = [{"gap": gap, "rows": sorted(groups[gap] + [rows.translate(unit.REFLECT) for rows in groups[gap]])}
               for gap in gaps]
    return winner[:DEGREE + 1], {
        "strict_rows": [strict.translate(unit.REFLECT), strict],
        "depth52_parents": list(parents),
        "depth52_strict_degree54": parents[parent][DEGREE],
        "depth52_parent_gap_degree54": parent_gap,
        "side_prepend_cost_degree54": side_cost,
        "center_prepend_cost_degree54": 4 * side_cost,
        "degree54_classes": classes,
        "degree55_winning_tie_gap": next_gap,
        "signed_order_ending1": order,
        "pairwise_gaps_higher_minus_lower": pairs,
        "critical_Y27_low_to_high": phase,
        "ending1_jets_degree55": {rows: children[rows][0] for rows in order},
    }


def certify(prior, polynomial, exact):
    inherited = prior["uniform_bound"]
    assert CUTOFF == Q(inherited["domain"]["eta_max"])
    assert CUTOFF <= RADIUS / 2 and 31 * CUTOFF < Q(1, 2)
    assert 1 + 31 * RADIUS < 2
    rank_table = json.loads((UNIFORM / "c52-ranks.json").read_bytes())["ranks"]
    for length, groups in ((52, prior["exact_rank"]["degree53_classes"]), (53, exact["degree54_classes"])):
        rank_table[str(length)] = {
            "winners_ending1": [rows for rows in groups[0]["rows"] if rows.endswith("1")],
            "positive_gaps": [group["gap"] for group in groups[1:]],
        }
    margins = []
    for length in range(2, DEPTH + 1):
        preceding = ["1"] if length == 2 else rank_table[str(length-1)]["winners_ending1"]
        reference = unit.strict_at(length)
        data = rank_table[str(length)]
        assert reference[1:] in preceding and reference in data["winners_ending1"]
        assert all(rows[1:] == reference[2:] for rows in preceding)
        gap = min(map(Q, data["positive_gaps"]))
        taylor = 128 * 31**(length-2) * CUTOFF / RADIUS**2
        restore = 64 * 31**length * CUTOFF if length < DEPTH else 0
        ratio = (taylor + restore) / gap
        assert ratio < Q(1, 2)
        margins.append({"length": length, "degree": length+1, "gap": gap,
                        "error": taylor + restore, "error_over_gap_at_cutoff": ratio})
    worst = max(margins, key=lambda item: item["error_over_gap_at_cutoff"])
    assert worst["length"] == DEPTH and worst["error_over_gap_at_cutoff"] == Q(512, 15717)

    bounds.analytic_box(DEPTH)
    caps, norm = bounds.physical_box(DEPTH, polynomial)
    assert caps == inherited["rounded_physical_derivative_enclosures"]
    assert ((1 + 2*unit.BOX) / Q(189, 200))**2 < 2
    pin = unit.BASE / "inputs/pinned.lean"
    assert digest(pin) == inherited["pinned_source_sha256"]
    with chdir(unit.BASE):
        graph = runpy.run_path("bounds.py")["native"](exact["strict_rows"])
    assert graph["states"] == 576 and graph["addressed_transitions"] == 36864
    assert graph["signed_incompatible_checks"] == 1136
    for lift in graph["reflected_lifts"]:
        assert list(map(str, lift["pullback_matrix"])) == inherited["native_graph"]["selected"]["pullback_matrix"]
    return {
        "domain": inherited["domain"], "reference_depth": DEPTH,
        "pinned_commit": inherited["pinned_commit"], "pinned_source_sha256": digest(pin),
        "remainder_exponent": DEGREE+1, "K54_formula": "9*3^53+6*2^880",
        "K54": 9*3**DEPTH + 6*RADIUS**(-(DEGREE+1)),
        "physical_transfer_constant": 9*3**DEPTH,
        "critical_taylor_constant": 6*RADIUS**(-(DEGREE+1)),
        "complex_radius": RADIUS, "rank_margins": margins,
        "largest_pruning_error_over_gap": worst,
        "rounded_physical_derivative_enclosures": caps, "polynomial_norm_at_2m29": norm,
        "native_graph": graph,
    }


def main():
    archive = UNIFORM / "coefficients.json"
    prior = json.loads(archive.read_bytes())
    polynomial, exact = extend(prior)
    uniform = certify(prior, polynomial, exact)
    sources = [archive, UNIFORM / "c52-ranks.json", Path(unit.__file__),
               Path(bounds.__file__), unit.ARITHMETIC, unit.BASE / "inputs/pinned.lean",
               unit.BASE / "inputs/interval.py", unit.BASE / "bounds.py"]
    print(json.dumps({
        "P54_low_to_high": polynomial, "C54": polynomial[-1],
        "C54_numerator": polynomial[-1].numerator,
        "C54_denominator_power_of_two": polynomial[-1].denominator.bit_length() - 1,
        "exact_rank": exact, "uniform_bound": uniform,
        "input_sha256": {str(path.relative_to(TARGET)): digest(path) for path in sources},
    }, default=str, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
