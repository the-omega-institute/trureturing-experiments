"""Derive and cross-check the Chapter 39 degree-58 partitions and phase."""

from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import runpy
import sys


INPUT = Path("/tmp/ch39-8453-evidence/sshx-r656-forward-models.3kzpVUKf")
POSITIVE = INPUT / "c57-positive"
AUDIT = INPUT / "c57-uniform-audit"
PROJECTIVE = POSITIVE / "inputs/c57-ranking/inputs/c56-uniform/inputs/exact_c46.py"
REFLECT = str.maketrans("01", "10")
DEPTH = 57
LOSS_DEGREE = 59
PHASE_DEGREE = 30

sys.path.insert(0, str(AUDIT))
from bounds_audit import BOX, EPS, interval_bounds
from jets import matched, stationary
from rank_audit import ETA, R


def read_json(path):
    return json.loads(path.read_text())


def rationals(sequence):
    return tuple(map(Q, sequence))


def first_gap(lower, upper):
    return next((i, hi - lo) for i, (lo, hi) in enumerate(zip(lower, upper, strict=True)) if hi != lo)


def separation(lower, upper, degree, gap, extension=False):
    common = next(i for i, (lo, hi) in enumerate(zip(reversed(lower), reversed(upper))) if lo != hi)
    assert degree >= common + 2 and gap > 0
    majorant = (32 if common == len(lower) - 1 else 64) * 31**common
    taylor = 2 * majorant * R**(common + 1 - degree)
    prepend = 64 * 31**len(lower) if extension else 0
    ratio = (taylor + prepend) * ETA / gap
    assert ratio < Q(1, 2)
    return dict(lower=lower, upper=upper, degree=degree, gap=gap, common_tail=common,
                error_over_gap_at_cutoff=ratio, taylor_bound=taylor, extension_bound=prepend)


def derive():
    positive = read_json(POSITIVE / "certificate.json")
    archived_loss = positive["loss"]
    audit = read_json(AUDIT / "ranking.json")
    p57 = rationals(audit["polynomial"])
    assert p57 == rationals(archived_loss["P57_low_to_high"])
    a = audit["winner"]
    parents = {rows: rationals(jet) for rows, jet in audit["frontier"].items()}
    survivors = sorted((rows for rows, jet in parents.items() if jet[:58] == p57), key=parents.get)
    b, = set(survivors) - {a}
    assert a == "10" * 27 + "21" and b == "0" + a[1:]
    assert parents[a][58] == Q(audit["C58"]) == Q(archived_loss["pure_C58"])

    projective = runpy.run_path(str(PROJECTIVE))
    branches, phase_targets = {}, {}
    for rows in (a, b, *(d + parent for parent in survivors for d in "012")):
        # A stationary inlet residual O(eta^31) suffices through degree 61.
        plus_loss, target = stationary(rows, 2 * PHASE_DEGREE, return_target=True)
        plus_y = ((1 + target) / (1 - target)).log()
        inlet, projective_y = projective["stationary"](rows, PHASE_DEGREE + 1)
        projective_loss = projective["propagate"](rows, inlet.resize(LOSS_DEGREE + 1))[1].values()
        assert projective_loss == plus_loss[:LOSS_DEGREE + 1] and projective_y == plus_y
        assert plus_loss[:58] == p57
        branches[rows] = projective_loss
        phase_targets[rows] = (plus_y, target)

    y, _ = phase_targets[a]
    assert all(phase == y for phase, _ in phase_targets.values())
    assert y[:30] == rationals(audit["y"]) == rationals(archived_loss["Y29_low_to_high"])
    assert y[:29] == rationals(archived_loss["Y28_low_to_high"])
    assert y[29] == Q(736839821802076641151737173897, 2**81)

    depth57 = {rows: jet for rows, jet in branches.items() if len(rows) == DEPTH}
    ordered = sorted(depth57, key=depth57.get)
    winner = ordered[0]
    minimum = depth57[winner]
    assert winner == "0" + a and ordered[1] == "1" + a
    assert minimum[58] == Q(archived_loss["equal_phase_physical_C58"])
    assert all(branches[parent][:59] == parents[parent] for parent in survivors)
    native_suffix = positive["native"]["rows"][-DEPTH:]
    assert native_suffix == winner

    classes = defaultdict(list)
    increments = {}
    for rows in ordered:
        classes[depth57[rows][58] - minimum[58]].append(rows)
        increments[rows] = depth57[rows][58] - parents[rows[1:]][58]
        assert increments[rows] == Q(4 if rows[0] == "2" else 1, 2**116)
    assert [(gap, len(group)) for gap, group in classes.items()] == [
        (0, 2), (Q(3, 2**116), 1), (Q(268435453, 2**112), 2),
        (Q(268435453, 2**112) + Q(3, 2**116), 1),
    ]
    partition = [dict(gap=gap, suffixes=group,
                      reflected_suffixes=[rows.translate(REFLECT) for rows in group],
                      count_with_reflections=2 * len(group)) for gap, group in classes.items()]

    frontier_pairs = [separation(lo, hi, *first_gap(depth57[lo], depth57[hi]))
                      for lo, hi in combinations(ordered, 2)]
    pruned = [separation(a, rows, *first_gap(parents[a], jet), extension=True)
              for rows, jet in parents.items() if rows not in survivors]
    assert len(pruned) == 4 and all(record["degree"] == 57 for record in pruned)
    earlier = max(Q(record["error_over_gap_at_cutoff"]) for record in audit["first_gaps"])
    max_ratio = max(earlier, *(record["error_over_gap_at_cutoff"] for record in frontier_pairs + pruned))

    # Match y in the independent U=1 chart and z in the plus-trace chart.
    # Since z=tanh(y/2), a shift in y at degree 29 changes z there by half.
    probes = []
    target = phase_targets[winner][1].resize(30)
    for label, offset in (("Y28", -y[29]), ("Y29", Q(0)), ("Y29_minus_eta29", Q(-1)),
                          ("Y29_plus_eta29", Q(1))):
        shifted_y = y[:29] + (y[29] + offset,)
        inlet, slope = projective["match_y"](winner, shifted_y, 30)
        assert not any(slope[:29]) and slope[29] == offset / 4
        projective_loss = projective["propagate"](winner, inlet.resize(59))[1].values()
        shifted_z = target + type(target)((0,) * 29 + (offset.numerator,),
                                         offset.denominator.bit_length())
        plus_loss = matched(winner, shifted_z, 58)
        assert plus_loss == projective_loss and plus_loss[:58] == p57
        assert plus_loss[58] - minimum[58] == offset**2 / 8
        probes.append(dict(target=label, offset_degree29=offset, loss_gap_degree58=offset**2 / 8))

    mixed = matched(winner, phase_targets[winner][1], LOSS_DEGREE,
                    (Q(1, 64), Q(3, 16), Q(1, 4)))
    assert mixed[:59] == minimum[:59] and mixed[59] - minimum[59] == Q(1, 2**118)
    reflected = winner.translate(REFLECT)
    inlet, reflected_y = projective["stationary"](reflected, PHASE_DEGREE + 1)
    assert reflected_y == y and projective["propagate"](reflected, inlet.resize(60))[1].values() == minimum

    p58 = minimum[:59]
    bounds = interval_bounds(p58)
    assert Q(3, 32) + 2 * DEPTH * R < Q(1, 8) and 2 * DEPTH * R < Q(1, 32)
    assert Q(3, 4) / (1 - (DEPTH - 1) * BOX) < Q(6, 7)
    assert EPS / 2 + DEPTH * BOX < EPS and 2 * DEPTH * BOX < Q(1, 2)
    assert 2 + 2 * DEPTH * BOX < 3

    input_files = [POSITIVE / "certificate.json", POSITIVE / "evidence.sha256", PROJECTIVE,
                   AUDIT / "ranking.json", AUDIT / "audit.sha256", AUDIT / "jets.py",
                   AUDIT / "rank_audit.py", AUDIT / "bounds_audit.py"]
    return dict(
        model_revision=positive["model_revision"], input_sha256={str(p): sha256(p.read_bytes()).hexdigest()
                                                                 for p in input_files},
        parents=dict(a=a, b=b, pure_C58=parents[a][58], competing_C58=parents[b][58]),
        P58_low_to_high=p58, C58=minimum[58], strict_reference=winner, strict_reflection=reflected,
        degree58_partition=partition, strict_order_ending1=ordered, loss_jets_through59=branches,
        prepended_degree58_increments=increments, Y30_low_to_high=y, first_new_phase_degree=29,
        Y29_coefficient=y[29], next_phase_degree30_coefficient=y[30], phase_controls=probes,
        degree58_phase_penalty="lambda^2/8 for y_end = Y29 + lambda*eta^29 with bounded lambda",
        physical=dict(archived_positive_tail=native_suffix, depth56_side_correction=Q(1, 2**116),
                      depth56_center_correction=Q(1, 2**114), depth57_side_correction=Q(1, 2**118),
                      depth57_equal_phase_error_bound=9 * 3**DEPTH),
        separation=dict(cutoff=ETA, complex_radius=R, earlier_pruning_count=len(audit["first_gaps"]),
                        first_losses_at_depth56=pruned, depth57_pairwise=frontier_pairs,
                        maximum_error_over_gap_at_cutoff=max_ratio),
        lower_bound=dict(inequality="D >= P58(eta) - (9*3^57 + 6*2^944)*eta^59 for both losses",
                         eta_max_included=ETA, polynomial_test_eta=bounds["polynomial_test_eta"],
                         polynomial_absolute_sum_at_test_eta=bounds["polynomial_absolute_sum_at_test_eta"],
                         Taylor_tail=6 * R**(-59)),
        independent_checks=dict(charts=["U=1 projective", "plus-block trace"],
                                stationary_suffix_count=len(branches), loss_degree_checked=LOSS_DEGREE,
                                phase_degree_checked=PHASE_DEGREE, matched_phase_probe_count=len(probes),
                                comparison="exact coefficient equality"),
    )


if __name__ == "__main__":
    print(json.dumps(derive(), default=str, allow_nan=False, indent=2))
