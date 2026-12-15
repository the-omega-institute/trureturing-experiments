"""Replay the portable C55 baseline and verify the exact C56 increment."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import os
import runpy
import subprocess
import sys

from native_gates import audit_native

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DEPTH = 55
DEGREE = 56
RADIUS = Q(1, 2**16)
CUTOFF = Q(1, 2**30 * 54**2 * 124**54)
NATIVE_KEYS = ("states", "addressed_transitions", "signed_incompatible_checks")


def read(path):
    return json.loads(path.read_bytes())


def vector(data, key):
    return tuple(map(Q, data[key]))


def vector_digest(values):
    return sha256(json.dumps(list(map(str, values)), separators=(",", ":")).encode()).hexdigest()


def replay(path, expected):
    env = dict(os.environ, LC_ALL="C", PYTHONHASHSEED="0", TZ="UTC")
    env.pop("PYTHONPATH", None)
    env.pop("PYTHONOPTIMIZE", None)
    run = subprocess.run([sys.executable, "-s", "-B", str(path)], env=env, cwd=ROOT,
                         stdin=subprocess.DEVNULL, capture_output=True, check=True)
    assert not run.stderr and run.stdout == expected.read_bytes(), path
    return json.loads(run.stdout)


def check_model(c55, c54, uniform, positive_record, uniform_record):
    model = positive_record["model"]
    word_bound = uniform_record["all_word_bound"]
    assert model["revision"] == uniform_record["model_revision"] == c55["pinned_revision"] == c54["pinned_commit"]
    assert model["seed"] == "w*w^T/10 with w=(2,1,1,-2)^T"
    assert word_bound["seed"] == "ww^T/10 for w=(2,1,1,-2)^T on the definite sheet"
    assert model["reader"] == "B=ZZ+ZX+XZ-XX" and word_bound["reader"] == model["reader"] + ", sheet-blind"
    assert model["retention"] == word_bound["common_retention"] == "1-eta"
    assert model["addresses"] == "64 native zero-based addresses"
    assert word_bound["word_domain"] == (
        "Every finite chronological word over zero-based native addresses 0 through 63, including the empty word, with no length cap"
    )
    assert c54["domain"]["word_lengths"] == "all finite, including zero"
    assert word_bound["losses"] == {"D_plus": "1-S/(2*sqrt(2))", "D_abs": "1-|S|/(2*sqrt(2))"}
    shared = uniform["input_sha256"]
    assert shared["inputs/pinned.lean"] == c55["pinned_source_sha256"] == c54["pinned_source_sha256"]
    assert shared["inputs/exact_c46.py"] == c55["shared_exact_arithmetic_sha256"]
    assert shared["inputs/interval.py"] == sha256(
        (ROOT / "degree54/inputs/bounds/inputs/interval.py").read_bytes()).hexdigest()
    assert shared["inputs/candidate/exact-c56.json"] == sha256((HERE / "inputs/split.json").read_bytes()).hexdigest()
    return {**model, "pinned_source_sha256": shared["inputs/pinned.lean"],
            "shared_exact_arithmetic_sha256": shared["inputs/exact_c46.py"],
            "common_interval_arithmetic_sha256": shared["inputs/interval.py"],
            "losses": word_bound["losses"]}


def check_frontier(unit, c55, rank, split):
    p55 = vector(c55, "P55_low_to_high")
    s, t = c55["strict_suffix"], c55["witness_suffix"]
    winner = unit.strict_at(DEPTH)
    assert winner == "0" + s and (s, t) == ("10"*26 + "21", "0" + s[1:])
    order = ["0"+s, "1"+s, "2"+s, "1"+t, "0"+t, "2"+t]
    assert rank["depth55_order_ending1"] == order
    assert rank["strict_reference"] == split["winner"] == winner
    assert rank["strict_reflection"] == winner.translate(unit.REFLECT)
    jets = {}
    phases = {}

    for rows in (s, t, *order, *(branch.translate(unit.REFLECT) for branch in order)):
        loss, phase = unit.critical(rows, DEGREE+1)
        inlet, projective_phase = unit.arithmetic["stationary"](rows, 29)
        projective_loss = unit.arithmetic["propagate"](rows, inlet.resize(58))[1].values()
        assert (loss, phase) == (projective_loss, projective_phase) and loss[:56] == p55
        jets[rows], phases[rows] = loss, phase

    gap = jets[t][56] - jets[s][56]
    assert gap == Q(c55["witness_gap_degree56"]) == unit.alternate_gap(51) == Q(134217725, 2**108)
    assert rank["parent_comparison"] == {"s": s, "t": t, "degree": 56, "gap": str(gap)}
    assert (split["parent"], split["alternate_parent"], Q(split["parent_gap"])) == (s, t, gap)
    assert split["parent_C56"] == {rows: str(jets[rows][56]) for rows in (s, t)}
    polynomial, phase = jets[winner][:57], phases[winner]
    assert sorted(order, key=jets.__getitem__) == order
    assert len(polynomial) == 57 and len(phase) == 29
    assert phase[:28] == vector(c55, "Y27_low_to_high")
    assert phase[-1] == Q(164976090449987497312577313701, 7*2**77)
    side = Q(1, 2**112)
    assert [jets[rows][56] - polynomial[56] for rows in order] == [0, 0, 3*side, gap, gap, gap+3*side]
    assert [record["rows"] for record in split["rows"]] == order

    for rows, record in zip(order, split["rows"], strict=True):
        mirror = rows.translate(unit.REFLECT)
        assert jets[rows] == jets[mirror] == vector(rank["depth55_jets_degree57"], rows)
        assert phases[rows] == phases[mirror] == phase
        assert record["reflection"] == mirror
        assert (Q(record["C56"]), Q(record["C57"])) == jets[rows][56:]
        assert Q(record["gap"]) == jets[rows][56] - polynomial[56]
        increment = jets[rows][56] - jets[rows[1:]][56]
        assert increment == Q(rank["prepend_increments"][rows]) == (4 if rows[0] == "2" else 1)*side

    pairs = []
    for lower, upper in combinations(order, 2):
        degree, margin = next((i, b-a) for i, (a, b) in
                              enumerate(zip(jets[lower], jets[upper], strict=True)) if a != b)
        assert degree in (56, 57) and margin > 0
        tail = len(os.path.commonprefix([lower[::-1], upper[::-1]]))
        assert tail >= degree-3
        factor = 128*31**53 if degree == 56 else 64*31**54
        ratio = factor*CUTOFF/(RADIUS**2*margin)
        assert ratio < Q(1, 2)
        pairs.append(dict(lower=lower, upper=upper, degree=degree, gap=str(margin), common_tail=tail,
                          error_over_gap=str(ratio)))
    assert pairs == rank["depth55_pairwise"]
    ties = [pair for pair in pairs if pair["degree"] == 57]
    assert [Q(pair["gap"]) for pair in ties] == [Q(167772157, 2**110), Q(704643057, 2**110)]
    assert [{"lower": p["lower"], "higher": p["upper"], "degree": 57, "gap": p["gap"]} for p in ties
            ] == split["degree57_splits"]
    return polynomial, phase, jets, pairs


def check_pruning(unit, bounds, c54_uniform, c55, rank, split, jets):
    records = rank["ranks"]
    prior = read(ROOT / "degree54/inputs/uniform/c52-ranks.json")["ranks"]
    old_margins = c54_uniform["uniform_bound"]["rank_margins"]
    assert len(old_margins) == 52 and list(map(int, records)) == list(range(2, 56))
    p56 = vector(rank, "P56_low_to_high")
    survivors = ["1"]
    reference = "1"
    worst = Q(0)
    for depth in range(2, DEPTH+1):
        key = str(depth)
        record = records[key]
        winner = record["winner"]
        assert winner == unit.strict_at(depth) and winner[1:] == reference
        assert vector(record, "polynomial") == p56[:depth+2]
        branches = {branch["rows"]: branch for branch in record["branches"]}
        assert set(branches) == {label + rows for rows in survivors for label in "012"}
        survivors = sorted(rows for rows, branch in branches.items() if not Q(branch["gap"]))
        assert survivors == sorted(record["survivors"]) and winner in survivors
        gaps = sorted({Q(branch["gap"]) for branch in branches.values()} - {Q(0)})
        if depth <= 51:
            assert gaps == sorted(vector(prior[key], "positive_gaps"))
            assert survivors == sorted(prior[key]["winners_ending1"])
        elif depth == 52:
            c52 = read(ROOT / "degree54/inputs/uniform/coefficients.json")
            inherited = {rows: Q(group["gap"]) for group in c52["exact_rank"]["degree53_classes"]
                         for rows in group["rows"] if rows.endswith("1")}
            assert inherited == {rows: Q(branch["gap"]) for rows, branch in branches.items()}
        else:
            if depth == 53:
                old = c54_uniform["exact_rank"]["ending1_jets_degree55"]
                local_jets = {rows: vector(old, rows) for rows in branches}
            elif depth == 54:
                local_jets = {rows: unit.critical(rows, 56)[0] for rows in branches}
            else:
                local_jets = jets
            assert all(Q(branch["gap"]) == local_jets[rows][depth+1] - local_jets[winner][depth+1]
                       for rows, branch in branches.items())
        if depth <= 53:
            assert min(gaps) == Q(old_margins[depth-2]["gap"])
        if depth == 54:
            assert min(gaps) == Q(c55["uniform_bound"]["worst_pruning_error_over_gap"]["gap"])
        taylor = 128*31**(depth-2)/RADIUS**2
        restore = 64*31**depth if depth < DEPTH else 0
        ratios = []
        for rows, branch in branches.items():
            tail = len(os.path.commonprefix([rows[::-1], winner[::-1]]))
            assert branch["common_tail"] == tail
            gap = Q(branch["gap"])
            if gap:
                assert tail >= depth-2 and gap > 0
            ratio = (taylor+restore)*CUTOFF/gap if gap else Q(0)
            assert ratio == Q(branch["error_over_gap"]) < Q(1, 2)
            ratios.append(ratio)
        assert max(ratios) == Q(split["ranking_error_over_gap"][key])
        worst = max(worst, *ratios)
        reference = winner
    assert worst == Q(2048, 67797)
    assert CUTOFF == bounds.cutoff(54) < Q(c55["uniform_bound"]["eta_max"])
    return worst


def check_physical(positive, native, c54_positive, uniform, split, s, t, p56, y28, bounds):
    from trace_chart import Series, differentiate, walk

    def matched(rows, target, degree, masses=None):
        inlet = Series.constant(0, 1)
        while len(inlet.coefficients) < len(target.coefficients):
            size = min(2*len(inlet.coefficients), len(target.coefficients))
            inlet = inlet.resize(size)
            reached, _ = differentiate(rows, inlet, masses)
            assert reached.slope.values()[0] == 2
            inlet += (target.resize(size) - reached.value)/reached.slope
        assert walk(rows, inlet, masses)[0].values() == target.values()
        return walk(rows, inlet.resize(degree+1), masses)[1].values()

    old, new = native["attachments"]
    evidence = positive["native"]
    baseline = c54_positive["native"]
    assert old["addresses"] == baseline["attachment_addresses"]
    assert old["rows"] == baseline["attachment_rows"] and old["suffix"] == "0"+t
    assert new["addresses"] == old["addresses"][:-2] + [8, 8] + old["addresses"][-2:]
    assert (new["addresses"], new["rows"], new["suffix"], tuple(new["terminal_doubled_frame"]),
            new["reader_pullback"]) == (
        evidence["addresses"], evidence["rows"], evidence["suffix"], tuple(evidence["doubled_frame"]),
        evidence["pullback"])
    assert new["addresses"] == split["new_attachment_addresses"] and new["rows"] == split["new_attachment_rows"]
    assert old["terminal_doubled_frame"] == new["terminal_doubled_frame"] == baseline["doubled_product"]
    assert old["reader_pullback"] == new["reader_pullback"] == split["pullback"] == "+B"
    assert new["suffix"] == "0"+s and new["rows"][-56] == "0"
    assert split["old_55_rows"] == old["suffix"]

    phase_probes = {}
    for rows in (s, new["suffix"]):
        depth = len(rows)
        degree = depth+2
        inlet = Series.constant(0, 1)
        while len(inlet.coefficients) < 29:
            inlet = inlet.resize(min(29, 2*len(inlet.coefficients)))
            _, loss = differentiate(rows, inlet)
            inlet -= loss.slope / loss.curvature
        terminal, loss = differentiate(rows, inlet)
        assert not any(loss.slope.values())
        target = terminal.value
        reference = walk(rows, inlet.resize(degree+1))[1].values()
        if depth == 55:
            assert reference[:57] == p56
        weight = Q(split[f"depth{depth}_mass_weight"])
        assert weight == Q(1, 4**(depth-1))
        for masses in ((1, 0, 0), (0, 1, 0), (0, 1, 1), (1, 1, 1)):
            probe = matched(rows, target, degree, masses)
            assert probe[:degree] == reference[:degree]
            assert probe[degree] - reference[degree] == weight*masses[0] == Q(
                split[f"depth{depth}_mass_probes"][str(masses)])
        if depth == 54:
            for label, offset in (("minus_unit_offset", -1), ("plus_unit_offset", 1)):
                shift = Series((0,)*28 + (offset,), 1)
                probe = matched(rows, target+shift, degree)
                assert probe[:degree] == reference[:degree]
                phase_probes[label] = str(probe[degree] - reference[degree])
            assert phase_probes == split["phase_probes"] == {"minus_unit_offset": "1/8", "plus_unit_offset": "1/8"}
    assert Q(split["omitted_Y28_excess"]) == y28[-1]**2/8

    bounds.analytic_box(DEPTH)
    rounded, norm = bounds.physical_box(DEPTH, p56)
    assert rounded == positive["loss"]["derivative_caps"] == uniform["physical"]["measured_caps_rounded_up"]
    assert Q(uniform["physical"]["polynomial_norm_at_test_eta"]) == norm
    assert Q(positive["loss"]["complex_radius"]) == Q(uniform["analytic"]["radius"]) == RADIUS
    box = Q(1, 2**19)
    assert Q(positive["loss"]["real_row_box_limit"]) == Q(uniform["physical"]["real_box_eta_max"]) == box
    assert Q(uniform["physical"]["short_word_ratio_bound"]) == Q(3, 4)/(1-(DEPTH-1)*box)
    assert tuple(Q(uniform["physical"][key]) for key in
                 ("incompatible_floor", "short_word_floor", "distant_phase_floor")) == (
        Q(1, 5), Q(1, 1000), Q(1, 2**30))
    assert Q(positive["loss"]["physical_error_constant"]) == uniform["physical"]["transfer_coefficient"] == 9*3**55
    assert Q(positive["loss"]["taylor_error_constant"]) == Q(uniform["analytic"]["tail_coefficient"]) == 6*2**912
    assert Q(positive["loss"]["curvature_upper_bound"]) < 1
    return {"attachment": new, "prior_attachment": old, "mass_probes": {
        "depth54": split["depth54_mass_probes"], "depth55": split["depth55_mass_probes"]},
        "phase_probes": phase_probes, "omitted_Y28_excess": split["omitted_Y28_excess"],
        "physical_derivative_enclosures": rounded}


def main():
    if not __debug__:
        raise SystemExit("Use Python with assertions enabled.")
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(ROOT / "degree54/inputs/positive"))
    c55 = replay(ROOT / "degree55/verify_c55.py", ROOT / "degree55/expected.json")
    positive = replay(HERE / "verify_positive.py", HERE / "inputs/positive.json")
    c54_positive = read(ROOT / "degree54/expected-positive.json")
    c54_uniform = read(ROOT / "degree54/expected-uniform.json")
    portable = runpy.run_path(str(ROOT / "degree54/check_c54.py"))
    unit, bounds = portable["unit"], portable["bounds"]
    uniform = read(HERE / "inputs/uniform.json")
    candidate = read(HERE / "inputs/split.json")
    positive_record = read(HERE / "inputs/positive-model.json")["conclusion"]
    uniform_record = read(HERE / "inputs/uniform-model.json")["conclusion"]
    model = check_model(c55, c54_uniform["uniform_bound"], uniform, positive_record, uniform_record)
    rank = uniform["ranking"]
    split = candidate["frontier"]
    p56, y28, jets, pairs = check_frontier(unit, c55, rank, split)
    p55 = vector(c55, "P55_low_to_high")
    assert p55 == p56[:56] and vector_digest(p55) == c55["P55_sha256"]
    assert p56[:55] == vector(c54_uniform, "P54_low_to_high") == vector(c54_positive["exact"], "P54_low_to_high")
    assert all(vector(data, "P56_low_to_high") == p56 for data in
               (rank, split, positive["loss"], positive_record["loss"], uniform_record["all_word_bound"]))
    assert all(vector(data, "Y28_low_to_high") == y28 for data in
               (rank, split, positive["loss"], positive_record["terminal_phase"]))
    assert y28[:28] == vector(c54_positive["exact"], "Y27_low_to_high")
    assert p56[-1] == Q(1009562959110155735772433223231972141748200098035491811826114410835, 2**164)
    assert Q(uniform_record["all_word_bound"]["C56"]) == Q(positive["loss"]["C56"]) == p56[-1]
    assert p56[-1] == Q(int(positive_record["loss"]["C56_numerator"]),
                        2**positive_record["loss"]["C56_denominator_power_of_two"])
    worst = check_pruning(unit, bounds, c54_uniform, c55, rank, candidate["all_word"], jets)
    word_bound = uniform["all_word"]
    assert word_bound == {key: uniform_record["all_word_bound"][key] for key in word_bound}
    assert Q(word_bound["eta_max"]) == Q(candidate["all_word"]["eta_max"]) == CUTOFF
    assert word_bound["eta_min"] == 0 and word_bound["remainder_degree"] == 57
    assert word_bound["K"] == candidate["all_word"]["K56"] == 9*3**55 + 6*2**912
    assert Q(word_bound["maximum_pruning_error_over_gap"]) == worst
    ties = [Q(pair["error_over_gap"]) for pair in pairs if pair["degree"] == 57]
    assert ties == list(map(Q, candidate["all_word"]["final_tie_error_over_gap"]))
    pinned = unit.BASE / "inputs/pinned.lean"
    assert sha256(pinned.read_bytes()).hexdigest() == model["pinned_source_sha256"]
    native = json.loads(json.dumps(audit_native(pinned, rank["strict_reference"]), default=str))
    assert native == uniform["native"]
    assert all(native[key] == c55["uniform_bound"]["native"][key] == candidate["all_word"]["native"][key]
               for key in NATIVE_KEYS)
    s, t = c55["strict_suffix"], c55["witness_suffix"]
    physical = check_physical(positive, native, c54_positive, uniform, candidate["physical"], s, t,
                              p56, y28, bounds)
    assert jets["0"+t][56] == Q(candidate["physical"]["old_attachment_C56"])
    assert jets["0"+t][56]-p56[-1] == Q(split["parent_gap"])
    assert Q(candidate["physical"]["side_prepend_correction"]) == Q(rank["prepend_increments"]["0"+t])
    assert Q(candidate["physical"]["new_attachment_degree57_mass_correction"]) == Q(1, 2**114)
    assert positive_record["loss"]["phase_penalty_order"] == 58
    assert positive_record["loss"]["physical_remainder_order"] == word_bound["remainder_degree"]
    receipt = {
        "model": model, "P56_low_to_high": p56, "P56_sha256": vector_digest(p56), "C56": p56[-1],
        "Y28_low_to_high": y28, "Y28_sha256": vector_digest(y28), "a28": y28[-1],
        "coefficient_comparison_counts": {"degree56": 57, "degree55_prefix": 56,
                                          "degree54_prefix": 55, "terminal_phase": 29},
        "replayed_byte_identically": ["degree54 positive", "degree54 uniform", "degree55", "degree56 positive"],
        "strict_reference": rank["strict_reference"], "strict_reflection": rank["strict_reflection"],
        "old_attachment_degree56_excess": jets["0"+t][56]-p56[-1],
        "depth55_pairwise": pairs,
        "uniform_bound": word_bound, "native": {key: native[key] for key in NATIVE_KEYS},
        "physical": physical,
        "positive_witness": {"score": "S>0", "duration": "n*eta<92/3",
                             "phase_error_order": 29, "phase_penalty_order": 58,
                             "loss_remainder_order": 57, "sufficient_defect_cutoff": "implicit",
                             "bank23": positive["bank23"]},
    }
    print(json.dumps(receipt, default=str, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
