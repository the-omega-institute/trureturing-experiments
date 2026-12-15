"""Recompute the degree-57 suffix split and its physical correction exactly."""

from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

import unit_trace
from r623_audit import I2, Native, lag

HERE = Path(__file__).resolve().parent
INPUTS = HERE / "inputs"
PRIOR = INPUTS / "c56-uniform"
sys.path.insert(0, str(PRIOR))
from native_gates import doubled_literals, pull, scale, times
from ranking import CUTOFF, RADIUS, REFLECT, common_tail, critical, separation
from verify import BOX, EPS, analytic_constants, physical_constants

DEPTH = 56
PINNED_HASH = "5f36daf71d2d4159c4a7863e8293ce9ccf014599f52e733def01335cb22fc2f7"
REVISION = "33b070763fe518b562f133e8d4abe9b2ea54f734"


def check_jets(rows):
    loss, phase = critical(rows, 58)
    alternate_loss, alternate_phase, _ = unit_trace.critical(rows, 58)
    assert (alternate_loss, alternate_phase) == (loss, phase), rows
    return loss, phase


def suffix_calculation(prior):
    parent = prior["ranking"]
    strict_parent = parent["strict_reference"]
    parents = parent["ranks"]["55"]["survivors"]
    assert strict_parent == "0" + "10"*26 + "21"
    assert parents == [strict_parent, "1"+strict_parent[1:]]
    for rows, archived in parent["depth55_jets_degree57"].items():
        loss, phase = check_jets(rows)
        assert loss[:58] == tuple(map(Q, archived))
        assert phase[:29] == tuple(map(Q, parent["Y28_low_to_high"]))

    rows_by_jet = {}
    parents_jets = {rows: check_jets(rows)[0] for rows in parents}
    phase_set = set()
    for suffix in parents:
        for prepend in "012":
            rows = prepend + suffix
            loss, phase = check_jets(rows)
            assert check_jets(rows.translate(REFLECT)) == (loss, phase)
            assert loss[:57] == tuple(map(Q, parent["P56_low_to_high"]))
            assert loss[57] - parents_jets[suffix][57] == Q(4 if prepend == "2" else 1, 2**114)
            rows_by_jet[rows] = loss
            phase_set.add(phase)
    phase, = phase_set
    order = sorted(rows_by_jet, key=rows_by_jet.__getitem__)
    s = strict_parent[1:]
    assert order == [prefix+s for prefix in ("10", "00", "20", "01", "11", "21")]
    winner = order[0]
    best = rows_by_jet[winner]
    assert best[57] == Q(293321892840666590942588660561428363556539750497189673762795201958333, 2**167)
    assert phase[29] == Q(736839821802076641151737173897, 2**81)
    groups = defaultdict(list)
    increments = {}
    for rows in order:
        groups[rows_by_jet[rows][57]-best[57]].append(rows)
        increments[rows] = rows_by_jet[rows][57] - parents_jets[rows[1:]][57]
    side_gap = Q(167772157, 2**110)
    center_gap = Q(3, 2**114)
    assert list(groups) == [0, center_gap, side_gap, side_gap+center_gap]
    return dict(strict_reference=winner, strict_reflection=winner.translate(REFLECT),
                parents=parents, order_ending1=order, P57_low_to_high=best[:58],
                Y28_low_to_high=phase[:29], Y29_low_to_high=phase,
                depth56_degree57_classes=[
                    dict(gap=gap, ending1=group, reflected_count=2*len(group))
                    for gap, group in groups.items()],
                prepended_degree57_increments=increments, depth56_jets_degree58=rows_by_jet)


def error_certificate(lower, upper, degree, gap, extend):
    """Cauchy deviation of the gap after division by eta**degree."""
    depth = len(lower)
    tail = common_tail(lower, upper)
    assert tail >= depth-2 and tail+2 <= degree and gap > 0
    multiplier = 32 if tail == depth-1 else 64
    analytic_bound = multiplier*31**tail
    taylor_error = 2*analytic_bound*RADIUS**(tail+1-degree)
    extension_error = 64*31**depth if extend else 0
    ratio = (taylor_error+extension_error)*CUTOFF/gap
    assert ratio < Q(1, 2), (depth, lower, upper, ratio)
    return dict(lower=lower, upper=upper, depth=depth, degree=degree, gap=gap,
                common_tail=tail, taylor_error_coefficient=taylor_error,
                extension_error_coefficient=extension_error, error_over_gap_at_cutoff=ratio)


def rational_order(prior, frontier):
    analytic_constants()
    drift = 2*DEPTH*RADIUS
    assert Q(3, 32)+drift < Q(1, 8) and drift < Q(1, 32)
    assert 0 < CUTOFF < RADIUS/2 and 31*RADIUS < Q(1, 2)
    pruning = []
    for depth, record in prior["ranking"]["ranks"].items():
        depth = int(depth)
        for branch in record["branches"]:
            gap = Q(branch["gap"])
            if gap:
                pruning.append(error_certificate(record["winner"], branch["rows"], depth+1, gap, True))

    jets = frontier["depth56_jets_degree58"]
    pairs = []
    for lower, upper in combinations(frontier["order_ending1"], 2):
        degree, gap = separation(jets[upper], jets[lower])
        assert degree in (57,58)
        pairs.append(error_certificate(lower, upper, degree, gap, False))
    degree58 = [entry["gap"] for entry in pairs if entry["degree"] == 58]
    assert degree58 == [Q(268435453, 2**112), Q(939524081, 2**112)]
    peak = max(entry["error_over_gap_at_cutoff"] for entry in pruning+pairs)
    assert peak == Q(31, 34992)
    return dict(eta_min_excluded=0, eta_max_included=CUTOFF,
                eta_max_formula="1/(2^30*54^2*124^54)", complex_radius=RADIUS,
                maximum_error_over_gap_at_cutoff=peak,
                first_losses_depth2_to55=pruning, depth56_pairwise=pairs,
                guarantee="Each displayed loss gap is at least half its first nonzero coefficient times eta^degree.")


def attachments(frontier, prior, positive):
    pinned = PRIOR / "inputs/pinned.lean"
    assert sha256(pinned.read_bytes()).hexdigest() == PINNED_HASH
    source = pinned.read_text()
    native = Native(source)
    gates = doubled_literals(source.split("private def gateTable")[1].split("private theorem")[0])
    records = []
    for count in (52, 54):
        addresses = [0, 10] + [0]*3 + [8]*count + [1, 37]
        terminal, rows = native.trace(addresses)
        step = I2
        chronology = []
        for address, row in zip(addresses, rows, strict=True):
            raw = times(gates[address], step)
            assert all(entry % 2 == 0 for entry in raw)
            step = tuple(entry//2 for entry in raw)
            assert native.labels[step] == row
            chronology.append(dict(address=address, row=row, doubled_frame=step))
        assert step == terminal and pull(step, native.reader) == scale(4, native.reader)
        assert rows == "0"*5 + "10"*(count//2) + "21"
        suffix, preceding = rows[-DEPTH:], rows[-DEPTH-1]
        assert preceding == "0"
        records.append(dict(addresses=addresses, rows=rows, suffix=suffix, preceding_row=preceding,
                            lag=lag(rows), doubled_terminal_frame=terminal, pullback="+B",
                            chronology=chronology))

    old, new = records
    archived = prior["native"]["attachments"][1]
    assert old["addresses"] == archived["addresses"] == positive["native"]["addresses"]
    assert old["rows"] == archived["rows"] == positive["native"]["rows"]
    assert list(old["doubled_terminal_frame"]) == archived["terminal_doubled_frame"]
    assert old["doubled_terminal_frame"] == new["doubled_terminal_frame"]
    assert old["suffix"] == frontier["order_ending1"][1]
    assert new["suffix"] == frontier["strict_reference"]
    return dict(archived_degree56_attachment=old, strict_degree57_attachment=new)


def physical_corrections(frontier, native):
    winner = frontier["strict_reference"]
    pure, phase, target = unit_trace.critical(winner, 58)
    gain = Q(1, 4**(DEPTH-1))
    mass_probes = []
    for masses in ((Q(1), Q(0), Q(0)), (Q(0), Q(1), Q(0)), (Q(0), Q(1), Q(1)),
                   (Q(1,64), Q(3,16), Q(1,4)), (Q(1,64), Q(3,16), -Q(1,4)),
                   (Q(1,16), Q(0), Q(0))):
        measured = unit_trace.matched_loss(winner, target, 58, masses)
        assert measured[:58] == pure[:58] and measured[58]-pure[58] == gain*masses[0]
        mass_probes.append(dict(scaled_inlet_b_q_T=masses, degree58_gap=gain*masses[0]))
    # A side or center immediately before a 56-row suffix realizes these
    # leading mass coefficients, now checked by exact pure prepends.
    physical_prepend_probes = {}
    for row in "012":
        loss = check_jets(row+winner)[0]
        expected = Q(4 if row == "2" else 1, 2**116)
        assert loss[:58] == pure[:58] and loss[58]-pure[58] == expected
        physical_prepend_probes[row] = expected
    assert native["strict_degree57_attachment"]["preceding_row"] == "0"

    phase_probes = []
    for offset in (-Q(1), Q(1), -phase[29]):
        coefficients = list(target.values())
        coefficients[29] += offset/2
        shift = max(c.denominator.bit_length()-1 for c in coefficients)
        altered = unit_trace.Series(tuple(int(c*2**shift) for c in coefficients), shift)
        measured = unit_trace.matched_loss(winner, altered, 58)
        assert measured[:58] == pure[:58] and measured[58]-pure[58] == offset**2/8
        phase_probes.append(dict(terminal_y_coefficient_offset_degree29=offset,
                                 degree58_excess=offset**2/8))

    return dict(depth55_matched_loss_weight=Q(1,4**54), depth56_matched_loss_weight=gain,
                depth55_preceding_side_correction_degree57=Q(1,2**114),
                depth56_preceding_side_correction_degree58=Q(1,2**116),
                depth56_preceding_center_correction_degree58=Q(1,2**114),
                degree58_mass_probes=mass_probes, physical_prepend_probes=physical_prepend_probes,
                degree58_phase_probes=phase_probes, degree58_pure_C58=pure[58],
                strict_attachment_matched_C58=pure[58]+Q(1,2**116))


def all_word(frontier, prior, positive):
    poly = frontier["P57_low_to_high"]
    caps = physical_constants(poly)
    assert Q(3,4) / (1-(DEPTH-1)*BOX) < Q(6,7)
    assert EPS/2+DEPTH*BOX < EPS and 2*DEPTH*BOX < Q(1,2)
    assert 2+2*DEPTH*BOX < 3
    report = prior["native"]
    assert (report["states"], report["addressed_transitions"], report["signed_incompatible_checks"]) == (
        576, 36864, 1136)
    assert tuple(map(Q, positive["loss"]["P56_low_to_high"])) == poly[:57]
    assert tuple(map(Q, positive["loss"]["Y28_low_to_high"])) == frontier["Y28_low_to_high"]
    assert positive["bank23"]["phase_tracking_order"] == 32
    assert positive["bank23"]["step_order_at_fixed_radius"] == 29
    assert Q(2,32)/(1-Q(1,32)**2) < Q(1,8)
    transfer = 9*3**DEPTH
    tail = 6*RADIUS**-58
    return dict(eta_min=0, eta_max=CUTOFF, degree=57, remainder_degree=58,
                losses=["1-S/(2*sqrt(2))", "1-abs(S)/(2*sqrt(2))"],
                word_domain="Every finite native word, including the empty word.",
                remainder_coefficient=transfer+tail, remainder_formula="9*3^56+6*2^928",
                physical_transfer_coefficient=transfer, critical_taylor_coefficient=tail,
                norm_gate_eta=caps["norm_test_eta"], polynomial_floor_norm=caps["polynomial_norm_at_test_eta"],
                phase_tracking_order=29,
                sharpness="The archived bank-23 selector with the 59-address attachment attains P57 + O(eta^58) as eta tends to zero.")


def main():
    prior = json.loads((PRIOR / "certificate.json").read_bytes())
    positive = json.loads((INPUTS / "c56-positive/certificate.json").read_bytes())
    frontier = suffix_calculation(prior)
    bounds = rational_order(prior, frontier)
    native = attachments(frontier, prior, positive)
    physical = physical_corrections(frontier, native)
    uniform = all_word(frontier, prior, positive)
    inputs = {str(path.relative_to(HERE)): sha256(path.read_bytes()).hexdigest()
              for path in sorted(INPUTS.rglob("*")) if path.is_file()}
    print(json.dumps(dict(model_revision=REVISION, suffix_ranking=frontier, rational_separation=bounds,
                          native_attachments=native, physical_corrections=physical,
                          all_word_bound=uniform, input_sha256=inputs),
                     default=str, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
