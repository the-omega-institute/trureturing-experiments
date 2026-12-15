"""Reproduce the degree-56 Pell ranking and physical corrections exactly."""
from contextlib import chdir
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
import json
from pathlib import Path
import runpy
import sys

ROOT = Path("/tmp/ch39-8453-evidence")
PRIOR = ROOT / "sshx-r652-frontier-reconcile.XHR4eBxz"
RECOVERY = PRIOR / "c55-proof-recovery"
COLLISION = PRIOR / "c55-collision-structure"
UNIFORM = ROOT / "sshx-r648-sharp-coherent-and-pell.tWNxh1TJ/pell-c52-uniform"
RADIUS = Q(1, 2**16)
CUTOFF = Q(1, 2**30 * 54**2 * 124**54)

sys.dont_write_bytecode = True
sys.path[:0] = [str(RECOVERY), str(COLLISION), str(UNIFORM)]
import derive_c55 as trace
from structure import REFLECT, alternating_gap, leading_classes, same_minus_opposite, strict
from uniform import analytic_box, physical_box
from exact import BASE


@cache
def critical(rows, degree=56):
    # The inlet Hessian is 4. Order 29 stationarity makes the loss exact
    # through degree 57 and the critical terminal phase exact through 28.
    size = max(29, degree // 2 + 1)
    inlet = trace.Series.constant(0, 1)
    while len(inlet.coefficients) < size:
        inlet = inlet.resize(min(size, 2 * len(inlet.coefficients)))
        _, loss = trace.differentiate(rows, inlet)
        assert loss.curvature.values()[0] == 4
        inlet -= loss.slope / loss.curvature
    terminal, loss = trace.differentiate(rows, inlet)
    assert not any(loss.slope.values()) and terminal.slope.values()[0] == 2
    one = trace.Series.constant(1, size)
    phase = ((one + terminal.value) / (one - terminal.value)).log_unit()
    return trace.walk(rows, inlet.resize(degree+1))[1].values(), terminal.value, phase


def first_gap(higher, lower):
    return next((i, hi-lo) for i, (hi, lo) in enumerate(zip(higher, lower, strict=True)) if hi != lo)


def matched_loss(rows, target, degree, masses=None):
    size = len(target.coefficients)
    inlet = trace.Series.constant(0, 1)
    while len(inlet.coefficients) < size:
        inlet = inlet.resize(min(size, 2 * len(inlet.coefficients)))
        terminal, _ = trace.differentiate(rows, inlet, masses)
        assert terminal.slope.values()[0] == 2
        inlet += (target.resize(len(inlet.coefficients)) - terminal.value) / terminal.slope
    reached, _ = trace.walk(rows, inlet, masses)
    assert reached.values() == target.values()
    return trace.walk(rows, inlet.resize(degree+1), masses)[1].values()


def check_inputs():
    # Read the published records and pinned exact inputs directly.
    witness_record = RECOVERY / "runner-result.ready.json"
    rank_record = COLLISION / "envelope.ready.json"
    input_paths = [
        witness_record, rank_record, RECOVERY / "PROOF.md", COLLISION / "PROOF.md",
        RECOVERY / "derive_c55.py", RECOVERY / "replay_evidence.py", COLLISION / "structure.py",
        trace.MODEL / "pinned.lean", trace.MODEL / "u1_chart.py", trace.MODEL / "r623_audit.py",
        UNIFORM / "uniform.py", UNIFORM / "exact.py", BASE / "inputs/interval.py",
        BASE / "bounds.py", BASE / "inputs/pinned.lean",
    ]
    witness = json.loads(witness_record.read_bytes())["conclusion"]
    rank = json.loads(rank_record.read_bytes())["conclusion"]
    return witness, rank, {str(path): sha256(path.read_bytes()).hexdigest() for path in input_paths}


def check_frontier(witness, rank):
    parent = strict(54)
    other = "0" + parent[1:]
    winning = strict(55)
    parent_jets = {rows: critical(rows)[0] for rows in (parent, other)}
    base = parent_jets[parent]
    other_jet = parent_jets[other]
    assert first_gap(other_jet, base) == (56, alternating_gap(51)) == (56, Q(134217725, 2**108))
    assert other == trace.SUFFIX
    assert base[55] == Q(witness["dependent_results"]["C55"])
    rank_poly = rank["dependent_results"]["uniform_bound"]["P55_low_to_high"]
    assert base[:56] == tuple(map(Q, rank_poly))

    classes = leading_classes(55)
    expected_order = ["0"+parent, "1"+parent, "2"+parent, "1"+other, "0"+other, "2"+other]
    loss, _, phase = critical(winning, 57)
    jets = {rows: critical(rows, 57)[0] for rows in expected_order}
    assert sorted(jets, key=jets.get) == expected_order
    assert winning == expected_order[0]
    assert all(jet[:56] == base[:56] for jet in jets.values())
    assert all(jet[56]-loss[56] == classes[rows] for rows, jet in jets.items())
    assert all(jet[56]-parent_jets[rows[1:]][56] == Q(4 if rows[0] == "2" else 1, 2**112)
               for rows, jet in jets.items())
    assert all(critical(rows, 57)[2] == phase for rows in expected_order)
    assert all(critical(rows.translate(REFLECT), 57)[::2] == (jets[rows], phase)
               for rows in expected_order)
    assert phase[27] == Q(witness["dependent_results"]["phase"]["Y27_coefficient"])

    pairs = [(expected_order[0], expected_order[1]), (expected_order[3], expected_order[4])]
    splits = []
    for better, worse in pairs:
        gap = same_minus_opposite(better[1:])
        assert first_gap(jets[worse], jets[better]) == (57, gap) and gap > 0
        splits.append({"lower": better, "higher": worse, "degree": 57, "gap": gap})
    return dict(parent=parent, alternate_parent=other, parent_C56={p: j[56] for p, j in parent_jets.items()},
                parent_gap=other_jet[56]-base[56], winner=winning,
                rows=[dict(rows=s, reflection=s.translate(REFLECT), gap=classes[s],
                           C56=jets[s][56], C57=jets[s][57]) for s in expected_order],
                degree57_splits=splits, P56_low_to_high=loss[:57], Y28_low_to_high=phase)


def check_physical(frontier, witness):
    # At common terminal phase, a unit b coefficient survives all rows.
    result = {}
    for depth, rows in ((54, frontier["parent"]), (55, frontier["winner"])):
        degree = depth + 2
        loss, target, phase = critical(rows, degree)
        mass_gain = Q(1, 4**(depth-1))
        probes = {}
        for masses in ((1, 0, 0), (0, 1, 0), (0, 1, 1), (1, 1, 1)):
            delta = matched_loss(rows, target, degree, masses)
            gap = mass_gain*masses[0]
            assert delta[:degree] == loss[:degree] and delta[degree]-loss[degree] == gap
            probes[str(masses)] = gap
        if depth == 54:
            offsets = {"minus_unit_offset": -1, "plus_unit_offset": 1}
            phase_probes = {}
            for label, offset in offsets.items():
                # dy/dz=2 at eta=0, so only the top z coefficient moves.
                extra_shift = max(target.shift, 1)
                altered = [c << (extra_shift-target.shift) for c in target.coefficients]
                altered[28] += offset << (extra_shift-1)
                delta = matched_loss(rows, trace.Series(tuple(altered), extra_shift), degree)
                excess = Q(offset**2, 8)
                assert delta[:degree] == loss[:degree] and delta[degree]-loss[degree] == excess
                phase_probes[label] = excess
            result["phase_probes"] = phase_probes
            result["omitted_Y28_excess"] = phase[28]**2/8
        result[f"depth{depth}_mass_probes"] = probes

    # Extend the archived compatible attachment by one period of [8].
    native = trace.r623_audit.Native((trace.MODEL / "pinned.lean").read_text())
    old = bytes(witness["dependent_results"]["attachment_addresses_zero_based"])
    new = old[:-2] + bytes([8, 8]) + old[-2:]
    terminal, old_rows = native.trace(old, trace.r623_audit.I2)
    end, new_rows = native.trace(new, trace.r623_audit.I2)
    assert old_rows == witness["dependent_results"]["attachment_rows"]
    assert terminal == end
    assert trace.r623_audit.congruence(end, native.reader) == tuple(4*x for x in native.reader)
    assert old_rows[-55:] == "0" + frontier["alternate_parent"]
    assert new_rows[-55:] == frontier["winner"] and new_rows[-56] == "0"
    v = Q(1, 2**112)
    assert critical(old_rows[-55:])[0][56] == frontier["parent_C56"][frontier["alternate_parent"]]+v
    assert critical(new_rows[-55:])[0][56] == frontier["P56_low_to_high"][-1]
    result.update(old_55_rows=old_rows[-55:], old_attachment_C56=critical(old_rows[-55:])[0][56],
                  new_attachment_rows=new_rows, new_attachment_addresses=list(new),
                  pullback="+B", side_prepend_correction=v,
                  depth54_mass_weight=Q(1, 2**106), depth55_mass_weight=Q(1, 2**108),
                  new_attachment_degree57_mass_correction=Q(1, 2**114))
    return result


def check_bounds(frontier):
    assert CUTOFF < Q(1, 2**29) < RADIUS/2 and 31*CUTOFF < Q(1, 2)
    analytic_box(55)
    caps, norm = physical_box(55, frontier["P56_low_to_high"])
    assert ((1+Q(2, 2**19))/Q(189, 200))**2 < 2
    ratios = {}
    for r in range(2, 56):
        base = {2: Q(1, 128), 3: Q(3, 256), 4: Q(3, 1024)}
        gap = base[r] if r in base else min(g for g in leading_classes(r).values() if g > 0)
        taylor = 128*31**(r-2)/RADIUS**2
        extension = 64*31**r if r < 55 else 0
        ratios[str(r)] = (taylor+extension)*CUTOFF/gap
    assert max(ratios.values()) == ratios["55"] < Q(1, 2)
    tie_ratios = [64*31**54*CUTOFF/(RADIUS**2 * split["gap"]) for split in frontier["degree57_splits"]]
    assert max(tie_ratios) < Q(1, 2)
    winner = frontier["winner"]
    with chdir(BASE):
        native = runpy.run_path("bounds.py")["native"]([winner, winner.translate(REFLECT)])
    assert (native["states"], native["addressed_transitions"], native["signed_incompatible_checks"]) == (
        576, 36864, 1136)
    return dict(eta_max=CUTOFF, cutoff_formula="1/(2^30*54^2*124^54)",
                ranking_error_over_gap=ratios, final_tie_error_over_gap=tie_ratios,
                poly_norm_at_2m29=norm, physical_caps=caps, remainder_degree=57,
                K56=9*3**55+6*2**912, K56_formula="9*3^55+6*2^912", native=native)


def main():
    witness, rank, hashes = check_inputs()
    frontier = check_frontier(witness, rank)
    physical = check_physical(frontier, witness)
    bounds = check_bounds(frontier)
    print(json.dumps(dict(frontier=frontier, physical=physical, all_word=bounds, input_sha256=hashes),
                     default=str, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
