"""Replay parity-dependent source selection on the sixteen-dimensional pair cut."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace


PINS = {
    "verify_bell_cut.py": "51e061dd243c919e8e62ff3bdc26e5b97c95ad254dee7a60cd0a5775bc2c4a63",
    "verify_detector_placement.py": "6d917330a9624591286930c11fdd33dcc2e4d43a6b2b06e540b399f95db41eea",
    "completed-selection-timing.replay.json": "40150709142d1c1d4c3984be0fec254169d627ed92e9d2f3d9a7e2e37797c4d3",
    "exclusive-reference-slots.replay.json": "f9ee7c97910551576ea97631c353ef5352e76adf9935856f04cee91dedaa8dd3",
    "joint-effect-coverage.replay.json": "38f5b75aae5aa2023d9bd75007480a0b2152cdc582f27d9262dc214037a57634",
}


def replay(directory):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    files = {name: (directory / name).read_bytes() for name in PINS}
    for name, contents in files.items():
        assert sha256(contents).hexdigest() == PINS[name], name
    lab = SimpleNamespace(**run_path(str(directory / "verify_bell_cut.py")))
    placement = run_path(str(directory / "verify_detector_placement.py"))
    bell, _ = lab.pair_and_records()
    identity4, identity16 = lab.identity(4), lab.identity(16)

    def complement(projection):
        return lab.add(lab.identity(len(projection)), lab.scale(-1, projection))

    def trace(matrix):
        return lab.pairing(lab.identity(len(matrix)), matrix)

    ab_effect, psi = lab.projector((0, 18, 1, 0)), bell["psi_plus"]
    ab_preparations = tuple(lab.projector(vector) for vector in (
        (1, 1, 0, 0), (0, 1, 0, 0), (1, 0, 0, 0),
    ))
    prefix_rates = tuple(lab.pairing(ab_effect, lab.branch(psi, state)) for state in ab_preparations)
    weight, even_rate, odd_rate = prefix_rates
    coverage = json.loads(files["joint-effect-coverage.replay.json"])
    assert weight == F(coverage["AB_masses_with_psi_plus"]["click"]) == F(361, 2600)
    assert 0 < even_rate == 2 * weight < 1 and odd_rate == 0

    even = lab.scale(F(1, 2), lab.add(identity4, lab.tensor(lab.X, lab.X)))
    odd = complement(even)
    even_cut, odd_cut = lab.tensor(identity4, even), lab.tensor(identity4, odd)
    assert lab.add(even_cut, odd_cut) == identity16
    assert lab.multiply(even_cut, odd_cut) == lab.scale(0, identity16)
    target = lab.tensor(bell["phi_plus"], identity4)
    negative = complement(target)
    target_kept, negative_kept = (lab.multiply(effect, even_cut) for effect in (target, negative))
    target_dark, negative_dark = (lab.multiply(effect, odd_cut) for effect in (target, negative))
    detector = lab.add(target_kept, negative_dark)
    for projection in (even_cut, odd_cut, target, negative, target_kept, negative_kept,
                       target_dark, negative_dark, detector):
        assert projection == lab.transpose(projection)
        assert lab.multiply(projection, projection) == projection
    ranks = tuple(int(trace(effect)) for effect in (target, negative, target_kept, negative_kept))
    assert ranks == (4, 12, 2, 6)
    assert tuple(trace(effect) for effect in (target_dark, negative_dark)) == (2, 6)
    error = lab.add(detector, lab.scale(-1, target))
    assert lab.multiply(error, error) == odd_cut

    def select(state):
        return lab.add(lab.scale(even_rate, lab.branch(even_cut, state)),
                       lab.scale(odd_rate, lab.branch(odd_cut, state)))

    positive_input = lab.scale(F(1, ranks[0]), target)
    negative_input = lab.scale(F(1, ranks[1]), negative)
    positive_test, negative_test = map(select, (positive_input, negative_input))
    eigenvalues = (even_rate / ranks[0], even_rate / ranks[1])
    assert positive_test == lab.scale(eigenvalues[0], target_kept)
    assert negative_test == lab.scale(eigenvalues[1], negative_kept)
    traces = tuple(map(trace, (positive_test, negative_test)))
    assert traces == (weight, weight)
    floors = (lab.pairing(target_dark, positive_test), lab.pairing(negative_dark, negative_test))
    assert floors == (0, 0)
    wrong = (lab.pairing(complement(detector), positive_test), lab.pairing(detector, negative_test))
    assert wrong == (0, 0)

    normalized_control = lab.scale(F(1, trace(even)), even)
    first_control = lab.matrix(2, lambda a, b: sum(normalized_control[2*a+i][2*b+i] for i in range(2)))
    second_control = lab.matrix(2, lambda a, b: sum(normalized_control[2*i+a][2*i+b] for i in range(2)))
    assert first_control == second_control == lab.scale(F(1, 2), lab.identity(2))

    rows = []
    for (label, sr), control in product(bell.items(), range(4)):
        probe = lab.tensor(sr, lab.unit(4, control, control))
        selected = select(probe)
        independent = lab.scale(weight, probe)
        actual = (trace(selected), lab.pairing(detector, selected), lab.pairing(complement(detector), selected))
        expected = (trace(independent), lab.pairing(target, independent), lab.pairing(negative, independent))
        assert actual == expected
        rows.append(dict(bell=label, control=format(control, "02b"), kept=actual[0],
                         click=actual[1], miss=actual[2]))
    diagnostics = {}
    for label, control in (("++", (1, 1, 1, 1)), ("+-", (1, -1, 1, -1))):
        probe = lab.tensor(bell["phi_plus"], lab.projector(control))
        diagnostics[label] = dict(independent=weight, conditioned=trace(select(probe)))
    assert diagnostics == {"++": {"independent": weight, "conditioned": even_rate},
                           "+-": {"independent": weight, "conditioned": 0}}

    slot, margin = (placement[name] for name in ("Slot", "leg_margin"))
    timing = json.loads(files["completed-selection-timing.replay.json"])
    supplied = json.loads(files["exclusive-reference-slots.replay.json"])["placements_site_start_finish"]
    ab, pair, matcher = (slot(*timing["accepted_order_site_start_finish"][key])
                         for key in ("AB", "pair", "matcher"))
    source, bob_reset, c_release = slot(16, -60, -59), slot(32, 5, 6), slot(16, 28, 29)
    pads = dict(
        source_to_bob_reset=margin(source, bob_reset),
        bob_reset_to_cut=margin(bob_reset, slot(32, 7, 7)),
        source_to_t_delivery=margin(source, slot(48, -26, -25)),
        source_to_r_delivery=margin(source, slot(24, -42, -41)),
        source_to_c_cut=margin(source, slot(16, 7, 7)),
        c_cut_to_release=margin(slot(16, 7, 7), c_release),
        c_release_to_pair=margin(c_release, pair),
        t_release_to_pair=margin(slot(*supplied["T_release"]), pair),
        ab_to_matcher=margin(ab, matcher),
        pair_to_matcher=margin(pair, matcher),
    )
    assert min(pads.values()) >= timing["required_padding_per_leg"] == 1
    assert margin(ab, pair) == -1 and timing["padded_serial_matcher_lower_bound"] == 66
    return dict(
        input_sha256=PINS, pair_cut_factor_order=("S", "R", "T", "C"),
        prefix_rates=dict(independent=weight, even=even_rate, odd=odd_rate),
        sector_ranks=dict(input=ranks[:2], selected=ranks[2:]), selected_traces=traces,
        full_sector_floors=floors, nonzero_selected_eigenvalues=eigenvalues, wrong_weights=wrong,
        single_control_marginals=(first_control, second_control), full_effect_distance=1,
        computational_probe_rows=rows, x_basis_diagnostics=diagnostics,
        source_site_start_finish=source, bob_reset_site_start_finish=bob_reset,
        c_release_site_start_finish=c_release, timing_margins=pads,
    )


if __name__ == "__main__":
    print(json.dumps(replay(Path(__file__).resolve().parent), default=str, indent=2))
