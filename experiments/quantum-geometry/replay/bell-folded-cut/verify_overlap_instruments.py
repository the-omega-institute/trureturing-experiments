"""Exact overlap checks using the merged #3440 lab matrix operations."""

import json
import runpy
import sys
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from types import SimpleNamespace


LAB_SHA256 = "51e061dd243c919e8e62ff3bdc26e5b97c95ad254dee7a60cd0a5775bc2c4a63"
A, B, S, T = 0, 32, 16, 48
OVERLAP = (A, B)
LEFT, RIGHT, UNION = (A, B, S), (B, A, T), (A, B, S, T)
SINGLET = "psi_minus"


def embed(matrix, source, target):
    """Act in the source site order and tensor identity at omitted sites."""
    assert len(set(source)) == len(source) and len(set(target)) == len(target)
    assert set(source) <= set(target) and len(matrix) == 2 ** len(source)
    omitted = tuple(site for site in target if site not in source)
    indices = []
    for bits in product((0, 1), repeat=len(target)):
        at = dict(zip(target, bits))
        index = sum(at[site] << shift for shift, site in enumerate(reversed(source)))
        indices.append((index, tuple(at[site] for site in omitted)))
    return tuple(
        tuple(matrix[i][j] if unused_row == unused_col else 0 for j, unused_col in indices)
        for i, unused_row in indices
    )


def pullback(lab, kraus, effect):
    # All coefficients are real, so conjugate transpose is transpose here.
    return lab.branch(lab.transpose(kraus), effect)


def stages(lab, sites, bell, flip_singlet=False):
    za = embed(lab.Z, (A,), sites)
    xb = embed(lab.X, (B,), sites)
    transport = lab.multiply(za, xb)
    dimension = len(transport)
    one = lab.identity(dimension)
    generic_effects = {label: embed(p, OVERLAP, sites) for label, p in bell.items()}
    assert transport == lab.multiply(xb, za)
    for gate in (za, xb, transport):
        assert pullback(lab, gate, one) == one
    analyzer = {
        label: lab.multiply(effect, lab.transpose(transport))
        for label, effect in generic_effects.items()
    }
    if flip_singlet:
        analyzer[SINGLET] = lab.multiply(za, analyzer[SINGLET])
    composed = {label: lab.multiply(kraus, transport) for label, kraus in analyzer.items()}
    for label, effect in generic_effects.items():
        assert pullback(lab, composed[label], one) == effect
        arrived_effect = lab.branch(transport, effect)
        assert pullback(lab, analyzer[label], one) == arrived_effect
    for family in (analyzer, composed):
        assert lab.add(*(pullback(lab, k, one) for k in family.values())) == one
    return (za, xb, transport), analyzer, composed


def verify_overlap(lab, bell, left, right, modified):
    mismatches = {stage: {label: [] for label in bell} for stage in ("analyzer", "composed")}
    for row, col in product(range(4), repeat=2):
        effect = lab.unit(4, row, col)
        in_left, in_right = (embed(effect, OVERLAP, sites) for sites in (LEFT, RIGHT))
        in_union = embed(effect, OVERLAP, UNION)
        assert embed(in_left, LEFT, UNION) == embed(in_right, RIGHT, UNION) == in_union
        for left_gate, right_gate in zip(left[0], right[0]):
            assert embed(pullback(lab, left_gate, in_left), LEFT, UNION) == embed(
                pullback(lab, right_gate, in_right), RIGHT, UNION
            )
        for stage, left_k, right_k, bad_k in zip(mismatches, left[1:], right[1:], modified[1:]):
            for label in bell:
                left_effect = embed(pullback(lab, left_k[label], in_left), LEFT, UNION)
                right_effect = embed(pullback(lab, right_k[label], in_right), RIGHT, UNION)
                bad_effect = embed(pullback(lab, bad_k[label], in_right), RIGHT, UNION)
                assert left_effect == right_effect
                if right_effect != bad_effect:
                    mismatches[stage][label].append([row, col])
    for stage in mismatches:
        for label, entries in mismatches[stage].items():
            assert entries == ([[1, 2], [2, 1]] if label == SINGLET else [])
    return mismatches


def planar_records(lab):
    return {
        (x, y, a, b): lab.scale(Fraction(1, 4), lab.tensor(
            lab.sign_effect(lab.SETTINGS_A[x], a), lab.sign_effect(lab.SETTINGS_B[y], b)
        ))
        for x, y, a, b in product(range(2), range(2), (-1, 1), (-1, 1))
    }


def verify_witness(lab, bell, good, bad):
    p = bell[SINGLET]
    good_k, bad_k = good[SINGLET], bad[SINGLET]
    assert lab.branch(bad_k, p) == bell["psi_plus"]
    assert pullback(lab, good_k, p) == p
    assert pullback(lab, bad_k, p) == lab.scale(0, p)

    # The spectator state may be entangled. The mixed probe has all four labels.
    spectator = bell["phi_plus"]
    good_k, bad_k = (embed(k, OVERLAP, UNION) for k in (good_k, bad_k))
    sharp = embed(p, OVERLAP, UNION)
    pure = lab.tensor(p, spectator)
    mixed = lab.tensor(lab.scale(Fraction(1, 4), lab.identity(4)), spectator)
    outputs = [lab.branch(k, mixed) for k in (good_k, bad_k)]
    sharp_pure = [lab.pairing(sharp, lab.branch(k, pure)) for k in (good_k, bad_k)]
    sharp_mixed = [lab.pairing(sharp, output) for output in outputs]
    assert sharp_pure == [1, 0] and sharp_mixed == [Fraction(1, 4), 0]
    records = planar_records(lab)
    assert len(records) == 16 and lab.add(*records.values()) == lab.identity(4)
    distributions = [
        {r: lab.pairing(embed(effect, OVERLAP, UNION), output) for r, effect in records.items()}
        for output in outputs
    ]
    assert [sum(law.values()) for law in distributions] == [Fraction(1, 4)] * 2
    for wing, setting, sign in product((0, 1), range(2), (-1, 1)):
        marginals = [sum(mass for r, mass in law.items() if (r[wing], r[wing + 2]) == (setting, sign))
                     for law in distributions]
        assert marginals == [Fraction(1, 16)] * 2
    record = (1, 0, 1, 1)  # Original, unflipped #3445 outcome labels.
    planar_joint = [law[record] for law in distributions]
    assert planar_joint == [Fraction(1, 320), Fraction(9, 320)]
    return {
        "input_for_uniform_labels": "(I_AB/4) tensor P_phi_plus on S,T",
        "bell_label_marginals_for_uniform_probe": ["1/4"] * 4,
        "pure_probe_input": "P_psi_minus on A,B tensor P_phi_plus on S,T",
        "sharp_joint_singlet_for_pure_probe": list(map(str, sharp_pure)),
        "sharp_joint_singlet_for_uniform_probe": list(map(str, sharp_mixed)),
        "planar_record_for_uniform_probe": list(record),
        "planar_record_and_singlet_label_joint_for_uniform_probe": list(map(str, planar_joint)),
        "planar_single_wing_marginal_checks_in_singlet_branch": 8,
    }


def main():
    if sys.flags.optimize or len(sys.argv) != 2:
        raise SystemExit("Run without optimization: python3 -IBS verify_overlap_instruments.py verify_bell_cut.py")
    source = Path(sys.argv[1])
    if sha256(source.read_bytes()).hexdigest() != LAB_SHA256:
        raise SystemExit("The #3440 checker digest does not match the merged source.")
    lab = SimpleNamespace(**runpy.run_path(str(source)))
    bell, _ = lab.pair_and_records()
    left, right, union = (stages(lab, sites, bell) for sites in (LEFT, RIGHT, UNION))
    modified = stages(lab, RIGHT, bell, flip_singlet=True)
    for sites, chart in ((LEFT, left), (RIGHT, right)):
        for local, common in zip(chart[0], union[0]):
            assert embed(local, sites, UNION) == common
        for local, common in zip(chart[1:], union[1:]):
            for label in bell:
                assert embed(local[label], sites, UNION) == common[label]

    mismatches = verify_overlap(lab, bell, left, right, modified)
    _, good_analyzer_ab, good_ab = stages(lab, OVERLAP, bell)
    _, bad_analyzer_ab, bad_ab = stages(lab, OVERLAP, bell, flip_singlet=True)
    uniform_ab = lab.scale(Fraction(1, 4), lab.identity(4))
    for label in bell:
        for ab, chart in ((good_analyzer_ab, right[1]), (good_ab, right[2]),
                          (bad_analyzer_ab, modified[1]), (bad_ab, modified[2])):
            assert embed(ab[label], OVERLAP, RIGHT) == chart[label]
        assert good_ab[label] == bell[label]
        for k in (good_ab[label], bad_ab[label]):
            assert lab.pairing(lab.identity(4), lab.branch(k, uniform_ab)) == Fraction(1, 4)
    for site, row, col in product(OVERLAP, range(2), range(2)):
        local_obs = embed(lab.unit(2, row, col), (site,), OVERLAP)
        for label in bell:
            assert pullback(lab, good_ab[label], local_obs) == pullback(lab, bad_ab[label], local_obs)

    print(json.dumps({
        "lab_source_sha256": LAB_SHA256,
        "site_orders": {"left": LEFT, "right": RIGHT, "overlap": OVERLAP, "union": UNION},
        "bell_label_order": list(bell),
        "release_order_commutation": True,
        "compatible_overlap_matrix_unit_checks_per_branch_per_stage": 16,
        "compatible_union_kraus_restrictions_checked_in_both_charts": True,
        "branch_unit_effects_equal_at_analyzer_and_root": len(bell),
        "bad_overlap_matrix_unit_mismatches_zero_based": mismatches,
        "composed_single_wing_matrix_unit_checks": 2 * 4 * len(bell),
        "witness": verify_witness(lab, bell, good_ab, bad_ab),
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
