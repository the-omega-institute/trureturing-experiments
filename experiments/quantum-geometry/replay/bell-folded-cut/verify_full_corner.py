"""Exact full-corner laboratory on the accepted #3449 finite instrument."""

import json
import runpy
import subprocess
import sys
from fractions import Fraction
from hashlib import sha1, sha256
from itertools import product
from pathlib import Path
from types import SimpleNamespace


HEAD = "22bbadabc9af2b497cf4efeb7407439bc06ca51f"
MERGE = "9e005eda9f9927c0181340fb07d6556af9f56a06"
PINS = {
    "verify_bell_cut.py": (
        "51e061dd243c919e8e62ff3bdc26e5b97c95ad254dee7a60cd0a5775bc2c4a63",
        "3471d40fad8cd2be419b4eaedcc3daddc4120465",
    ),
    "verify_overlap_instruments.py": (
        "eea8752dbe5b94a88d62f4e784e0ee0f7696dda6ad0c4afd04185797bee579c6",
        "799732be04d2b9546f480fdd904780aeeecb3af8",
    ),
    "overlap-instruments.replay.json": (
        "d600a6a0968bce050f57b886f73d2b4836bac85a3859210d25eacf8d803f7ee6",
        "cb1e6505b2eaa59cea7457625cd75ec37df66b65",
    ),
    "exact.json": (
        "7ad40f305073c4e4d879e7f75065d95417aa7a771d9a455daeb00ba3f9d6dfca",
        "5ec8fcc4cf1c53609136551b9c2acfa32ca0c9c6",
    ),
}
UNITS = tuple(product(range(2), repeat=2))
SINGLET = "psi_minus"


def verified_sources():
    accepted = Path(__file__).resolve().parent
    files = {name: accepted / name for name in PINS}
    for name, (digest, blob) in PINS.items():
        contents = files[name].read_bytes()
        assert sha256(contents).hexdigest() == digest, name
        assert sha1(f"blob {len(contents)}\0".encode() + contents).hexdigest() == blob, name
    folded, overlap = (files[name] for name in ("verify_bell_cut.py", "verify_overlap_instruments.py"))
    for command, expected in (([folded], "exact.json"), ([overlap, folded], "overlap-instruments.replay.json")):
        actual = subprocess.check_output([sys.executable, "-IBS", *command], cwd=accepted)
        assert actual == files[expected].read_bytes(), expected
    return SimpleNamespace(**runpy.run_path(str(folded))), SimpleNamespace(**runpy.run_path(str(overlap)))


def apply(lab, family, value):
    return lab.add(*(lab.branch(operator, value) for operator in family))


def families(kraus, **changes):
    return {label: changes.get(label, (operator,)) for label, operator in kraus.items()}


def corner_data(lab, overlap, bell, sites, transport, instrument):
    one = lab.identity(8)
    zero = lab.scale(0, one)
    output_units = {
        label: {
            ij: overlap.embed(lab.tensor(projection, lab.unit(2, *ij)), (*overlap.OVERLAP, sites[-1]), sites)
            for ij in UNITS
        }
        for label, projection in bell.items()
    }
    input_units = {ij: lab.branch(transport, unit) for ij, unit in output_units[SINGLET].items()}
    input_projection = lab.add(input_units[0, 0], input_units[1, 1])
    choi, leakage, effects, retained, blocks = {}, {}, {}, {}, {}
    for label, family in instrument.items():
        frame = output_units[label]
        output_projection = lab.add(frame[0, 0], frame[1, 1])
        complement = lab.add(one, lab.scale(-1, output_projection))
        effects[label] = lab.add(*(overlap.pullback(lab, operator, one) for operator in family))
        residuals = [
            lab.multiply(complement, lab.multiply(operator, input_projection)) for operator in family
        ]
        leakage[label] = sum(value**2 for operator in residuals for row in operator for value in row)
        images = {ij: apply(lab, family, unit) for ij, unit in input_units.items()}
        blocks[label] = {
            ij: lab.matrix(2, lambda a, b: lab.pairing(frame[b, a], image))
            for ij, image in images.items()
        }
        # Output then input index order, J[(a,i),(b,j)] = Phi(E_ij)[a,b].
        choi[label] = lab.matrix(4, lambda r, c: blocks[label][r % 2, c % 2][r // 2][c // 2])
        retained[label] = lab.pairing(lab.identity(4), choi[label])
        unit_image = lab.add(images[0, 0], images[1, 1])
        assert lab.pairing(complement, unit_image) == leakage[label]
        assert lab.pairing(output_projection, unit_image) == retained[label]
        supported = all(lab.branch(output_projection, image) == image for image in images.values())
        assert supported == (leakage[label] == 0) == all(operator == zero for operator in residuals)
    assert lab.add(*effects.values()) == one
    assert sum(retained.values()) + sum(leakage.values()) == 2
    return SimpleNamespace(
        choi=choi, leakage=leakage, effects=effects, retained=retained, blocks=blocks,
        input_mixed=lab.scale(Fraction(1, 2), input_projection),
    )


def check_cut(lab, overlap, bell, transport_left, transport_right, left, right, flipped):
    left_sites, right_sites = overlap.LEFT, overlap.RIGHT
    embed = overlap.embed
    x_left = embed(lab.X, (overlap.A,), left_sites)
    left_singlet, right_singlet = left[SINGLET], right[SINGLET]
    fractions = Fraction(3, 5), Fraction(4, 5)
    left_family = families(left)
    right_family = families(right)
    split_right = families(right, psi_minus=tuple(lab.scale(weight, right_singlet) for weight in fractions))
    dephased_right = families(right, psi_minus=tuple(
        lab.multiply(embed(lab.unit(2, k, k), (overlap.T,), right_sites), right_singlet)
        for k in range(2)
    ))
    left_x = families(left, psi_minus=(
        lab.scale(fractions[0], left_singlet),
        lab.scale(fractions[1], lab.multiply(x_left, left_singlet)),
    ))
    right_z = families(right, psi_minus=(
        lab.scale(fractions[0], right_singlet),
        lab.scale(fractions[1], flipped[SINGLET]),
    ))
    instruments = {
        "accepted_left": (left_sites, transport_left, left_family),
        "accepted_right": (right_sites, transport_right, right_family),
        "split_right": (right_sites, transport_right, split_right),
        "dephased_right": (right_sites, transport_right, dephased_right),
        "accepted_flipped_right": (right_sites, transport_right, families(flipped)),
        "partial_x_left": (left_sites, transport_left, left_x),
        "partial_z_right": (right_sites, transport_right, right_z),
    }
    data = {name: corner_data(lab, overlap, bell, *model) for name, model in instruments.items()}
    good, right_good, split, dephased, full_flip, partial_x, partial_z = data.values()

    # All variants are complete and have the same ambient effect for every record.
    for name, (sites, _, _) in instruments.items():
        for label in bell:
            assert embed(data[name].effects[label], sites, overlap.UNION) == embed(
                good.effects[label], left_sites, overlap.UNION
            )

    identity_choi = lab.scale(2, bell["phi_plus"])
    assert good.choi[SINGLET] == identity_choi
    assert good.choi == right_good.choi == split.choi
    assert all(sum(case.leakage.values()) == 0 for case in (good, right_good, split, dephased))
    assert all(sum(case.retained.values()) == 2 for case in (good, right_good, split, dephased))
    assert good.choi.keys() == dephased.choi.keys()
    assert [label for label in bell if good.choi[label] != dephased.choi[label]] == [SINGLET]

    # The shared pullbacks are compared in the entire union input space.
    shared_checks = 0
    for label in bell:
        for i, j in product(range(4), repeat=2):
            effect = lab.unit(4, i, j)
            in_left = embed(effect, overlap.OVERLAP, left_sites)
            in_right = embed(effect, overlap.OVERLAP, right_sites)
            left_pullback = overlap.pullback(lab, left[label], in_left)
            dephased_pullback = lab.add(*(
                overlap.pullback(lab, k, in_right) for k in dephased_right[label]
            ))
            assert embed(left_pullback, left_sites, overlap.UNION) == embed(
                dephased_pullback, right_sites, overlap.UNION
            )
            shared_checks += 1

    assert all(good.blocks[SINGLET][k, k] == dephased.blocks[SINGLET][k, k] for k in range(2))
    assert dephased.choi[SINGLET] == lab.add(lab.unit(4, 0, 0), lab.unit(4, 3, 3))
    coherence = [case.choi[SINGLET][0][3] for case in (good, dephased)]
    plus = lab.projector((1, 1))
    plus_masses = []
    for case in (good, dephased):
        output = lab.add(*(lab.scale(plus[i][j], case.blocks[SINGLET][i, j]) for i, j in UNITS))
        plus_masses.append(lab.pairing(plus, output))
    reference_masses = [
        lab.pairing(bell["phi_plus"], lab.scale(Fraction(1, 2), case.choi[SINGLET]))
        for case in (good, dephased)
    ]
    assert coherence == [1, 0]
    assert plus_masses == reference_masses == [1, Fraction(1, 2)]

    assert full_flip.choi[SINGLET] == lab.scale(0, identity_choi)
    assert full_flip.leakage[SINGLET] == 2
    assert sum(full_flip.retained.values()) == 0
    assert partial_x.choi == partial_z.choi
    assert partial_x.choi[SINGLET] == lab.scale(Fraction(9, 25), identity_choi)
    assert partial_x.leakage[SINGLET] == partial_z.leakage[SINGLET] == Fraction(32, 25)
    assert sum(partial_x.retained.values()) == sum(partial_z.retained.values()) == Fraction(18, 25)
    assert all(partial_x.choi[label] == lab.scale(0, identity_choi) for label in bell if label != SINGLET)
    probe_masses = [
        lab.pairing(
            embed(bell["psi_plus"], overlap.OVERLAP, sites),
            apply(lab, family[SINGLET], case.input_mixed),
        )
        for sites, family, case in ((left_sites, left_x, partial_x), (right_sites, right_z, partial_z))
    ]
    assert probe_masses == [0, Fraction(16, 25)]

    return {
        "complete_ambient_instruments": list(instruments),
        "ambient_label_effects_equal_for_all_variants": list(bell),
        "accepted_and_split": {
            "compared_as": ["accepted_left", "accepted_right", "split_right"],
            "singlet_choi": identity_choi,
            "total_retained_trace": 2,
            "total_leakage_trace": 0,
            "full_corner_pass": True,
        },
        "spectator_dephasing": {
            "compared_as": ["accepted_left", "dephased_right"],
            "shared_pullbacks_equal": shared_checks,
            "shared_matrix_units_per_label": 16,
            "diagonal_sectors_equal": [0, 1],
            "total_leakage_trace": [0, 0],
            "coherence_entry_output_input_00_to_11": coherence,
            "spectator_plus_joint_masses": plus_masses,
            "spectator_reference_phi_plus_joint_masses": reference_masses,
            "full_corner_pass": False,
        },
        "accepted_full_flip": {
            "singlet_choi_equals_zero_branch": True,
            "total_retained_trace": 0,
            "singlet_leakage_trace": 2,
            "singlet_outside_code_joint_mass": 1,
        },
        "false_projected_pass": {
            "compared_as": ["partial_x_left", "partial_z_right"],
            "all_projected_labels_equal": True,
            "singlet_choi": partial_x.choi[SINGLET],
            "total_retained_trace": [sum(partial_x.retained.values()), sum(partial_z.retained.values())],
            "total_leakage_trace": [sum(partial_x.leakage.values()), sum(partial_z.leakage.values())],
            "singlet_outside_code_joint_mass": [
                partial_x.leakage[SINGLET] / 2, partial_z.leakage[SINGLET] / 2
            ],
            "singlet_and_psi_plus_joint_masses": probe_masses,
            "full_corner_pass": False,
        },
    }


def encode_fraction(value):
    if isinstance(value, Fraction):
        return int(value) if value.denominator == 1 else str(value)
    raise TypeError(f"Unsupported exact value {type(value)}")


def main():
    if sys.flags.optimize or len(sys.argv) != 1:
        raise SystemExit("Run without optimization: python3 -IBS verify_full_corner.py")
    lab, overlap = verified_sources()
    bell, _ = lab.pair_and_records()
    left = overlap.stages(lab, overlap.LEFT, bell)
    right = overlap.stages(lab, overlap.RIGHT, bell)
    flipped = overlap.stages(lab, overlap.RIGHT, bell, flip_singlet=True)
    output = {
        "accepted_experiment": {"number": 3449, "head": HEAD, "merge": MERGE},
        "accepted_replays_byte_equal": ["exact.json", "overlap-instruments.replay.json"],
        "verified_inputs": {
            name: {"sha256": digest, "git_blob_at_head_and_merge": blob}
            for name, (digest, blob) in PINS.items()
        },
        "input_rank": 2,
        "output_rank_per_label": 2,
        "site_orders": {"left": overlap.LEFT, "right": overlap.RIGHT, "union": overlap.UNION},
        "analyzer": check_cut(lab, overlap, bell, left[0][2], right[0][2], left[1], right[1], flipped[1]),
        "root": check_cut(lab, overlap, bell, lab.identity(8), lab.identity(8), left[2], right[2], flipped[2]),
    }
    print(json.dumps(output, indent=2, sort_keys=True, default=encode_fraction))


if __name__ == "__main__":
    main()
