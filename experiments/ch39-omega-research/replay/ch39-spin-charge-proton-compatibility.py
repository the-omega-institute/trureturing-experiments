"""Replay the character-lattice, Dirac-index and mixed-anomaly checks."""

from dataclasses import replace
from fractions import Fraction
from pathlib import Path
from runpy import run_path


REPLAY = Path(__file__).resolve().parent


def verify_character_lattice(fields, charges):
    # On the cover, the color and weak definitions have weights -2 and 3.
    color, weak = -2, 3
    assert charges == (color + weak, -weak, 2 * color, -color, 2 * weak)
    determinant_weight = 2 * weak
    kernel_weights = tuple(2 * f.color + 3 * (f.weak - 1) for f in fields)
    bare_phases = tuple(a + q for a, q in zip(kernel_weights, charges, strict=True))
    assert tuple(phase % 6 for phase in bare_phases) == (0,) * 5

    # Exhaust the two parity classes of k and all elements of the cover kernel.
    # A determinant character contributes 6m, which is zero in these residues.
    for parity in (0, 1):
        half_weight = determinant_weight * parity // 2
        for power in range(6):
            internal = tuple(power * (phase + half_weight) % 6 for phase in bare_phases)
            spin = 3 * parity * power
            assert internal == (spin % 6,) * 5
            assert tuple((phase + spin) % 6 for phase in internal) == (0,) * 5
        # Six times an integer cannot cancel the half weight in the odd class.
        assert (-half_weight) % determinant_weight == 3 * parity
    for k in (-2, 0, 2):
        compensator = Fraction(-k, 2)
        assert compensator.denominator == 1
        assert tuple(q + 3 * k + determinant_weight * compensator for q in charges) == charges

    # The only nonidentity involution in the central circle is t = -1.
    assert tuple((-1) ** (q % 2) for q in charges) == (-1, -1, 1, 1, 1)
    assert charges[3] - charges[0] == 1
    assert 3 * charges[0] + charges[1] == 0
    print("q =", charges, "| even k: unique exponent -k/2 | odd k: no integer exponent")


def verify_indices(index_replay):
    index_replay["check_chern_roots"]()
    indices = index_replay["indices"]
    evaluate = index_replay["evaluate"]
    charges = index_replay["CHARGES"]
    target = index_replay["TARGET"]
    target_inputs = index_replay["invert"](target)
    assert target_inputs == (3, 0, 0, 0, 0)
    g, square, pairing, b, c = target_inputs
    assert square - 8 * g == -24  # Here d = kx and x^2 = 0.

    # The existing uncompensated odd-k example uses one H and 24 negative lines.
    characteristic = (2, 6) + (1,) * 24
    for k in (-3, -1, 1, 3):
        determinant = tuple(k * coordinate for coordinate in characteristic)
        assert evaluate(1, (-1,) * 24, characteristic, determinant) == (g, square, pairing)
        assert indices(g, square, pairing, b, c) == target

    # After cancellation use the ordinary spin table on a basis of its inputs.
    for spin_g, a, b, c in ((2, 0, 0, 0), (0, 2, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)):
        values = indices(spin_g, a, 0, b, c)
        assert sum(q * value for q, value in zip(charges, values, strict=True)) == 0
        assert values[4] - values[2] + values[3] == spin_g
    assert target[4] - target[2] + target[3] == 3
    print("target =", target, "| required singlet index difference = 3 | allowed on spin: even")


def verify_mixed_anomaly(fields, anomaly_replay):
    anomalies = anomaly_replay["anomalies"]
    # Read the mixed SU(2)^2 X component in the existing anomaly certificate.
    mixed_weak = 6
    row = tuple(anomalies([replace(field, x=1, copies=3)])[0][mixed_weak] for field in fields)
    operator = ("Q", "Q", "Q", "L")
    operator_row = tuple(operator.count(field.name) for field in fields)
    assert operator_row == (3, 1, 0, 0, 0)
    assert row == tuple(3 * weight for weight in operator_row)

    # Family-dependent L_e-L_mu keeps the mixed coefficient and all local
    # anomaly traces zero while individual QQQL flavor charges differ.
    families = [
        [replace(field, x=charge) for field, charge in zip(fields, (0, f, 0, 0, -f), strict=True)]
        for f in (1, -1, 0)
    ]
    assert anomalies([field for family in families for field in family]) == ((0,) * 11, 12)
    flavor_charges = tuple(
        sum(count * field.x for count, field in zip(operator_row, family, strict=True))
        for family in families
    )
    assert flavor_charges == (1, -1, 0)

    # For the discrete instanton check, a residue 1 passes at order three.
    assert 3 * 1 % 3 == 0 and 1 % 3 != 0
    print("mixed SU(2)^2 X row =", row, "| QQQL row =", operator_row)
    print("L_e-L_mu QQQL charges =", flavor_charges)


def main():
    index_replay = run_path(str(REPLAY / "ch39-spin-c-common-determinant.py"))
    anomaly_replay = run_path(str(REPLAY / "ch39-flavor-remnant-proton-model.py"))
    multiplet = anomaly_replay["Multiplet"]
    fields = (
        multiplet("Q", 1, 2, 1, 0),
        multiplet("L", 0, 2, -3, 0),
        multiplet("uc", -1, 1, -4, 0),
        multiplet("dc", -1, 1, 2, 0),
        multiplet("ec", 0, 1, 6, 0),
    )
    charges = index_replay["CHARGES"]
    assert tuple(field.q for field in fields) == charges
    verify_character_lattice(fields, charges)
    verify_indices(index_replay)
    verify_mixed_anomaly(fields, anomaly_replay)
    anomaly_replay["verify"]()


if __name__ == "__main__":
    main()
