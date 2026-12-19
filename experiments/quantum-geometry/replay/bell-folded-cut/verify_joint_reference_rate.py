"""Replay exact absolute rate controls for the spectator and reference."""

from fractions import Fraction as F
import json
from pathlib import Path
import runpy
from types import SimpleNamespace


def replay(directory):
    experiment = SimpleNamespace(**runpy.run_path(str(directory / "verify_approximate_corner.py")))
    _, lab, overlap = experiment.accepted_inputs(directory)
    identity_a = lab.identity(4)
    mixed_a = lab.scale(F(1, 4), identity_a)
    mixed_r = lab.scale(F(1, 2), lab.I2)
    z_s = overlap.embed(lab.Z, (overlap.S,), (overlap.S, overlap.T, "R"))
    cases = {
        "reference_filter": lab.tensor(identity_a, ((F(3, 4), 0), (0, F(1, 4)))),
        "spectator_phase": lab.scale(F(3, 5), z_s),
        "scalar_transport": lab.scale(F(3, 5), lab.identity(8)),
    }
    probes_r = {
        "Z+": (lab.Z, 1),
        "Z-": (lab.Z, -1),
        "X+": (lab.X, 1),
    }
    probes_a = {str(i): lab.unit(4, i, i) for i in range(4)}
    probes_a["flat"] = lab.projector((1, 1, 1, 1))
    rows = {}
    for name, k in cases.items():
        assert all(k[i][j] == 0 for i in range(8) for j in range(8) if i != j)
        assert all(abs(k[i][i]) <= 1 for i in range(8))
        a = lab.matrix(4, lambda i, j: sum(k[2*i+r][2*j+r] for r in range(2))/2)
        error_operator = lab.add(k, lab.scale(-1, lab.tensor(a, lab.I2)))

        def reduced(operator, state):
            output = lab.branch(operator, lab.tensor(state, mixed_r))
            return lab.matrix(4, lambda i, j: sum(output[2*i+r][2*j+r] for r in range(2)))

        for i in range(4):
            for j in range(4):
                state = lab.unit(4, i, j)
                assert reduced(k, state) == lab.add(lab.branch(a, state), reduced(error_operator, state))

        wrong_r = {}
        for label, (axis, sign) in probes_r.items():
            state = lab.tensor(mixed_a, lab.sign_effect(axis, sign))
            effect = lab.tensor(identity_a, lab.sign_effect(axis, -sign))
            wrong_r[label] = lab.pairing(effect, lab.branch(k, state))
        wrong_a, selection_a = {}, {}
        for label, state in probes_a.items():
            output = reduced(k, state)
            complement = lab.add(identity_a, lab.scale(-1, state))
            wrong_a[label] = lab.pairing(complement, output)
            selection_a[label] = lab.pairing(identity_a, output)
        observed = sum(selection_a[str(i)] for i in range(4))/4
        projected = lab.pairing(identity_a, lab.branch(a, mixed_a))
        difference = lab.pairing(identity_a, reduced(error_operator, mixed_a))
        assert observed == projected + difference
        rows[name] = {
            "wrong_R": wrong_r,
            "wrong_ST": wrong_a,
            "observed_ST_basis_mean_selection": observed,
            "projected_ST_mean_selection": projected,
            "reduced_CP_difference_on_I_over_4": difference,
        }
    reference = rows["reference_filter"]
    assert tuple(reference["wrong_R"].values()) == (0, 0, F(1, 16))
    assert all(value == 0 for value in reference["wrong_ST"].values())
    assert (reference["observed_ST_basis_mean_selection"],
            reference["projected_ST_mean_selection"],
            reference["reduced_CP_difference_on_I_over_4"]) == (F(5, 16), F(1, 4), F(1, 16))
    spectator, scalar = rows["spectator_phase"], rows["scalar_transport"]
    for row in (spectator, scalar):
        assert all(value == 0 for value in row["wrong_R"].values())
        assert all(row["wrong_ST"][str(i)] == 0 for i in range(4))
        assert row["observed_ST_basis_mean_selection"] == F(9, 25)
    assert spectator["wrong_ST"]["flat"] == F(9, 25)
    assert scalar["wrong_ST"]["flat"] == 0
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    print(json.dumps(replay(Path(__file__).resolve().parent), default=str, indent=2))
