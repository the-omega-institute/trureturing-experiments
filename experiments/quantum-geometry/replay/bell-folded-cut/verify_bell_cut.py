"""Exact replay of the marked Bell experiment, using only the standard library."""

from fractions import Fraction
from itertools import product
import json
import sys


def matrix(size, entry):
    return tuple(tuple(Fraction(entry(i, j)) for j in range(size)) for i in range(size))


def identity(size):
    return matrix(size, lambda i, j: i == j)


def unit(size, row, col):
    return matrix(size, lambda i, j: i == row and j == col)


def scale(coefficient, a):
    return matrix(len(a), lambda i, j: coefficient * a[i][j])


def add(*matrices):
    return matrix(len(matrices[0]), lambda i, j: sum(a[i][j] for a in matrices))


def multiply(a, b):
    size = len(a)
    return matrix(size, lambda i, j: sum(a[i][k] * b[k][j] for k in range(size)))


def transpose(a):
    return tuple(zip(*a))


def tensor(a, b):
    width = len(b)
    return matrix(
        len(a) * width,
        lambda i, j: a[i // width][j // width] * b[i % width][j % width],
    )


def pairing(a, b):
    return sum(a[i][j] * b[j][i] for i, j in product(range(len(a)), repeat=2))


def branch(kraus, state):
    return multiply(multiply(kraus, state), transpose(kraus))


def rank(matrices):
    rows = [[value for row in m for value in row] for m in matrices]
    pivots = 0
    for col in range(len(rows[0])):
        pivot = next((i for i in range(pivots, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[pivots], rows[pivot] = rows[pivot], rows[pivots]
        lead = rows[pivots]
        for row in rows[pivots + 1:]:
            multiple = row[col] / lead[col]
            if multiple:
                for j in range(col, len(row)):
                    row[j] -= multiple * lead[j]
        pivots += 1
    return pivots


def projector(vector):
    norm_squared = sum(value * value for value in vector)
    return matrix(len(vector), lambda i, j: Fraction(vector[i] * vector[j], norm_squared))


I2 = identity(2)
X = ((0, 1), (1, 0))
Z = ((1, 0), (0, -1))
J = multiply(Z, X)  # Y = -i J, so two copies of Y contribute the phase -1.
SETTINGS_A = (Z, X)
SETTINGS_B = (
    add(scale(Fraction(3, 5), Z), scale(Fraction(4, 5), X)),
    add(scale(Fraction(4, 5), Z), scale(Fraction(-3, 5), X)),
)
OUTCOMES = ("phi_plus", "phi_minus", "psi_plus", "psi_minus")
PARITIES = ((1, 1), (-1, 1), (1, -1), (-1, -1))


def sign_effect(observable, sign):
    return scale(Fraction(1, 2), add(I2, scale(sign, observable)))


def overlaid_marks():
    frame = add(I2, J)
    assert multiply(transpose(frame), frame) == scale(2, I2)
    assert multiply(frame, transpose(frame)) == scale(2, I2)
    for before, after in ((X, Z), (Z, scale(-1, X)), (J, J)):
        assert branch(frame, before) == scale(2, after)

    anti = multiply(X, Z)
    assert add(anti, J) == scale(0, I2)
    commutator = add(anti, scale(-1, J))
    assert commutator == scale(-2, J)
    assert multiply(Z, scale(-1, X)) == anti
    # In the overlaid representation Y_A Y_B=(-i)^2 J^2=I.
    yy = scale(-1, multiply(J, J))
    assert yy == I2
    phi = scale(Fraction(1, 4), add(I2, anti, scale(-1, yy), anti))
    singlet = scale(Fraction(1, 4), add(I2, scale(-1, anti), scale(-1, yy), scale(-1, anti)))
    assert phi == scale(Fraction(-1, 2), J)
    assert singlet == scale(Fraction(1, 2), J)
    for fake_effect in (phi, singlet):
        assert transpose(fake_effect) == scale(-1, fake_effect)
        assert multiply(fake_effect, fake_effect) == scale(Fraction(-1, 4), I2)

    for observable in SETTINGS_A + SETTINGS_B:
        plus, minus = (sign_effect(observable, sign) for sign in (1, -1))
        assert add(plus, minus) == I2
        for effect in (plus, minus):
            assert effect == transpose(effect) == multiply(effect, effect)

    return {
        "dimension": len(I2),
        "cross_x_commutator": [[int(value) for value in row] for row in commutator],
        "phi_plus_product_substitution": "-J/2",
        "singlet_product_substitution": "J/2",
    }


def marked_matrix_units(size, actions):
    labels = tuple(product(range(2), repeat=2))
    i_cut, zero = identity(size), scale(0, identity(size))
    for action in actions:
        assert add(action(unit(2, 0, 0)), action(unit(2, 1, 1))) == i_cut
        for i, j in labels:
            e = action(unit(2, i, j))
            assert transpose(e) == action(unit(2, j, i))
            for k, l in labels:
                expected = action(unit(2, i, l)) if j == k else zero
                assert multiply(e, action(unit(2, k, l))) == expected

    cross_checks = 0
    for left, right in product(labels, repeat=2):
        e, f = actions[0](unit(2, *left)), actions[1](unit(2, *right))
        assert multiply(e, f) == multiply(f, e)
        cross_checks += 1
    return cross_checks


def pair_and_records():
    i4 = identity(4)
    xx, zz, yy = tensor(X, X), tensor(Z, Z), scale(-1, tensor(J, J))
    assert multiply(xx, zz) == multiply(zz, xx) == scale(-1, yy)
    vectors = ((1, 0, 0, 1), (1, 0, 0, -1), (0, 1, 1, 0), (0, 1, -1, 0))
    bell = {name: projector(vector) for name, vector in zip(OUTCOMES, vectors)}
    assert add(*bell.values()) == i4
    for (s, t), p in zip(PARITIES, bell.values()):
        a, b = add(i4, scale(s, xx)), add(i4, scale(t, zz))
        assert p == scale(Fraction(1, 4), multiply(a, b))
        assert p == transpose(p) == multiply(p, p)
        assert pairing(p, i4) == 1

    singlet = bell["psi_minus"]
    rho_minus = scale(Fraction(1, 4), add(i4, scale(-1, yy)))
    rho_plus = scale(Fraction(1, 4), add(i4, yy))
    assert rho_minus == scale(Fraction(1, 2), add(bell["phi_plus"], singlet))
    assert rho_plus == scale(Fraction(1, 2), add(bell["phi_minus"], bell["psi_plus"]))

    conditional = {}
    for x, y in product(range(2), repeat=2):
        for a, b in product((-1, 1), repeat=2):
            conditional[x, y, a, b] = tensor(
                sign_effect(SETTINGS_A[x], a), sign_effect(SETTINGS_B[y], b)
            )
    effects = {label: scale(Fraction(1, 4), r) for label, r in conditional.items()}
    assert add(*effects.values()) == i4
    assert {pairing(yy, e) for e in effects.values()} == {0}
    assert pairing(yy, singlet) == -1
    assert {pairing(rho_minus, e) for e in conditional.values()} == {Fraction(1, 4)}
    assert {pairing(rho_plus, e) for e in conditional.values()} == {Fraction(1, 4)}
    law_minus = [pairing(e, rho_minus) for e in effects.values()]
    law_plus = [pairing(e, rho_plus) for e in effects.values()]
    assert law_minus == law_plus == [Fraction(1, 16)] * 16
    sharp = [pairing(singlet, rho) for rho in (rho_minus, rho_plus)]
    assert sharp == [Fraction(1, 2), 0]

    image_rank = rank(list(effects.values()))
    augmented_rank = rank([*effects.values(), singlet])
    assert (image_rank, augmented_rank) == (9, 10)
    assert set(rank([*effects.values(), p]) for p in bell.values()) == {10}

    chsh = add(*(scale((-1) ** (x * y) * a * b, e)
                 for (x, y, a, b), e in conditional.items()))
    pinched_phi_plus = scale(Fraction(1, 2), add(unit(4, 0, 0), unit(4, 3, 3)))
    scores = [pairing(chsh, state) for state in (bell["phi_plus"], pinched_phi_plus, singlet)]
    assert scores == [Fraction(14, 5), Fraction(7, 5), Fraction(-14, 5)]

    return bell, {
        "dimension": len(i4),
        "cross_matrix_unit_checks": marked_matrix_units(4, (
            lambda m: tensor(m, I2), lambda m: tensor(I2, m),
        )),
        "record_count": len(effects),
        "common_conditional_record_probability": "1/4",
        "common_uniform_joint_record_probability": str(law_minus[0]),
        "real_record_effect_span_rank": image_rank,
        "rank_with_singlet": augmented_rank,
        "sharp_singlet_probabilities_rho_minus_rho_plus": [str(value) for value in sharp],
        "pair_witness_worst_case_error_lower_bound": str(abs(sharp[0] - sharp[1]) / 2),
        "chsh_phi_plus_pinched_phi_plus_singlet": [str(value) for value in scores],
    }


def causal_margins():
    alice, bob, joint, matcher = (8, 11, 0), (36, 39, 32), (44, 45, 32), (64, 65, 16)

    def margin(before, after):
        return after[0] - before[1] - abs(after[2] - before[2])

    margins = [margin(before, after) for before, after in ((alice, joint), (bob, joint), (joint, matcher))]
    null_gaps = [alice[0] - alice[2] - (bob[1] - bob[2]),
                 bob[0] + bob[2] - (alice[1] + alice[2])]
    assert margins == [1, 5, 3]
    assert null_gaps == [1, 57]
    return margins, null_gaps


def coherent_run(bell):
    i8 = identity(8)
    alice = tensor(tensor(Z, I2), I2)
    bob = tensor(tensor(I2, X), I2)
    transport = multiply(bob, alice)
    adjoint = transpose(transport)
    assert transport == multiply(alice, bob)
    assert multiply(adjoint, transport) == multiply(transport, adjoint) == i8

    lift = {name: tensor(p, I2) for name, p in bell.items()}
    ranks = [int(pairing(f, i8)) for f in lift.values()]
    assert ranks == [2, 2, 2, 2]
    singlet = lift["psi_minus"]
    instruments = {
        "bell": lift,
        "binary": {"pass": singlet, "fail": add(i8, scale(-1, singlet))},
    }
    basis = [unit(8, i, j) for i, j in product(range(8), repeat=2)]
    routed = []
    for e in basis:
        forward = branch(bob, branch(alice, e))
        assert forward == branch(alice, branch(bob, e)) == branch(transport, e)
        routed.append(forward)

    branch_counts = {}
    for name, effects in instruments.items():
        kraus = {label: multiply(f, adjoint) for label, f in effects.items()}
        arrived_effects = {label: multiply(transpose(k), k) for label, k in kraus.items()}
        assert add(*arrived_effects.values()) == i8
        for label, f in effects.items():
            assert branch(adjoint, arrived_effects[label]) == f
            assert multiply(kraus[label], transport) == f
        checks = 0
        for e, after in zip(basis, routed):
            for label, f in effects.items():
                output = branch(kraus[label], after)
                assert output == branch(f, e)
                assert pairing(i8, output) == pairing(f, e)
                checks += 1
        branch_counts[name] = checks

    phi_seed = tensor(bell["phi_plus"], unit(2, 0, 0))
    expected = projector((1, 0, 0, 0, 0, 0, 1, 0))
    assert phi_seed == expected
    margins, null_gaps = causal_margins()
    return {
        "dimension": len(i8),
        "tensor_order": [0, 32, 16],
        "bell_outcome_order": list(lift),
        "bell_outcome_ranks": ranks,
        "normalized_instruments": list(instruments),
        "complex_matrix_basis_size": len(basis),
        "verified_branch_basis_checks": branch_counts,
        "causal_margins_alice_to_join_bob_to_join_join_to_matcher": margins,
        "spacelike_wing_null_gaps_ticks": null_gaps,
    }


def main():
    if sys.flags.optimize:
        raise SystemExit("Run without Python optimization to enable matrix checks.")
    overlaid = overlaid_marks()
    bell, records = pair_and_records()
    coherent = coherent_run(bell)
    evidence = {
        "overlaid_marks": overlaid,
        "commuting_marks_and_records": records,
        "coherent_folded_run": coherent,
    }
    print(json.dumps(evidence, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
