"""Replay the finite premises and witnesses of the all-depth Pell bound."""

from fractions import Fraction
from math import gcd
from pathlib import Path
from runpy import run_path


def scale(factor, matrix):
    return tuple(tuple(factor * entry for entry in row) for row in matrix)


def check_gate_action(gates, rows, identity, multiply, rotate):
    # Gates are stored doubled. Their conjugates therefore carry a factor of 4.
    signed_axes = {
        scale(4 * sign, axis): (r, c)
        for r, row in enumerate(rows) for c, axis in enumerate(row) for sign in (-1, 1)
    }
    assert len(gates) == len(set(gates.values())) == 64
    assert len(signed_axes) == 18
    for gate in gates.values():
        assert multiply(gate, tuple(zip(*gate))) == scale(4, identity)
        images = tuple(tuple(signed_axes[rotate(axis, gate)] for axis in row) for row in rows)
        row_images = [{r for r, _ in row} for row in images]
        col_images = [{c for _, c in col} for col in zip(*images, strict=True)]
        for lines in (row_images, col_images):
            assert all(len(line) == 1 for line in lines)
            assert set.union(*lines) == {0, 1, 2}


def ellipse_residue(bound, multiplier, axis_scale):
    return (bound - multiplier - 4 / (bound + multiplier)
            - 4 / (bound + multiplier / axis_scale**2))


def check_bound(ceiling, retention):
    cut = Fraction(199, 200)
    contracted_axis = 2 * retention / (1 + retention)
    high_z_bound = Fraction(14137, 5000)

    def plus_mass(z):
        return 2 * (1 + retention * z)**2 / (2 * (1 + retention * z)**2 + (1 - retention * z)**2)

    def shift(z):
        return (1 - retention) * (1 - z) / (2 * (1 + retention * z))

    row_three_residue = ellipse_residue(ceiling, Fraction(3, 20), retention)
    low_z_residue = ceiling**2 - 8 * plus_mass(cut)**2
    high_z_ellipse_residue = ellipse_residue(high_z_bound, Fraction(3, 40), contracted_axis)
    high_z_residue = ceiling - plus_mass(Fraction(1)) * (high_z_bound + 4 * shift(cut))
    spectral_gap = 8 - ceiling**2

    assert contracted_axis == Fraction(18, 19)
    assert shift(cut) == Fraction(1, 7582)
    assert plus_mass(Fraction(1)) == Fraction(722, 723)
    assert min(row_three_residue, low_z_residue, high_z_ellipse_residue, high_z_residue, spectral_gap) > 0
    print("Exact positive margins for the final-pinch bound and squared gap")
    print(f"Row 3: {row_three_residue}, rows 1 and 2 at low z: {low_z_residue}")
    print(f"High z ellipse: {high_z_ellipse_residue}, high z score: {high_z_residue}, "
          f"squared gap: {spectral_gap}")


def main():
    here = Path(__file__).resolve().parent
    folded = run_path(str(here / "ch39-folded-pell-preparation.py"))
    pauli = run_path(str(here / "ch39-rational-chsh-cutoff.py"))
    pinching = run_path(str(here / "ch39-folded-pell-positive-pinching.py"))
    multiply, rotate, trace = (pinching[name] for name in ("multiply", "rotate", "trace"))
    gates, recipes = folded["folded_controls"]()
    x, z, kron = pauli["X"], pauli["Z"], pauli["kron"]
    identity_2 = ((1, 0), (0, 1))
    identity = kron(identity_2, identity_2)
    w = multiply(x, z)
    a_axis, d_axis = kron(x, z), kron(z, x)
    f_axis, n_axis, q_axis = kron(z, z), scale(-1, kron(x, x)), scale(-1, kron(w, w))
    rows = (
        (kron(identity_2, z), kron(z, identity_2), f_axis),
        (kron(x, identity_2), kron(identity_2, x), scale(-1, n_axis)),
        (a_axis, d_axis, q_axis),
    )
    check_gate_action(gates, rows, identity, multiply, rotate)
    print(f"Signed Pauli row and column action verified for {len(gates)} native generators")

    axes = tuple(axis for row in rows for axis in row)
    for axis in axes:
        assert axis == tuple(zip(*axis))
        assert trace(axis) == 0 and multiply(axis, axis) == identity
        for other in axes:
            assert trace(multiply(axis, other)) == (4 if axis == other else 0)
    assert multiply(a_axis, d_axis) == multiply(f_axis, n_axis) == q_axis
    for axis, partner in ((a_axis, d_axis), (d_axis, a_axis), (f_axis, n_axis), (n_axis, f_axis)):
        assert multiply(q_axis, axis) == multiply(axis, q_axis) == partner
    for axis in (a_axis, d_axis):
        for other in (f_axis, n_axis):
            assert multiply(axis, other) == scale(-1, multiply(other, axis))

    parities = tuple(folded["pullback"](gates[u, v], signs) for u, v, signs in recipes)
    assert parities == (f_axis, d_axis, a_axis, scale(-1, n_axis))
    bell = pauli["chsh"](z, x, z, x)
    m, n = next(pauli["pell_parameters"](5))
    assert (m, n) == (2, 1)
    seed = (m, n, n, -m)
    payload = tuple(tuple(a * b for b in seed) for a in seed)
    expansion = (scale(5, identity), scale(4, a_axis), scale(4, d_axis),
                 scale(3, f_axis), scale(3, n_axis), scale(5, q_axis))
    assert scale(2, payload) == tuple(
        tuple(sum(term[i][j] for term in expansion) for j in range(4)) for i in range(4)
    )

    score = pinching["score"]
    ceiling = Fraction(14121, 5000)
    assert score(payload, bell) == Fraction(14, 5) < ceiling and 2 < ceiling
    check_bound(ceiling, Fraction(9, 10))

    # Exact comparisons used in the strong-pinching interval.
    row_one_two_at_five_sevenths = 8 * Fraction(72, 73)**2
    assert row_one_two_at_five_sevenths < Fraction(196, 25)
    assert 28**2 < 2 * 20**2
    assert 53**2 - 2 * 20**2 == 49 * 41

    u = tuple(Fraction(sign, 2) for sign in (1, -1, -1, 1))
    v = tuple(Fraction(sign, 2) for sign in (1, -1, 1, 1))
    gate = gates[u, v]
    scores = []
    for _ in range(5):
        # The factors from a doubled gate and the weights 10, 9 cancel in the score.
        squared = pinching["square_pinched"](payload, gate, 10, 9)
        divisor = gcd(*(entry for row in squared for entry in row))
        payload = tuple(tuple(entry // divisor for entry in row) for row in squared)
        scores.append(score(payload, bell))

    assert scores[0] == Fraction(12255, 4373)
    assert scores[1] == Fraction(604588860, 215166211)
    assert scores[2] == Fraction(62498155224126739248, 22197028796061236239) > scores[1]
    assert Fraction(28211, 10000) < scores[4] < ceiling
    print(f"Repeated address scores at depths 1, 2, 3 and 5: "
          f"{scores[0]}, {scores[1]}, {scores[2]}, {scores[4]}")


if __name__ == "__main__":
    main()
