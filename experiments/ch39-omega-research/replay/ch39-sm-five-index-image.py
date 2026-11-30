"""Exact checks of the five spin-Dirac indices and the fixed clock box."""

from itertools import combinations

import sympy as sp


RANKS = (6, 2, 3, 3, 1)
CHARGES = (1, -3, -4, 2, 6)


def ch2(roots):
    return sp.expand(sum(root**2 for root in roots) / sp.Integer(2))


def verify_chern_characters():
    x, v1, v2, w1 = sp.symbols("x v1 v2 w1")
    color = (v1, v2, -x - v1 - v2)
    weak = (w1, x - w1)
    color_pairs = tuple(combinations(color, 2))
    v_c2 = sum(left * right for left, right in color_pairs)
    w_c2 = weak[0] * weak[1]
    half_square = x**2 / 2
    associated_roots = (
        tuple(v + w for v in color for w in weak),
        tuple(-w for w in weak),
        tuple(left + right for left, right in color_pairs),
        tuple(-v for v in color),
        (x,),
    )
    expected = (
        3 * half_square - 2 * v_c2 - 3 * w_c2,
        half_square - w_c2,
        2 * half_square - v_c2,
        half_square - v_c2,
        half_square,
    )
    assert tuple(map(len, associated_roots)) == RANKS
    computed = tuple(map(ch2, associated_roots))
    assert computed == tuple(map(sp.expand, expected))

    r, s, t, y = sp.symbols("r s t y")
    colors = (r, s, -r - s)
    weights = (
        tuple(color_weight + weak_weight + y
              for color_weight in colors for weak_weight in (t, -t)),
        (t - 3 * y, -t - 3 * y),
        tuple(-color_weight - 4 * y for color_weight in colors),
        tuple(-color_weight + 2 * y for color_weight in colors),
        (6 * y,),
    )
    local_ch2 = tuple(map(ch2, weights))
    embedding = {x: 6 * y, v1: r - 2 * y, v2: s - 2 * y, w1: 3 * y + t}
    assert local_ch2 == tuple(sp.expand(term.subs(embedding)) for term in computed)
    assert sum(q * rank for q, rank in zip(CHARGES, RANKS)) == 0
    assert sp.expand(sum(q * term for q, term in zip(CHARGES, local_ch2))) == 0
    print("Chern characters agree from bundle roots and local gauge weights")


def obstructions(indices):
    _, _, up, down, electron = indices
    singlet = electron - up + down
    weighted = sum(charge * index for charge, index in zip(CHARGES, indices))
    return sp.expand(singlet), sp.expand(weighted)


def full_indices(g, a, b, c):
    return (
        6 * g + 3 * a - 2 * b - 3 * c,
        2 * g + a - c,
        3 * g + 2 * a - b,
        3 * g + a - b,
        g + a,
    )


def verify_integer_image():
    g, a, b, c = sp.symbols("g a b c", integer=True)
    assert obstructions(full_indices(g, a, b, c)) == (g, 0)

    full = sp.symbols("Q L U D_down E", integer=True)
    quark, lepton, _, down, electron = full
    gravity, weighted = obstructions(full)
    half_square = electron - gravity
    color_number = 3 * gravity + half_square - down
    weak_number = 2 * gravity + half_square - lepton
    reconstructed = full_indices(gravity, half_square, color_number, weak_number)
    assert tuple(map(sp.expand, reconstructed)) == (quark - weighted, *full[1:])
    coordinates = sp.Matrix((gravity, half_square, color_number, weak_number, weighted))
    assert abs(coordinates.jacobian(full).det()) == 1

    m, n = sp.symbols("m n", integer=True)
    hyperbolic_form = sp.Matrix(((0, 1), (1, 0)))
    vector = sp.Matrix((m, n))
    assert ((vector.T * hyperbolic_form * vector)[0] / 2).expand() == m * n
    h = sp.symbols("h")
    quartic_chern = sp.series((1 + h)**4 / (1 + 4 * h), h, 0, 3).removeO()
    assert quartic_chern == 1 + 6 * h**2
    quartic_p1_number = -2 * quartic_chern.coeff(h, 2) * 4
    assert -sp.Rational(quartic_p1_number, 24) == 2
    print("Unimodular inverse, hyperbolic half-square mn and K3 spin index 2 verified")


def verify_common_line_and_box():
    f1, f2, f3 = sp.symbols("f1 f2 f3", integer=True)
    weak_weights = ((1, -1), (1, -1), (0,), (0,), (0,))
    color_counts = (3, 1, 3, 3, 1)
    powers = tuple(
        tuple(sp.Rational(charge + weight, 2) for weight in weights)
        for charge, weights in zip(CHARGES, weak_weights)
    )
    assert powers == ((1, 0), (-1, -2), (-2,), (1,), (3,))
    line_index = (0, f1, f2, f3)
    phases = tuple(
        colors * sum(line_index[abs(power)] for power in representation)
        for colors, representation in zip(color_counts, powers)
    )
    assert phases == (3 * f1, f1 + f2, 3 * f2, 3 * f1, f3)
    singlet, weighted = obstructions(phases)
    assert singlet == f3 - 3 * f2 + 3 * f1
    assert sp.expand(weighted - 6 * singlet) == 3 * f2 - 12 * f1
    assert sp.solve((singlet, weighted), (f2, f3)) == {f2: 4 * f1, f3: 9 * f1}

    t = sp.symbols("t", integer=True)
    spin_substitution = {f2: 4 * t, f3: 10 * t - f1}
    assert sp.expand(weighted.subs(spin_substitution)) == 0
    assert sp.expand(singlet.subs(spin_substitution)) == 2 * (f1 - t)

    # det(W) = A^3, c2(V) = 3 c1(A)^2, c2(W) = 2 c1(A)^2.
    assert full_indices(0, 9 * f1, 6 * f1, 4 * f1) == tuple(
        index.subs({f2: 4 * f1, f3: 9 * f1}) for index in phases
    )
    box = tuple(index.subs({f1: 3, f2: 2, f3: 0}) for index in phases)
    assert box == (9, 5, 6, 9, 0)
    assert obstructions(box) == (3, -12)
    coefficients = tuple(weighted.coeff(value) for value in (f1, f2, f3))
    assert coefficients == (6, -15, 6)
    lower_bound = abs(coefficients[1]) - abs(coefficients[0]) - abs(coefficients[2])
    assert lower_bound == 3 == abs(sum(coefficients))
    print("T4 common line (n, 4n, 9n) verified")
    print(f"Clock 38 full indices {box}, Delta = 3, D = -12")
    print(f"Haar Lp lower bound coefficient {lower_bound} for all 1 <= p <= infinity")


if __name__ == "__main__":
    verify_chern_characters()
    verify_integer_image()
    verify_common_line_and_box()
