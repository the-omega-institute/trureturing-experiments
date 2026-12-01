#!/usr/bin/env python3
"""Certify the Serre orbit from the first native arc clock by outward balls."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
from math import gcd, prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb, arb_mat, ctx, fmpz_mat


HERE = Path(__file__).resolve().parent
FIRST_ZERO = "ch39-first-zero-traceless-flat-completion.py"
HARDY = "ch39-four-high-magnetic-targets.py"
SERRE = "ch39-metric-serre-three-charge-self-dual-bundle.py"
SOURCE_HASHES = {
    FIRST_ZERO: "b81f76e35c397060d32f85b84d83303aa745e4184205cf90d5864b99510e18e8",
    HARDY: "68184ea614fd173af112efbad3708a9ef9f1fb313cce4840e697d59b2b044045",
    SERRE: "39bf55ed3dd7592749bbf38e450bf09604cb18a728d73e84c17f4b4428f225df",
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
}
F = (0, 1, -1, 0, 1, 0)
H = (1, 0, 0, 1, 0, 1)
AXES = range(4)
PAIRS = tuple(combinations(AXES, 2))
BITS = tuple(product(range(2), repeat=2))
CUTOFF = 8
THETA_BOUNDS = (
    ("0.18398536849", "0.18398536851"),
    ("0.13281331104", "0.13281331107"),
    ("1.12592216239", "1.12592216243"),
    ("1.12592216239", "1.12592216243"),
    ("0.13281331104", "0.13281331107"),
)


def form_matrix(form):
    entries = [[0] * 4 for _ in AXES]
    for (i, j), value in zip(PAIRS, form, strict=True):
        entries[i][j], entries[j][i] = value, -value
    return fmpz_mat(entries)


def marked_geometry(serre):
    eye = fmpz_mat([[int(i == j) for j in AXES] for i in AXES])
    ones = fmpz_mat([[1] * 4 for _ in AXES])
    g5 = 5 * eye - ones
    g_inverse = eye + ones
    rotation = fmpz_mat([[0, 0, 0, -1], [1, 0, 0, -1],
                         [0, 1, 0, -1], [0, 0, 1, -1]])
    f_matrix = form_matrix(F)
    assert g5 * g_inverse == 5 * eye and g5.det() == 5**3
    assert rotation**5 == eye and rotation.det() == 1
    assert rotation.transpose() * g5 * rotation == g5
    assert rotation.transpose() * f_matrix * rotation == f_matrix
    steps = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0),
             (0, 0, 0, 1), (-1, -1, -1, -1))

    def column(vector):
        return fmpz_mat([[entry] for entry in vector])

    assert all(rotation * column(v) == column(w)
               for v, w in zip(steps, steps[1:] + steps[:1], strict=True))
    assert all(gcd(*(x - y for x, y in zip(v, w, strict=True))) == 1
               for v, w in combinations(steps, 2))
    fixed_numerator = (4, 3, 2, 1)
    assert (eye - rotation).det() == 5
    assert (eye - rotation) * column(fixed_numerator) == 5 * column(steps[0])

    wedge = tuple(
        tuple(serre["permutation_sign"](ab + cd) if len(set(ab + cd)) == 4 else 0
              for cd in PAIRS)
        for ab in PAIRS
    )
    k = serre["exterior_square"](g_inverse.tolist())
    star = serre["multiply"](wedge, k)
    assert serre["multiply"](star, star) == tuple(
        tuple(5 * int(i == j) for j in range(6)) for i in range(6)
    )
    star_f = tuple(sum(a * b for a, b in zip(row, F, strict=True)) for row in star)
    assert star_f == tuple(-2 * f - h for f, h in zip(F, H, strict=True))
    assert serre["bilinear"](F, k, F) == 5
    assert [int(-serre["bilinear"](a, wedge, b)) for a, b in
            ((F, F), (F, H), (H, H))] == [2, 1, -2]
    assert (F[0], H[0], F[1], H[1]) == (0, 1, 1, 0)
    # In the exact slope argument, kappa = sqrt(5) - 2 lies in (0, 1/2).
    assert 2**2 < 5 < Fraction(5, 2)**2
    print("NS matrix: [[2, 1], [1, -2]]; S f = -2 f - h")

    # Columns are a1, a2, b1, b2 in the marked coordinates.
    basis = fmpz_mat([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 1], [0, 0, 0, 1]])
    symplectic = fmpz_mat([[0, 0, 1, 0], [0, 0, 0, 1],
                           [-1, 0, 0, 0], [0, -1, 0, 0]])
    assert basis.det() == 1 and basis.transpose() * f_matrix * basis == symplectic
    m = basis.inv(integer=True) * rotation * basis
    assert m.transpose() * symplectic * m == symplectic

    def refinement(v, char):
        return (v[0] * v[2] + v[1] * v[3]
                + sum(x * c for x, c in zip(v, char, strict=True))) % 2

    columns = list(zip(*m.tolist()))
    invariants = [
        char for char in product(range(2), repeat=4)
        if all(refinement(v, char) == c for v, c in zip(columns, char, strict=True))
    ]
    assert invariants == [(1, 1, 1, 0)]
    print("R-invariant characteristic (2 alpha; 2 beta) = (1, 1; 1, 0)")

    root5 = arb(5).sqrt()
    f_plus = (arb_mat(f_matrix) - arb_mat(form_matrix(star_f)) / root5) / 2
    # J_complex = -G^-1 omega, omega = sqrt(2) f_+ / |f_+|.
    normalization = ((5 + 2 * root5) / 4).sqrt()
    j = -arb_mat(basis.inv(integer=True) * g_inverse) * f_plus * arb_mat(basis)
    j = j / normalization
    u = arb_mat([[j[i, l] for l in range(2)] for i in range(2)])
    v = arb_mat([[j[i, l] for l in range(2)] for i in range(2, 4)])
    y = v.inv()
    x = -u * y
    for matrix in (x, y):
        assert (matrix[0, 1] - matrix[1, 0]).contains(0)
    assert all(y[i, i] - abs(y[i, 1 - i]) > arb(1) / 2 for i in range(2))
    print("Im Omega dominates (1/2) I by the two row bounds")
    return x, y, steps, fixed_numerator


def theta_tail(level):
    # With centered lifts and half characteristics, |alpha_i+q_i| <= 1.
    # Each coordinate is bounded by exp(-b * max(|n_i|-1, 0)^2).
    b = arb.pi() * level / 2
    g = (-b).exp()
    full = 3 + 2 * g / (1 - g)
    one_tail = 2 * (-b * CUTOFF**2).exp() / (1 - (-b * (2 * CUTOFF + 1)).exp())
    return 2 * full * one_tail


def centered(value):
    winding = int((value + arb(1) / 2).floor().unique_fmpz())
    result = value - winding
    assert abs(result) < arb(1) / 2
    return result


def dot(v, w):
    return sum(a * b for a, b in zip(v, w, strict=True))


def action(matrix, v):
    return tuple(dot(row, v) for row in matrix.tolist())


def normalized_theta(x, y, point, level, alpha_bits, beta_bits, tail):
    # Native coordinates (u1,u2,u3,u4) become (p1,p2,q1,q2)=(u1,u2,u3-u4,u4).
    p = tuple(centered(z) for z in point[:2])
    q = (centered(point[2] - point[3]), centered(point[3]))
    alpha = tuple(arb(bit) / 2 for bit in alpha_bits)
    beta = tuple(arb(bit) / 2 for bit in beta_bits)
    real_z = tuple(a + b for a, b in zip(p, action(x, q), strict=True))
    pi = arb.pi()
    value = acb(0)
    for n in product(range(-CUTOFF, CUTOFF + 1), repeat=2):
        w = tuple(a + b for a, b in zip(n, alpha, strict=True))
        shifted = tuple(a + b for a, b in zip(w, q, strict=True))
        real = -pi * level * dot(shifted, action(y, shifted))
        imag = pi * (level * dot(w, action(x, w))
                     + 2 * sum(a * (level * z + b)
                               for a, z, b in zip(w, real_z, beta, strict=True)))
        value += acb(real, imag).exp()
    error = arb(0, tail.upper())
    return value + acb(error, error)


def complex_determinant(rows, sign):
    return sum(sign(order) * prod(row[j] for row, j in zip(rows, order, strict=True))
               for order in permutations(range(len(rows))))


def strictly_between(value, lower, upper):
    assert arb(lower) < value < arb(upper), (value, lower, upper)


def certify_orbit(serre, t):
    x, y, steps, fixed_numerator = marked_geometry(serre)
    assert 0 < t < 1
    orbit = [tuple(t * v for v in step) for step in steps]
    tail1, tail2 = theta_tail(1), theta_tail(2)
    assert tail1 < arb("3.09e-43") and tail2 < arb("5.92e-87")
    print("theta tails (levels 1, 2):", tail1.str(9), tail2.str(9))
    values = [[normalized_theta(x, y, point, 2, alpha, (0, 0), tail2)
               for alpha in BITS] for point in orbit]
    for omitted in range(5):
        rows = [row for j, row in enumerate(values) if j != omitted]
        magnitude = abs(complex_determinant(rows, serre["permutation_sign"]))
        strictly_between(magnitude, "0.0002443392373747", "0.0002443392373749")
        print(f"omit {omitted}: |det| = {magnitude.str(13)}")

    for k, (lower, upper) in enumerate(THETA_BOUNDS):
        shift = tuple(arb(k * v) / 5 for v in fixed_numerator)
        magnitudes = []
        for point in orbit:
            lifted = tuple(a - b for a, b in zip(point, shift, strict=True))
            magnitude = abs(normalized_theta(x, y, lifted, 1, (1, 1), (1, 0), tail1))
            strictly_between(magnitude, lower, upper)
            magnitudes.append(magnitude.str(12))
        print(f"translate {k}: " + "  ".join(magnitudes))


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    ctx.threads, ctx.prec = 1, 256
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    hardy_z = run_path(str(HERE / HARDY))["hardy_z"]
    first_zero_phases = run_path(str(HERE / FIRST_ZERO))["first_zero_phases"]
    t, _ = first_zero_phases(hardy_z)
    strictly_between(t, "0.92708282782569018223119", "0.92708282782569018223120")
    certify_orbit(run_path(str(HERE / SERRE)), t)


if __name__ == "__main__":
    main()
