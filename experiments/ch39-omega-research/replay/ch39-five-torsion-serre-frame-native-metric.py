#!/usr/bin/env python3
"""Replay the finite torsion frames on the marked Serre torus."""

import argparse
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
SOURCE = "ch39-metric-serre-three-charge-self-dual-bundle"
SOURCE_HASHES = {
    ".md": "552f06b98e9ddfa5636babc5315d8105abaa27aa98a7355c3c8eb5ade46139a1",
    ".py": "39bf55ed3dd7592749bbf38e450bf09604cb18a728d73e84c17f4b4428f225df",
}
FRAME_TWO = (
    (0, 0, 0, 0),
    (0, 0, 0, 1),
    (0, 0, 1, 0),
    (0, 1, 0, 0),
    (1, 0, 0, 1),
)
FRAME_FIVE = (
    (0, 0, 0, 0),
    (1, 0, 0, 4),
    (0, 1, 4, 0),
    (0, 0, 0, 1),
    (0, 0, 1, 0),
)


def fiber(point, level, sign=-1):
    x1, x2, x3, x4 = point
    return (x1 + sign * x4) % level, (x2 + sign * x3) % level


def check_greedy_bounds(f, h, source):
    pfaffian = source["pfaffian"]
    f_square = -2 * pfaffian(f)
    h_square = -2 * pfaffian(h)
    f_plus_h = tuple(a + b for a, b in zip(f, h))
    f_minus_h = tuple(a - b for a, b in zip(f, h))
    twice_f_dot_h = -2 * pfaffian(f_plus_h) - f_square - h_square
    assert (f_square, twice_f_dot_h) == (2, 0)
    for sign, fiber_class in ((-1, f_minus_h), (1, f_plus_h)):
        left, right = (1, 0, 0, sign), (0, 1, sign, 0)
        assert fiber_class == tuple(left[i] * right[j] - left[j] * right[i]
                                    for i, j in source["PAIRS"])
    theta_degree = f_square
    fiber_degree = f_square - twice_f_dot_h // 2
    hyperplane_degree = 2 * f_square
    assert (theta_degree, fiber_degree, hyperplane_degree) == (2, 2, 4)
    assert len({fiber(point, 5) for point in product(range(5), repeat=4)}) == 25

    for level in (5, 4):
        size = level**4
        hyperplane_bound = hyperplane_degree * level**2
        # At most two theta translates and at most one fiber already containing the pair.
        third_bound = (hyperplane_degree + 2 * theta_degree + fiber_degree) * level**2
        # Four basis points are each counted in three of the four span hyperplanes.
        fifth_bound = 4 * hyperplane_bound - 4 * (3 - 1)
        bounds = (hyperplane_bound, third_bound, hyperplane_bound, fifth_bound)
        assert max(bounds) < size
        remaining = tuple(size - bound for bound in bounds)
        print(f"A[{level}] size {size}; minimum choices at stages 2-5: {remaining}")


def check_two_torsion():
    grid = tuple(product(range(2), repeat=4))
    blocks = {}
    for shift in grid:
        block = set()
        for point in grid:
            x1, x2, x3, x4 = (x ^ y for x, y in zip(point, shift))
            if (x1 * x2 + x3 * x4) % 2:
                block.add(point)
        blocks[shift] = block
    assert all(len(block) == 6 for block in blocks.values())
    assert all(len(left & right) == 2 for left, right in combinations(blocks.values(), 2))
    assert len(set(FRAME_TWO)) == 5 and all(point in grid for point in FRAME_TWO)
    assert all(not set(FRAME_TWO) <= block for block in blocks.values())
    assert len({fiber(point, 2) for point in FRAME_TWO}) > 1
    print(f"A[2] frame: {FRAME_TWO}")

    for points in combinations(FRAME_TWO, 4):
        remaining = set(points)
        witnesses = []
        while remaining:
            for shift, block in blocks.items():
                outside = remaining - block
                if len(outside) == 1:
                    point = outside.pop()
                    witnesses.append((FRAME_TWO.index(point) + 1, "".join(map(str, shift))))
                    remaining.remove(point)
                    break
            else:
                raise AssertionError(f"Missing triangular certificate for {points}")
        omitted = (set(FRAME_TWO) - set(points)).pop()
        print(f"omit {FRAME_TWO.index(omitted) + 1}; (point, theta shift): {witnesses}")
    assert 1**4 < len(FRAME_TWO)
    print("A[2] minimal; |Z| - f^2 = 3")


def check_five_torsion(f, h, pairs):
    from flint import acb, acb_mat, arb, arb_mat, ctx

    ctx.prec = 128
    form_matrices = []
    for form in (f, h):
        matrix = arb_mat(4, 4)
        for (i, j), entry in zip(pairs, form):
            matrix[i, j] = entry
            matrix[j, i] = -entry
        form_matrices.append(matrix)
    f_matrix, h_matrix = form_matrices
    inverse_metric = arb_mat([[1 + int(i == j) for j in range(4)] for i in range(4)])
    root_five = arb(5).sqrt()
    scale = arb(2).sqrt() / (2 * (3 + root_five).sqrt())
    omega = scale * (f_matrix * (1 + 3 / root_five) - h_matrix * (2 / root_five))
    complex_structure = -inverse_metric * omega

    # Symplectic basis (e1, e3; e2, -e4); normalize the a-periods to the identity.
    a_indices = (0, 2)
    b_axes = ((1, 1), (3, -1))
    aa = acb_mat([[complex_structure[i, j] for j in a_indices] for i in a_indices])
    ba = acb_mat([
        [sign * complex_structure[i, j] for j in a_indices] for i, sign in b_axes
    ])
    imaginary_identity = acb_mat([[acb(0, int(i == j)) for j in range(2)] for i in range(2)])
    tau = (imaginary_identity - aa) * ba.inv()
    y00 = tau[0, 0].imag - arb(1) / 5
    y11 = tau[1, 1].imag - arb(1) / 5
    assert y00 > 0 and y00 * y11 - tau[0, 1].imag**2 > 0
    assert 2 * arb.pi() / 5 > 1

    radius = 7
    tail = arb("1e-19")
    assert 40 * arb(-radius**2).exp() < tail
    tail_box = acb(arb(0, tail), arb(0, tail))
    two_pi_i = acb(0, 2 * arb.pi())
    indices = tuple(product(range(-radius, radius + 1), repeat=2))

    def evaluate(point):
        x1, x2, x3, x4 = ((x + 2) % 5 - 2 for x in point)
        a1, a2, b1, b2 = (arb(x) / 5 for x in (x1, x3, x2, -x4))
        coordinates = []
        for epsilon1, epsilon2 in product(range(2), repeat=2):
            total = acb(0)
            for n1, n2 in indices:
                m1, m2 = arb(n1) + arb(epsilon1) / 2, arb(n2) + arb(epsilon2) / 2
                u1, u2 = m1 + b1, m2 + b2
                phase = (tau[0, 0] * u1**2 + 2 * tau[0, 1] * u1 * u2
                         + tau[1, 1] * u2**2 + 2 * (m1 * a1 + m2 * a2))
                total += (two_pi_i * phase).exp()
            coordinates.append(total + tail_box)
        return coordinates

    assert len(set(FRAME_FIVE)) == 5
    assert all(0 <= x < 5 for point in FRAME_FIVE for x in point)
    assert len({fiber(point, 5, sign=1) for point in FRAME_FIVE[:3]}) == 1
    assert fiber(FRAME_FIVE[1], 5) != fiber(FRAME_FIVE[0], 5)
    rows = tuple(evaluate(point) for point in FRAME_FIVE)
    determinants = tuple(abs(acb_mat(list(quadruple)).det()) for quadruple in combinations(rows, 4))
    assert all(determinant > arb(1) / 200 for determinant in determinants), determinants
    print(f"A[5] frame: {FRAME_FIVE}")
    print("A[5] determinant moduli in lexicographic 4-subset order:")
    for determinant in determinants:
        print(determinant.str(10))


def main():
    if not __debug__:
        raise SystemExit("Run the replay with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--a5", action="store_true", help="also certify the concrete A[5] frame with Arb")
    args = parser.parse_args()
    for suffix, expected in SOURCE_HASHES.items():
        path = HERE / (SOURCE + suffix)
        assert sha256(path.read_bytes()).hexdigest() == expected, path
    source = run_path(str(HERE / (SOURCE + ".py")))
    f, h = source["F"], source["H"]
    check_greedy_bounds(f, h, source)
    check_two_torsion()
    if args.a5:
        check_five_torsion(f, h, source["PAIRS"])


if __name__ == "__main__":
    main()
