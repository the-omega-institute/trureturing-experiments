"""Exact unequal-weight witness on the five-face #3420 spin-link diagram."""

from fractions import Fraction
import json


# Use homogeneous lifts h=(s,j) in the (I,J) plane. A unit lift is h/||h||.
# The short lift of the second pinned path is -K^{-1}, which gives the same
# physical rotation as K^{-1}. The first edge of each two-edge path is I.
PATHS = ((0, 1), (0, 2, 1), (0, 3, 1), (0, 4, 1), (0, 5, 1))
LIFTS = ((1, 7), (7, 24), (0, 1), (3, 4), (-3, 4))
FACES = (
    (0, 1, Fraction(1)),
    (0, 2, Fraction(1)),
    (1, 2, Fraction(425, 336)),
    (1, 3, Fraction(625, 429)),
    (2, 4, Fraction(1)),
)
FREE = range(3)


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def oriented_area(left, right):
    return left[0] * right[1] - left[1] * right[0]


def positive_pivots(matrix):
    """Give the exact pivots of symmetric elimination, preserving the input."""
    remainder = [row[:] for row in matrix]
    pivots = []
    for i in FREE:
        pivot = remainder[i][i]
        assert pivot > 0
        pivots.append(pivot)
        for j in range(i + 1, len(matrix)):
            for k in range(i + 1, len(matrix)):
                remainder[j][k] -= remainder[j][i] * remainder[i][k] / pivot
    return pivots


def main():
    norms_squared = [dot(lift, lift) for lift in LIFTS]
    left_pin, right_pin = LIFTS[3:]
    assert Fraction(dot(left_pin, right_pin), 25) == Fraction(7, 25)
    assert Fraction(oriented_area(left_pin, right_pin), 25) == Fraction(24, 25)
    # A, v, u, w, B lie in strict order on the short arc. All lifts have j>0.
    ordered = (3, 1, 0, 2, 4)
    assert all(lift[1] > 0 for lift in LIFTS)
    assert all(oriented_area(LIFTS[i], LIFTS[j]) > 0 for i, j in zip(ordered, ordered[1:]))
    assert all(weight > 0 for _, _, weight in FACES)
    assert FACES[3][2] != FACES[4][2]

    gradient = [Fraction(0) for _ in FREE]
    axial = [[Fraction(0) for _ in FREE] for _ in FREE]
    normal = [[Fraction(0) for _ in FREE] for _ in FREE]
    costs = {}
    energy = Fraction(0)
    for i, j, weight in FACES:
        # Ordered loop p_i p_j^{-1} has spin product q_j^{-1} q_i.
        # Its scalar numerator is the dot product and its J numerator is
        # the negative oriented area, with the same sqrt(N_i N_j) denominator.
        scalar = dot(LIFTS[i], LIFTS[j])
        area = oriented_area(LIFTS[i], LIFTS[j])
        denominator = norms_squared[i] * norms_squared[j]
        assert 0 < scalar and 0 < scalar**2 < denominator
        cost = Fraction(area**2, denominator)
        assert cost == 1 - Fraction(scalar**2, denominator)
        costs[f"f{i}{j}"] = str(cost)
        energy += weight * cost

        # Angular variables increase toward J from I. Normal coordinates
        # perturb h_i by z_i e before normalizing, with e a unit plane normal.
        # These are half-Hessian blocks in this nonsingular chart.
        torque = weight * Fraction(2 * scalar * area, denominator)
        axial_coefficient = weight * (1 - 2 * cost)
        for vertex, sign in ((i, -1), (j, 1)):
            if vertex in FREE:
                gradient[vertex] += sign * torque
                axial[vertex][vertex] += axial_coefficient
                normal[vertex][vertex] += weight * Fraction(
                    scalar**2, denominator * norms_squared[vertex]
                )
        if i in FREE and j in FREE:
            axial[i][j] -= axial_coefficient
            axial[j][i] -= axial_coefficient
            normal[i][j] -= weight * Fraction(scalar, denominator)
            normal[j][i] -= weight * Fraction(scalar, denominator)

    assert gradient == [0, 0, 0]
    assert energy == Fraction(10603, 15600)
    assert tuple(costs.values()) == ("1/50", "1/50", "49/625", "1936/15625", "9/25")
    axial_pivots = positive_pivots(axial)
    normal_pivots = positive_pivots(normal)

    print(json.dumps({
        "graph_merge": "c29b7a9a6b162a202ef98562da47622ef182a67e",
        "paths": PATHS,
        "face_weights": {f"f{i}{j}": str(weight) for i, j, weight in FACES},
        "homogeneous_lifts_p0_to_p4": LIFTS,
        "cos_free_separation": str(Fraction(dot(LIFTS[1], LIFTS[2]), 25)),
        "unweighted_face_costs": costs,
        "energy": str(energy),
        "axial_gradient": list(map(str, gradient)),
        "half_hessian_axial_pivots": list(map(str, axial_pivots)),
        "half_hessian_each_of_two_normal_pivots": list(map(str, normal_pivots)),
        "hessian_inertia_positive_zero_negative": [9, 0, 0],
    }, indent=2))


if __name__ == "__main__":
    main()
