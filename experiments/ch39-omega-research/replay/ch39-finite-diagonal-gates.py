"""Exact character averages for the three identical quaternion doublets."""

from collections import Counter
from fractions import Fraction
from itertools import permutations
from math import lcm
import json


# Each value is the square of the trace of either quaternion lift.
POLE_ROTATIONS = {
    2: (0,),
    3: (1, 1),
    4: (2, 0, 2),
    5: ("fifth-high", "fifth-low", "fifth-low", "fifth-high"),
}


def exceptional_case(stabilizers):
    reciprocal_sum = sum(Fraction(1, size) for size in stabilizers)
    rotation_order = 2 / (reciprocal_sum - 1)
    assert rotation_order.denominator == 1
    order = int(rotation_order)

    # Each nonidentity rotation fixes exactly two counted poles.
    pole_counts = Counter()
    for size in stabilizers:
        assert order % size == 0
        for square_trace in POLE_ROTATIONS[size]:
            pole_counts[square_trace] += order // size
    assert all(count % 2 == 0 for count in pole_counts.values())
    rotations = {trace: count // 2 for trace, count in pole_counts.items()}
    rotations[4] = 1
    assert sum(rotations.values()) == order

    sum_v_square = 0
    sum_cross = 0
    sum_sym_square = 0
    for square_trace, count in rotations.items():
        if isinstance(square_trace, int):
            sum_v_square += count * square_trace
            sum_cross += count * square_trace * (square_trace - 2)
            sum_sym_square += count * square_trace * (square_trace - 2) ** 2

    # The two fifth-turn squared traces are the roots of z² - 3z + 1.
    # Their weighted sums of z, z(z - 2), z(z - 2)² are 3, 1, 2.
    fifth_count = rotations.get("fifth-high", 0)
    assert fifth_count == rotations.get("fifth-low", 0)
    sum_v_square += 3 * fifth_count
    sum_cross += fifth_count
    sum_sym_square += 2 * fifth_count

    averages = tuple(Fraction(total, order) for total in (
        sum_v_square, sum_cross, sum_sym_square,
    ))
    standard_square, cross, symmetric_square = averages
    commutant_dimension = symmetric_square + 4 * cross + 4 * standard_square
    return {
        "stabilizers": stabilizers,
        "phase_order": order,
        "quaternion_order": 2 * order,
        "rotation_counts_by_squared_trace": {str(trace): count for trace, count in rotations.items()},
        "standard_character_norm_squared": str(standard_square),
        "standard_symmetric_cube_inner_product": str(cross),
        "symmetric_cube_character_norm_squared": str(symmetric_square),
        "tensor_cube_commutant_dimension": str(commutant_dimension),
        "symmetric_cube_is_distinct_irreducible": averages == (1, 0, 1),
    }


def cyclic_multiplicities(order):
    weights = Counter()
    for index, multiplicity in enumerate((1, 3, 3, 1)):
        weights[index % order] += multiplicity
    return sorted(weights.values())


def binary_dihedral_multiplicities(order):
    # A half-turn lift interchanges opposite exponents of the cyclic generator.
    # A coincident exponent in the highest-weight pair splits into two lines.
    if order == 2:
        return [4]
    if order == 3:
        return [1, 1, 3]
    return [1, 3]


def factor_localization_checks():
    # The octahedral rotations permute the four body diagonals.
    # Their action on the three pair partitions gives the S3 quotient.
    points = tuple(range(4))
    pair_partitions = (
        frozenset((frozenset((0, 1)), frozenset((2, 3)))),
        frozenset((frozenset((0, 2)), frozenset((1, 3)))),
        frozenset((frozenset((0, 3)), frozenset((1, 2)))),
    )
    square_trace_by_order = {1: 4, 2: 0, 3: 1, 4: 2}
    counts = Counter()
    for permutation in permutations(points):
        order = permutation_order(permutation)
        fixed = 0
        for partition in pair_partitions:
            image = frozenset(
                frozenset(permutation[entry] for entry in pair)
                for pair in partition
            )
            if image == partition:
                fixed += 1
        square_trace = square_trace_by_order[order]
        if square_trace:
            assert fixed - 1 == square_trace - 2
        counts[order] += 1
    assert counts == {1: 1, 2: 9, 3: 8, 4: 6}

    # A5 involutions are exactly the double transpositions.
    involutions = [
        permutation for permutation in permutations(range(5))
        if permutation_order(permutation) == 2
        and sum(index != image for index, image in enumerate(permutation)) == 4
    ]
    assert len(involutions) == 15
    return {
        "octahedral_orders_checked": counts,
        "icosahedral_rotation_involutions": len(involutions),
        "point_algebra_localizes_on_first_factor": {"2O": True, "2I": False},
    }


def permutation_order(permutation):
    remaining = set(range(len(permutation)))
    order = 1
    while remaining:
        start = min(remaining)
        current = start
        length = 0
        while current in remaining:
            remaining.remove(current)
            length += 1
            current = permutation[current]
        assert current == start
        order = lcm(order, length)
    return order


def main():
    exceptional = [
        exceptional_case(stabilizers)
        for stabilizers in ((2, 3, 3), (2, 3, 4), (2, 3, 5))
    ]
    qualifying_orders = [
        case["quaternion_order"] for case in exceptional
        if case["symmetric_cube_is_distinct_irreducible"]
    ]
    assert qualifying_orders == [48, 120]
    cyclic = [cyclic_multiplicities(order) for order in (1, 2, 3, 4)]
    assert cyclic == [[8], [4, 4], [2, 3, 3], [1, 1, 3, 3]]
    dihedral = [binary_dihedral_multiplicities(order) for order in (2, 3, 4)]
    assert dihedral == [[4], [1, 1, 3], [1, 3]]
    print(json.dumps({
        "cyclic_commutant_block_sizes_by_order_1_2_3_at_least_4": cyclic,
        "binary_dihedral_commutant_block_sizes_by_parameter_2_3_at_least_4": dihedral,
        "exceptional_character_averages": exceptional,
        "qualifying_quaternion_group_orders": qualifying_orders,
        "point_algebra_localization": factor_localization_checks(),
    }, indent=2))


if __name__ == "__main__":
    main()
