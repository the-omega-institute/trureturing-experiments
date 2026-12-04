#!/usr/bin/env python3
"""Verify native Cayley right returns with exact arithmetic.

SymPy supplies univariate factorization, root counts and field remainders.
"""

from collections import Counter, defaultdict, deque
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import gcd


def multiply(first, second):
    a, b, c, d = first
    e, f, g, h = second
    return (
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g - b * h + c * e + d * f,
        a * h + b * g - c * f + d * e,
    )


def conjugate(quaternion):
    return quaternion[0], *(-coordinate for coordinate in quaternion[1:])


def dot(first, second):
    return sum(a * b for a, b in zip(first, second))


def gate_numerator(start, address):
    signs = tuple(1 if address % prime == 0 else -1 for prime in (2, 3, 5, 7, 11, 13))
    left, right = (1, *signs[:3]), (1, *signs[3:])
    return multiply(multiply(left, start), conjugate(right))


def gate(start, address):
    numerator = gate_numerator(start, address)
    assert all(coordinate % 4 == 0 for coordinate in numerator)
    return tuple(coordinate // 4 for coordinate in numerator)


def signed_word(start, word):
    output = start
    for address in word:
        output = gate(output, address)
    return output

UNITS = tuple(
    tuple(2 * sign * (coordinate == axis) for coordinate in range(4))
    for axis, sign in product(range(4), (-1, 1))
) + tuple(product((-1, 1), repeat=4))
FAMILY = ((1, 0, 0, 0), (0, 1, 1, 0), (0, 0, 0, 1))
EDGE = (4, 0, 0, 0, -4)
DIAGONAL = (16, 0, -32, 0, 16)


def evaluate_action(left, right, quaternion):
    return multiply(multiply(left, quaternion), conjugate(right))


def gram_difference(first, second, target):
    coefficients = [-coefficient for coefficient in target]
    for left_degree, right_degree in product(range(3), repeat=2):
        coefficients[left_degree + right_degree] += dot(first[left_degree], second[right_degree])
    return tuple(coefficients)


def check_rational_slopes(action_images):
    endpoint_pairs = Counter()
    candidate_checks = Counter()
    zero_pairs = []
    differences = set()
    for left, right, image in action_images:
        difference = gram_difference(FAMILY, image, EDGE)
        differences.add(difference)
        nonzero = [index for index, coefficient in enumerate(difference) if coefficient]
        if not nonzero:
            zero_pairs.append((left, right))
            continue
        content = gcd(*difference)
        absolute_constant = abs(difference[nonzero[0]]) // content
        absolute_leading = abs(difference[nonzero[-1]]) // content
        endpoint_pairs[absolute_constant, absolute_leading] += 1
        for numerator, denominator in product(
            range(1, absolute_constant + 1), range(1, absolute_leading + 1)
        ):
            if (
                numerator >= denominator
                or absolute_constant % numerator
                or absolute_leading % denominator
                or gcd(numerator, denominator) != 1
            ):
                continue
            slope = Fraction(numerator, denominator)
            assert sum(coefficient * slope**index for index, coefficient in enumerate(difference))
            candidate_checks[slope] += 1
    assert len(differences) == 73
    assert endpoint_pairs == {
        (1, 1): 252, (1, 2): 16, (1, 3): 96,
        (2, 1): 16, (3, 1): 96, (3, 3): 96,
    }
    assert candidate_checks == {Fraction(1, 3): 192, Fraction(1, 2): 16}
    assert len(zero_pairs) == 4
    assert all(left == right and abs(left[1]) + abs(left[2]) == 2 for left, right in zero_pairs)
    print("576 signed factor pairs, 73 comparison polynomials, 208 rational-root checks")


def all_factor_pairs():
    return [
        (left, right, tuple(evaluate_action(left, right, vector) for vector in FAMILY))
        for left, right in product(UNITS, repeat=2)
    ]


def check_native_generation():
    letters = tuple((1, *signs) for signs in product((-1, 1), repeat=3))
    generators = tuple(product(letters, repeat=2))
    identity = ((2, 0, 0, 0),) * 2
    seen = {identity}
    pending = [identity]
    while pending:
        left, right = pending.pop()
        for left_letter, right_letter in generators:
            following = (
                tuple(value // 2 for value in multiply(left_letter, left)),
                tuple(value // 2 for value in multiply(right_letter, right)),
            )
            if following not in seen:
                seen.add(following)
                pending.append(following)
    assert seen == set(product(UNITS, repeat=2))


def right_transition_graph(actions, local_pairs, representative):
    transitions = defaultdict(set)
    for left, right in actions.values():
        image = tuple(evaluate_action(left, right, vector) for vector in FAMILY)
        middle = representative(tuple(tuple(4 * value for value in vector) for vector in image))
        for first, second in local_pairs:
            preceding = representative(tuple(evaluate_action(left, right, vector) for vector in first))
            following = representative(tuple(evaluate_action(left, right, vector) for vector in second))
            transitions[preceding, middle].add((middle, following))
            transitions[following, middle].add((middle, preceding))
    return transitions


def shortest_return(transitions, start, target):
    pending = deque((step, (start, step)) for step in transitions.get(start, ()))
    seen = set()
    while pending:
        current, route = pending.popleft()
        if current == target:
            return route
        if current in seen:
            continue
        seen.add(current)
        pending.extend((following, (*route, following)) for following in transitions.get(current, ()))
    return ()


def negate(vertex):
    return tuple(tuple(-coefficient for coefficient in coordinate) for coordinate in vertex)


def verify_six_leg_word():
    left = (0, 2, 0, 0)
    right = (1, 1, 1, 1)
    start = ((16, 0, 0, 16), (0, 16, 16, -32))
    word = (1, 3)
    route = [start]
    for _ in range(6):
        vertex = route[-1]
        image = tuple(signed_word(vector, word) for vector in vertex)
        assert all(
            evaluate_action(left, right, first) == tuple(4 * value for value in second)
            for first, second in zip(vertex, image)
        )
        route.append(image)
    assert route[-1] == negate(start)
    route.append(negate(route[1]))

    def inner_product(first, second):
        quadratic = dot(first[1], second[1])
        return (
            dot(first[0], second[0]) + quadratic,
            dot(first[0], second[1]) + dot(first[1], second[0]) - 2 * quadratic,
        )

    for first, second, third in zip(route, route[1:], route[2:]):
        assert inner_product(first, first) == (2048, -4096)
        assert inner_product(first, second) == (-1024, 3072)
        assert inner_product(first, third) == (1024, -2048)
    print("The registered two-address word (1, 3) gives the six-leg antipodal return.")


def check_real_slopes(action_images):
    from sympy import Poly, symbols

    slope = symbols("t")
    actions = {image: (left, right) for left, right, image in action_images}
    assert len(actions) == 288
    edge_images = defaultdict(set)
    for image in actions:
        difference = gram_difference(FAMILY, image, EDGE)
        edge_images[Poly.from_list(difference[::-1], slope)].add(image)
    regular = edge_images.pop(Poly(0, slope))
    exceptional = defaultdict(set)
    for polynomial, images in edge_images.items():
        for factor, _ in polynomial.factor_list()[1]:
            open_roots = factor.count_roots(0, 1) - (factor.eval(0) == 0) - (factor.eval(1) == 0)
            if open_roots:
                assert open_roots == 1
                exceptional[factor].update(images)
    assert len(exceptional) == 23
    off_square_returns = {}
    for factor, extra in exceptional.items():
        pairs = [
            (first, second)
            for first, second in combinations(regular | extra, 2)
            if Poly.from_list(gram_difference(first, second, DIAGONAL)[::-1], slope)
            .rem(factor).is_zero
        ]
        alternate = [(first, second) for first, second in pairs if first in extra or second in extra]
        assert sum(first in regular and second in regular for first, second in pairs) == 1
        if not alternate:
            continue
        if factor.degree() == 4:
            assert len(alternate) == 1 and all(image in extra for image in alternate[0])
            active_neighbors = {image for pair in pairs for image in pair}
            for image in alternate[0]:
                left, right = actions[image]
                inverse_image = tuple(
                    evaluate_action(conjugate(left), conjugate(right), vector)
                    for vector in FAMILY
                )
                assert inverse_image not in active_neighbors

        @cache
        def representative(coefficients):
            return tuple(
                tuple(Poly.from_list(coordinate[::-1], slope).rem(factor).all_coeffs())
                for coordinate in zip(*coefficients)
            )

        transitions = right_transition_graph(actions, pairs, representative)
        base = representative(tuple(tuple(16 * value for value in vector) for vector in FAMILY))
        shortest_positive = None
        shortest_negative = None
        for image in set(vertex for pair in alternate for vertex in pair) & extra:
            neighbor = representative(tuple(tuple(4 * value for value in vector) for vector in image))
            start = (base, neighbor)
            for target, expected in ((start, 4), (tuple(map(negate, start)), 6)):
                route = shortest_return(transitions, start, target)
                if factor.degree() == 2:
                    assert len(route) == expected + 1
                if not route:
                    continue
                length = len(route) - 1
                if target == start:
                    shortest_positive = length if shortest_positive is None else min(shortest_positive, length)
                else:
                    shortest_negative = length if shortest_negative is None else min(shortest_negative, length)
        off_square_returns[str(factor.as_expr())] = (
            len(extra), len(alternate), shortest_positive, shortest_negative,
        )
        representative.cache_clear()
    assert off_square_returns == {
        "3*t**4 + 2*t**3 + 2*t**2 - 2*t - 1": (4, 1, None, None),
        "3*t**4 + 2*t**3 - 2*t**2 + 2*t - 1": (4, 1, None, None),
        "3*t**4 - 2*t**3 + 2*t**2 + 2*t - 1": (4, 1, None, None),
        "t**2 + 2*t - 1": (10, 27, 4, 6),
        "t**4 + 2*t**3 + 2*t**2 + 2*t - 3": (4, 1, None, None),
    }
    for factor, counts in sorted(off_square_returns.items()):
        print(f"{factor}: extra neighbors, additional turns, and shortest positive/negative returns {counts}")
    print(f"{len(exceptional)} open-interval roots of distinct irreducible edge factors")


if __name__ == "__main__":
    check_native_generation()
    action_images = all_factor_pairs()
    check_rational_slopes(action_images)
    check_real_slopes(action_images)
    verify_six_leg_word()
