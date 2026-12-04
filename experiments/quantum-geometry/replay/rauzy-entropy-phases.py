#!/usr/bin/env python3
"""Certify two Rauzy crossing-count coefficients with integer intervals."""

from collections import Counter
from functools import lru_cache
from math import isqrt
import sys


# An interval (lo, hi) represents [lo / SCALE, hi / SCALE].
SCALE = 10**105
BULK_POLYNOMIAL = (-1, -1, -1, 1)
CONTACT_MINUS = (-1, -2, 0, 0, 1)
CONTACT_PLUS = (1, -2, 0, 0, 1)
ZERO_CARRY = (0, 0, 0)
ROOT_STATE = (0, 0, *ZERO_CARRY)
STATE_COUNT = 135
APPROXIMATION_DEPTH = 72
OVERLAP_DEPTH = 160
DIRECTIONS = (
    ((1, 0, 1), (8900600149142571883357453988,
                 13739758656596844404774656555,
                 16370755967775119680026331092)),
    ((0, 1, 1), (11634707961141826489768383643,
                 17960370845495666879552491457,
                 21399564253712918373007320052)),
    ((3, 4, 5), (14648126457344038170417237887,
                 22612151868726100489810127707,
                 26942104981695021236930413548)),
    ((-4, 3, 5), (-139655342665200657259038669,
                  -215584418036017210811619228,
                  -256866222058998714665940856)),
)
TARGETS = ((112957, 112966), (114920, 114927))


def integer(value):
    return value * SCALE, value * SCALE


ZERO = integer(0)
ONE = integer(1)


def add(left, right):
    return left[0] + right[0], left[1] + right[1]


def negate(interval):
    return -interval[1], -interval[0]


def sub(left, right):
    return add(left, negate(right))


def scale(factor, interval):
    if factor < 0:
        return factor * interval[1], factor * interval[0]
    return factor * interval[0], factor * interval[1]


def multiply(left, right):
    products = [a * b for a in left for b in right]
    return min(products) // SCALE, -(-max(products) // SCALE)


def divide(numerator, denominator):
    assert denominator[0] > 0, "division requires a positive denominator"
    floors = [SCALE * a // b for a in numerator for b in denominator]
    return min(floors), max(floors) + 1


def square(interval):
    low, high = interval
    minimum = 0 if low <= 0 <= high else min(low * low, high * high)
    maximum = max(low * low, high * high)
    return minimum // SCALE, -(-maximum // SCALE)


def square_root(interval):
    assert interval[0] >= 0, "square root requires a nonnegative interval"
    return isqrt(interval[0] * SCALE), isqrt(interval[1] * SCALE) + 1


def power(interval, exponent):
    result = ONE
    for _ in range(exponent):
        result = multiply(result, interval)
    return result


def root_interval(coefficients, lower_tenths, upper_tenths):
    """Bisect a sign-changing bracket for the designated root above 1."""
    degree = len(coefficients) - 1

    def sign_value(x):
        # This is SCALE**degree times the polynomial evaluated at x/SCALE.
        result = coefficients[-1]
        for k in range(1, degree + 1):
            result = result * x + coefficients[degree - k] * SCALE**k
        return result

    low = lower_tenths * SCALE // 10
    high = upper_tenths * SCALE // 10
    assert sign_value(low) < 0 < sign_value(high), "invalid initial root bracket"
    while high - low > 1:
        middle = (low + high) // 2
        if sign_value(middle) < 0:
            low = middle
        else:
            high = middle
    assert sign_value(low) < 0 < sign_value(high), "invalid final root bracket"
    return low, high


def embedding(beta, inverse_beta):
    real = divide(sub(ONE, beta), integer(2))
    imaginary = square_root(sub(inverse_beta, square(real)))
    real_squared = sub(square(real), square(imaginary))
    imaginary_squared = scale(2, multiply(real, imaginary))

    def coordinates(carry):
        a, b, c = carry
        return (
            add(integer(a), add(scale(b, real), scale(c, real_squared))),
            add(scale(b, imaginary), scale(c, imaginary_squared)),
        )

    return coordinates


def successors(state):
    i, j, a, b, c = state
    for u in range(1 if i == 2 else 2):
        for v in range(1 if j == 2 else 2):
            k = a + v - u
            yield (i + 1 if u else 0, j + 1 if v else 0, b - k, c - k, k)


def transfer_graph(within):
    states = [ROOT_STATE]
    indices = {ROOT_STATE: 0}
    edges = []
    for state in states:
        targets = []
        for successor in successors(state):
            if within(successor[2:], 5):
                if successor not in indices:
                    assert len(states) < STATE_COUNT, "too many transfer states"
                    indices[successor] = len(states)
                    states.append(successor)
                targets.append(indices[successor])
        edges.append(targets)
    return states, indices, edges


def cyclic_components(edges):
    reachable = []
    for start in range(len(edges)):
        seen = {start}
        queue = [start]
        for vertex in queue:
            for target in edges[vertex]:
                if target not in seen:
                    seen.add(target)
                    queue.append(target)
        reachable.append(seen)

    components = []
    for start, seen in enumerate(reachable):
        component = {vertex for vertex in seen if start in reachable[vertex]}
        if min(component) == start and (len(component) > 1 or start in edges[start]):
            components.append(component)
    return components


def verify_graph(states, indices, edges):
    parts = cyclic_components(edges)
    assert len(states) == STATE_COUNT, "wrong number of transfer states"
    assert sum(map(len, edges)) == 213, "wrong number of transfer arcs"
    assert sorted(map(len, parts)) == [3, 14], "wrong cyclic components"

    diagonal = [indices[(i, i, *ZERO_CARRY)] for i in range(3)]
    assert set(diagonal) in parts, "missing diagonal component"
    diagonal_arcs = [
        [diagonal.index(target) for target in edges[vertex] if target in diagonal]
        for vertex in diagonal
    ]
    assert diagonal_arcs == [[0, 1], [0, 2], [0]], "wrong diagonal component"

    contact = next(part for part in parts if len(part) == 14)
    first = indices[(0, 1, 0, 2, -1)]
    second = indices[(1, 0, 0, -2, 1)]
    marked = {first, second}
    assert marked <= contact, "marked states are outside the contact component"
    for start, other in ((first, second), (second, first)):
        counts = Counter()
        pending = [(start, 0, frozenset())]
        while pending:
            vertex, distance, seen = pending.pop()
            for target in edges[vertex]:
                if target in marked:
                    counts[(target, distance + 1)] += 1
                elif target in contact:
                    assert target not in seen, "cycle avoiding the marked states"
                    pending.append((target, distance + 1, seen | {target}))
        assert counts == Counter({(start, 3): 2, (other, 4): 1}), (
            "wrong contact first-passage counts"
        )


def row_step(row, edges):
    result = [ZERO] * len(row)
    for source, entry in enumerate(row):
        for target in edges[source]:
            result[target] = add(result[target], entry)
    return result


def apply_power(row, exponent, edges):
    for _ in range(exponent):
        row = row_step(row, edges)
    return row


def apply_polynomial(row, polynomial, edges):
    result = [ZERO] * len(row)
    for coefficient in reversed(polynomial):
        result = [
            add(entry, multiply(coefficient, original))
            for entry, original in zip(row_step(result, edges), row)
        ]
    return result


def evaluate_polynomial(polynomial, argument):
    result = ZERO
    for coefficient in reversed(polynomial):
        result = add(coefficient, multiply(result, argument))
    return result


def quotient_at_root(coefficients, root):
    """Enclose the coefficients after synthetic division by X - root."""
    descending = []
    term = integer(coefficients[-1])
    for coefficient in reversed(coefficients[1:-1]):
        descending.append(term)
        term = add(integer(coefficient), multiply(root, term))
    descending.append(term)
    return tuple(reversed(descending))


def projector_row(root, factors, edges):
    """Evaluate e_0^T Q(A) / Q(root), with Q = charpoly(A) / (X - root)."""
    zero_multiplicity = len(edges) - 11
    row = [ONE] + [ZERO] * (len(edges) - 1)
    row = apply_power(row, zero_multiplicity, edges)
    denominator = power(root, zero_multiplicity)
    for factor in factors:
        row = apply_polynomial(row, factor, edges)
        denominator = multiply(denominator, evaluate_polynomial(factor, root))
    if denominator[1] < 0:
        return [divide(negate(entry), negate(denominator)) for entry in row]
    return [divide(entry, denominator) for entry in row]


def norm_upper(row):
    return sum(max(abs(low), abs(high)) for low, high in row)


def overlap_evaluator(inverse_beta, within):
    weights = [ONE]
    for _ in range(OVERLAP_DEPTH):
        weights.append(multiply(weights[-1], inverse_beta))
    tile_areas = [ONE, sub(ONE, weights[3]), inverse_beta]

    @lru_cache(maxsize=1024)
    def overlap(start):
        if not within(start[2:], 4):
            return ZERO

        live = Counter({start: 1})
        total = ZERO
        for depth, weight in enumerate(weights):
            hits = [0, 0, 0]
            following = Counter()
            unresolved = 0
            for state, multiplicity in live.items():
                i, j = state[:2]
                if state[2:] == ZERO_CARRY:
                    hits[max(i, j)] += multiplicity
                elif depth == OVERLAP_DEPTH:
                    unresolved += multiplicity
                else:
                    for successor in successors(state):
                        if within(successor[2:], 4):
                            following[successor] += multiplicity

            exact_hits = ZERO
            for count, area in zip(hits, tile_areas):
                exact_hits = add(exact_hits, scale(count, area))
            total = add(total, multiply(weight, exact_hits))
            total = add(total, (0, weight[1] * unresolved))
            live = following
            if not live:
                break
        return total

    return overlap


def main():
    beta = root_interval(BULK_POLYNOMIAL, 18, 19)
    rho = root_interval(CONTACT_MINUS, 13, 15)
    inverse_beta = divide(ONE, beta)
    coordinates = embedding(beta, inverse_beta)
    assert 16 * inverse_beta[1] < 9 * SCALE, "requires r < 3/4"

    @lru_cache(maxsize=8192)
    def within(carry, radius):
        real, imaginary = coordinates(carry)
        lower_squared = square(real)[0] + square(imaginary)[0]
        return lower_squared <= radius * radius * SCALE

    states, indices, edges = transfer_graph(within)
    verify_graph(states, indices, edges)
    bulk = tuple(map(integer, BULK_POLYNOMIAL))
    contact_minus = tuple(map(integer, CONTACT_MINUS))
    contact_plus = tuple(map(integer, CONTACT_PLUS))
    bulk_row = projector_row(
        beta, (quotient_at_root(BULK_POLYNOMIAL, beta), contact_minus, contact_plus), edges
    )
    contact_row = projector_row(
        rho, (bulk, contact_plus, quotient_at_root(CONTACT_MINUS, rho)), edges
    )

    depth = APPROXIMATION_DEPTH - 2
    power_row = apply_power([ONE] + [ZERO] * (len(states) - 1), depth, edges)
    beta_power = power(beta, depth)
    residual = [
        sub(entry, multiply(beta_power, bulk_entry))
        for entry, bulk_entry in zip(power_row, bulk_row)
    ]
    modulus = multiply((0, norm_upper(residual)), power(inverse_beta, depth))[1]
    projection_norm = norm_upper(contact_row)
    error = multiply((0, projection_norm), (0, modulus))[1]
    assert projection_norm < 44 * SCALE, "projector norm bound failed"
    assert modulus < 176 * SCALE // 10**9, "overlap modulus bound failed"
    assert error < 773 * SCALE // 10**8, "directional error bound failed"

    overlap = overlap_evaluator(inverse_beta, within)
    distance_limit = power(inverse_beta, APPROXIMATION_DEPTH)
    values = []
    for (real, imaginary, denominator), carry in DIRECTIONS:
        x, y = coordinates(carry)
        target_x = divide(integer(real), integer(denominator))
        target_y = divide(integer(imaginary), integer(denominator))
        distance_squared = add(square(sub(x, target_x)), square(sub(y, target_y)))
        assert distance_squared[1] < distance_limit[0], f"bad carry for {(real, imaginary)}"

        value = ZERO
        for state, entry in zip(states, contact_row):
            if entry == ZERO:
                continue
            shifted = state[:2] + tuple(a + b for a, b in zip(state[2:], carry))
            deficit = sub(overlap(state), overlap(shifted))
            value = add(value, multiply(entry, deficit))
        values.append(add(value, (-error, error)))

    for index, (lower, upper) in enumerate(TARGETS):
        low, high = add(values[2 * index], values[2 * index + 1])
        assert lower * SCALE <= low * 10**5 <= high * 10**5 <= upper * SCALE, (
            f"interval inclusion failed for directional pair {index + 1}"
        )

    for lower, upper in TARGETS:
        print(f"[{lower // 10**5}.{lower % 10**5:05d}, {upper // 10**5}.{upper % 10**5:05d}]")
    print("135 states, 213 arcs, 2 cyclic components of sizes 3 and 14")
    print("Signed projection, translation errors, and both interval inclusions certified")
    return 0


if __name__ == "__main__":
    if not __debug__:
        print("Certificate requires Python assertions to be enabled.", file=sys.stderr)
        sys.exit(2)
    try:
        sys.exit(main())
    except AssertionError as error:
        print(f"Certificate failed: {error}", file=sys.stderr)
        sys.exit(1)
