#!/usr/bin/env python3
"""Certify the folded Rauzy modes and two signed covariogram projections."""

from collections import Counter, deque
from itertools import product
from math import comb, isqrt


ZERO_CARRY = (0, 0, 0)
ROOT = (0, 0, *ZERO_CARRY)
CARRY_CUTOFF = 20
SCALE = 1 << 832
APPROXIMATION_DEPTH = 410
ABSORPTION_DEPTH = 790
SAMPLE_START = 10
BULK = (-1, -1, -1, 1)
CONTACT = (-1, -2, 0, 0, 1)


def digits(run):
    return range(1 if run == 2 else 2)


def next_run(run, digit):
    return run + 1 if digit else 0


def update(carry, difference):
    a, b, c = carry
    k = a + difference
    return b - k, c - k, k


def successors(state):
    i, j, *carry = state
    for u, v in product(digits(i), digits(j)):
        yield next_run(i, u), next_run(j, v), *update(carry, v - u)


def cutoff_successors(state):
    for child in successors(state):
        if max(map(abs, child[2:])) <= CARRY_CUTOFF:
            yield child


def fold(state):
    i, j, a, b, c = state
    return min(state, (j, i, -a, -b, -c))


def graph(roots, step):
    states = list(roots)
    indices = {state: index for index, state in enumerate(states)}
    edges = []
    for state in states:
        row = []
        for child in step(state):
            if child not in indices:
                indices[child] = len(states)
                states.append(child)
            row.append(indices[child])
        edges.append(row)
    return states, edges, indices


def reverse(edges):
    incoming = [[] for _ in edges]
    for source, row in enumerate(edges):
        for target in row:
            incoming[target].append(source)
    return incoming


def cyclic_components(edges):
    incoming = reverse(edges)
    visited, finishing_order = set(), []
    for root in range(len(edges)):
        if root in visited:
            continue
        visited.add(root)
        stack = [(root, iter(edges[root]))]
        while stack:
            vertex, row = stack[-1]
            target = next(row, None)
            if target is None:
                stack.pop()
                finishing_order.append(vertex)
            elif target not in visited:
                visited.add(target)
                stack.append((target, iter(edges[target])))
    visited.clear()
    for root in reversed(finishing_order):
        if root in visited:
            continue
        visited.add(root)
        component, stack = {root}, [root]
        while stack:
            for vertex in incoming[stack.pop()]:
                if vertex not in visited:
                    visited.add(vertex)
                    component.add(vertex)
                    stack.append(vertex)
        if len(component) > 1 or root in edges[root]:
            yield component


def first_returns(edges, component, marked, start):
    returns = Counter()
    seen = {start}
    stack = [(start, 0, frozenset())]
    while stack:
        vertex, length, passed = stack.pop()
        for target in edges[vertex]:
            if target not in component:
                continue
            seen.add(target)
            if target in marked:
                returns[target, length + 1] += 1
            else:
                assert target not in passed
                stack.append((target, length + 1, passed | {target}))
    return returns, seen


def indefinitely_extendible(edges):
    incoming = reverse(edges)
    degrees = list(map(len, edges))
    dead = deque(vertex for vertex, degree in enumerate(degrees) if degree == 0)
    while dead:
        for vertex in incoming[dead.popleft()]:
            degrees[vertex] -= 1
            if degrees[vertex] == 0:
                dead.append(vertex)
    return {vertex for vertex, degree in enumerate(degrees) if degree > 0}


def triple_successors(state, allowed):
    i, j, k, c, d = state
    for u, v, w in product(digits(i), digits(j), digits(k)):
        first = next_run(i, u)
        second = next_run(j, v)
        third = next_run(k, w)
        new_c, new_d = update(c, v - u), update(d, w - u)
        other = tuple(y - x for x, y in zip(new_c, new_d))
        if {(first, second, *new_c), (first, third, *new_d),
                (second, third, *other)} <= allowed:
            yield first, second, third, new_c, new_d


def row_step(row, edges):
    result = Counter()
    for source, entry in row.items():
        for target in edges[source]:
            result[target] += entry
    return result


def verify_graphs():
    roots = [(i, i, *ZERO_CARRY) for i in range(3)]
    pairs, pair_edges, _ = graph(roots, cutoff_successors)
    pair_components = list(cyclic_components(pair_edges))
    assert (len(pairs), sum(map(len, pair_edges)),
            sorted(map(len, pair_components))) == (2853, 4745, [3, 14])
    allowed = {pairs[vertex] for vertex in indefinitely_extendible(pair_edges)}
    assert len(allowed) == 33
    print("pair: 2853 states, 4745 arcs, 33 indefinitely extendible")

    roots = [(i, i, i, ZERO_CARRY, ZERO_CARRY) for i in range(3)]
    triples, triple_edges, _ = graph(
        roots, lambda state: triple_successors(state, allowed)
    )
    assert (len(triples), sum(map(len, triple_edges))) == (171, 257)
    prefix_counts = [len({ZERO_CARRY, first, second})
                     for _, _, _, first, second in triples]
    for source, targets in enumerate(triple_edges):
        assert all(prefix_counts[target] >= prefix_counts[source]
                   for target in targets)
    counts = Counter()
    for component in cyclic_components(triple_edges):
        distinct = {prefix_counts[v] for v in component}
        assert len(distinct) == 1
        cardinality = distinct.pop()
        internal_degrees = [
            sum(target in component for target in triple_edges[v])
            for v in component
        ]
        counts[cardinality, len(component), sum(internal_degrees)] += 1
        if cardinality == 3:
            assert all(degree == 1 for degree in internal_degrees)
    assert counts == {(1, 3, 5): 1, (2, 14, 18): 3, (3, 3, 3): 4}
    print("triple: 171 states, 257 arcs, four simple distinct-prefix 3-cycles")

    folded, edges, indices = graph(
        [ROOT], lambda state: map(fold, cutoff_successors(state))
    )
    components = list(cyclic_components(edges))
    assert (len(folded), sum(map(len, edges)),
            sorted(map(len, components))) == (1428, 2377, [3, 7])
    diagonal = [indices[i, i, *ZERO_CARRY] for i in range(3)]
    assert set(diagonal) in components
    assert [[diagonal.index(v) for v in edges[i] if v in diagonal]
            for i in diagonal] == [[0, 1], [0, 2], [0]]
    contact = next(component for component in components if len(component) == 7)
    marked = indices[fold((0, 1, 0, 2, -1))]
    assert marked in contact
    returns, seen = first_returns(edges, contact, {marked}, marked)
    assert seen == contact and returns == {(marked, 3): 2, (marked, 4): 1}

    polynomial = [0] * (len(BULK) + len(CONTACT) - 1)
    for i, left in enumerate(BULK):
        for j, right in enumerate(CONTACT):
            polynomial[i + j] += left * right
    row = Counter({indices[ROOT]: 1})
    for _ in range(SAMPLE_START):
        row = row_step(row, edges)
    remainder = Counter()
    for coefficient in polynomial:
        for vertex, entry in row.items():
            remainder[vertex] += coefficient * entry
        row = row_step(row, edges)
    assert not any(remainder.values())
    print("folded pair: 1428 states, 2377 arcs, returns 3, 3, 4, row identity verified")


# An interval (lo, hi) represents [lo / SCALE, hi / SCALE].
def integer(value):
    return value * SCALE, value * SCALE


ONE = integer(1)


def add(left, right):
    return left[0] + right[0], left[1] + right[1]


def negate(interval):
    return -interval[1], -interval[0]


def subtract(left, right):
    return add(left, negate(right))


def scale(factor, interval):
    if factor < 0:
        return factor * interval[1], factor * interval[0]
    return factor * interval[0], factor * interval[1]


def multiply(left, right):
    values = [a * b for a in left for b in right]
    return min(values) // SCALE, -(-max(values) // SCALE)


def divide(numerator, denominator):
    assert denominator[0] > 0
    quotients = [(SCALE * a, b) for a in numerator for b in denominator]
    return min(a // b for a, b in quotients), max(-(-a // b) for a, b in quotients)


def square_root(interval):
    assert interval[0] >= 0
    return isqrt(interval[0] * SCALE), isqrt(interval[1] * SCALE) + 1


def root_bracket(test, low, high):
    assert test(low) < 0 < test(high)
    while high - low > 1:
        middle = (low + high) // 2
        if test(middle) < 0:
            low = middle
        else:
            high = middle
    assert test(low) < 0 < test(high)
    return low, high


def require_range(interval, low, high, denominator):
    assert low * SCALE < interval[0] * denominator
    assert interval[1] * denominator < high * SCALE


def minimum_abs(interval):
    low, high = interval
    return max(0, low, -high)


def maximum_abs(interval):
    return max(map(abs, interval))


def times_alpha(carry):
    a, b, c = carry
    return c, a + c, b + c


def polynomial_product(left, right):
    result = [integer(0)] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[i + j] = add(result[i + j], multiply(a, b))
    return result


def linear_combination(coefficients, samples):
    value = integer(0)
    for coefficient, sample in zip(coefficients, samples):
        value = add(value, multiply(coefficient, sample))
    return value


class Covariogram:
    def __init__(self):
        q = SCALE
        self.beta = root_bracket(
            lambda z: z**3 - z*z*q - z*q**2 - q**3, q, 2*q
        )
        self.rho = root_bracket(
            lambda z: z**4 - 2*z*q**3 - q**4, q, 3*q//2
        )
        self.nu = root_bracket(
            lambda z: -z**4 + 2*z*q**3 + q**4, -q, 0
        )
        require_range(self.beta, 180, 185, 100)
        require_range(self.rho, 139, 140, 100)
        require_range(self.nu, -48, -47, 100)
        inverse_beta = divide(ONE, self.beta)
        self.x = divide(subtract(ONE, self.beta), integer(2))
        self.y = square_root(subtract(inverse_beta, multiply(self.x, self.x)))
        self.x2 = subtract(multiply(self.x, self.x), multiply(self.y, self.y))
        self.y2 = scale(2, multiply(self.x, self.y))
        self.coordinate_cache = {}

    def coordinates(self, carry):
        a, b, c = carry
        return (
            add(integer(a), add(scale(b, self.x), scale(c, self.x2))),
            add(scale(b, self.y), scale(c, self.y2)),
        )

    def possibly_inside(self, carry):
        if carry not in self.coordinate_cache:
            real, imag = self.coordinates(carry)
            self.coordinate_cache[carry] = (
                minimum_abs(real)**2 + minimum_abs(imag)**2 <= 16 * SCALE**2
            )
        return self.coordinate_cache[carry]

    def directions(self):
        back = (1, 0, 0)
        for _ in range(APPROXIMATION_DEPTH):
            back = update(back, 0)
        x, y = self.coordinates(back)
        sqrt_half = square_root(divide(ONE, integer(2)))
        targets = [
            (negate(y), x),
            (multiply(subtract(x, y), sqrt_half), multiply(add(x, y), sqrt_half)),
            (negate(multiply(add(x, y), sqrt_half)), multiply(subtract(x, y), sqrt_half)),
        ]
        result = [(1, 0, 0)]
        for target_x, target_y in targets:
            # Choose an integer near the midpoint of each indicated interval.
            b = (sum(divide(target_y, self.y)) + SCALE) // (2 * SCALE)
            a_interval = subtract(target_x, scale(b, self.x))
            a = (sum(a_interval) + SCALE) // (2 * SCALE)
            lattice_point = (a, b, 0)
            real, imag = self.coordinates(lattice_point)
            error_x = maximum_abs(subtract(real, target_x))
            error_y = maximum_abs(subtract(imag, target_y))
            assert error_x**2 + error_y**2 < SCALE**2
            for _ in range(APPROXIMATION_DEPTH):
                lattice_point = times_alpha(lattice_point)
            result.append(lattice_point)
        return result

    def overlap(self, carry):
        weights = [0] * (ABSORPTION_DEPTH + 3)
        layer = Counter({fold((0, 0, *carry)): 1})
        for depth in range(ABSORPTION_DEPTH + 1):
            outgoing = Counter()
            for state, count in layer.items():
                i, j, *coordinates = state
                if tuple(coordinates) == ZERO_CARRY:
                    for shift in ((0,), (1, 2), (1,))[max(i, j)]:
                        weights[depth + shift] += count
                elif depth == ABSORPTION_DEPTH:
                    outgoing[state] += count
                else:
                    for child in successors(state):
                        if self.possibly_inside(child[2:]):
                            outgoing[fold(child)] += count
            layer = outgoing
        tail = sum(layer.values())

        low = high = 0
        beta_low, beta_high = self.beta
        for index in reversed(range(len(weights))):
            low = (low * SCALE // beta_high) + weights[index] * SCALE
            upper_weight = weights[index] + (tail if index == ABSORPTION_DEPTH else 0)
            high = -(-high * SCALE // beta_low) + upper_weight * SCALE
        assert (high - low) * 10**15 < SCALE
        self.coordinate_cache.clear()
        return low, high

    def samples(self, first, second, approximated):
        depth = APPROXIMATION_DEPTH
        shift = depth - SAMPLE_START
        # Bound the displacement error using the six-root recurrence.
        assert (6 * 2**23 * comb(shift + 5, 5) * 3**shift * 5**depth * 10**14
                < 2**shift * 9**depth)
        error = approximated * (-(-SCALE // 10**14))
        beta_power = ONE
        for _ in range(SAMPLE_START):
            first, second = times_alpha(first), times_alpha(second)
            beta_power = multiply(beta_power, self.beta)
        result = []
        for _ in range(6):
            overlap_sum = add(self.overlap(first), self.overlap(second))
            deficit = add(subtract(integer(2), overlap_sum), (-error, error))
            result.append(multiply(beta_power, deficit))
            first, second = times_alpha(first), times_alpha(second)
            beta_power = multiply(beta_power, self.beta)
        return result

    def verify_projections(self):
        stable = [divide(ONE, self.beta), subtract(self.beta, ONE), ONE]
        complex_filter = polynomial_product(
            stable, polynomial_product([negate(self.rho), ONE], [negate(self.nu), ONE])
        )
        rho_squared = multiply(self.rho, self.rho)
        leading_filter = polynomial_product(
            stable,
            [subtract(multiply(rho_squared, self.rho), integer(2)),
             rho_squared, self.rho, ONE],
        )
        one, imaginary, diagonal, rotated_diagonal = self.directions()
        phase_zero = self.samples(one, imaginary, 1)
        complex_value = linear_combination(complex_filter, phase_zero)
        require_range(complex_value, 1776, 1777, 10000)
        print("complex projection filter: (0.1776, 0.1777)", flush=True)
        phase_diagonal = self.samples(diagonal, rotated_diagonal, 2)
        phase_difference = [
            subtract(value, other) for value, other in zip(phase_zero, phase_diagonal)
        ]
        leading_value = linear_combination(leading_filter, phase_difference)
        require_range(leading_value, -18575, -18574, 1000)
        print("Perron projection filter difference: (-18.575, -18.574)")


if __name__ == "__main__":
    verify_graphs()
    Covariogram().verify_projections()
