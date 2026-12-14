"""Replay the order-24 projective image using exact monomial matrices."""

from collections import Counter, deque
from itertools import product


# A column is (output row, phase exponent) for the root exp(2*pi*i/24).
MODULUS = 24


def diagonal(*exponents):
    return tuple(enumerate(exponents))


def multiply(left, right):
    return tuple(
        (left[row][0], (left[row][1] + exponent) % MODULUS)
        for row, exponent in right
    )


def tensor(left, right):
    return tuple(
        (left_row * len(right) + right_row, (left_phase + right_phase) % MODULUS)
        for (left_row, left_phase), (right_row, right_phase) in product(left, right)
    )


def projective(matrix):
    return tuple((row, (phase - matrix[0][1]) % MODULUS) for row, phase in matrix)


def restrict(matrix, indices):
    return tuple((indices.index(matrix[i][0]), matrix[i][1]) for i in indices)


def closure_of_pairs(generators):
    identity = (diagonal(0, 0), diagonal(0, 0, 0, 0))
    known = {identity}
    pending = deque([identity])
    while pending:
        a, b = pending.popleft()
        for gen_a, gen_b in generators:
            pair = multiply(gen_a, a), multiply(gen_b, b)
            if pair not in known:
                known.add(pair)
                pending.append(pair)
    return known


def order(matrix, up_to_scalar=False):
    identity = diagonal(*(0 for _ in matrix))
    current = matrix
    for exponent in range(1, 2 * MODULUS + 1):
        if (projective(current) if up_to_scalar else current) == identity:
            return exponent
        current = multiply(matrix, current)
    raise AssertionError("order exceeds the bound used by this replay")


def commutant_dimension(generators):
    # Conjugation transports each matrix unit to a matrix unit times a phase.
    # An orbit contributes one dimension exactly when its phases are consistent.
    size = len(generators[0])
    unvisited = set(product(range(size), repeat=2))
    dimension = 0
    while unvisited:
        start = min(unvisited)
        phases = {start: 0}
        pending = deque([start])
        consistent = True
        while pending:
            i, j = pending.popleft()
            for generator in generators:
                row_i, phase_i = generator[i]
                row_j, phase_j = generator[j]
                target = (row_i, row_j)
                phase = (phases[i, j] + phase_i - phase_j) % MODULUS
                if target not in phases:
                    phases[target] = phase
                    pending.append(target)
                elif phase != phases[target]:
                    consistent = False
        unvisited.difference_update(phases)
        dimension += consistent
    return dimension


def shift_phase(matrix, exponent):
    return tuple((row, (phase + exponent) % MODULUS) for row, phase in matrix)


def trace_squared(matrix):
    exponents = [phase for column, (row, phase) in enumerate(matrix) if column == row]
    coefficients = [0] * MODULUS
    for first, second in product(exponents, repeat=2):
        coefficients[(first + second) % MODULUS] += 1
    # The primitive 24th root satisfies z**8 - z**4 + 1 = 0.
    for degree in range(MODULUS - 1, 7, -1):
        coefficients[degree - 4] += coefficients[degree]
        coefficients[degree - 8] -= coefficients[degree]
    assert all(value == 0 for value in coefficients[1:8])
    return coefficients[0]


def verify_lift_classes(generators, image, a_image, a_kernel, identity):
    def commute_up_to_phase(left, right):
        return projective(multiply(left, right)) == projective(multiply(right, left))

    a_identity = generators[0][0]
    b_identity = diagonal(0, 0, 0, 0)
    minus_identity = shift_phase(identity, MODULUS // 2)
    a_center = {
        element for element in a_image
        if all(commute_up_to_phase(element, other) for other in a_image)
    }
    rotations = {pair for pair in image if order(pair[0], up_to_scalar=True) == 4}
    reflections = {
        (a, b) for a, b in image
        if a not in a_center and projective(multiply(a, a)) == a_identity
        and projective(multiply(b, b)) == b_identity
        and all(commute_up_to_phase(b, k) for k in a_kernel)
    }
    assert len(rotations) == 6 and len(reflections) == 2
    k, r, s = generators
    for u, v in product(range(2), repeat=2):
        twisted = (k, (shift_phase(r[0], 6 * u), r[1]), (shift_phase(s[0], 6 * v), s[1]))
        pairs = closure_of_pairs(twisted)
        gates = {tensor(a, b) for a, b in pairs}
        assert {(projective(a), projective(b)) for a, b in pairs} == image
        assert len(gates) == 48
        assert {gate for gate in gates if projective(gate) == identity} == {identity, minus_identity}
        traces = Counter(
            trace_squared(tensor(a, b)) for a, b in pairs
            if (projective(a), projective(b)) in rotations
        )
        squares = Counter(
            multiply(tensor(a, b), tensor(a, b)) for a, b in pairs
            if (projective(a), projective(b)) in reflections
        )
        assert traces == {8 * (-1) ** u: 12}
        assert squares == {(identity if v == 0 else minus_identity): 4}
        reflection_square = "+I" if v == 0 else "-I"
        print(f"phase labels {u},{v}, trace square {8 * (-1) ** u}, reflection squares {reflection_square}")


def main():
    a_identity = diagonal(0, 0)
    b_identity = diagonal(0, 0, 0, 0)
    r_a = diagonal(3, 21)
    s_a = ((1, 0), (0, 0))
    k_b = diagonal(8, 16, 0, 0)
    r_b = ((1, 0), (0, 12), (2, 0), (3, 0))
    s_b = diagonal(0, 12, 0, 12)
    generators = ((a_identity, k_b), (r_a, r_b), (s_a, s_b))

    pairs = closure_of_pairs(generators)
    lifts = {tensor(a, b) for a, b in pairs}
    image = {(projective(a), projective(b)) for a, b in pairs}
    a_image = {a for a, _ in image}
    b_image = {b for _, b in image}
    a_kernel = {b for a, b in image if a == a_identity}
    b_kernel = {a for a, b in image if b == b_identity}
    global_identity = tensor(a_identity, b_identity)
    scalar_lifts = {g for g in lifts if projective(g) == global_identity}
    assert scalar_lifts == {global_identity, diagonal(*([12] * 8))}
    assert (len(lifts), len(image), len(a_image), len(b_image)) == (48, 24, 8, 24)
    assert (len(a_kernel), len(b_kernel)) == (3, 1)
    assert a_kernel == {b_identity, projective(k_b), projective(multiply(k_b, k_b))}
    assert Counter(order(a, up_to_scalar=True) for a in a_image) == {1: 1, 2: 5, 4: 2}
    assert multiply(s_a, multiply(r_a, s_a)) == diagonal(21, 3)
    assert order(k_b) == 3
    assert order(r_b) == 4 and order(s_b) == 2
    r_b_inverse = multiply(r_b, multiply(r_b, r_b))
    assert multiply(s_b, multiply(r_b, s_b)) == r_b_inverse
    assert multiply(r_b, k_b) == multiply(multiply(k_b, k_b), r_b)
    assert multiply(s_b, k_b) == multiply(k_b, s_b)

    e_image = {projective(restrict(b, (2, 3))) for b in b_image}
    assert e_image == {a_identity, diagonal(0, 12)}
    full = tuple(tensor(a, b) for a, b in generators)
    f_actions = tuple(restrict(g, (0, 1, 4, 5)) for g in full)
    e_actions = tuple(restrict(g, (2, 3, 6, 7)) for g in full)
    e_first = tuple(restrict(g, (2, 6)) for g in full)
    e_second = tuple(restrict(g, (3, 7)) for g in full)
    intertwiner = diagonal(0, 12)
    for first, second in zip(e_first, e_second, strict=True):
        assert multiply(intertwiner, first) == multiply(second, intertwiner)
    dimensions = tuple(
        commutant_dimension(action) for action in (f_actions, e_actions, e_first, full)
    )
    assert dimensions == (1, 4, 1, 5)

    print("lift order=48; scalar order=2; projective order=24")
    print("p_A image order=8 (D8); p_B image order=24; p_E image order=2")
    print("projective coordinate kernels: p_A=C3, p_B=1")
    print("F kernel weights: exp(2*pi*i/3), exp(-2*pi*i/3); swapped by r, fixed by s")
    print("commutant dimensions: A tensor F=1, A tensor E=4, first E doublet=1, total=5")
    print("explicit intertwiner between the E doublets verified")
    verify_lift_classes(generators, image, a_image, a_kernel, global_identity)


if __name__ == "__main__":
    main()
