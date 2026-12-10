"""Replay exact real-product witnesses for a normalized-square beat."""

import argparse
from collections import Counter
from fractions import Fraction
from functools import reduce
from itertools import combinations, product


IDENTITY = ((1, 0), (0, 1))
X = ((0, 1), (1, 0))
Z = ((1, 0), (0, -1))
J = ((0, -1), (1, 0))
IDENTITY_THREE = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
# Columns of the multiplication (u dot v, u cross v) in the product basis.
DOT_CROSS_FACTOR = (
    (1, 0, 0, 0, 1, 0, 0, 0, 1),
    (0, 0, 0, 0, 0, 1, 0, -1, 0),
    (0, 0, -1, 0, 0, 0, 1, 0, 0),
    (0, 1, 0, -1, 0, 0, 0, 0, 0),
)


def scale(factor, matrix):
    return tuple(tuple(factor * entry for entry in row) for row in matrix)


def add(left, right):
    return tuple(
        tuple(a + b for a, b in zip(left_row, right_row, strict=True))
        for left_row, right_row in zip(left, right, strict=True)
    )


def tensor(left, right):
    return tuple(
        tuple(a * b for a in left_row for b in right_row)
        for left_row in left
        for right_row in right
    )


def multiply(left, right):
    columns = tuple(zip(*right, strict=True))
    return tuple(
        tuple(
            sum(a * b for a, b in zip(row, column, strict=True))
            for column in columns
        )
        for row in left
    )


def diagonal(matrix):
    return tuple(row[i] for i, row in enumerate(matrix))


def trace(matrix):
    return sum(diagonal(matrix))


def projection(identity, involution, sign=1):
    return scale(Fraction(1, 2), add(identity, scale(sign, involution)))


def verify_projector(matrix):
    # A symmetric idempotent is its own Gram factor.
    assert matrix == tuple(zip(*matrix, strict=True))
    assert multiply(matrix, matrix) == matrix


def next_frame(state, retention):
    retained = tuple(
        tuple(value if i == j else retention * value for j, value in enumerate(row))
        for i, row in enumerate(state)
    )
    assert retained == tuple(zip(*retained, strict=True))
    squared = multiply(retained, retained)
    normalization = trace(squared)
    assert normalization > 0
    normalized = scale(1 / normalization, squared)
    assert trace(normalized) == 1
    assert normalized == tuple(zip(*normalized, strict=True))
    return normalized


def verify_witnesses(states, observable, sites):
    minus, plus = states
    assert trace(minus) == trace(plus) == 1
    assert diagonal(minus) == diagonal(plus) == (Fraction(1, 2**sites),) * 2**sites

    readouts = 0
    for factors in product((IDENTITY, X, Z), repeat=sites):
        word = reduce(tensor, factors)
        assert trace(multiply(minus, word)) == trace(multiply(plus, word))
        readouts += 1
    assert readouts == 3**sites

    zero_outputs = tuple(next_frame(state, Fraction(0)) for state in states)
    mixed = scale(Fraction(1, 2**sites), reduce(tensor, (IDENTITY,) * sites))
    assert zero_outputs == (mixed, mixed)

    retentions = sorted({Fraction(i, d) for d in range(1, 13) for i in range(d + 1)})
    for c in retentions:
        expected = c**2 / (2 + c**2)
        actual = tuple(trace(multiply(next_frame(state, c), observable)) for state in states)
        assert actual == (-expected, expected)
    half = tuple(
        trace(multiply(next_frame(state, Fraction(1, 2)), observable))
        for state in states
    )
    assert half == (Fraction(-1, 9), Fraction(1, 9))
    print(f"{sites} rebits | {readouts} matching input moments | {len(retentions)} rational retentions")
    print(f"  c = 0 gives identical states. c = 1/2 gives {half[0]}, {half[1]} and gap {half[1] - half[0]}.")


def flat_rank_two_state(sites):
    # Real and imaginary parts of the unnormalized tensor power of (1, i).
    real, imaginary = (1,), (0,)
    for _ in range(sites):
        real, imaginary = real + tuple(-value for value in imaginary), imaginary + real
    dimension = len(real)
    density = tuple(
        tuple(Fraction(a * b + u * v, dimension) for b, v in zip(real, imaginary, strict=True))
        for a, u in zip(real, imaginary, strict=True)
    )
    verify_projector(scale(2, density))
    assert trace(density) == 1
    assert trace(multiply(density, density)) == Fraction(1, 2)
    return density


def symmetric_expectation(state, observable):
    return sum(
        sum(a * b for a, b in zip(row, test_row, strict=True))
        for row, test_row in zip(state, observable, strict=True)
    )


def verify_output_disks():
    rotation = scale(Fraction(1, 5), ((3, -4), (4, 3)))
    rotation_transpose = tuple(zip(*rotation, strict=True))
    assert multiply(rotation, rotation_transpose) == IDENTITY
    positive_sector = projection(IDENTITY, Z)
    negative_sector = projection(IDENTITY, Z, -1)
    retentions = (Fraction(0), Fraction(1, 2), Fraction(1), Fraction(-2, 3))
    mixtures = (Fraction(1, 2), Fraction(1))

    for sites in range(2, 6):
        identity_block = reduce(tensor, (IDENTITY,) * (sites - 1))
        block_size = len(identity_block)
        mixed_block = scale(Fraction(1, block_size), identity_block)
        mixed = tensor(mixed_block, scale(Fraction(1, 2), IDENTITY))
        purest_block = flat_rank_two_state(sites - 1)
        endpoint = scale(
            Fraction(1, 2),
            add(tensor(purest_block, positive_sector), tensor(mixed_block, negative_sector)),
        )
        local_rotation = tensor(identity_block, rotation)
        local_transpose = tensor(identity_block, rotation_transpose)
        local_flip = tensor(identity_block, X)
        negative = multiply(multiply(local_flip, endpoint), local_flip)
        tilted = multiply(multiply(local_rotation, endpoint), local_transpose)
        witnesses = (endpoint, negative, tilted)
        axes = ((0, 1), (0, -1), (Fraction(24, 25), Fraction(-7, 25)))
        readouts = (tensor(identity_block, X), tensor(identity_block, Z))

        for factors in product((IDENTITY, X, Z), repeat=sites):
            word = reduce(tensor, factors)
            expected = symmetric_expectation(mixed, word)
            assert all(symmetric_expectation(state, word) == expected for state in witnesses)

        checked_vectors = 0
        for state, axis in zip(witnesses, axes, strict=True):
            for weight in mixtures:
                interior = add(scale(weight, state), scale(1 - weight, mixed))
                assert trace(interior) == 1
                for retention in retentions:
                    radius_term = (retention * weight)**2 * (block_size - 2)
                    radius = radius_term / (4 + radius_term)
                    output = next_frame(interior, retention)
                    actual = tuple(symmetric_expectation(output, readout) for readout in readouts)
                    assert actual == tuple(radius * component for component in axis)
                    if retention == 0:
                        assert output == mixed
                    if sites == 3 and retention == Fraction(1, 2) and weight == 1:
                        assert radius == Fraction(1, 9)
                    checked_vectors += 1

        half_term = Fraction(block_size - 2, 4)
        half_radius = half_term / (4 + half_term)
        print(f"{sites} rebits | {3**sites} input moments per witness | {checked_vectors} exact output vectors")
        print(f"  c = 1/2 gives diameter {2 * half_radius}.")


def verify_seven_state_instrument():
    def input_state(p, coherence=Fraction(0)):
        assert 0 <= p <= 1 and coherence**2 <= p*(1-p)
        return ((p, coherence), (coherence, 1-p))

    populations = tuple(map(Fraction, (0, 1))) + (
        Fraction(1, 3), Fraction(1, 2), Fraction(2, 3),
    )
    diagonal_inputs = tuple(input_state(p) for p in populations)
    coherent_inputs = tuple(input_state(Fraction(1, 2), sign*Fraction(1, 4))
                            for sign in (1, -1))

    # The two pure tests force Φ(P₀₀)=aP₀ and Φ(P₁₁)=bP₁. Write x,y for
    # the diagonal of Φ(P₀₁)+Φ(P₁₀). Match the conditional output odds by
    # cross multiplication before dividing by the strictly positive p*q.
    equations = []
    for state in diagonal_inputs[2:]:
        p, q = diagonal(state)
        weights = diagonal(tensor(state, state))
        mixed_weight = p*q
        assert weights == (p**2, mixed_weight, mixed_weight, q**2)
        first_odds, second_odds = p**2, q**2
        assert diagonal(next_frame(state, Fraction(1))) == (
            first_odds/(first_odds + second_odds), second_odds/(first_odds + second_odds),
        )
        # Coordinates are (a−b, x, y). The coefficients of a and b are opposite.
        assert second_odds*weights[0] == first_odds*weights[3]
        equations.append((second_odds*weights[0]/mixed_weight,
                          second_odds, -first_odds))
    rank = exact_matrix_rank(equations)
    assert rank == 3

    # Full rank forces x=y=0. Each mixed output is positive, so each has
    # trace zero. That trace is a sum of squared Kraus column norms. Thus
    # every accepted Kraus operator annihilates |01⟩ and |10⟩.
    surviving_inputs = tuple(
        tuple(tuple(copies[i][j] for j in (0, 3)) for i in (0, 3))
        for copies in (tensor(state, state) for state in coherent_inputs)
    )
    assert surviving_inputs[0] == surviving_inputs[1] == (
        (Fraction(1, 4), Fraction(1, 16)), (Fraction(1, 16), Fraction(1, 4)),
    )

    # Coefficients of the exact square as a polynomial in c. Both targets
    # share the denominator 1/2+c²/8 and have opposite nonzero linear terms.
    for sign, state in zip((1, -1), coherent_inputs, strict=True):
        diagonal_part = scale(Fraction(1, 2), IDENTITY)
        off_diagonal = add(state, scale(-1, diagonal_part))
        constant = multiply(diagonal_part, diagonal_part)
        linear = add(multiply(diagonal_part, off_diagonal),
                     multiply(off_diagonal, diagonal_part))
        quadratic = multiply(off_diagonal, off_diagonal)
        coefficients = (constant, linear, quadratic)
        assert tuple(map(trace, coefficients)) == (Fraction(1, 2), 0, Fraction(1, 8))
        assert tuple(matrix[0][1] for matrix in coefficients) == (0, sign*Fraction(1, 4), 0)
        for c in (Fraction(-1), Fraction(1, 2), Fraction(1)):
            assert next_frame(state, c)[0][1] == sign*2*c/(4+c**2)

    # The c=0 operation uses the fixed accepted Kraus maps |0⟩⟨00| and |1⟩⟨11|.
    kraus = (((1, 0, 0, 0), (0, 0, 0, 0)), ((0, 0, 0, 0), (0, 0, 0, 1)))
    adjoints = tuple(tuple(zip(*operator, strict=True)) for operator in kraus)
    effect = add(*(multiply(adj, operator) for operator, adj in zip(kraus, adjoints, strict=True)))
    verify_projector(effect)
    assert diagonal(effect) == (1, 0, 0, 1)
    probabilities = []
    for state in diagonal_inputs + coherent_inputs:
        p, q = diagonal(state)
        copies = tensor(state, state)
        accepted = add(*(multiply(multiply(operator, copies), adj)
                         for operator, adj in zip(kraus, adjoints, strict=True)))
        probability = trace(accepted)
        assert probability == p**2 + q**2 and 0 < probability <= 1
        assert scale(1/probability, accepted) == next_frame(state, Fraction(0))
        probabilities.append(probability)
    print(f"2 pure and 3 diagonal tests | rank {rank} | a=b and both mixed output diagonals vanish")
    print("2 coherent tests | identical accepted support | target coherences ±2c/(4+c²)")
    print(f"c=0 collision probabilities for all 7 inputs: {', '.join(map(str, probabilities))}")


def verify_finite_copy_local_response():
    def dyad(left, right):
        return tuple(tuple(a*b for b in right) for a in left)

    def tensor_value_and_derivative(base, tangent, k):
        value, derivative = base, tangent
        for _ in range(k - 1):
            derivative = add(tensor(derivative, base), tensor(value, tangent))
            value = tensor(value, base)
        return value, derivative

    def verify(k, alpha, beta, fill):
        dimension = 2**k
        anchor = (1,) + (0,) * (dimension - 1)
        zero = (0,) * dimension
        excitations = {2**i: i for i in range(k)}
        width = 1 if k == 1 else 2
        # Walsh rows give a rational orthonormal basis at k=1 and k=4.
        rows = tuple(
            tuple(Fraction((-1)**((i & excitations[word]).bit_count() % 2), width)
                  if word in excitations else 0 for word in range(dimension))
            for i in range(k)
        )
        basis = (anchor, *rows)
        assert multiply(basis, tuple(zip(*basis, strict=True))) == tuple(
            tuple(int(i == j) for j in range(k+1)) for i in range(k+1)
        )

        main = (tuple(alpha*x for x in anchor), tuple(beta*x for x in rows[0]))
        capacities = (1 - beta**2,) + (Fraction(1),) * (k - 1)
        # A nonnegative weight represents the squared real Kraus prefactor.
        weighted = [(Fraction(1), main)]
        weighted.extend((fill*capacity, (zero, row))
                        for capacity, row in zip(capacities, rows, strict=True)
                        if fill*capacity > 0)
        assert all(weight >= 0 for weight, _ in weighted)
        if sum(capacities) == 0:
            assert len(weighted) == 1
        branches = tuple((weight, operator, tuple(zip(*operator, strict=True)))
                         for weight, operator in weighted)
        effect = reduce(add, (scale(weight, multiply(adj, operator))
                              for weight, operator, adj in branches))
        q = alpha**2
        effect_weights = (q, beta**2 + fill*capacities[0]) + (fill,) * (k - 1)
        assert all(0 <= weight <= 1 for weight in effect_weights)
        assert effect == reduce(add, (scale(weight, dyad(row, row))
                                      for weight, row in zip(effect_weights, basis, strict=True)))

        def accepted(matrix):
            return reduce(add, (scale(weight, multiply(multiply(operator, matrix), adj))
                                for weight, operator, adj in branches))

        base = ((1, 0), (0, 0))
        # The scalar normalizations of both input paths cancel on conditioning.
        value, diagonal_tangent = tensor_value_and_derivative(base, ((0, 0), (0, 1)), k)
        _, coherent_tangent = tensor_value_and_derivative(base, X, k)
        assert value == dyad(anchor, anchor)
        assert accepted(value) == ((q, 0), (0, 0)) and 0 < q <= 1
        # Both observed numerators vanish at the anchor, so their slopes divide by q.
        leakage = accepted(diagonal_tangent)[1][1] / q
        coherence = accepted(coherent_tangent)[0][1] / q
        assert leakage == (beta**2 + fill*(k-beta**2)) / q
        assert coherence == width*beta / alpha
        assert 0 <= leakage <= k / q
        assert coherence**2 <= min(k*leakage, k/q)
        no_capacity = sum(capacities) == 0
        assert (leakage == k/q) == (fill == 1 or no_capacity)
        assert (coherence**2 == k/q) == (abs(beta) == 1)
        assert (coherence**2 == k*leakage) == (fill == 0 or no_capacity)
        return q, leakage, coherence

    probes = tuple(product((1, 4), map(Fraction, ("1", "3/4", "1/2")),
                           map(Fraction, ("-1", "-1/2", "0", "1/2", "1")),
                           map(Fraction, ("0", "1/3", "1/2", "1"))))
    results = {parameters: verify(*parameters) for parameters in probes}
    for parameters in ((1, Fraction(1), Fraction(1), Fraction(0)),
                       (4, Fraction(3, 4), Fraction(1, 2), Fraction(0)),
                       (4, Fraction(3, 4), Fraction(1, 2), Fraction(1))):
        q, leakage, coherence = results[parameters]
        print(f"k={parameters[0]} q={q} wrong-label slope={leakage} off-diagonal slope={coherence}")
    print(f"{len(results)} exact Kraus instruments verified")


def verify_three_level_composition():
    gram_factor = DOT_CROSS_FACTOR
    transpose_factor = tuple(zip(*gram_factor, strict=True))
    row_gram = multiply(gram_factor, transpose_factor)
    assert diagonal(row_gram) == (3, 2, 2, 2)
    assert row_gram == tuple(
        tuple(row[i] if i == j else 0 for j in range(4))
        for i, row in enumerate(row_gram)
    )
    block = scale(Fraction(1, 9), multiply(transpose_factor, gram_factor))
    assert trace(block) == 1
    assert trace(multiply(block, block)) == Fraction(7, 27)
    mixed_block = scale(Fraction(1, 9), tensor(IDENTITY_THREE, IDENTITY_THREE))

    # These six matrices span all real symmetric one-site tests.
    symmetric_tests = tuple(
        tuple(
            tuple(int((i, j) in ((a, b), (b, a))) for j in range(3))
            for i in range(3)
        )
        for a in range(3)
        for b in range(a, 3)
    )
    for first, second in product(symmetric_tests, repeat=2):
        test = tensor(first, second)
        assert symmetric_expectation(block, test) == symmetric_expectation(mixed_block, test)

    identity_block = tensor(IDENTITY_THREE, IDENTITY_THREE)
    mixed = tensor(mixed_block, scale(Fraction(1, 2), IDENTITY))
    endpoint = scale(
        Fraction(1, 2),
        add(tensor(block, projection(IDENTITY, Z)), tensor(mixed_block, projection(IDENTITY, Z, -1))),
    )
    rotation = scale(Fraction(1, 5), ((3, -4), (4, 3)))
    rotation_transpose = tuple(zip(*rotation, strict=True))
    assert multiply(rotation, rotation_transpose) == IDENTITY
    lift = tensor(identity_block, rotation)
    lift_transpose = tensor(identity_block, rotation_transpose)
    flip = tensor(identity_block, X)
    witnesses = (endpoint, multiply(multiply(flip, endpoint), flip),
                 multiply(multiply(lift, endpoint), lift_transpose))
    axes = ((0, 1), (0, -1), (Fraction(24, 25), Fraction(-7, 25)))
    readouts = (tensor(identity_block, X), tensor(identity_block, Z))

    input_checks = 0
    for first, second, control in product(symmetric_tests, symmetric_tests, (IDENTITY, X, Z)):
        test = tensor(tensor(first, second), control)
        expected = symmetric_expectation(mixed, test)
        assert all(symmetric_expectation(state, test) == expected for state in witnesses)
        input_checks += 1

    output_checks = 0
    retentions = (Fraction(0), Fraction(1, 2), Fraction(1), Fraction(-2, 3))
    for witness, axis in zip(witnesses, axes, strict=True):
        for weight in (Fraction(1, 2), Fraction(1)):
            state = add(scale(weight, witness), scale(1 - weight, mixed))
            for retention in retentions:
                effective = (weight * retention)**2
                radius = 2 * effective / (3 + 2 * effective)
                result = next_frame(state, retention)
                actual = tuple(symmetric_expectation(result, readout) for readout in readouts)
                assert actual == tuple(radius * component for component in axis)
                if effective:
                    general_bound = effective / (1 + effective)
                    assert radius < general_bound
                else:
                    assert result == mixed
                output_checks += 1

    print("Two real three-level systems | rank 4 | purity 7/27")
    print(f"Two-level control | {input_checks} input moments per witness | {output_checks} exact output vectors")
    print("  c = 1/2 gives radius 1/7. c = 1 gives radius 2/5, below the purity-based bound 1/2.")


def exact_matrix_rank(matrix):
    rows = [list(map(Fraction, row)) for row in matrix]
    rank = 0
    for column in range(len(rows[0])):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][column]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for row in rows[rank + 1:]:
            factor = row[column] / rows[rank][column]
            if factor:
                for j in range(column, len(row)):
                    row[j] -= factor * rows[rank][j]
        rank += 1
    return rank


def symmetric_test_vectors(dimension):
    for i in range(dimension):
        yield tuple(int(j == i) for j in range(dimension))
    for i, j in combinations(range(dimension), 2):
        yield tuple(int(k in (i, j)) for k in range(dimension))


def verify_rectangular_purity():
    sectors = tuple(projection(IDENTITY, Z, sign) for sign in (1, -1))
    rotation = scale(Fraction(1, 5), ((3, -4), (4, 3)))
    moments = axis_checks = rotation_checks = 0
    for n in range(1, 11):
        identity = tuple(tuple(int(i == j) for j in range(n)) for i in range(n))
        skew = [[0] * n for _ in range(n)]
        for j in range(0, n - 1, 2):
            skew[j][j + 1] = 1
            skew[j + 1][j] = -1
        factor = tuple(left + tuple(right) for left, right in zip(identity, skew, strict=True))
        if n % 2:
            factor += ((0,) * (2 * n - 1) + (1,),)
        witness = scale(Fraction(1, 2 * n), multiply(tuple(zip(*factor, strict=True)), factor))
        assert trace(witness) == 1
        assert diagonal(witness) == (Fraction(1, 2 * n),) * (2 * n)
        state_rank = exact_matrix_rank(witness)
        assert state_rank == n + n % 2
        purity = trace(multiply(witness, witness))
        assert purity == Fraction(1, n) - Fraction(n % 2, 2 * n * n)
        for u, v in product(symmetric_test_vectors(2), symmetric_test_vectors(n)):
            w = tuple(a * b for a in u for b in v)
            rank_one = tuple(tuple(a * b for b in w) for a in w)
            expected = Fraction(sum(a * a for a in w), 2 * n)
            assert symmetric_expectation(witness, rank_one) == expected
            moments += 1

        environment_identity = tensor(IDENTITY, identity)
        uniform_block = scale(Fraction(1, 2 * n), environment_identity)
        uniform = scale(Fraction(1, 2), tensor(IDENTITY, uniform_block))
        endpoint = scale(
            Fraction(1, 2),
            add(tensor(sectors[0], witness), tensor(sectors[1], uniform_block)),
        )
        lifted = tensor(rotation, environment_identity)
        observables = tuple(tensor(test, environment_identity) for test in (X, Z))
        for retention, mixture in product(
            (Fraction(0), Fraction(1, 2), Fraction(1), Fraction(-3, 2)),
            (Fraction(0), Fraction(2, 5), Fraction(1)),
        ):
            state = add(scale(mixture, endpoint), scale(1 - mixture, uniform))
            power = (retention * mixture) ** 2 * (n - n % 2)
            expected = power / (2 * n + power)
            result = next_frame(state, retention)
            readout = tuple(symmetric_expectation(result, obs) for obs in observables)
            assert readout == (0, expected)
            axis_checks += 1
            if retention == 1 and mixture == 1:
                rotated = multiply(multiply(lifted, state), tuple(zip(*lifted, strict=True)))
                result = next_frame(rotated, retention)
                hx, hz = (symmetric_expectation(result, obs) for obs in observables)
                assert (hx, hz) == (Fraction(24, 25) * expected, Fraction(-7, 25) * expected)
                assert hx * hx + hz * hz == expected * expected
                rotation_checks += 1
        print(f"n={n} purity={purity} attaining_rank={state_rank}")
    print(f"{moments} exact product moments, {axis_checks} exact axis readouts, "
          f"and {rotation_checks} exact rotated readouts")


def qutrit_gram_factor(block_sizes):
    # Each row uses a separate output coordinate for its summand of the second factor.
    quaternion = (
        (0, -1, 0, 0, 0, 0, -1, 0, 0, 0, 0, -1),
        (1, 0, 0, 0, 0, 0, 0, 1, 0, 0, -1, 0),
        (0, 0, 0, -1, 1, 0, 0, 0, 0, 1, 0, 0),
        (0, 0, 1, 0, 0, -1, 0, 0, 1, 0, 0, 0),
    )
    two_level_residual = (
        (1, 0, 0, 1, 0, 0),
        (0, -1, 1, 0, 0, 0),
        (0, 0, 0, 0, 1, 0),
        (0, 0, 0, 0, 0, 1),
    )
    factors = ((), IDENTITY_THREE, two_level_residual, DOT_CROSS_FACTOR, quaternion)
    return direct_sum_gram_factor(3, block_sizes, factors)


def direct_sum_gram_factor(left_dimension, block_sizes, factors):
    n = sum(block_sizes)
    rows = []
    offset = 0
    for width in block_sizes:
        for row in factors[width]:
            packed = [0] * (left_dimension * n)
            for i in range(left_dimension):
                start = i * n + offset
                packed[start:start + width] = row[i * width:(i + 1) * width]
            rows.append(tuple(packed))
        offset += width
    return tuple(rows)


def flat_real_product_blocks(raw_state, identity):
    n = len(identity)
    left_dimension = len(raw_state) // n
    assert len(raw_state) == left_dimension * n
    blocks = tuple(
        tuple(
            tuple(row[j * n:(j + 1) * n] for row in raw_state[i * n:(i + 1) * n])
            for j in range(left_dimension)
        )
        for i in range(left_dimension)
    )
    for i in range(left_dimension):
        assert blocks[i][i] == identity
    for i, j in combinations(range(left_dimension), 2):
        assert tuple(zip(*blocks[i][j], strict=True)) == scale(-1, blocks[i][j])
    return blocks


def verify_qutrit_by_n():
    frame = ((Fraction(3, 5), Fraction(4, 5), 0),
             (Fraction(-12, 25), Fraction(9, 25), Fraction(4, 5)),
             (Fraction(16, 25), Fraction(-12, 25), Fraction(3, 5)))
    assert multiply(frame, tuple(zip(*frame, strict=True))) == IDENTITY_THREE
    for n in range(1, 13):
        quotient, remainder = divmod(n, 4)
        block_sizes = (4,) * quotient + ((remainder,) if remainder else ())
        factor = qutrit_gram_factor(block_sizes)
        transpose_factor = tuple(zip(*factor, strict=True))
        raw_state = multiply(transpose_factor, factor)
        output_gram = multiply(factor, transpose_factor)
        identity = tuple(tuple(int(i == j) for j in range(n)) for i in range(n))
        assert trace(raw_state) == trace(output_gram) == 3 * n
        blocks = flat_real_product_blocks(raw_state, identity)
        raw_purity = 9 * n - (0, 6, 8, 6)[n % 4]
        assert trace(multiply(raw_state, raw_state)) == raw_purity
        assert trace(multiply(output_gram, output_gram)) == raw_purity
        minimum_rank = n + (0, 2, 2, 1)[remainder]
        assert exact_matrix_rank(raw_state) == minimum_rank
        if remainder == 2 and quotient:
            # Splitting a 4+2 contribution into 3+3 preserves rank and reduces purity.
            split_factor = qutrit_gram_factor((4,) * (quotient - 1) + (3, 3))
            split_state = multiply(tuple(zip(*split_factor, strict=True)), split_factor)
            assert exact_matrix_rank(split_state) == minimum_rank
            assert trace(multiply(split_state, split_state)) == raw_purity - 4
            flat_real_product_blocks(split_state, identity)
            print(f"n={n:2d}  rank={minimum_rank}  split tr(C²)={raw_purity - 4}")


        # Each coordinate of the mixed second input is nonzero.
        u = (Fraction(3, 2), Fraction(-2, 3), Fraction(5, 7))
        v = tuple(Fraction((-1) ** j * (j + 1), j + 2) for j in range(n))
        image = multiply(factor, tuple((a * b,) for a, b in product(u, v)))
        assert sum(value**2 for (value,) in image) == sum(a*a for a in u) * sum(b*b for b in v)

        # Rotate the qutrit factor via its Gram representation and compare each
        # resulting block with the signed bivector expansion.
        rotated_factor = multiply(factor, tensor(tuple(zip(*frame, strict=True)), identity))
        rotated = multiply(tuple(zip(*rotated_factor, strict=True)), rotated_factor)
        deficits = []
        for i, j in combinations(range(3), 2):
            a, b = frame[i], frame[j]
            cross = tuple(a[(k + 1) % 3] * b[(k + 2) % 3]
                          - a[(k + 2) % 3] * b[(k + 1) % 3] for k in range(3))
            actual = tuple(row[j * n:(j + 1) * n] for row in rotated[i * n:(i + 1) * n])
            expected = add(add(scale(cross[0], blocks[1][2]), scale(cross[1], blocks[2][0])),
                           scale(cross[2], blocks[0][1]))
            assert actual == expected
            deficit = n - sum(value**2 for row in actual for value in row)
            assert deficit >= 0
            deficits.append(deficit)
        assert 2 * sum(deficits) == 9 * n - raw_purity
        print(f"n={n:2d}  tr(C²)={raw_purity:3d}  purity={Fraction(raw_purity, 9 * n * n)}"
              f"  attaining rank={minimum_rank}")

    print("12 exact Gram witnesses, mixed-input product checks, and rational frame checks")


def quaternion_product(left, right):
    a, b, c, d = left
    p, q, r, s = right
    return (
        a*p - b*q - c*r - d*s,
        a*q + b*p + c*s - d*r,
        a*r - b*s + c*p + d*q,
        a*s + b*r - c*q + d*p,
    )


def verify_four_by_n():
    basis = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
    factors = ((),) + tuple(
        tuple(zip(*(quaternion_product(u, v) for u, v in product(basis, basis[:width])),
                  strict=True))
        for width in range(1, 5)
    )

    def verify_blocks(widths):
        n = sum(widths)
        factor = direct_sum_gram_factor(4, widths, factors)
        transposed = tuple(zip(*factor, strict=True))
        state = multiply(transposed, factor)
        row_gram = multiply(factor, transposed)
        row_diagonal = [width for width in widths for _ in basis]
        assert row_gram == tuple(
            tuple(width if i == j else 0 for j in range(len(row_diagonal)))
            for i, width in enumerate(row_diagonal)
        )
        identity = tuple(tuple(int(i == j) for j in range(n)) for i in range(n))
        flat_real_product_blocks(state, identity)
        assert trace(state) == 4*n
        rank = exact_matrix_rank(state)
        assert rank == len(row_diagonal)
        purity = trace(multiply(state, state))
        assert purity == sum(width**2 for width in row_diagonal)
        triple_purities = []
        for i, j, k in combinations(range(4), 3):
            coordinates = [a*n+b for a in (i, j, k) for b in range(n)]
            triple = tuple(tuple(state[r][c] for c in coordinates) for r in coordinates)
            triple_purities.append(trace(multiply(triple, triple)))
        triple_cap = 9*n - (0, 6, 8, 6)[n % 4]
        assert all(value <= triple_cap for value in triple_purities)
        assert sum(triple_purities) == 2*purity + 4*n
        return rank, purity

    for n in range(1, 13):
        quotient, remainder = divmod(n, 4)
        widths = (4,) * quotient + ((remainder,) if remainder else ())
        rank, purity = verify_blocks(widths)
        assert rank == 4*((n+3)//4)
        assert purity == 16*n - (0, 12, 16, 12)[remainder]
        print(f"n={n:2d}  tr(C²)={purity:3d}  purity={Fraction(purity, (4*n)**2)}  rank={rank}")

    for n, widths, expected_gap in ((5, (3, 2), 16), (6, (3, 3), 8), (9, (3, 3, 3), 24)):
        rank, purity = verify_blocks(widths)
        assert rank == 4*((n+3)//4)
        assert purity == 16*n - (0, 12, 16, 12)[n % 4] - expected_gap
        print(f"n={n:2d}  alternative tr(C²)={purity:3d}  same rank={rank}")

    print("12 quaternion witnesses and 3 matched-rank purity comparisons verified.")


def octonion_product(left, right):
    def conjugate(quaternion):
        scalar, *imaginary = quaternion
        return (scalar, *(-value for value in imaginary))

    a, b = left[:4], left[4:]
    c, d = right[:4], right[4:]
    # Cayley–Dickson multiplication on quaternion pairs.
    ac = quaternion_product(a, c)
    d_bar_b = quaternion_product(conjugate(d), b)
    da = quaternion_product(d, a)
    b_c_bar = quaternion_product(b, conjugate(c))
    first = tuple(x - y for x, y in zip(ac, d_bar_b, strict=True))
    second = tuple(x + y for x, y in zip(da, b_c_bar, strict=True))
    return first + second


def octonion_basis_table():
    basis = tuple(tuple(int(i == j) for j in range(8)) for i in range(8))
    table = tuple(tuple(octonion_product(u, v) for v in basis) for u in basis)
    for i, j in product(range(8), repeat=2):
        # Each column has the single signed unit entry specified by XOR.
        assert tuple(map(abs, table[i][j])) == basis[i ^ j]
    return table


def verify_five_by_five():
    table = octonion_basis_table()

    def verify_flat_factor(factor, n, raw_purity):
        transposed = tuple(zip(*factor, strict=True))
        state = multiply(transposed, factor)
        row_gram = multiply(factor, transposed)
        size = 5 * n
        assert trace(state) == trace(row_gram) == size
        assert exact_matrix_rank(state) == exact_matrix_rank(factor) == 8
        assert trace(multiply(state, state)) == trace(multiply(row_gram, row_gram)) == raw_purity
        identity = tuple(tuple(int(i == j) for j in range(n)) for i in range(n))
        blocks = flat_real_product_blocks(state, identity)

        # Rank-one tests at the basis vectors and pair sums span each real
        # symmetric matrix space. Evaluate them on the factor independently.
        moments = 0
        for u, v in product(symmetric_test_vectors(5), symmetric_test_vectors(n)):
            image = multiply(factor, tuple((a * b,) for a, b in product(u, v)))
            assert sum(value**2 for (value,) in image) == sum(a*a for a in u) * sum(b*b for b in v)
            moments += 1
        assert moments == 15 * n * (n + 1) // 2
        return blocks, row_gram, moments

    for n, row_energies, raw_purity in (
        (5, (5, 4, 4, 4, 2, 2, 2, 2), 89),
        (8, (5,) * 8, 200),
    ):
        factor = tuple(zip(*(table[i][j] for i, j in product(range(5), range(n))), strict=True))
        blocks, row_gram, moments = verify_flat_factor(factor, n, raw_purity)
        assert row_gram == tuple(
            tuple(energy if i == j else 0 for j in range(8))
            for i, energy in enumerate(row_energies)
        )
        pair_energies = []
        coefficient_checks = 0
        for i, j in combinations(range(5), 2):
            block = blocks[i][j]
            # The u_i*u_j*v_a*v_b coefficient is twice this sum.
            for a, b in combinations(range(n), 2):
                assert block[a][b] + block[b][a] == 0
                coefficient_checks += 1
            pair_gram = multiply(tuple(zip(*block, strict=True)), block)
            # At width five, only pairs involving the fifth slice lose two more rows.
            expected = 8 if n == 8 else (4 if j < 4 else 2)
            assert sorted(diagonal(pair_gram)) == [0] * (n - expected) + [1] * expected
            assert all(pair_gram[a][b] == 0 for a, b in combinations(range(n), 2))
            pair_energies.append(trace(pair_gram))
        assert 5 * n + 2 * sum(pair_energies) == raw_purity
        print(f"[5,{n},8] rank=8  row energies={row_energies}  pair energies={tuple(pair_energies)}")
        print(f"  tr(C²)={raw_purity}  purity={Fraction(raw_purity, (5*n)**2)}  "
              f"moments={moments}  mixed coefficients={coefficient_checks}")

        if n == 5:
            verify_five_by_five_partial_transpose(blocks, row_energies)
            verify_five_by_five_separable_endpoint(blocks, factor[0])
            rotation = scale(Fraction(1, 5), ((3, -4), (4, 3)))
            frame = (
                *(row + (0, 0, 0) for row in rotation),
                *((0, 0) + row for row in IDENTITY_THREE),
            )
            frame_transpose = tuple(zip(*frame, strict=True))
            assert multiply(frame, frame_transpose) == blocks[0][0]
            rotated = multiply(factor, tensor(frame, frame_transpose))
            _, rotated_row_gram, rotated_moments = verify_flat_factor(rotated, n, raw_purity)
            assert rotated_row_gram == row_gram
            print(f"  rational local basis change preserved all {rotated_moments} moments and the row Gram matrix")


def verify_five_by_five_partial_transpose(blocks, row_energies):
    # Each block has fixed first-factor indices. Transposing the second
    # factor transposes within blocks, including the diagonal blocks.
    for i, j, k, l in product(range(5), repeat=4):
        identity_entry = int(i == k and j == l)
        assert blocks[i][k][l][j] == 2 * identity_entry - blocks[i][k][j][l]

    # The nonzero eigenvalues of the raw Gram are the verified diagonal
    # entries of the row Gram. The remaining 17 eigenvalues are zero.
    spectrum = row_energies + (0,) * (25 - len(row_energies))
    ppt_limit = Fraction(1, max(spectrum) - 1)
    assert ppt_limit == Fraction(1, 4)
    for t, expected in (
        (Fraction(0), Fraction(0)),
        (ppt_limit, Fraction(0)),
        (Fraction(1, 3), Fraction(1, 75)),
        (Fraction(1, 2), Fraction(1, 10)),
        (Fraction(1), Fraction(9, 25)),
    ):
        partial_transpose_spectrum = tuple(1 + t * (1 - value) for value in spectrum)
        assert sum(partial_transpose_spectrum) == 25
        assert (min(partial_transpose_spectrum) >= 0) == (t <= ppt_limit)
        negative_mass = -sum(value for value in partial_transpose_spectrum if value < 0)
        assert Fraction(negative_mass, 25) == expected
    endpoint_negativity = sum(Fraction(max(value - 2, 0), 25) for value in spectrum)
    assert endpoint_negativity == Fraction(9, 25)
    print(f"  positive partial transpose for t <= {ppt_limit}, "
          f"endpoint negativity={endpoint_negativity}")


def verify_five_by_five_separable_endpoint(blocks, scalar_row):
    cells = tuple(product(range(5), repeat=2))
    signs = tuple(scalar_row[5*i+i] for i in range(5))
    assert all(abs(sign) == 1 for sign in signs)
    aligned = tuple(tuple(signs[i] * signs[k] * blocks[i][k][j][l]
                          for k, l in cells) for i, j in cells)
    planes = tuple(combinations(range(5), 2))
    projectors = {
        plane: tuple(tuple(int(i == k and i in plane) for k in range(5)) for i in range(5))
        for plane in planes
    }
    skew = {
        (a, b): tuple(tuple(int((i, k) == (a, b)) - int((i, k) == (b, a))
                            for k in range(5)) for i in range(5))
        for a, b in planes
    }

    # Each summand is four times an equally weighted pair of complex product
    # projectors. Opposite imaginary signs cancel the mixed imaginary terms.
    contribution = tuple((0,) * 25 for _ in cells)
    count = 0
    for p, q in product(planes, repeat=2):
        signed_coefficient = aligned[5*p[0]+q[0]][5*p[1]+q[1]]
        if not signed_coefficient:
            continue
        assert abs(signed_coefficient) == 1
        contribution = add(contribution, add(tensor(projectors[p], projectors[q]),
                                               scale(signed_coefficient, tensor(skew[p], skew[q]))))
        count += 1

    # Four times the raw Gram at t=1/4 is 3I+C. The residual must be a
    # nonnegative diagonal, which is a mixture of the coordinate products.
    target = tuple(tuple(3 * int(i == j) + aligned[i][j] for j in range(25)) for i in range(25))
    residual = add(target, scale(-1, contribution))
    assert all(residual[i][j] == 0 for i, j in product(range(25), repeat=2) if i != j)
    assert all(entry >= 0 for entry in diagonal(residual))
    assert count == 16 and trace(residual) == 36
    print(f"  separable endpoint verified by {2*count} complex products "
          f"and {sum(entry > 0 for entry in diagonal(residual))} coordinate products")


def verify_signed_five_by_five():
    table = octonion_basis_table()
    labels = tuple(tuple(i ^ j for j in range(8)) for i in range(8))
    signs = tuple(tuple(table[i][j][labels[i][j]] for j in range(8)) for i in range(8))
    pairs = tuple(combinations(range(8), 2))
    for (i, j), (a, b) in product(pairs, repeat=2):
        # Polarized mixed coefficients of the actual signed table.
        first = signs[i][a] * signs[j][b] * (labels[i][a] == labels[j][b])
        second = signs[i][b] * signs[j][a] * (labels[i][b] == labels[j][a])
        assert first + second == 0

    subsets = tuple(combinations(range(8), 5))
    histogram = Counter()
    for left, right in product(subsets, repeat=2):
        frequencies = Counter(labels[i][j] for i, j in product(left, right)).values()
        histogram[max(frequencies), sum(frequency**2 for frequency in frequencies)] += 1
    assert histogram == {(5, 89): 448, (4, 81): 2688}
    print(f"Octonion coordinate boxes={sum(histogram.values())} histogram={sorted(histogram.items())}")
    print(f"Signed octonion table: {len(pairs)**2} polarized mixed coefficients verified")

    left = (0, 1, 2, 3, 4)
    identity = tuple(tuple(int(i == j) for j in range(5)) for i in range(5))
    for right, raw_purity, spectrum in (
        (left, 89, (5, 4, 4, 4, 2, 2, 2, 2)),
        ((0, 1, 2, 4, 5), 81, (4, 4, 3, 3, 3, 3, 3, 2)),
    ):
        factor = tuple(zip(*(table[i][j] for i, j in product(left, right)), strict=True))
        transposed = tuple(zip(*factor, strict=True))
        state = multiply(transposed, factor)
        row_gram = multiply(factor, transposed)
        energies = diagonal(row_gram)
        assert row_gram == tuple(tuple(energy if i == j else 0 for j in range(8))
                                 for i, energy in enumerate(energies))
        assert tuple(sorted(energies, reverse=True)) == spectrum
        assert exact_matrix_rank(state) == 8
        assert trace(state) == 25 and trace(multiply(state, state)) == raw_purity
        flat_real_product_blocks(state, identity)
        print(f"rows={left} columns={right} spectrum={spectrum} raw purity={raw_purity}")

    rows = range(5)
    row_pairs = tuple(combinations(rows, 2))
    supports = {width: tuple(combinations(rows, width)) for width in range(1, 5)}
    pair_masks = {
        support: sum(1 << i for i, (a, b) in enumerate(row_pairs) if a in support and b in support)
        for choices in supports.values() for support in choices
    }

    def frequency_profiles(total, cap):
        if total == 0:
            yield ()
        for frequency in range(min(total, cap), 0, -1):
            for tail in frequency_profiles(total - frequency, frequency):
                yield (frequency, *tail)

    def has_even_row_intersections(profile):
        def place_label(index, row_sizes, parity, previous_choice):
            if index == len(profile):
                return row_sizes == (5,) * 5 and parity == 0
            frequency = profile[index]
            start = previous_choice if index and frequency == profile[index - 1] else 0
            # Row relabeling fixes the first support. Equal-frequency labels
            # can be placed in nondecreasing support order.
            choices = supports[frequency][start:] if index else supports[frequency][:1]
            remaining = len(profile) - index - 1
            for choice, support in enumerate(choices, start=start):
                sizes = tuple(size + (row in support) for row, size in enumerate(row_sizes))
                if all(size <= 5 <= size + remaining for size in sizes):
                    if place_label(index + 1, sizes, parity ^ pair_masks[support], choice):
                        return True
            return False

        return place_label(0, (0,) * 5, 0, 0)

    candidates = []
    for profile in frequency_profiles(25, 4):
        energy = sum(frequency**2 for frequency in profile)
        if len(profile) >= 8 and energy > 81:
            candidates.append((energy, profile))
    assert len(candidates) == 10
    for energy, profile in sorted(candidates, reverse=True):
        assert not has_even_row_intersections(profile)
        print(f"energy={energy} profile={profile} parity-compatible incidences=0")

    # A frequency-five label leaves ten transposed pairs. Every other label
    # occupies a matching of size one or two among those pairs.
    energies = tuple((25 + 4*doubles + 16*quadruples, doubles, quadruples)
                     for quadruples in range(6)
                     for doubles in (10 - 2*quadruples,)
                     if doubles + quadruples >= 7)
    assert max(energies) == (89, 4, 3)
    print("Signed-coordinate bound at rank at least 8: raw purity ≤ 89, or ≤ 81 without a frequency-five label")


def verify_five_by_five_sign_mixtures():
    table = octonion_basis_table()
    subsets = tuple(combinations(range(8), 5))
    cells = tuple(product(range(5), repeat=2))
    # A global sign has no effect on conjugation. Fix each first local sign.
    sign_masks = tuple(
        sum(1 << cell for cell, (i, j) in enumerate(cells)
            if ((row_mask >> i) ^ (column_mask >> j)) & 1)
        for row_mask, column_mask in product(range(0, 32, 2), repeat=2)
    )
    assert len(set(sign_masks)) == 256

    rank_counts = Counter()
    for left, right in product(subsets, repeat=2):
        label_masks = [0] * 8
        for cell, (i, j) in enumerate(product(left, right)):
            label_masks[i ^ j] |= 1 << cell
        assert all(label_masks)
        for sign_mask in sign_masks:
            # Each label contributes one rank per nonempty sign class.
            splits = sum(0 < (mask & sign_mask) < mask for mask in label_masks)
            rank_counts[8 + splits] += 1

    assert sum(rank_counts.values()) == len(subsets)**2 * len(sign_masks) == 802816
    assert rank_counts == {8: 25088, 11: 3584, 13: 311808, 14: 215040, 15: 71680, 16: 175616}
    print(f"Octonion sign mixtures={sum(rank_counts.values())} rank counts={sorted(rank_counts.items())}")

    # Both factors use the first five basis vectors and negate the second one.
    signs = (1, -1, 1, 1, 1)
    cell_signs = tuple(signs[i] * signs[j] for i, j in cells)
    original_factor = tuple(zip(*(table[i][j] for i, j in cells), strict=True))
    factor = tuple(
        tuple(entry if cell_sign == sign else 0
              for entry, cell_sign in zip(axis, cell_signs, strict=True))
        for axis in original_factor for sign in (1, -1)
    )
    transposed = tuple(zip(*factor, strict=True))
    state = multiply(transposed, factor)
    original = multiply(tuple(zip(*original_factor, strict=True)), original_factor)
    conjugated = tuple(
        tuple(cell_signs[i] * cell_signs[j] * value for j, value in enumerate(row))
        for i, row in enumerate(original)
    )
    assert state == scale(Fraction(1, 2), add(original, conjugated))

    row_gram = multiply(factor, transposed)
    energies = diagonal(row_gram)
    assert row_gram == tuple(
        tuple(energy if i == j else 0 for j in range(len(energies)))
        for i, energy in enumerate(energies)
    )
    spectrum = tuple(sorted(filter(None, energies), reverse=True))
    assert spectrum == (5,) + (2,) * 10
    assert exact_matrix_rank(state) == exact_matrix_rank(factor) == 11
    assert trace(state) == trace(row_gram) == 25
    squared_trace = trace(multiply(state, state))
    assert squared_trace == trace(multiply(row_gram, row_gram)) == 65

    identity = tuple(tuple(int(i == j) for j in range(5)) for i in range(5))
    flat_real_product_blocks(state, identity)
    moments = 0
    for u, v in product(symmetric_test_vectors(5), repeat=2):
        image = multiply(factor, tuple((a * b,) for a, b in product(u, v)))
        assert sum(value**2 for (value,) in image) == sum(a*a for a in u) * sum(b*b for b in v)
        moments += 1
    assert moments == 225
    print(f"Rank-11 witness spectrum={spectrum} trace={trace(state)} tr(C²)={squared_trace} "
          f"purity={Fraction(squared_trace, trace(state)**2)} moments={moments}")


    canonical_masks = tuple(
        sum(1 << cell for cell, (i, j) in enumerate(cells) if i ^ j == label)
        for label in range(8)
    )
    widths = tuple(mask.bit_count() for mask in canonical_masks)
    assert widths == (5, 4, 4, 4, 2, 2, 2, 2)

    def split_weights(sign_mask):
        negative = ((mask & sign_mask).bit_count() for mask in canonical_masks)
        return tuple(count * (width - count)
                     for count, width in zip(negative, widths, strict=True))

    ratios = Counter()
    for sign_mask in sign_masks:
        weights = split_weights(sign_mask)
        if sum(weights):
            tail_slope = sum(Fraction(4 * w, n) for w, n in zip(weights, widths, strict=True))
            ratios[tail_slope / (8 * sum(weights))] += 1
    assert sum(ratios.values()) == 248
    assert max(ratios) == Fraction(7, 40) and ratios[Fraction(7, 40)] == 8

    # Flip four right coordinates to retain determinant one.
    right = (-1, -1, -1, -1, 1)
    rotation = tuple(right[j] for _, j in cells)
    rotated_factor = tuple(
        tuple(entry * sign for entry, sign in zip(row, rotation, strict=True))
        for row in original_factor
    )
    rotated_gram = multiply(tuple(zip(*rotated_factor, strict=True)), rotated_factor)
    flat_real_product_blocks(original, identity)
    flat_real_product_blocks(rotated_gram, identity)
    difference = add(rotated_gram, scale(-1, original))
    assert trace(multiply(original, original)) == trace(multiply(rotated_gram, rotated_gram)) == 89
    assert trace(multiply(original, difference)) == -32
    assert trace(multiply(difference, difference)) == 64

    overlap = diagonal(multiply(original_factor, tuple(zip(*rotated_factor, strict=True))))
    determinants = tuple(n**2 - inner**2 for n, inner in zip(widths, overlap, strict=True))
    assert determinants == (16, 0, 0, 0, 4, 4, 4, 4)

    for slope in (Fraction("6.39"), Fraction("6.399"), Fraction("6.3999")):
        # Parameterize the quadratic discriminant as a rational square.
        amount = (64 - 10 * slope) / (64 - slope**2)
        root = 5 - slope * amount
        assert 0 < amount < Fraction(1, 100) and root > 0
        assert root**2 == 25 - 64 * amount * (1 - amount)
        loss = (5 - root) / 2
        spectrum = (5 - loss, 4, 4, 4, *((2 * (1 - amount),) * 4),
                    loss, *((2 * amount,) * 4), *((0,) * 12))
        assert min(spectrum[:8]) > max(spectrum[8:])
        mixed = add(original, scale(amount, difference))
        flat_real_product_blocks(mixed, identity)
        assert exact_matrix_rank(mixed) == 13
        assert trace(mixed) == sum(spectrum) == 25
        purity = trace(multiply(mixed, mixed))
        deficit = 89 - purity
        assert purity == sum(value**2 for value in spectrum)
        assert 0 < deficit == 64 * amount * (1 - amount)
        tail = sum(spectrum[8:])
        assert tail == 8 * amount + loss
        assert tail / deficit == 1 / (8 * (1 - amount)) + 1 / (2 * (5 + root)) > Fraction(7, 40)
        print(f"Sign rotation t={amount} rank=13 raw deficit={deficit} tail/deficit={tail / deficit}")

    print(f"Maximum limiting raw tail/deficit among fixed-box sign mixtures: {max(ratios)}")


    verify_five_by_five_directional_tail(cells, original_factor, original, rotated_gram, widths)


def verify_five_by_five_directional_tail(cells, factor, anchor, rotated_gram, widths):
    """Check a dual bound for every chord from the fixed octonion Gram."""
    labels = tuple(i ^ j for i, j in cells)
    signs = tuple(map(sum, zip(*factor, strict=True)))
    size = len(cells)
    bound = Fraction(7, 40)
    kernel = tuple(
        tuple(int(a == b) - Fraction(anchor[a][b], widths[labels[a]]) for b in range(size))
        for a in range(size)
    )
    assert trace(kernel) == 17
    assert multiply(kernel, kernel) == kernel
    assert not any(map(any, multiply(kernel, anchor)))

    # Each edge adds weight times the outer product of a signed difference.
    slack = [[Fraction(0) for _ in cells] for _ in cells]
    weights = Counter()
    for a, b in combinations(range(size), 2):
        tag = labels[a]
        if tag != labels[b]:
            continue
        (i, j), (k, l) = cells[a], cells[b]
        assert i != k and j != l
        paired_tag = i ^ l
        assert paired_tag == k ^ j
        weight = 2 * bound - (Fraction(1, widths[tag]) + Fraction(1, widths[paired_tag])) / 2
        assert weight >= 0
        weights[weight] += 1
        slack[a][a] += weight
        slack[b][b] += weight
        slack[a][b] -= weight * signs[a] * signs[b]
        slack[b][a] = slack[a][b]

    assert weights == {Fraction(0): 8, Fraction(1, 10): 12, Fraction(1, 8): 12}
    slack = tuple(map(tuple, slack))
    assert not any(map(any, multiply(slack, anchor)))
    dual = add(add(kernel, scale(2 * bound, anchor)), slack)
    for (i, k), (j, l) in product(combinations(range(5), 2), repeat=2):
        assert dual[5*i+j][5*k+l] == dual[5*i+l][5*k+j]
    assert trace(dual) == 178 * bound == Fraction(623, 20)

    tail_slope = trace(multiply(kernel, rotated_gram))
    deficit_slope = 2 * (89 - trace(multiply(anchor, rotated_gram)))
    assert (tail_slope, deficit_slope) == (Fraction(56, 5), 64)
    assert tail_slope == bound * deficit_slope
    assert trace(multiply(slack, rotated_gram)) == 0
    print(f"Directional tail certificate dual trace={trace(dual)} "
          f"tail slope={tail_slope} deficit slope={deficit_slope} optimum={bound}")


    verify_five_by_five_near_orbit(cells, factor, anchor, widths, kernel, slack, bound)


def verify_five_by_five_near_orbit(cells, factor, anchor, widths, kernel, slack, bound):
    """Certify quadratic estimates at the octonion orbit using exact rational forms."""
    size = len(cells)
    pairs = tuple(combinations(range(5), 2))

    def transpose(matrix):
        return tuple(zip(*matrix, strict=True))

    def flatten(matrix):
        return tuple(entry for row in matrix for entry in row)

    def identity(dimension):
        return tuple(tuple(Fraction(i == j) for j in range(dimension))
                     for i in range(dimension))

    def nullspace(matrix, dimension):
        rows = [list(map(Fraction, row)) for row in matrix]
        pivots = []
        for column in range(dimension):
            index = len(pivots)
            pivot = next((i for i in range(index, len(rows)) if rows[i][column]), None)
            if pivot is None:
                continue
            rows[index], rows[pivot] = rows[pivot], rows[index]
            pivot_value = rows[index][column]
            rows[index] = [value / pivot_value for value in rows[index]]
            for i, row in enumerate(rows):
                if i != index and row[column]:
                    rows[i] = [value - row[column] * entry
                               for value, entry in zip(row, rows[index], strict=True)]
            pivots.append(column)
        return tuple(
            tuple(-rows[pivots.index(i)][free] if i in pivots else Fraction(i == free)
                  for i in range(dimension))
            for free in range(dimension) if free not in pivots
        )

    def check_psd(matrix, subspace=None):
        if subspace is not None:
            if not subspace:
                return
            matrix = multiply(multiply(subspace, matrix), transpose(subspace))
        assert matrix == transpose(matrix)
        residual = [list(row) for row in matrix]
        for i, row in enumerate(residual):
            pivot = row[i]
            assert pivot >= 0
            if pivot == 0:
                assert not any(row[i + 1:])
                continue
            for j in range(i + 1, len(row)):
                for column in range(i + 1, len(row)):
                    residual[j][column] -= residual[j][i] * row[column] / pivot

    q = add(kernel, slack)
    check_psd(add(scale(Fraction(3, 2), kernel), scale(-1, q)))

    # Group the rectangle basis and the infinitesimal local rotations by XOR grade.
    rectangles = [[] for _ in range(8)]
    for (i, k), (j, l) in product(pairs, repeat=2):
        a, b, c, d = 5*i+j, 5*k+l, 5*i+l, 5*k+j
        rectangle = [[Fraction(0)] * size for _ in cells]
        rectangle[a][b] = rectangle[b][a] = Fraction(1, 2)
        rectangle[c][d] = rectangle[d][c] = -Fraction(1, 2)
        rectangles[i ^ k ^ j ^ l].append(rectangle)
    orbit = [[] for _ in range(8)]
    for side, (first, second) in product(range(2), pairs):
        skew = [[0] * size for _ in cells]
        for index, (i, j) in enumerate(cells):
            coordinate = (i, j)[side]
            if coordinate in (first, second):
                other = second if coordinate == first else first
                column = 5*other+j if side == 0 else 5*i+other
                skew[index][column] = 1 if coordinate == first else -1
        product_with_anchor = multiply(skew, anchor)
        orbit[first ^ second].append(flatten(add(product_with_anchor, transpose(product_with_anchor))))

    # The rows of the factor divided by their squared norms give the square root
    # factor for the pseudoinverse. All traces then stay rational.
    inverse_factor = tuple(
        tuple(Fraction(entry, width) for entry in row)
        for row, width in zip(factor, widths, strict=True)
    )
    # Differentiate the exact rank-13 sign chord at its octonion endpoint.
    quotient_derivative = Fraction(1, 8) + Fraction(64, 4 * 5 * 10**2)
    sign_chord_coefficient = quotient_derivative / 64
    assert sign_chord_coefficient == Fraction(157, 64000)

    tangent_dimensions = []
    orbit_ranks = []
    equality_dimensions = []
    for grade, grade_rectangles in enumerate(rectangles):
        basis = tuple(map(flatten, grade_rectangles))
        dimension = len(basis)
        unit = identity(dimension)
        assert multiply(basis, transpose(basis)) == unit
        kernel_restrictions = tuple(multiply(multiply(kernel, r), kernel)
                                    for r in grade_rectangles)
        compressed = tuple(map(flatten, kernel_restrictions))
        compression_form = multiply(compressed, transpose(compressed))
        inverse_images = tuple(multiply(inverse_factor, r) for r in grade_rectangles)
        images = tuple(map(flatten, inverse_images))
        q_images = tuple(flatten(multiply(image, q)) for image in inverse_images)
        curvature = add(multiply(q_images, transpose(images)), scale(-bound, unit))

        # First-order saturation forces S P D P = 0, where P is the
        # kernel projector and S is the positive directional slack.
        slack_restrictions = tuple(flatten(multiply(slack, block))
                                   for block in kernel_restrictions)
        equality_space = nullspace(transpose(slack_restrictions), dimension)
        slopes = scale(-2, multiply(basis, transpose((flatten(anchor),))))
        shifted_curvature = add(curvature, scale(
            sign_chord_coefficient, multiply(slopes, transpose(slopes))))
        check_psd(shifted_curvature, equality_space)
        equality_dimensions.append(len(equality_space))

        tangent = nullspace(compression_form, dimension)
        orbit_coordinates = multiply(orbit[grade], transpose(basis))
        assert multiply(orbit_coordinates, basis) == tuple(orbit[grade])
        orbit_normal = nullspace(orbit_coordinates, dimension)
        orbit_rank = dimension - len(orbit_normal)
        tangent_normal = nullspace(compression_form + orbit_coordinates, dimension)
        for direction in orbit_coordinates:
            assert not any(multiply((direction,), compression_form)[0])
            if tangent:
                assert not any(multiply((direction,), multiply(curvature, transpose(tangent)))[0])
        assert len(tangent_normal) == len(tangent) - orbit_rank
        tangent_dimensions.append(len(tangent))
        orbit_ranks.append(orbit_rank)

        normal_gap = Fraction(21, 160)
        if tangent_normal:
            gap_form = add(curvature, scale(-normal_gap, unit))
            assert not any(map(any, multiply(multiply(tangent_normal, gap_form),
                                             transpose(tangent_normal))))
        for penalty, margin in ((1, Fraction(3, 40)), (Fraction(7, 10), Fraction(1, 1000))):
            shifted = add(add(curvature, scale(penalty, compression_form)), scale(-margin, unit))
            check_psd(shifted, orbit_normal)

    assert tangent_dimensions == [0, 2, 2, 2, 4, 4, 4, 4]
    assert orbit_ranks == [0, 2, 2, 2, 2, 2, 2, 2]
    radius = Fraction(1, 4)
    large_gap = Fraction(3, 40) - bound * radius / 2 - bound**2 * (2*radius + radius**2)
    assert large_gap == Fraction(919, 25600) > bound**2
    beta = Fraction(1, 32)
    assert large_gap >= beta * (1 + radius/2)
    large_coefficient = bound**3 / (bound + beta)
    small_deficit = Fraction(1, 140)
    small_coefficient = Fraction(7, 10) * bound**2
    small_gap = (Fraction(1, 1000) - bound * small_deficit / 2
                 - small_coefficient * (2*small_deficit + small_deficit**2))
    assert small_gap == Fraction(433, 6400000) > 0
    assert (large_coefficient, small_coefficient) == (Fraction(343, 13200), Fraction(343, 16000))

    assert equality_dimensions == [1, 2, 2, 2, 4, 4, 4, 4]
    print(f"Sharp asymptotic near-orbit quadratic coefficient={sign_chord_coefficient}, "
          f"equality space dimension={sum(equality_dimensions)}")
    print(f"Near-octonion tail certificate tangent rank={sum(tangent_dimensions)} "
          f"orbit rank={sum(orbit_ranks)} leading={bound} "
          f"quadratic bounds={large_coefficient},{small_coefficient} "
          f"sign-chord quadratic term={sign_chord_coefficient}")


def verify_five_by_five_four_plane():
    basis = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))
    zero = (0,) * 4
    cells = tuple(product(range(5), repeat=2))
    identity = tuple(tuple(int(i == j) for j in range(5)) for i in range(5))

    def hodge_coefficients(gram):
        def residual(i, j, k, l):
            ij, ji = 5*i + j, 5*j + i
            kl, lk = 5*k + l, 5*l + k
            # The alternating wedge column is (F(i,j) − F(j,i)) / sqrt(2).
            return -Fraction(gram[ij][kl] - gram[ij][lk] - gram[ji][kl] + gram[ji][lk], 2)

        # Project the residual to embedded four-forms in the wedge basis.
        return tuple(
            (residual(i, j, k, l) - residual(i, k, j, l) + residual(i, l, j, k)) / 3
            for i, j, k, l in combinations(range(5), 4)
        )

    def column(i, j, theta, tau):
        if i < 4 and j < 4:
            return quaternion_product(basis[i], basis[j]) + zero + zero + (0,)
        if i < 4:
            return zero + basis[i] + zero + (0,)
        if j < 4:
            scalar, *imaginary = basis[j]
            conjugate = (scalar, *(-value for value in imaginary))
            return (zero + tuple(-theta * value for value in conjugate)
                    + tuple(tau * value for value in basis[j]) + (0,))
        return (theta, 0, 0, 0) + zero + zero + (tau,)

    for theta, tau in ((0, 1), (Fraction(3, 5), Fraction(4, 5)), (1, 0)):
        assert theta**2 + tau**2 == 1
        columns = tuple(column(i, j, theta, tau) for i, j in cells)
        core = tuple(vector for (i, j), vector in zip(cells, columns, strict=True)
                     if i < 4 and j < 4)
        assert all(not any(vector[4:]) for vector in core)
        assert exact_matrix_rank(core) == 4
        assert sum(value**2 for value in columns[-1][:4]) == theta**2

        factor = tuple(zip(*columns, strict=True))
        gram = multiply(columns, factor)
        covariance = multiply(factor, columns)
        rank = exact_matrix_rank(gram)
        squared_trace = trace(multiply(gram, gram))
        assert rank == exact_matrix_rank(factor) == (8 if theta == 1 else 13)
        assert trace(gram) == trace(covariance) == 25
        assert squared_trace == trace(multiply(covariance, covariance)) == 73 + 16*theta**2
        flat_real_product_blocks(gram, identity)
        moments = 0
        for u, v in product(symmetric_test_vectors(5), repeat=2):
            image = multiply(factor, tuple((x * y,) for x, y in product(u, v)))
            assert sum(value**2 for (value,) in image) == sum(x*x for x in u) * sum(y*y for y in v)
            moments += 1
        assert moments == 225
        print(f"Four-plane witness theta={theta} rank={rank} trace={trace(gram)} "
              f"tr(C²)={squared_trace} purity={Fraction(squared_trace, 625)} moments={moments}")

        if theta == 0:
            # The real unit of the core is a top output eigenvector.
            assert covariance == tuple(
                tuple((4 if i < 4 else 1) if i == j else 0 for j in range(13))
                for i in range(13)
            )
            assert tuple(vector[0] for vector in columns) == tuple(
                (1 if i == 0 else -1) if i == j and i < 4 else 0 for i, j in cells
            )
            # Quaternion conjugation on the second core and identity on its
            # normal is the SVD identification for that scalar coefficient.
            aligned = tuple(tuple(-value for value in vector) if 0 < j < 4 else vector
                            for (_, j), vector in zip(cells, columns, strict=True))
            aligned_gram = multiply(aligned, tuple(zip(*aligned, strict=True)))
            original_hodge = hodge_coefficients(gram)
            aligned_hodge = hodge_coefficients(aligned_gram)
            assert original_hodge == (0,) * 5
            assert abs(aligned_hodge[0]) == 2 and aligned_hodge[1:] == (0,) * 4
            print("Hodge amplitude at theta=0: original identification=0, top-output SVD identification=2")


def verify_five_by_five_spectral_cap(study="original"):
    def constant(value):
        return (Fraction(value), 0, 0)

    def sum_affine(*forms):
        return tuple(sum(terms) for terms in zip(*forms, strict=True))

    def times(form, factor):
        return tuple(factor * coefficient for coefficient in form)

    def difference(left, right):
        return sum_affine(left, times(right, -1))

    def evaluate(form, deficit, tail):
        offset, deficit_coefficient, tail_coefficient = form
        return offset + deficit_coefficient * deficit + tail_coefficient * tail

    def crossing(first, second):
        c, a, b = first
        f, e, g = second
        determinant = a*g - b*e
        if determinant:
            return Fraction(b*f - c*g, determinant), Fraction(c*e - a*f, determinant)
        return None

    def maximizing_spectra(lower, upper, fifth_cap):
        deficit, tail = (0, 1, 0), (0, 0, 1)
        leading = difference(constant(5), deficit)
        front = [leading]
        for bound in (constant(4), constant(4), constant(4), fifth_cap, fifth_cap):
            front.append(sum_affine(front[-1], bound))
        sixth_options = (constant(22), difference(constant(23), tail), front[-1])
        candidates = set()
        for sixth in sixth_options:
            # p6 is the minimum of its three caps. There must be room for
            # five terms at least lambda_7 above the tail, and for the tail.
            constraints = [
                difference(deficit, constant(lower)),
                difference(constant(upper), deficit),
                tail,
                difference(fifth_cap, tail),
                difference(sixth, sum_affine(leading, times(tail, 5))),
                difference(sum_affine(sixth, times(tail, 19)), constant(25)),
                *(difference(option, sixth) for option in sixth_options),
            ]
            # Breaks of the prefix majorizer subdivide the polygon into cells
            # on which the full spectrum is affine in (deficit, tail).
            breaks = [
                difference(bound, difference(sixth, times(tail, 6 - k)))
                for k, bound in enumerate(front[1:-1], start=2)
            ] + [
                difference(constant(25), sum_affine(sixth, times(tail, k - 6)))
                for k in range(7, 26)
            ]
            for first, second in combinations(constraints + breaks, 2):
                point = crossing(first, second)
                if point is None or any(evaluate(form, *point) < 0 for form in constraints):
                    continue
                delta, cutoff = point
                mass = evaluate(sixth, *point)
                prefixes = [Fraction(0), evaluate(leading, *point)]
                prefixes += [
                    min(evaluate(bound, *point), mass - (6 - k)*cutoff)
                    for k, bound in enumerate(front[1:], start=2)
                ]
                prefixes += [min(Fraction(25), mass + (k - 6)*cutoff) for k in range(7, 26)]
                spectrum = tuple(right - left for left, right in zip(prefixes, prefixes[1:]))
                assert len(spectrum) == 25 and sum(spectrum) == 25
                assert all(left >= right >= 0 for left, right in zip(spectrum, spectrum[1:]))
                assert spectrum[1] <= 4 and spectrum[4] <= evaluate(fifth_cap, *point)
                assert prefixes[6] <= 22 and prefixes[7] <= 23
                assert spectrum[6] == cutoff
                candidates.add((sum(value**2 for value in spectrum), delta, cutoff, spectrum))

        peak = max(record[0] for record in candidates)
        return len(candidates), sorted((record for record in candidates if record[0] == peak), reverse=True)

    if study == "explicit-gap":
        verify_five_by_five_explicit_gap(maximizing_spectra)
        return
    if study == "sharp":
        verify_five_by_five_sharp_purity(maximizing_spectra)
        return

    switch = Fraction(32, 75)
    slope = Fraction(75, 16)
    peak = Fraction(505973, 5625)
    prefix = (Fraction(343, 75), 4, 4, 4, 4)
    zeros = (0,) * 16
    expected = [
        (peak, switch, Fraction(91, 75), prefix + (Fraction(91, 75),)*3 + (Fraction(59, 75),) + zeros),
        (peak, switch, Fraction(1), prefix + (Fraction(107, 75), 1, 1, 1) + zeros),
    ]
    for label, lower, upper, fifth_cap, count in (
        ("near", Fraction(0), switch, (2, slope, 0), 61),
        ("far", switch, Fraction(1), constant(4), 46),
    ):
        vertex_count, maxima = maximizing_spectra(lower, upper, fifth_cap)
        assert vertex_count == count and maxima == expected
        print(f"{label}: {vertex_count} distinct checked vertices, {len(maxima)} maximizing vertices")
        for squared_trace, delta, cutoff, spectrum in maxima:
            print(f"  tr(C²)={squared_trace} delta={delta} lambda_7={cutoff} "
                  f"spectrum={tuple(str(value) for value in spectrum if value)}")

    # The coefficient in the sharper analytic fifth cap increases up to
    # the switch. Bound its square root there from below by 53/70.
    root_lower = Fraction(53, 70)
    assert 0 < root_lower and root_lower**2 < 1 - switch
    coefficient = (6 - 2*switch) / (5 - 2*switch) * (Fraction(3, 2) + 4/(1 + root_lower))
    assert coefficient == Fraction(179297, 38253) < slope and slope*switch == 2
    sharper_fifth_cap = 2 + coefficient*switch
    assert sharper_fifth_cap == Fraction(11475454, 2868975) < 4
    print(f"Relaxation maximum raw={peak} normalized={peak/625}")
    print(f"Sharper fifth cap at both maximizing spectra={sharper_fifth_cap} < 4")


def verify_five_by_five_explicit_gap(maximizing_spectra):
    def crossing_polynomial(deficit):
        # On [0, 1] both sides of the unsquared cap comparison are nonnegative.
        root_side_squared = 64 * (3 - deficit)**2 * (1 - deficit)
        rational_side_squared = (14 + 5*deficit - 3*deficit**2)**2
        return root_side_squared - rational_side_squared

    def peak_at_cutoff(deficit):
        return 93 - 8*deficit + 2*deficit**2

    count, maxima = maximizing_spectra(Fraction(0), Fraction(1), (3, 0, 0))
    assert count == 43 and {entry[0] for entry in maxima} == {89}
    print(f"Fifth cap 3: {count} distinct checked vertices, raw maximum 89")

    def verify_cutoff(label, deficit, expected_peak, expected_gap, cap_evidence):
        leading = 5 - deficit
        tail = 1 + deficit/2
        prefix = (leading, 4, 4, 4, 4)
        zeros = (0,) * 16
        peak = peak_at_cutoff(deficit)
        assert peak == expected_peak
        expected = [
            (peak, deficit, tail, prefix + (tail, tail, tail, 2 - tail) + zeros),
            (peak, deficit, Fraction(1), prefix + (2*tail - 1, 1, 1, 1) + zeros),
        ]
        near = maximizing_spectra(Fraction(0), deficit, (2, 2/deficit, 0))
        far = maximizing_spectra(deficit, Fraction(1), (4, 0, 0))
        assert near == (61, expected) and far == (46, expected)
        old_peak = Fraction(505973, 5625)
        gap = (old_peak - peak) / 625
        assert gap == expected_gap > 0
        print(f"{label} cutoff {deficit}: {cap_evidence}")
        print(f"Near and far: {near[0]} and {far[0]} checked vertices, two shared maxima")
        for _, _, lambda_seven, spectrum in expected:
            print(f"  lambda_7={lambda_seven} spectrum={tuple(str(value) for value in spectrum if value)}")
        print(f"Raw maximum={peak} normalized={peak/625} normalized improvement={gap}")

    deficit = Fraction(533377, 1250000)
    polynomial = crossing_polynomial(deficit)
    assert polynomial == Fraction(52272886202755622231, 2441406250000000000000000) > 0
    verify_cutoff("Original weighted cap", deficit, Fraction(70273856024129, 781250000000),
                  Fraction(1545782839, 4394531250000000), f"positive polynomial {polynomial}")

    tighter_deficit = Fraction(433, 1000)
    root_lower = Fraction(7529, 10000)
    other_root_lower = Fraction(236, 125)
    assert 0 < root_lower and root_lower**2 <= 1 - tighter_deficit
    assert 0 < other_root_lower and other_root_lower**2 <= 4 - tighter_deficit
    weight = 1 + 1/(2*other_root_lower + root_lower)
    fifth_cap = 2 + weight*(Fraction(3, 2)*tighter_deficit + 4*(1 - root_lower))
    assert fifth_cap == Fraction(1811358531, 452890000) < 4
    verify_cutoff("Tighter weighted cap", tighter_deficit, Fraction(44955489, 500000),
                  Fraction(178999, 2812500000), f"fifth eigenvalue upper bound {fifth_cap} < 4")

    lower = Fraction(426701631, 10**9)
    upper = Fraction(426701632, 10**9)
    assert deficit < lower < upper
    assert crossing_polynomial(lower) > 0 > crossing_polynomial(upper)
    print(f"Original nonlinear cap crossing bracket: ({lower}, {upper})")
    print(f"Original nonlinear relaxed normalized peak bracket: ({peak_at_cutoff(upper)/625}, "
          f"{peak_at_cutoff(lower)/625})")


def verify_five_by_five_sharp_purity(maximizing_spectra):
    # For 0 <= deficit <= 3/4, the chord of sqrt(1-deficit) gives
    # a fifth-eigenvalue cap of 2 + 4*deficit/3. Otherwise use cap 4.
    split = Fraction(3, 4)
    maximizing_spectrum = (5, 4, 4, 4, 2, 2, 2, 2) + (0,) * 17
    assert sum(maximizing_spectrum) == 25
    assert sum(value**2 for value in maximizing_spectrum) == 89

    near_count, near_maxima = maximizing_spectra(
        Fraction(0), split, (2, Fraction(4, 3), 0)
    )
    assert near_count == 60 and near_maxima == [(89, 0, 2, maximizing_spectrum)]
    print(f"Leading eigenvalue at least 17/4: {near_count} checked vertices, raw maximum 89")
    print(f"  Unique maximizing spectrum: {maximizing_spectrum[:8]}")

    far_count, far_maxima = maximizing_spectra(split, Fraction(1), (4, 0, 0))
    assert far_count == 46 and {record[0] for record in far_maxima} == {Fraction(705, 8)}
    print(f"Leading eigenvalue between 4 and 17/4: {far_count} checked vertices, "
          f"raw maximum {far_maxima[0][0]}")
    print(f"Normalized maximum: {Fraction(89, 625)}")



def verify_five_by_five_spectral_stability():
    table = octonion_basis_table()
    factor = tuple(zip(*(table[i][j] for i, j in product(range(5), repeat=2)), strict=True))
    transpose = tuple(zip(*factor, strict=True))
    attaining_gram = multiply(transpose, factor)
    covariance = multiply(factor, transpose)
    energies = diagonal(covariance)
    assert energies == (5, 4, 4, 4, 2, 2, 2, 2)
    assert all(covariance[i][j] == 0 for i, j in combinations(range(8), 2))
    target = energies + (0,) * 17
    identity = tuple(tuple(int(i == j) for j in range(25)) for i in range(25))

    tests = tuple(symmetric_test_vectors(5))
    for amount in (Fraction(0), Fraction(1, 1000), Fraction(1, 500),
                   Fraction(1, 200), Fraction(1, 2), Fraction(1)):
        gram = add(scale(1 - amount, attaining_gram), scale(amount, identity))
        assert trace(gram) == 25
        rank = exact_matrix_rank(gram)
        assert rank == (8 if amount == 0 else 25)

        spectrum = tuple((1 - amount) * value + amount for value in target)
        projected_rows = multiply(gram, transpose)
        assert projected_rows == tuple(
            tuple(value * eigenvalue for value, eigenvalue in zip(row, spectrum[:8], strict=True))
            for row in transpose
        )
        # The other seventeen dimensions are the kernel of the attaining Gram.
        assert exact_matrix_rank(add(gram, scale(-amount, identity))) == (0 if amount == 1 else 8)

        purity = trace(multiply(gram, gram))
        assert purity == sum(value**2 for value in spectrum)
        deficit = 89 - purity
        leading_loss = target[0] - spectrum[0]
        tail_mass = sum(spectrum[8:])
        distance = sum(abs(a - b) for a, b in zip(spectrum, target, strict=True))
        assert (deficit, leading_loss, tail_mass, distance) == (
            64 * amount * (2 - amount), 4 * amount, 17 * amount, 34 * amount
        )
        if deficit < Fraction(7, 8):
            assert leading_loss <= Fraction(2, 9) * deficit
            assert tail_mass <= Fraction(13, 18) * deficit
            assert distance <= Fraction(103, 27) * deficit

        for left, right in product(tests, repeat=2):
            vector = tuple(a * b for a, b in product(left, right))
            image = multiply(gram, tuple((value,) for value in vector))
            moment = sum(value * entry for value, (entry,) in zip(vector, image, strict=True))
            assert moment == sum(value**2 for value in vector)

        print(f"s={amount} rank={rank} tr(C^2)={purity} deficit={deficit} "
              f"leading loss={leading_loss} tail mass={tail_mass} L1={distance} "
              f"product moments={len(tests)**2}")


def verify_five_by_five_orbit_tilt():
    table = octonion_basis_table()
    indices = range(5)
    identity = tuple(tuple(int(i == j) for j in indices) for i in indices)
    columns = tuple(table[i][j] for i, j in product(indices, repeat=2))
    factor = tuple(zip(*columns, strict=True))
    maximizer = multiply(columns, factor)
    covariance = multiply(factor, columns)

    def normal(matrix):
        # The (1,2),(2,4) entry minus the (0,0),(1,4) entry.
        return matrix[7][14] - matrix[0][9]

    generator_checks = 0
    for i, j in combinations(indices, 2):
        skew = tuple(
            tuple(int((r, s) == (i, j)) - int((r, s) == (j, i)) for s in indices)
            for r in indices
        )
        generators = (tensor(skew, identity), tensor(identity, skew))
        for side, generator in enumerate(generators):
            tangent = add(multiply(maximizer, generator), scale(-1, multiply(generator, maximizer)))
            assert normal(tangent) == 0, (side, i, j)
            generator_checks += 1
    assert generator_checks == 20

    # Only the first five product columns change under the input tilt.
    inside, outside = columns[:5], table[5][:5]
    assert maximizer[7][14] == maximizer[0][9] == 0
    # The second entry pairs the tilted column (0,0) with the unit column (1,4).
    assert outside[0] == columns[9]
    inside_factor = tuple(zip(*inside, strict=True))
    outside_factor = tuple(zip(*outside, strict=True))
    difference = add(multiply(outside_factor, outside), scale(-1, multiply(inside_factor, inside)))
    cross = multiply(inside_factor, outside)
    cross = add(cross, tuple(zip(*cross, strict=True)))

    # Expand the squared trace of R + s² E + cs H using c² + s² = 1.
    assert trace(multiply(covariance, covariance)) == 89
    assert trace(multiply(covariance, difference)) == -7
    assert trace(multiply(difference, difference)) == trace(multiply(cross, cross)) == 6
    assert trace(multiply(covariance, cross)) == trace(multiply(difference, cross)) == 0
    print(f"Orbit tangent: {generator_checks} exact skew generators annihilated.")

    # The output covariance is the direct sum of two singleton blocks and
    # three two-by-two blocks. The signs of the off-diagonal terms do not
    # affect the two-by-two characteristic factors.
    diagonal = (5, 4, 4, 4, 2, 2, 2, 2)
    shifts = (-1, 0, -1, -1, 0, 1, 1, 1)
    couplings = {(0, 5): 1, (2, 7): -1, (3, 6): 1}
    for i, j in product(range(8), repeat=2):
        assert covariance[i][j] == (diagonal[i] if i == j else 0)
        assert difference[i][j] == (shifts[i] if i == j else 0)
        assert cross[i][j] == couplings.get((min(i, j), max(i, j)), 0)

    for parameter in map(Fraction, (0, "1/8", "-1/8", "1/16", "1/32", "1/128")):
        c = (1 - parameter**2) / (1 + parameter**2)
        s = 2 * parameter / (1 + parameter**2)
        assert c > 0 and c**2 + s**2 == 1
        tilted_columns = add(scale(c, inside), scale(s, outside)) + columns[5:]
        tilted_factor = tuple(zip(*tilted_columns, strict=True))
        gram = multiply(tilted_columns, tilted_factor)
        flat_real_product_blocks(gram, identity)
        tilted_covariance = multiply(tilted_factor, tilted_columns)
        assert tilted_covariance == add(covariance, add(scale(s**2, difference), scale(c*s, cross)))
        purity = trace(multiply(gram, gram))
        assert purity == trace(multiply(tilted_covariance, tilted_covariance)) == 89 - 8*s**2
        assert normal(gram) == -s
        assert trace(gram) == 25
        u = s**2
        block_factors = []
        for i, j in couplings:
            block_trace = tilted_covariance[i][i] + tilted_covariance[j][j]
            block_det = (tilted_covariance[i][i] * tilted_covariance[j][j]
                         - tilted_covariance[i][j] * tilted_covariance[j][i])
            block_factors.append((block_trace, block_det))
        assert block_factors == [(7, 10 + 2*u), (6, 8 + u), (6, 8 + u)]
        assert all(constant > 0 and linear > 0 for linear, constant in block_factors)
        assert tilted_covariance[1][1] == 4 and tilted_covariance[4][4] == 2
        print(f"c={c} s={s} tr(C^2)={purity} deficit={89 - purity} normal={normal(gram)} "
              f"rank=8 quadratic constants={10 + 2*u},{8 + u},{8 + u}")


def verify_five_by_five_leading_five():
    pairs = tuple(product(range(5), repeat=2))
    wedge_pairs = tuple(combinations(range(5), 2))
    test_vectors = tuple(symmetric_test_vectors(5))

    def volume(first, second):
        indices = first + second
        if set(indices) != {0, 1, 2, 3}:
            return 0
        inversions = sum(left > right for left, right in combinations(indices, 2))
        return (-1) ** inversions

    def wedge_vector(pair):
        i, j = pair
        return tuple(int((a, b) == pair) - int((a, b) == (j, i)) for a, b in pairs)

    wedges = {pair: wedge_vector(pair) for pair in wedge_pairs}
    leading = tuple(int(i == j) for i, j in pairs)
    null_symmetric = [
        tuple(int((i, j) == (a, b)) + int((j, i) == (a, b)) for i, j in pairs)
        for a, b in wedge_pairs
    ] + [
        tuple(int(i == j == a) - int(i == j == 4) for i, j in pairs) for a in range(4)
    ]
    normal_wedges = [wedges[i, 4] for i in range(4)]
    coupled_wedges = (
        ((0, 1), (2, 3)),
        ((0, 2), (1, 3)),
        ((0, 3), (1, 2)),
    )

    for amplitude in map(Fraction, (0, "1/2", 1, "3/2", 2)):
        gram = tuple(
            tuple(
                int(i == j and k == l) + int(i == k and j == l) - int(i == l and j == k)
                - amplitude * volume((i, j), (k, l)) / 2
                for k, l in pairs
            )
            for i, j in pairs
        )
        for left, right in product(test_vectors, repeat=2):
            vector = tuple(left[i] * right[j] for i, j in pairs)
            moment = sum(x * cell * y for x, row in zip(vector, gram, strict=True)
                         for cell, y in zip(row, vector, strict=True))
            assert moment == sum(x**2 for x in left) * sum(y**2 for y in right)

        basis = [(5, leading)]
        basis += [(0, vector) for vector in null_symmetric]
        basis += [(2, vector) for vector in normal_wedges]
        for first, second in coupled_wedges:
            for sign in (-1, 1):
                vector = tuple(x + sign * volume(first, second) * y
                               for x, y in zip(wedges[first], wedges[second], strict=True))
                basis.append((2 - sign * amplitude, vector))

        assert len(basis) == 25
        assert exact_matrix_rank([vector for _, vector in basis]) == 25
        for eigenvalue, vector in basis:
            assert eigenvalue >= 0
            assert tuple(sum(x * y for x, y in zip(row, vector, strict=True)) for row in gram) == (
                tuple(eigenvalue * x for x in vector)
            )
        rank = exact_matrix_rank(gram)
        raw_square = trace(multiply(gram, gram))
        assert trace(gram) == 25
        assert rank == (8 if amplitude == 2 else 11)
        assert raw_square == 65 + 6 * amplitude**2
        print(f"q={amplitude} rank={rank} tr(C²)={raw_square} "
              f"purity={raw_square/625} eigenbasis={len(basis)} moments={len(test_vectors)**2}")


def verify_three_factor_cross_energy():
    identity = tensor(IDENTITY, IDENTITY)
    zero = scale(0, identity)
    first_sector = add(identity, scale(-1, tensor(J, J)))
    u, v = (1, 0, 0, -1), (0, 1, 1, 0)
    factor = (u, v)
    assert multiply(tuple(zip(*factor, strict=True)), factor) == first_sector
    assert multiply(factor, tuple(zip(*factor, strict=True))) == scale(2, IDENTITY)
    verify_projector(scale(Fraction(1, 2), first_sector))
    skew = tuple(tuple(Fraction(u[i]*v[j] - v[i]*u[j], 2) for j in range(4))
                 for i in range(4))
    assert tuple(zip(*skew, strict=True)) == scale(-1, skew)

    def blocks(top_left, top_right, bottom_left, bottom_right):
        return (tuple(a + b for a, b in zip(top_left, top_right, strict=True))
                + tuple(a + b for a, b in zip(bottom_left, bottom_right, strict=True)))

    # Group the two copies by the measured control and the joint spectator.
    exchange = ((0, 0, 0, 0), (0, 0, Fraction(1, 2), 0),
                (0, Fraction(1, 2), 0, 0), (0, 0, 0, 0))
    spectator_pairs = tuple(product(range(4), repeat=2))
    swap = tuple(tuple(int(pair == other[::-1]) for other in spectator_pairs)
                 for pair in spectator_pairs)
    grouped_observable = tensor(exchange, swap)
    order = tuple((2*a + b)*16 + 4*i + j
                  for a, i, b, j in product(range(2), range(4), range(2), range(4)))
    observable = tuple(tuple(grouped_observable[i][j] for j in order) for i in order)
    vertical = tensor(Z, identity)
    mixed = scale(Fraction(1, 8), tensor(IDENTITY, identity))
    baseline_energy = trace(identity)
    cap = trace(multiply(first_sector, first_sector)) - baseline_energy
    assert baseline_energy == cap == 4

    for label, cross, schur_scale, raw_energy, readouts in (
        ("zero cross block", zero, 1, 0, (Fraction(1, 3), Fraction(1, 9))),
        ("skew cross block", skew, Fraction(1, 2), 2, (Fraction(1, 4), Fraction(1, 10))),
    ):
        cross_transpose = tuple(zip(*cross, strict=True))
        schur = add(first_sector, scale(-1, multiply(cross, cross_transpose)))
        assert schur == scale(schur_scale, first_sector)
        # The Schur complement is a positive multiple of the certified projector.
        triangular = blocks(identity, cross, zero, identity)
        raw = blocks(first_sector, cross, cross_transpose, identity)
        assert raw == multiply(multiply(triangular, blocks(schur, zero, zero, identity)),
                               tuple(zip(*triangular, strict=True)))
        assert trace(raw) == 8
        state = scale(Fraction(1, 8), raw)
        assert trace(state) == 1
        moments = 0
        for factors in product((IDENTITY, X, Z), repeat=3):
            test = reduce(tensor, factors)
            assert symmetric_expectation(state, test) == symmetric_expectation(mixed, test)
            moments += 1
        assert moments == 27
        assert sum(value**2 for row in cross for value in row) == raw_energy
        measured = trace(multiply(observable, tensor(state, state)))
        assert measured == Fraction(raw_energy, 8**2)
        for c, expected in zip((Fraction(1), Fraction(1, 2)), readouts, strict=True):
            z = symmetric_expectation(next_frame(state, c), vertical)
            refined = c**2 * cap / (2*baseline_energy + c**2 * (cap + 2*raw_energy))
            assert z == refined == expected
        print(f"{label} | Schur factor {schur_scale} | flat moments {moments} | "
              f"raw cross energy {raw_energy} | two-copy expectation {measured}")
        print(f"  z(c=1)={readouts[0]}  z(c=1/2)={readouts[1]}")


def main():
    identity_two = tensor(IDENTITY, IDENTITY)
    # The one-site Y is iJ, so the real two-site word YY is -J tensor J.
    yy = scale(-1, tensor(J, J))
    xx_projection = projection(identity_two, tensor(X, X))
    yy_projections = tuple(projection(identity_two, yy, sign) for sign in (1, -1))
    for projector in (xx_projection, *yy_projections):
        verify_projector(projector)
    two = tuple(
        scale(Fraction(1, 4), add(xx_projection, projector))
        for projector in yy_projections
    )
    verify_witnesses(two, tensor(Z, Z), 2)

    three = []
    for sign in (-1, 1):
        selected = projection(IDENTITY, Z, sign)
        other = projection(IDENTITY, Z, -sign)
        selected_yy = tensor(yy_projections[0], selected)
        other_block = tensor(identity_two, other)
        verify_projector(selected_yy)
        verify_projector(other_block)
        density = scale(Fraction(1, 8), add(scale(2, selected_yy), other_block))
        literal = scale(
            Fraction(1, 8), add(tensor(identity_two, IDENTITY), tensor(yy, selected))
        )
        assert density == literal
        three.append(density)
    verify_witnesses(three, tensor(identity_two, Z), 3)
    print("All exact projector, tomography and normalized-frame checks passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    replays = parser.add_mutually_exclusive_group()
    replays.add_argument("--seven-state-instrument", action="store_true",
                         help="replay the seven-state conditional preparation certificate")
    replays.add_argument("--finite-copy-local-response", action="store_true",
                         help="replay first-order responses of accepted finite-copy instruments")
    replays.add_argument("--output-disk", action="store_true", help="replay the output disk witnesses")
    replays.add_argument("--three-level", action="store_true", help="replay the real three-level witnesses")
    replays.add_argument("--rectangular-purity", action="store_true",
                         help="replay the sharp real two-by-n purity witnesses")
    replays.add_argument("--qutrit-by-n", action="store_true",
                         help="replay the sharp three-by-n purity witnesses")
    replays.add_argument("--four-by-n", action="store_true",
                         help="replay the sharp real four-by-n purity witnesses")
    replays.add_argument("--five-by-five", action="store_true",
                         help="replay the restricted octonion purity witnesses")
    replays.add_argument("--five-by-five-signed", action="store_true",
                         help="replay signed-coordinate five-by-five purity and row incidence")
    replays.add_argument("--five-by-five-sign-mixtures", action="store_true",
                         help="replay ranks and spectral tails of octonion Gram sign mixtures")
    replays.add_argument("--five-by-five-four-plane", action="store_true",
                         help="replay five-by-five witnesses with a four-dimensional restriction")
    replays.add_argument("--five-by-five-spectral-cap", action="store_true",
                         help="replay the exact five-by-five spectral relaxation and its ties")
    replays.add_argument("--five-by-five-explicit-gap", action="store_true",
                         help="replay the tightened five-by-five spectral bound and algebraic bracket")
    replays.add_argument("--five-by-five-sharp-purity", action="store_true",
                         help="replay the sharp scalar spectrum bound after the rank-two skew reduction")
    replays.add_argument("--five-by-five-spectral-stability", action="store_true",
                         help="replay full-rank near-maximal five-by-five octonion mixtures")
    replays.add_argument("--five-by-five-orbit-tilt", action="store_true",
                         help="replay the exact lower orbit-distance witness for five-by-five Grams")
    replays.add_argument("--five-by-five-leading-five", action="store_true",
                         help="replay the five-by-five Gram spectra at leading eigenvalue five")
    replays.add_argument("--three-factor-cross-energy", action="store_true",
                         help="replay the paired real three-factor cross-energy witnesses")
    arguments = parser.parse_args()
    if arguments.output_disk:
        verify_output_disks()
    elif arguments.rectangular_purity:
        verify_rectangular_purity()
    elif arguments.qutrit_by_n:
        verify_qutrit_by_n()
    elif arguments.seven_state_instrument:
        verify_seven_state_instrument()
    elif arguments.finite_copy_local_response:
        verify_finite_copy_local_response()
    elif arguments.four_by_n:
        verify_four_by_n()
    elif arguments.five_by_five:
        verify_five_by_five()
    elif arguments.five_by_five_signed:
        verify_signed_five_by_five()
    elif arguments.five_by_five_sign_mixtures:
        verify_five_by_five_sign_mixtures()
    elif arguments.five_by_five_four_plane:
        verify_five_by_five_four_plane()
    elif arguments.five_by_five_spectral_cap:
        verify_five_by_five_spectral_cap()
    elif arguments.five_by_five_explicit_gap:
        verify_five_by_five_spectral_cap("explicit-gap")
    elif arguments.five_by_five_sharp_purity:
        verify_five_by_five_spectral_cap("sharp")
    elif arguments.five_by_five_spectral_stability:
        verify_five_by_five_spectral_stability()
    elif arguments.five_by_five_orbit_tilt:
        verify_five_by_five_orbit_tilt()
    elif arguments.five_by_five_leading_five:
        verify_five_by_five_leading_five()
    elif arguments.three_factor_cross_energy:
        verify_three_factor_cross_energy()
    elif arguments.three_level:
        verify_three_level_composition()
    else:
        main()
