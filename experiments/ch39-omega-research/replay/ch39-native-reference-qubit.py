"""Exact replay of the Chapter 39 double-cross qubit-reference certificates."""

import json

from sympy import I, Matrix, Rational as R, diag, eye, expand, simplify, sqrt, symbols, zeros
from sympy import kronecker_product as kron


X = Matrix([[0, 1], [1, 0]])
Y = Matrix([[0, -I], [I, 0]])
Z = diag(1, -1)
PAULI = (eye(2), X, Y, Z)
LEFT = [kron(p, eye(2)) for p in PAULI]
RIGHT = [kron(eye(2), p) for p in PAULI]
P = Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
Q = (eye(2) + I * (X + Y + Z)) / 2
G = kron(Q, eye(2))
BELL_EVEN = Matrix([1, 0, 0, 1])
BELL_ODD = Matrix([0, 1, 1, 0])
SINGLET = Matrix([0, 1, -1, 0]) / sqrt(2)


def vec(operator):
    return operator.T.reshape(16, 1)


def dyad(left, right):
    return left * right.H


def expectation(operator, test):
    return expand((test.H * operator * test)[0])


def commutator(left, right):
    return left * right - right * left


def endpoint(coefficient, operator):
    transfer = operator.trace() * eye(4) / 4
    for a, b in coefficient.todok():
        transfer -= coefficient[a, b] * commutator(
            LEFT[a + 1], commutator(RIGHT[b + 1], operator)
        ) / 4
    return transfer.applyfunc(expand)


def choi(coefficient):
    # Reference first, with Omega_4 normalized.
    basis = eye(4)
    return Matrix.vstack(*(
        Matrix.hstack(*(
            endpoint(coefficient, dyad(basis[:, a], basis[:, b])) / 4
            for b in range(4)
        ))
        for a in range(4)
    ))


def check_choi_blocks():
    paired = [[vec(kron(a, b)) / 2 for b in PAULI] for a in PAULI]
    flat = Matrix.hstack(*(entry for row in paired for entry in row))
    assert (flat.H * flat).applyfunc(expand) == eye(16)
    for a in range(1, 4):
        for b in range(1, 4):
            elementary = zeros(3)
            elementary[a - 1, b - 1] = 1
            star = dyad(paired[a][b], paired[0][0])
            exchange = dyad(paired[a][0], paired[0][b])
            expected = star + star.H - exchange - exchange.H
            assert -4 * (choi(elementary) - eye(16) / 16) == expected


def physical_case(coefficient, inputs, tests):
    assert all(part.is_Rational for column in (*inputs, *tests)
               for entry in column for part in expand(entry).as_real_imag())
    assert sum(expectation(eye(4), column) for column in inputs) == 1
    assert sum(expectation(eye(4), column) for column in tests) == 1
    assert inputs[0].dot(inputs[1].conjugate(), hermitian=False).expand() == 0
    assert tests[0].dot(tests[1].conjugate(), hermitian=False).expand() == 0
    assert Matrix.hstack(*inputs).rank() == Matrix.hstack(*tests).rank() == 2

    # Direct amplification on the four spectator blocks.
    direct = sum(
        expand((tests[a].H * endpoint(coefficient, dyad(inputs[a], inputs[b])) * tests[b])[0])
        for a in range(2) for b in range(2)
    )
    # For a general pure spectator input, four times the unnormalized Choi
    # expectation equals the physical expectation.
    operator = sum((dyad(tests[a], inputs[a]) for a in range(2)), zeros(4))
    assert operator.rank() == 2
    probe = vec(operator)
    norm2 = expectation(eye(16), probe)
    normalized_choi = expectation(choi(coefficient), probe) / norm2
    assert direct == 4 * norm2 * normalized_choi < 0
    return direct, normalized_choi, norm2


def native_cyclic(scale):
    c, d, rho = R(7, 25), R(24, 25), R(72, 125)
    assert 0 < scale < rho**2
    assert 4 * (2 - c**2) * scale**2 < d**8


def check_isotropic_bound():
    w_iso = -4 * (choi(eye(3)) - eye(16) / 16)
    singlet_projector = dyad(SINGLET, SINGLET)
    pauli_sum = sum((kron(p, p) for p in PAULI[1:]), zeros(4))
    assert pauli_sum == eye(4) - 4 * singlet_projector
    trace_block = dyad(vec(eye(4)), vec(pauli_sum))
    trace_block = (trace_block + trace_block.H) / 4
    local_block = zeros(16)
    for left, right in zip(LEFT[1:], RIGHT[1:]):
        triplet = left * SINGLET
        cross = dyad(triplet, SINGLET)
        assert (left - right - 2*(cross + cross.H)).applyfunc(expand) == zeros(4)
        minus, plus = vec(left - right), vec(left + right)
        local_block += (dyad(minus, minus) - dyad(plus, plus)) / 8
    assert (trace_block + local_block).applyfunc(expand) == w_iso

    z = symbols("z", real=True)
    b = Matrix([0, 1 + I*z, 1 - I*z, 0])
    mu = z**2 / (1 + z**2)
    f0 = vec(BELL_EVEN * BELL_EVEN.T / 2)
    f1 = vec(b * b.T / (2 * (1 + z**2)))
    family = Matrix.hstack(f0, f1)
    assert (family.H * family).applyfunc(simplify) == eye(2)
    expected = Matrix([
        [R(1, 2), R(1, 2)], [R(1, 2), R(3, 4) - 4*(mu - R(1, 4))**2]
    ])
    assert (family.H * w_iso * family - expected).applyfunc(simplify) == zeros(2)


def main():
    check_choi_blocks()
    check_isotropic_bound()
    assert (Q.H * Q).applyfunc(expand) == eye(2)
    assert [(Q * p * Q.H).applyfunc(expand) for p in (X, Y, Z)] == [Z, X, Y]

    scale = R(41, 187)
    even = 141 * BELL_EVEN
    odd = Matrix([0, 139 + 80*I, 139 - 80*I, 0])
    inputs = tuple((G * col / 302).applyfunc(expand) for col in (even, odd.conjugate()))
    tests = tuple((G * col / 302).applyfunc(expand) for col in (even, odd))
    physical, choi_value, norm2 = physical_case(scale * P, inputs, tests)
    input_weights = [expectation(eye(4), column) for column in inputs]
    assert input_weights == [R(19881, 45602), R(25721, 45602)]
    assert sum(weight**2 for weight in input_weights) == norm2

    family_limit = (5 - sqrt(17)) / 4
    assert Matrix([[2, 2], [2, 3]]).eigenvals() == {
        (5 - sqrt(17))/2: 1, (5 + sqrt(17))/2: 1
    }
    slope = (1 - 16*choi_value) / (4*scale)
    upper = 1 / (4*slope)
    assert upper == R(528412001, 2410320004)
    old_upper = R(6929, 31602)
    assert R(7, 32) < family_limit < upper < scale < old_upper
    native_cyclic(scale)
    c, d, rho = R(7, 25), R(24, 25), R(72, 125)
    assert 0 < c < 1 and d*d + c*c == 1
    assert d**4/4 < scale < d**2*rho/2

    ordinary = (1 - 3*scale) / 4
    ordinary_test = kron(eye(2), Q) * SINGLET
    assert expectation(endpoint(scale*P, dyad(SINGLET, SINGLET)), ordinary_test) == ordinary
    assert ordinary == R(16, 187)
    assert 16*scale**2*3 > 1

    rank_one = diag(R(9, 32), 0, 0)
    even_odd = (BELL_EVEN / 2, BELL_ODD / 2)
    rank_one_physical, rank_one_choi, _ = physical_case(rank_one, even_odd, even_odd)
    assert rank_one_physical == (1 - 4*rank_one[0, 0]) / 8 == -R(1, 64)

    rank_two = diag(R(1, 4), R(1, 8), 0)
    rank_two_physical, rank_two_choi, _ = physical_case(
        rank_two, (BELL_ODD / 2, BELL_EVEN / 2),
        (17*BELL_ODD / 26, 7*BELL_EVEN / 26),
    )
    rank_two_good = diag(R(51, 250), R(153, 1000), 0)
    f = sqrt(sum(entry**2 for entry in rank_two_good))
    bell_weights = sorted((1 + (a*rank_two_good[0, 0] + b*rank_two_good[1, 1])/f)**2/8
                          for a in (-1, 1) for b in (-1, 1))
    p = sum(bell_weights[-2:])
    assert p == R(9, 10)
    u_bound = rank_two_good[0, 0] + (f - rank_two_good[0, 0]) * p
    assert u_bound == R(2499, 10000) < R(1, 4) < f == R(51, 200)
    for coefficient in (rank_one, rank_two, rank_two_good):
        assert coefficient[0, 0] < rho**2
        # The all-lift weighted sum is bounded by twice the Frobenius norm.
        assert 4*sum(entry**2 for entry in coefficient) < d**8

    # R402's strict 2-positive point is already outside 3-positivity.
    lower = R(7, 32)
    native_cyclic(lower)
    projector = eye(4) - dyad(SINGLET, SINGLET)
    triplet_probe = vec((G * projector * G.H).applyfunc(simplify)) / sqrt(3)
    assert projector.rank() == 3
    triplet_expectation = expectation(choi(lower * P), triplet_probe)
    assert triplet_expectation == -R(5, 256)
    assert 16*lower**2*3 > 1

    print(json.dumps({
        "cyclic": {
            "K": str(scale) + "*P",
            "input": [str(entry) for col in inputs for entry in col],
            "test": [str(entry) for col in tests for entry in col],
            "input_schmidt_weights_squared": list(map(str, input_weights)),
            "ordinary_floor": str(ordinary),
            "physical_expectation": str(physical),
            "normalized_choi_expectation": str(choi_value),
            "centered_choi_slope": str(slope),
            "rational_upper_bound": str(upper),
            "family_upper_bound": str(family_limit),
            "strict_lower_bound": str(lower),
            "strictly_two_positive_point_rank_three_expectation": str(triplet_expectation),
        },
        "rank_one": {
            "physical_expectation": str(rank_one_physical),
            "normalized_choi_expectation": str(rank_one_choi),
        },
        "rank_two_detected": {
            "physical_expectation": str(rank_two_physical),
            "normalized_choi_expectation": str(rank_two_choi),
        },
        "rank_two_two_positive_non_cp": {
            "normalized_rank_at_most_two_choi_floor": str((1 - 4*u_bound) / 16),
            "full_choi_minimum": str((1 - 4*f) / 16),
        },
        "elementary_choi_block_checks": 9,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
