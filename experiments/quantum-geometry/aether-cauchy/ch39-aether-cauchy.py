from fractions import Fraction as Q


def epsilon(i, j, k):
    if len({i, j, k}) < 3:
        return 0
    return 1 if (j - i) % 3 == 1 else -1


delta, gamma, sigma = Q(1, 2), Q(1, 2), Q(2, 9)
vector_speed2 = Q(1, 2)
scalar_speed2 = (2 - delta) * gamma / (2 + 3 * delta * gamma)
assert scalar_speed2 == Q(3, 11)


def column(unit, direction):
    def K(a, b):
        return int(unit == 3 * a + b)

    def N(a, b):
        return int(unit == 9 + 3 * a + b)

    def acc(b):
        return int(unit == 18 + b)

    trace = sum(K(a, a) for a in range(3))
    trace_source = (
        (gamma - sigma)
        * sum(epsilon(direction, c, d) * N(c, d) for c in range(3) for d in range(3))
        + (1 + gamma + delta * sigma) * acc(direction)
    )
    trace_coefficient = delta / (2 + 3 * delta * gamma)
    derivative_K = [
        sum(epsilon(a, direction, d) * N(d, b) for d in range(3))
        + int(a == direction) * acc(b)
        - trace_coefficient * int(a == b) * trace_source
        for a in range(3)
        for b in range(3)
    ]
    derivative_N = [
        -sum(epsilon(a, direction, d) * K(d, b) for d in range(3))
        + delta * gamma * epsilon(a, b, direction) * trace
        for a in range(3)
        for b in range(3)
    ]
    derivative_acc = [
        vector_speed2 * K(direction, b)
        + (gamma - vector_speed2 * (1 + delta * gamma)) * int(b == direction) * trace
        for b in range(3)
    ]
    return derivative_K + derivative_N + derivative_acc


def constraints(state, direction):
    def K(a, b):
        return state[3 * a + b]

    def N(a, b):
        return state[9 + 3 * a + b]

    def acc(b):
        return state[18 + b]

    curl_n = sum(epsilon(direction, a, b) * N(a, b) for a in range(3) for b in range(3))
    curl_k = sum(epsilon(direction, a, b) * K(a, b) for a in range(3) for b in range(3))
    trace_k = sum(K(a, a) for a in range(3))
    trace_n = sum(N(a, a) for a in range(3))
    hamiltonian = curl_n - delta * acc(direction)
    momentum = [K(b, direction) - (1 + delta * gamma) * (b == direction) * trace_k for b in range(3)]
    curvature = [N(b, direction) - (b == direction) * trace_n for b in range(3)]
    return hamiltonian, momentum, curvature, curl_k


def subsidiary(state, direction):
    hamiltonian, momentum, curvature, curl_k = state
    return (
        -(1 + delta * vector_speed2) * momentum[direction],
        [
            sum(epsilon(b, direction, j) * curvature[j] for j in range(3))
            - (1 + delta * sigma) * (b == direction) * hamiltonian
            for b in range(3)
        ],
        [
            -sum(epsilon(b, direction, j) * momentum[j] for j in range(3))
            + (b == direction) * curl_k
            for b in range(3)
        ],
        curvature[direction],
    )


diagonal = [Q(1)] * 18 + [1 / vector_speed2] * 3
trace_indices = (0, 4, 8)
trace_weight = Q(17, 48)
for direction in range(3):
    columns = [column(i, direction) for i in range(21)]
    hp = [
        [
            diagonal[i] * columns[j][i]
            + int(i in trace_indices) * trace_weight * sum(columns[j][k] for k in trace_indices)
            for j in range(21)
        ]
        for i in range(21)
    ]
    assert all(hp[i][j] == hp[j][i] for i in range(21) for j in range(21))
    for j, evolved in enumerate(columns):
        basis = [int(i == j) for i in range(21)]
        assert constraints(evolved, direction) == subsidiary(constraints(basis, direction), direction)
    if direction == 2:
        hp_z = hp

def apply_symbol(columns, vector):
    return [sum(column[i] * x for column, x in zip(columns, vector, strict=True)) for i in range(21)]


# The connection spectrum is direction-independent by spatial rotation.
# The exact annihilator along the third axis bounds all eigenvalues.
columns_z = [column(i, 2) for i in range(21)]
cone_speed2 = Q(25, 18)
for basis_image in columns_z:
    vector = basis_image
    for speed2 in (Q(1), vector_speed2, scalar_speed2, cone_speed2):
        square_image = apply_symbol(columns_z, apply_symbol(columns_z, vector))
        vector = [y - speed2 * x for x, y in zip(vector, square_image, strict=True)]
    assert all(x == 0 for x in vector)

# The nonzero spatial connection entries violate the Hamiltonian constraint.
witness = [Q(0)] * 21
witness[10], witness[12] = Q(1), Q(-1)
connection_source = column(10, 2)
opposite_source = column(12, 2)
for i in range(9):
    witness[i] = connection_source[i] - opposite_source[i]
assert tuple(witness[i] for i in trace_indices) == (Q(89, 99), Q(89, 99), Q(-10, 99))
hamiltonian = sum(
    epsilon(2, c, d) * witness[9 + 3 * c + d] for c in range(3) for d in range(3)
) - delta * witness[20]
assert hamiltonian == 2
time_form = (
    sum(weight * x**2 for weight, x in zip(diagonal, witness, strict=True))
    + trace_weight * sum(witness[i] for i in trace_indices)**2
)
flux_form = sum(
    witness[i] * hp_z[i][j] * witness[j] for i in range(21) for j in range(21)
)
assert time_form - flux_form == -Q(64, 99)
constraint_speed2 = (1 + delta * vector_speed2) * (1 + delta * sigma)
assert constraint_speed2 == cone_speed2

print("The exact tetrad reduction has a positive symmetrizer.")
print(f"Physical gravity/æther squared speeds: 1, {vector_speed2}, {scalar_speed2}.")
print("A constraint-violating direction gives metric-null quadratic form -64/99.")
print("The scalar subsidiary has squared speed 25/18.")
