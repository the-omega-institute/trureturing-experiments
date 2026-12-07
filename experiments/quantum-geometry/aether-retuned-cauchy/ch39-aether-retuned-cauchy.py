from fractions import Fraction as Q


def epsilon(i, j, k):
    if len({i, j, k}) < 3:
        return 0
    return 1 if (j - i) % 3 == 1 else -1


c1, c2, delta = Q(3, 5), Q(-2), Q(1)
dimension = 21


def column(basis, direction):
    def K(a, b):
        return Q(basis == 3 * a + b)

    def N(a, b):
        return Q(basis == 9 + 3 * a + b)

    def acc(a):
        return Q(basis == 18 + a)

    trace_K = sum(K(a, a) for a in range(3))
    unadjusted_K = [
        sum(epsilon(a, direction, j) * N(j, b) for j in range(3))
        + (a == direction) * acc(b) - delta / 2 * (a == b) * acc(direction)
        for a in range(3)
        for b in range(3)
    ]
    trace_rhs = sum(unadjusted_K[i] for i in (0, 4, 8))
    derivative_K = [
        value - (i in (0, 4, 8)) * c2 * trace_rhs / (2 + 3 * c2)
        for i, value in enumerate(unadjusted_K)
    ]
    derivative_N = [
        -sum(epsilon(a, direction, j) * K(j, b) for j in range(3))
        + c2 * epsilon(a, b, direction) * trace_K
        for a in range(3)
        for b in range(3)
    ]
    derivative_acc = [
        (c1 * (K(direction, b) - K(b, direction)) + c2 * (b == direction) * trace_K) / delta
        for b in range(3)
    ]
    return derivative_K + derivative_N + derivative_acc


def constraints(V, direction):
    K, N, acc = V[:9], V[9:18], V[18:]
    trace_K, trace_N = sum(K[i] for i in (0, 4, 8)), sum(N[i] for i in (0, 4, 8))
    m = sum(
        epsilon(direction, a, b) * N[3*a+b] for a in range(3) for b in range(3)
    ) - delta * acc[direction]
    p = [K[3*a+direction] - (a == direction) * (1 + c2) * trace_K for a in range(3)]
    q = [N[3*a+direction] - (a == direction) * trace_N for a in range(3)]
    z = sum(epsilon(direction, a, b) * K[3*a+b] for a in range(3) for b in range(3))
    return m, p, q, z


def subsidiary(state, direction):
    m, p, q, z = state
    return (
        -p[direction],
        [sum(epsilon(a, direction, b) * q[b] for b in range(3)) - (a == direction) * m
         for a in range(3)],
        [-sum(epsilon(a, direction, b) * p[b] for b in range(3)) + (a == direction) * z
         for a in range(3)],
        q[direction],
    )


def act(columns, vector):
    return [sum(column[i] * coefficient for column, coefficient in zip(columns, vector, strict=True))
            for i in range(dimension)]


speeds2 = (Q(1), Q(3, 5), Q(1, 2))
for direction in range(3):
    columns = [column(j, direction) for j in range(dimension)]
    for j, image in enumerate(columns):
        basis = [int(i == j) for i in range(dimension)]
        assert constraints(image, direction) == subsidiary(constraints(basis, direction), direction)
        for speed2 in speeds2:
            twice = act(columns, act(columns, image))
            image = [x - speed2 * y for x, y in zip(twice, image, strict=True)]
        assert not any(image)

# Exact traces of the P-squared spectral projectors give its multiplicities.
columns = [column(j, 2) for j in range(dimension)]
roots = (Q(0), *speeds2)
for root, multiplicity in zip(roots, (3, 12, 4, 2), strict=True):
    trace = Q(0)
    for j in range(dimension):
        vector = [Q(i == j) for i in range(dimension)]
        for other in roots:
            if other != root:
                twice = act(columns, act(columns, vector))
                vector = [(x - other * y) / (root - other) for x, y in zip(twice, vector, strict=True)]
        trace += vector[j]
    assert trace == multiplicity

# Add the standard null gradient form to the quadratic rod strain.
G = ((Q(1, 3), Q(4, 5), Q(-1, 7)), (Q(2, 9), Q(-2, 5), Q(3, 4)), (0, Q(5, 6), Q(1, 5)))
norm2 = sum(G[i][j]**2 for i in range(3) for j in range(3))
trace = sum(G[i][i] for i in range(3))
trace_square = sum(G[i][j] * G[j][i] for i in range(3) for j in range(3))
strain = sum((G[i][j] + G[j][i])**2 for i in range(3) for j in range(3)) / 8
assert strain + (trace**2 - trace_square) / 4 == (norm2 + trace**2) / 4

print("Raw connection symbol is diagonalizable with squared characteristic speeds 0, 1/2, 3/5, 1.")
print("The exact subsidiary intertwining and the positive spatial rod form both pass.")
