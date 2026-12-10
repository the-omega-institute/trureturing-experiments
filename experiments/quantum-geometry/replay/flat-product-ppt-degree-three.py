"""Exact finite checks for the degree-three block-support theorem."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product
from pathlib import Path
from runpy import run_path


def zeros(n, m):
    return [[0] * m for _ in range(n)]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def transpose(a):
    return [list(col) for col in zip(*a)]


def multiply(a, b):
    columns = transpose(b)
    return [[sum(x * y for x, y in zip(row, col)) for col in columns] for row in a]


def add(a, b, scale=1):
    return [[x + scale * y for x, y in zip(u, v)] for u, v in zip(a, b)]


def norm_squared(a):
    return sum(x * x for row in a for x in row)


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def trace_with_diag(diag, a):
    return sum(d * a[i][i] for i, d in enumerate(diag))


def is_psd(a):
    """Exact Schur elimination, including zero pivots."""
    assert a == transpose(a)
    a = [[F(x) for x in row] for row in a]
    n = len(a)
    for k in range(n):
        pivot = a[k][k]
        if pivot < 0:
            return False
        if pivot == 0:
            if any(a[i][k] for i in range(k + 1, n)):
                return False
            continue
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] -= a[i][k] * a[k][j] / pivot
    return True


def skew(i, j, value=1):
    a = zeros(5, 5)
    a[i][j], a[j][i] = value, -value
    return a


def block(a, i, j):
    return [row[5 * j : 5 * (j + 1)] for row in a[5 * i : 5 * (i + 1)]]


def put_edge(a, i, j, b):
    for u in range(5):
        for v in range(5):
            a[5 * i + u][5 * j + v] = b[u][v]
            a[5 * j + v][5 * i + u] = b[u][v]


def check_flat(a):
    for i in range(5):
        for j in range(5):
            b = block(a, i, j)
            assert block(a, j, i) == transpose(b)
            assert b == add(zeros(5, 5), transpose(b), -1)
            if i == j:
                assert not norm_squared(b)


def check_graphs():
    edges = tuple(combinations(range(5), 2))
    complete = frozenset(edges)
    maximal_isolate = complete.difference({(0, 4), (1, 4), (2, 4), (3, 4)})
    maximal_connected = complete.difference({(0, 1), (0, 2), (3, 4)})
    templates = {
        frozenset(tuple(sorted((p[i], p[j]))) for i, j in g)
        for p in permutations(range(5))
        for g in (maximal_isolate, maximal_connected)
    }
    assert len(templates) == 35
    admissible = []
    for mask in range(1 << len(edges)):
        graph = frozenset(e for bit, e in enumerate(edges) if (mask >> bit) & 1)
        if all(sum(i in e for e in graph) <= 3 for i in range(5)):
            admissible.append(graph)
    assert all(any(g <= t for t in templates) for g in admissible)
    assert {g for g in admissible if not any(g < h for h in admissible)} == templates
    print(f"Graph check: {len(admissible)} labeled degree-at-most-three graphs, 35 maximal.")


def check_quaternions():
    # Each multiplication table entry is (sign, basis index) in 1, i, j, k.
    table = [
        [(1, 0), (1, 1), (1, 2), (1, 3)],
        [(1, 1), (-1, 0), (1, 3), (-1, 2)],
        [(1, 2), (-1, 3), (-1, 0), (1, 1)],
        [(1, 3), (1, 2), (-1, 1), (-1, 0)],
    ]
    left, right = [], []
    for p in range(1, 4):
        l, r = zeros(4, 4), zeros(4, 4)
        for j in range(4):
            sign, i = table[p][j]
            l[i][j] = sign
            sign, i = table[j][p]
            r[i][j] = sign
        left.append(l)
        right.append(r)
    z = zeros(4, 4)
    for triple, sign in ((left, 1), (right, -1)):
        for j, a in enumerate(triple):
            assert add(a, transpose(a)) == z
            assert add(multiply(a, a), eye(4)) == z
            assert multiply(a, triple[(j + 1) % 3]) == add(z, triple[(j + 2) % 3], sign)
            assert multiply(triple[(j + 1) % 3], a) == add(z, triple[(j + 2) % 3], -sign)
    cross = [multiply(l, r) for l in left for r in right]
    assert cross == [multiply(r, l) for l in left for r in right]
    basis = [eye(4), *left, *right, *cross]
    for i, a in enumerate(basis):
        for j, b in enumerate(basis):
            assert trace(multiply(transpose(a), b)) == 4 * (i == j)
    print("Quaternion check: orthogonal 16-element basis and multiplication rules.")


def check_schur_deficit(x):
    check_flat(x)
    for sign in (1, -1):
        assert is_psd(add(eye(25), x, sign))
    b = block(x, 1, 2)
    q_matrix = add(eye(5), multiply(b, b))
    q = [q_matrix[i][i] for i in range(5)]
    assert all(0 <= t <= 1 for t in q)
    assert all(q_matrix[i][j] == 0 for i in range(5) for j in range(5) if i != j)
    q_inverse = [1 / F(t) if t else 0 for t in q]
    y = [row[15:] for row in x[:15]]
    m_diag = [1] * 5 + q_inverse * 2
    my = [[d * t for t in row] for d, row in zip(m_diag, y)]
    schur_slack = add(eye(10), multiply(transpose(y), my), -1)
    assert is_psd(schur_slack)

    s0 = zeros(5, 5)
    for j in (3, 4):
        a = block(x, 0, j)
        s0 = add(s0, multiply(transpose(a), a))
    row_slack = add(eye(5), s0, -1)
    assert is_psd(row_slack)

    pairing_loss = 0
    for i in (1, 2):
        for j in (3, 4):
            a = block(x, i, j)
            for u, v in combinations(range(5), 2):
                if q[u] and q[v]:
                    weight = F((q[u] - q[v]) ** 2) / (q[u] * q[v])
                    pairing_loss += weight * a[u][v] ** 2
                else:
                    assert a[u][v] == 0
    schur_loss = trace_with_diag(q * 2, schur_slack)
    row_loss = trace_with_diag([1 - t for t in q], row_slack)
    assert min(schur_loss, row_loss, pairing_loss) >= 0
    assert norm_squared(x) == 2 * (norm_squared(y) + norm_squared(b))
    assert 10 - norm_squared(b) - norm_squared(y) == schur_loss + row_loss + pairing_loss
    return norm_squared(b), 10 - norm_squared(y), pairing_loss


def check_fixtures():
    cycle = [0, 3, 1, 2, 4]
    anchor = zeros(25, 25)
    for i in range(5):
        put_edge(anchor, cycle[i], cycle[(i + 1) % 5], skew((i + 2) % 5, (i + 4) % 5))
    square = multiply(anchor, anchor)
    assert trace(square) == 20
    assert all(square[i][i] in (0, 1) for i in range(25))
    assert all(square[i][j] == 0 for i in range(25) for j in range(25) if i != j)
    assert check_schur_deficit(anchor) == (2, 2, 0)
    print("Sharp witness: raw 45, internal block squared norm and right deficit both 2.")

    # The star is K/sqrt(2); use the integer polynomial K^3=2K to check PPT.
    star = zeros(25, 25)
    put_edge(star, 0, 1, add(skew(0, 1), skew(3, 4)))
    put_edge(star, 0, 2, skew(1, 2))
    put_edge(star, 0, 3, add(skew(2, 0), skew(3, 4)))
    check_flat(star)
    square = multiply(star, star)
    assert multiply(square, star) == add(star, star)
    assert block(square, 0, 0) == add(eye(5), eye(5))
    assert trace(square) == 20
    print("Degree-three star: row energy 5, raw 35.")

    regular = zeros(25, 25)
    put_edge(regular, 1, 2, add(skew(0, 1, F(1, 2)), skew(2, 3, F(1, 3))))
    for i, j, u, v in [(0, 3, 0, 2), (0, 4, 3, 4), (1, 3, 0, 4),
                         (1, 4, 1, 2), (2, 3, 0, 3), (2, 4, 2, 4)]:
        put_edge(regular, i, j, skew(u, v, F(1, 10)))
    internal, deficit, pairing_loss = check_schur_deficit(regular)
    assert deficit > internal > 0 and pairing_loss > 0
    print(f"Regular mixed fixture: internal energy {internal}, right deficit {deficit}, "
          f"strict pairing loss {pairing_loss}.")


# A term is (first row, first column, second row, second column, sign).
BRIDGE = [(1, 2, 0, 1, 1)]
SCALED = [
    (0, 3, 0, 2, 1), (0, 3, 1, 3, 1),
    (0, 4, 0, 3, -1), (0, 4, 1, 2, 1),
    (1, 3, 3, 4, -1), (1, 4, 2, 4, 1),
    (2, 3, 2, 4, 1), (2, 4, 3, 4, 1),
]

def matrix_from_terms(terms):
    centered = zeros(25, 25)
    for i, k, j, l, sign in terms:
        put_edge(centered, i, k, add(block(centered, i, k), skew(j, l, sign)))
    return centered


def check_additional_witness():
    bridge_matrix = matrix_from_terms(BRIDGE)
    scaled_matrix = matrix_from_terms(SCALED)
    check_flat(bridge_matrix)
    check_flat(scaled_matrix)

    assert multiply(bridge_matrix, scaled_matrix) == zeros(25, 25)
    assert multiply(scaled_matrix, bridge_matrix) == zeros(25, 25)
    bridge_square = multiply(bridge_matrix, bridge_matrix)
    scaled_square = multiply(scaled_matrix, scaled_matrix)
    assert multiply(bridge_square, bridge_matrix) == bridge_matrix
    assert multiply(scaled_square, scaled_matrix) == add(scaled_matrix, scaled_matrix)
    assert (trace(bridge_square), trace(scaled_square)) == (4, 32)
    assert 25 + trace(bridge_square) + trace(scaled_square) / 2 == 45
    edges = {term[:2] for term in BRIDGE + SCALED}
    assert [sum(i in edge for edge in edges) for i in range(5)] == [2, 3, 3, 3, 3]

    size = 25
    kernel_supports = [
        [(0, 4, 1)],
        [(1, 2, 1), (2, 3, -1)],
        [(1, 3, 1), (2, 2, 1)],
        [(3, 1, 1), (4, 0, 1)],
        [(3, 0, -1), (4, 1, 1)],
    ]
    kernel_basis = []
    for support in kernel_supports:
        vector = [0] * size
        for i, j, sign in support:
            vector[5*i+j] = sign
        kernel_basis.append((vector, len(support)))
    for i in range(size):
        for j in range(size):
            twice_kernel_projection = sum(2*v[i] * v[j] // n for v, n in kernel_basis)
            assert 2*bridge_square[i][j] + scaled_square[i][j] + twice_kernel_projection == 2*(i == j)

    old = run_path(str(Path(__file__).with_name("flat-product-ppt-signed-orbits.py")))
    edge_matrix = old["skew_edge"]
    trace_word = old["trace_word"]
    crossed_order = old["RIGHT_ORDER"]

    @cache
    def word_trace(pairs):
        return trace_word([edge_matrix(*pair) for pair in pairs], range(5))

    scaled_terms = set(SCALED)
    contributions = []
    for word in product(BRIDGE + SCALED, repeat=5):
        left = word_trace(tuple(term[:2] for term in word))
        if not left:
            continue
        right = word_trace(tuple(word[i][2:4] for i in crossed_order))
        if not right:
            continue
        scaled_count = sum(term in scaled_terms for term in word)
        assert scaled_count == 4
        weight = F(left * right, 4)
        for term in word:
            weight *= term[4]
        contributions.append(weight)
    assert contributions == [F(-1, 4)] * 40
    print("Additional witness: raw 45, one centered product line, crossed trace -10.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run this exact replay with Python assertions enabled.")
    check_graphs()
    check_quaternions()
    check_fixtures()
    check_additional_witness()
