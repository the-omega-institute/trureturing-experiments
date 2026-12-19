"""Exact checks for the degree-four support bounds."""

from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from runpy import run_path


def check_star(math, crossed):
    eye, add, mul = (math[name] for name in ("eye", "add", "multiply"))
    trace, block = (math[name] for name in ("trace", "block"))
    zeros, skew = (math[name] for name in ("zeros", "skew"))
    matrix = math["matrix_from_terms"]
    scaled = matrix([(0, 1, 0, 1, 1), (0, 2, 1, 2, 1), (0, 3, 0, 2, -1)])
    unit = matrix([(0, 4, 3, 4, 1)])
    for part in (scaled, unit):
        math["check_flat"](part)
    scaled_square, unit_square = mul(scaled, scaled), mul(unit, unit)
    assert mul(scaled, unit) == mul(unit, scaled) == zeros(25, 25)
    assert mul(scaled_square, scaled) == add(scaled, scaled)
    assert mul(unit_square, unit) == unit
    square = add(unit_square, scaled_square, F(1, 2))
    assert block(square, 0, 0) == eye(5)
    assert (trace(scaled), trace(unit), trace(square)) == (0, 0, 10)
    assert [block(scaled, 0, i) for i in (1, 2, 3)] == [
        skew(0, 1), skew(1, 2), skew(2, 0),
    ]
    assert block(unit, 0, 4) == skew(3, 4)

    edge = crossed["skew_edge"]
    trace_word = crossed["trace_word"]
    left = [edge(0, i) for i in range(1, 5)]
    assert all(trace_word(left, word) == 0 for word in product(range(4), repeat=5))

    rotation = eye(25)
    for j in range(5):
        rotation[j][j] = rotation[5+j][5+j] = F(3, 5)
        rotation[j][5+j], rotation[5+j][j] = F(4, 5), -F(4, 5)
    rotation_t = math["transpose"](rotation)
    assert mul(rotation, rotation_t) == eye(25)

    def degrees(parts):
        return tuple(
            sum(any(block(part, i, j) != zeros(5, 5) for part in parts)
                for j in range(5))
            for i in range(5)
        )

    assert degrees((scaled, unit)) == (4, 1, 1, 1, 1)
    rotated = [mul(mul(rotation, part), rotation_t) for part in (scaled, unit)]
    assert degrees(rotated) == (4, 4, 2, 2, 2)
    print("Isolated star: coisometry, raw purity 35, exact rotation and F=0.")


def check_matching(math, leaf_block, leaf_couplings):
    eye, add, mul = (math[name] for name in ("eye", "add", "multiply"))
    trace, norm = (math[name] for name in ("trace", "norm_squared"))
    zeros, skew = (math[name] for name in ("zeros", "skew"))
    put_edge, is_psd = (math[name] for name in ("put_edge", "is_psd"))
    first_pair = add(skew(0, 1, F(1, 2)), skew(2, 3, F(1, 3)))
    couplings = (skew(0, 3, F(1, 20)), skew(1, 4, F(1, 20)), *leaf_couplings)
    x = zeros(25, 25)
    for i, a in enumerate(couplings, 1):
        put_edge(x, 0, i, a)
    put_edge(x, 1, 2, first_pair)
    put_edge(x, 3, 4, leaf_block)
    math["check_flat"](x)
    assert all(is_psd(add(eye(25), x, sign)) for sign in (-1, 1))

    total_m = zeros(5, 5)
    total_loss = F(0)
    second_eigenvalues = []
    for h, pair in ((first_pair, couplings[:2]), (leaf_block, couplings[2:])):
        q_matrix = add(eye(5), mul(h, h))
        q = [F(q_matrix[i][i]) for i in range(5)]
        assert all(q_matrix[i][j] == 0 for i in range(5) for j in range(5) if i != j)
        m = zeros(5, 5)
        pairing_loss = F(0)
        for a in pair:
            for i in range(5):
                if q[i] == 0:
                    assert all(entry == 0 for entry in a[i])
            inverse_times_transpose = [
                [a[j][i] / q[i] if q[i] else 0 for j in range(5)] for i in range(5)
            ]
            m = add(m, mul(a, inverse_times_transpose))
            for i, j in combinations(range(5), 2):
                if q[i] and q[j]:
                    pairing_loss += (q[i] - q[j])**2 / (q[i] * q[j]) * a[i][j]**2
        trace_loss = trace(mul(q_matrix, add(eye(5), m, -1)))
        loss = trace_loss + pairing_loss
        assert trace_loss >= 0 and pairing_loss >= 0
        assert loss == 5 - norm(h) - sum(norm(a) for a in pair)
        second = sorted(q)[-2]
        if second < 1:
            assert loss >= (1-second)**2
        second_eigenvalues.append(second)
        total_m = add(total_m, m)
        total_loss += loss
    assert is_psd(add(eye(5), total_m, -1))
    assert 2*total_loss == 20 - norm(x)
    delta = min(second_eigenvalues)
    assert total_loss >= delta + (1 - delta)**3
    raw = 25 + norm(x)
    assert raw <= 43 or 27 * (raw - 43)**2 <= 16
    return second_eigenvalues


def check_independent_triple(math):
    eye, add, mul = (math[name] for name in ("eye", "add", "multiply"))
    trace, norm = (math[name] for name in ("trace", "norm_squared"))
    zeros, skew = (math[name] for name in ("zeros", "skew"))
    put_edge, is_psd = (math[name] for name in ("put_edge", "is_psd"))
    x = zeros(25, 25)
    b = skew(0, 1, F(1, 5))
    put_edge(x, 0, 1, b)
    for i, j in product(range(2), range(2, 5)):
        put_edge(x, i, j, skew(i, j, F(1, 6)))
    math["check_flat"](x)
    assert all(is_psd(add(eye(25), x, sign)) for sign in (-1, 1))
    y = [row[10:] for row in x[:10]]
    t = [row[:10] for row in x[:10]]
    l = add(eye(10), mul(y, math["transpose"](y)), -1)
    assert all(is_psd(add(l, t, sign)) for sign in (-1, 1))
    nuclear_b = F(2, 5)
    assert trace(l) >= 2*nuclear_b
    assert 20 - norm(x) == 2*(trace(l) - norm(b))
    assert 20 - norm(x) >= 4*nuclear_b - 2*norm(b) >= 2*nuclear_b > 0
    print("Independent triple: exact two-sign Schur inequality and nuclear-norm deficit.")


def inverse(a):
    n = len(a)
    rows = [[F(x) for x in row] + [F(i == j) for j in range(n)]
            for i, row in enumerate(a)]
    for i in range(n):
        pivot = next(k for k in range(i, n) if rows[k][i])
        rows[pivot], rows[i] = rows[i], rows[pivot]
        scale = rows[i][i]
        rows[i] = [x / scale for x in rows[i]]
        for j in range(n):
            if j != i:
                factor = rows[j][i]
                rows[j] = [x - factor*y for x, y in zip(rows[j], rows[i])]
    return [row[n:] for row in rows]


def support_edges(math, x):
    block, norm = math["block"], math["norm_squared"]
    return {(i, j) for i in range(5) for j in range(i+1, 5)
            if norm(block(x, i, j))}


EDGES = {(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (2, 3)}


def check_schur(math, a, b, d, projection=False):
    eye, add, mul = (math[k] for k in ("eye", "add", "multiply"))
    zero, trace, norm = (math[k] for k in ("zeros", "trace", "norm_squared"))
    psd, put, transpose = (math[k] for k in ("is_psd", "put_edge", "transpose"))
    x = zero(25, 25)
    for i, ai in enumerate(a, 1):
        put(x, 0, i, ai)
    put(x, 1, 2, b)
    put(x, 2, 3, d)
    math["check_flat"](x)
    assert support_edges(math, x) == EDGES
    assert all(psd(add(eye(25), x, sign)) for sign in (-1, 1))
    u, t = [row[5:] for row in x[:5]], [row[5:] for row in x[5:]]
    q = add(eye(20), mul(t, t), -1)
    assert [row[10:15] for row in q[:5]] == add(zero(5, 5), mul(b, d), -1)
    assert mul(b, d) != zero(5, 5)
    if projection:
        assert mul(q, q) == q and trace(q) < 20
        assert mul(u, q) == u
        q_dagger = q
    else:
        q_dagger = inverse(q)
        assert mul(q, q_dagger) == eye(20)
    m = mul(mul(u, q_dagger), transpose(u))
    center_slack = add(eye(5), m, -1)
    weight_loss = add(m, mul(u, transpose(u)), -1)
    assert psd(center_slack) and psd(weight_loss)
    leaf_loss = 4 - norm(b) - norm(d)
    assert leaf_loss >= 0
    assert (18 - norm(x))/2 == trace(center_slack) + trace(weight_loss) + leaf_loss
    assert 25 + norm(x) < 43
    print("Path Schur identity:", "singular" if projection else "invertible", "and BD != 0")


def check_path_sharpness(math):
    eye, add, mul = (math[k] for k in ("eye", "add", "multiply"))
    zero, norm, trace = (math[k] for k in ("zeros", "norm_squared", "trace"))
    matrix = math["matrix_from_terms"]
    p = matrix([(1, 2, 0, 1, 1), (2, 3, 2, 3, 1), (0, 4, 1, 3, 1)])
    s = matrix([(0, 1, 2, 4, 1), (0, 3, 0, 4, 1), (0, 4, 0, 2, 1)])
    h = matrix([(0, 2, 0, 1, 1)])
    for part in (p, s, h):
        math["check_flat"](part)
        assert trace(part) == 0
    assert mul(p, s) == mul(s, p) == zero(25, 25)
    assert mul(mul(p, p), p) == p
    assert mul(mul(s, s), s) == add(s, s)
    square = add(mul(p, p), mul(s, s), F(1, 2))
    assert mul(square, square) == square
    assert math["block"](square, 0, 0) == eye(5)
    assert trace(square) == 18
    assert support_edges(math, p) | support_edges(math, s) == EDGES - {(0, 2)}
    assert mul(mul(h, h), h) == h and norm(h) == 4
    assert sum(x*y for row, other in zip(h, p) for x, y in zip(row, other)) == 0
    assert sum(x*y for row, other in zip(h, s) for x, y in zip(row, other)) == 0
    assert support_edges(math, p) | support_edges(math, s) | support_edges(math, h) == EDGES
    # X_* = p + s/sqrt(2), X_t = (X_* + t h)/(1+t).
    for t in (F(1, 2), F(1, 10), F(1, 100)):
        centered_energy = (18 + 4*t*t)/(1+t)**2
        assert centered_energy < 18
    print("Sharpness: orthogonal cubic identities, rank 18, all-edge limiting family")


def check_path_psd_only(math):
    matrix, psd = math["matrix_from_terms"], math["is_psd"]
    add, eye, trace = math["add"], math["eye"], math["trace"]
    y = matrix([(0, 1, 0, 1, 1), (0, 2, 0, 2, 1), (1, 2, 1, 2, 1)])
    z = matrix([(0, 3, 0, 1, 1), (0, 4, 0, 1, 1), (2, 3, 0, 1, 1)])
    t = F(1, 10)
    x = [[v/(1+3*t) for v in row] for row in add(y, z, t)]
    math["check_flat"](x)
    assert support_edges(math, x) == EDGES
    assert trace(x) == 0 and psd(add(eye(25), x))
    assert not psd(add(eye(25), x, -1))
    print("PSD-only case: exact flat support and exact NPT certificate")


def check_edge_union(math):
    terms = [(i, (i + 1) % 5, (2 * i) % 5, (2 * i + 1) % 5, 1) for i in range(5)]
    centered = math["matrix_from_terms"](terms)
    square = math["multiply"](centered, centered)
    assert math["multiply"](square, centered) == centered
    assert math["trace"](square) == 20
    leaf_union = EDGES | {(3, 4)}
    assert support_edges(math, centered) <= leaf_union
    print("The union of the two support templates admits raw purity 45.")


def main():
    replay = Path(__file__).resolve().parent
    math = run_path(str(replay / "flat-product-ppt-degree-three.py"))
    crossed = run_path(str(replay / "flat-product-ppt-signed-orbits.py"))
    check_star(math, crossed)
    skew, add, zero = (math[name] for name in ("skew", "add", "zeros"))
    a3, a4 = skew(2, 4, F(1, 20)), skew(3, 4, F(1, 20))
    regular = add(skew(0, 2, F(1, 4)), skew(1, 3, F(1, 3)))
    singular = add(skew(0, 1), skew(2, 3, F(9, 10)))
    assert check_matching(math, regular, (a3, a4)) == [F(8, 9), F(15, 16)]
    assert check_matching(math, singular, (a3, a4)) == [F(8, 9), F(19, 100)]
    rank_one = add(skew(0, 1), skew(2, 3))
    assert check_matching(math, rank_one, (zero(5, 5), zero(5, 5))) == [F(8, 9), 0]
    print("Matching leaves: exact regular, singular and rank-one Schur deficits.")
    check_independent_triple(math)
    regular_path = skew(0, 1, F(1, 8))
    check_schur(math, [regular_path] * 4, regular_path, regular_path)
    singular_center = skew(2, 3, F(1, 8))
    check_schur(
        math, [singular_center] * 4,
        skew(0, 1, F(3, 5)), skew(0, 1, F(4, 5)), projection=True,
    )
    check_path_sharpness(math)
    check_edge_union(math)
    check_path_psd_only(math)
    eps = F(1, 2000)
    assert 25 + 18 * (1 + 81 * eps)**2 + (85 * eps)**2 == F(177957323, 4000000) < 45
    print("Near-flat PPT calibration cutoff verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    main()
