"""Replay the same-prefix Frobenius distances using exact rational arithmetic."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product


AXES = range(5)
CELLS = tuple(product(AXES, repeat=2))
PAIRS = tuple(combinations_with_replacement(AXES, 2))
SIZE = len(CELLS)
PRODUCT_COEFFICIENTS = {
    ((i, k), (j, l)): int(i == k and j == l)
    for (i, k), (j, l) in product(PAIRS, repeat=2)
}


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def matrix(entry):
    return tuple(tuple(entry(i, j, k, l) for k, l in CELLS) for i, j in CELLS)


def volume(i, j, k, l):
    indices = (i, j, k, l)
    if set(indices) != {0, 1, 2, 3}:
        return 0
    return (-1) ** sum(a > b for a, b in combinations(indices, 2))


I = matrix(lambda i, j, k, l: int((i, j) == (k, l)))
B = matrix(
    lambda i, j, k, l: int((i, j) == (k, l)) + int(i == j and k == l)
    - int((i, j) == (l, k))
)
D = matrix(volume)


def combine(left, right, left_scale=1, right_scale=1):
    return tuple(
        tuple(left_scale * a + right_scale * b for a, b in zip(left_row, right_row))
        for left_row, right_row in zip(left, right)
    )


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def frobenius(left, right):
    return sum(dot(a, b) for a, b in zip(left, right))


def distance_squared(left, right):
    difference = combine(left, right, right_scale=-1)
    return frobenius(difference, difference)


def check_flat(gram):
    coefficients = dict.fromkeys(PRODUCT_COEFFICIENTS, 0)
    for (i, j), row in zip(CELLS, gram):
        for (k, l), value in zip(CELLS, row):
            key = ((min(i, k), max(i, k)), (min(j, l), max(j, l)))
            coefficients[key] += value
    require(coefficients == PRODUCT_COEFFICIENTS, "all 225 product coefficients")
    require(sum(gram[i][i] for i in range(SIZE)) == 25, "raw trace")


def vector(entries):
    return tuple(entries.get(cell, 0) for cell in CELLS)


def joint_eigenvectors():
    yield vector({(i, i): 1 for i in AXES}), 5, 0
    for k in range(1, 5):
        entries = {(i, i): 1 for i in range(k)}
        entries[k, k] = -k
        yield vector(entries), 0, 0
    for i, j in combinations(AXES, 2):
        yield vector({(i, j): 1, (j, i): 1}), 0, 0
    for i in range(4):
        yield vector({(i, 4): 1, (4, i): -1}), 2, 0
    for i, j, k, l in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
        for sign in (1, -1):
            pair = vector({(i, j): 1, (j, i): -1, (k, l): sign, (l, k): -sign})
            yield pair, 2, 2 * sign * volume(i, j, k, l)


BASIS = tuple(joint_eigenvectors())


def check_basis():
    require(len(BASIS) == SIZE, "basis dimension")
    require(all(dot(v, v) > 0 for v, _, _ in BASIS), "nonzero basis vectors")
    for (left, _, _), (right, _, _) in combinations(BASIS, 2):
        require(dot(left, right) == 0, "orthogonal basis")
    for gram, index in ((B, 1), (D, 2)):
        require(gram == tuple(zip(*gram)), "symmetric matrix")
        for record in BASIS:
            v, eigenvalue = record[0], record[index]
            require(tuple(dot(row, v) for row in gram) == tuple(eigenvalue * x for x in v),
                    "joint eigenvector")
    base_defect = combine(B, I, right_scale=-1)
    require(frobenius(base_defect, base_defect) == 40, "base-defect squared norm")
    require(frobenius(D, D) == 24, "four-form squared norm")
    require(frobenius(base_defect, D) == 0, "Frobenius orthogonality")
    print(f"joint_eigenbasis={len(BASIS)} flat_coefficients_per_gram={len(PRODUCT_COEFFICIENTS)}")


def witness(u, q):
    require(0 <= u < 1 and 0 <= q <= 2, "family parameters")
    gram = combine(I, combine(B, D, right_scale=q / 2), u, 1 - u)
    values = tuple(u + (1 - u) * (b + q * d / 2) for _, b, d in BASIS)
    spectrum = sorted(values, reverse=True)
    require(min(spectrum) == u, "least eigenvalue and PSD")
    check_flat(gram)
    require(frobenius(gram, gram) == sum(value**2 for value in values), "squared trace")
    return gram, spectrum, values


def check_attainment(gram, spectrum, target):
    prefix_bound = spectrum[0] + 2 * sum(spectrum[:4]) + 2 * sum(spectrum[:8])
    require(frobenius(gram, target) == prefix_bound, "attain full-orbit overlap bound")
    return distance_squared(gram, target)


def rotation(i, j, cosine, sine):
    require(cosine**2 + sine**2 == 1, "determinant-one plane rotation")
    result = [[int(a == b) for b in AXES] for a in AXES]
    result[i][i] = result[j][j] = cosine
    result[i][j], result[j][i] = -sine, sine
    return result


def multiply(left, right):
    columns = tuple(zip(*right))
    return tuple(tuple(dot(row, column) for column in columns) for row in left)


def check_selected(gram, values, target):
    # These weights are the squares of the row scalings of a real Gram factor.
    weights = tuple(value / dot(v, v) for (v, _, _), value in zip(BASIS, values))
    rebuilt = tuple(tuple(sum(w * v[i] * v[j] for (v, _, _), w in zip(BASIS, weights))
                          for j in range(SIZE)) for i in range(SIZE))
    require(min(weights) > 0 and rebuilt == gram, "positive Gram factor reconstruction")
    left = rotation(0, 4, Fraction(3, 5), Fraction(4, 5))
    right = rotation(1, 3, Fraction(5, 13), Fraction(12, 13))
    require(left != right, "independent factor choices")
    transform = matrix(lambda i, j, k, l: left[i][k] * right[j][l])
    rotated = multiply(tuple(zip(*transform)), multiply(target, transform))
    check_flat(rotated)
    require(frobenius(rotated, rotated) == 89, "rotated target purity")
    rotated_distance = distance_squared(gram, rotated)
    require(rotated_distance > 1, "distinct target and strict orbit distance gap")
    print(f"selected_factor_rows={len(weights)} rotated_target_raw_sq={rotated_distance}")


def replay():
    check_basis()
    target, spectrum, _ = witness(Fraction(0), Fraction(2))
    require(Counter(spectrum) == {5: 1, 4: 3, 2: 4, 0: 17}, "target spectrum")
    require(frobenius(target, target) == 89, "target squared trace")
    print("target_trace=25 target_trace_square=89")

    for t in (Fraction(4, 7), Fraction(7, 8), Fraction(255, 256)):
        prefix = 5 + 14 * t
        delta = 19 - prefix
        anchored_q = (prefix - 13) / 3
        anchored, anchored_spectrum, _ = witness(Fraction(0), anchored_q)
        radial, spectrum, values = witness(1 - t, Fraction(2))
        require(sum(spectrum[:5]) == sum(anchored_spectrum[:5]) == prefix, "same prefix")
        require(spectrum[0] == 1 + 4 * t < anchored_spectrum[0] == 5, "anchor absent")
        anchored_d2 = check_attainment(anchored, anchored_spectrum, target)
        radial_d2 = check_attainment(radial, spectrum, target)
        require(anchored_d2 == Fraction(2, 3) * delta**2, "anchored distance")
        require(radial_d2 == 64 * (1 - t)**2 == Fraction(24, 49) * anchored_d2,
                "radial distance")
        print(f"t={t} p5={prefix} lambda1={spectrum[0]} "
              f"anchored_raw_sq={anchored_d2} radial_raw_sq={radial_d2}")
        if t == Fraction(7, 8):
            require((prefix / 25, anchored_d2 / 625, radial_d2 / 625) ==
                    (Fraction(69, 100), Fraction(49, 15000), Fraction(1, 625)),
                    "selected trace-one values")
            check_selected(radial, values, target)

        best_u = 2 * delta / 31
        for u in (delta / 140, best_u, delta / 14):
            q = (anchored_q + Fraction(8, 3) * u) / (1 - u)
            gram, spectrum, _ = witness(u, q)
            require(sum(spectrum[:5]) == prefix and spectrum[0] == 5 - 4 * u,
                    "fixed prefix and anchor deficit")
            d2 = check_attainment(gram, spectrum, target)
            require(d2 == 40 * u**2 + Fraction(2, 3) * (delta - 8 * u)**2,
                    "fixed-prefix distance")
            require(anchored_d2 - d2 == 8 * u * (4 * delta - 31 * u) / 3 > 0,
                    "strict fixed-prefix improvement")
            require(d2 == Fraction(10, 31) * delta**2 + Fraction(248, 3) * (u - best_u)**2,
                    "fixed-prefix quadratic minimum")
            if u == delta / 14:
                require(gram == radial and d2 == radial_d2, "radial endpoint")
            print(f"p5={prefix} u={u} q={q} fixed_raw_sq={d2}")

    print("R93_UNANCHORED_DISTANCE_REPLAY_OK")


if __name__ == "__main__":
    replay()
