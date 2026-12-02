"""Integer-lattice and rational bound replay for the five square Wilson lines."""

from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, prod

from sympy import Matrix, ZZ, eye, ones
from sympy.matrices.normalforms import smith_normal_decomp


VERTICES = range(5)
PAIRS = list(combinations(range(4), 2))
STEPS = [eye(4)[:, i] for i in range(4)] + [-ones(4, 1)]
METRIC = eye(4) - ones(4, 4) / 5
HALF = F(1, 2)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def wedge(a, b):
    return [a[i] * b[j] - a[j] * b[i] for i, j in PAIRS]


def triangle(triple, roots):
    i, j, k = triple
    return wedge(roots[i] - roots[j], roots[j] - roots[k])


def skew(form):
    result = Matrix.zeros(4)
    for (i, j), coefficient in zip(PAIRS, form):
        result[i, j], result[j, i] = coefficient, -coefficient
    return result


def reading(form, period):
    return [coefficient * entry for coefficient in form for entry in period]


def schedules():
    for slots in product(range(1, 4), repeat=5):
        rounds = []
        for p, slot in enumerate(slots):
            others = [vertex for vertex in VERTICES if vertex != p]
            i, j = others[0], others[slot]
            k, l = [vertex for vertex in others if vertex not in (i, j)]
            rounds.append((i, j, k, l))
        edges = {(i, j) for i, j, _, _ in rounds} | {
            (k, l) for _, _, k, l in rounds
        }
        if len(edges) == 10:
            yield slots, rounds


def smith(matrix):
    diagonal, left, right = smith_normal_decomp(matrix, domain=ZZ)
    require(left * matrix * right == diagonal, "Smith equality")
    require(abs(left.det()) == abs(right.det()) == 1, "unimodular factors")
    # Verify the identity with all off-diagonal entries zero.
    factors = [abs(diagonal[i, i]) for i in range(min(diagonal.shape))]
    require(diagonal == Matrix(*diagonal.shape, lambda i, j: (
        diagonal[i, i] if i == j else 0
    )), "Smith diagonal")
    nonzero = [value for value in factors if value]
    require(factors == nonzero + [0] * (len(factors) - len(nonzero)),
            "Smith zeros at the end")
    require(all(b % a == 0 for a, b in zip(nonzero, nonzero[1:])),
            "Smith divisibility")
    return nonzero, left, right


def geometry(form, periods, expected_gram, expected_norm):
    field = skew(form)
    basis = Matrix.hstack(*periods)
    require(basis.T * METRIC * basis == expected_gram, "kernel Gram")
    require(field * basis == Matrix.zeros(4, 2), "kernel periods")
    require(field.rank() == 2, "rank-two flux")
    require(gcd(*map(int, form)) == 1, "primitive flux")
    minors = [basis[list(rows), :].det() for rows in PAIRS]
    require(gcd(*map(int, minors)) == 1, "saturated kernel basis")
    contraction = field * METRIC.inv() * field.T
    require((METRIC.inv() * contraction).trace() == 2 * expected_norm,
            "magnetic strength squared")
    return contraction


def lattice_certificate(draws, roots):
    triples = list(combinations(VERTICES, 3))
    require(Matrix([triangle(triple, roots) for triple in triples]).rank() == 6,
            "charges span the six Maxwell fields")
    indices = [(triple, p) for p in VERTICES for triple in triples if p not in triple]
    rows = {key: reading(triangle(key[0], roots), STEPS[key[1]]) for key in indices}
    matrix = Matrix([rows[key] for key in indices])
    factors, left, right = smith(matrix)
    require(factors == [1] * 15, "triangle Smith factors")
    # A common spin has four independent bits. Check all 16 affine targets.
    diagonal = left * matrix * right
    for bits in product(range(2), repeat=4):
        spin = bits + (sum(bits) % 2,)
        target = Matrix([1 - spin[p] for _, p in indices]) / 2
        transformed = left * target
        require(list(transformed[15:]) == [0] * 5, "affine spin compatibility")
        solution = right * Matrix([
            transformed[i] / diagonal[i, i] for i in range(15)
        ] + [0] * 9)
        require(matrix * solution == target, "explicit affine lift")
    field_basis = [skew(list(eye(6)[:, f])) for f in range(6)]
    translate = Matrix([[field[i, j] for i in range(4)]
                        for field in field_basis for j in range(4)])
    require(translate.rank() == 4 and matrix * translate == Matrix.zeros(20, 4),
            "four common translations")
    gram = Matrix([[4, -1], [-1, 4]]) / 5
    total = Matrix.zeros(4)
    for triple in triples:
        periods = [STEPS[p] for p in VERTICES if p not in triple]
        total += geometry(triangle(triple, roots), periods, gram, 3)
    require(total == 15 * METRIC, "triangle Maxwell shape stress")
    print("triangle Smith", factors, "components", prod(factors))
    square_gram = Matrix([[4, -2], [-2, 6]]) / 5
    require(square_gram.inv() == Matrix([[F(3, 2), HALF], [HALF, 1]]),
            "inverse square Gram")
    require((square_gram - eye(2) / 2).is_positive_definite,
            "square Gram > I/2")
    for slots, rounds in draws:
        second_rows = []
        total = Matrix.zeros(4)
        for p, (i, j, k, l) in enumerate(rounds):
            form = wedge(roots[i] - roots[j], roots[k] - roots[l])
            def oriented_row(h):
                triple = tuple(sorted((i, j, h)))
                # The cyclic orientation changes only when h lies between i and j.
                return Matrix(rows[triple, p]) * (-1 if i < h < j else 1)
            require(Matrix(reading(form, STEPS[p])) == oriented_row(l) - oriented_row(k),
                    "first square character is a triangle difference")
            second_rows.append(reading(form, STEPS[i] + STEPS[j]))
            total += geometry(form, [STEPS[p], STEPS[i] + STEPS[j]], square_gram, 4)
        require(total == 10 * METRIC, "square Maxwell shape stress")
        second = Matrix(second_rows)
        require(second * translate == Matrix.zeros(5, 4), "square translations")
        combined, _, _ = smith(matrix.col_join(second))
        restricted, _, _ = smith(second * right[:, 15:])
        require(restricted == [1, 1, 1, 1, 2], "connected-fiber covering degree")
        require(combined == [1] * 19 + [2],
                "combined rank and discrete multiplicity")
        print(slots, "combined Smith", combined, "restricted Smith", restricted,
              "lifts per connected component", prod(restricted))


def bounds():
    # Integral bounds on sums over even m >= 2, with pi < 22/7, sqrt(5) < 9/4.
    even_loss = F(6, 5)**3 * (
        F(1, 16) * (1 + F(1, 3))
        + F(3, 16) * F(22, 7) * F(9, 4) * F(1, 8) * (1 + HALF)
    )
    require(F(9, 4)**2 > 5 and even_loss < F(3, 5), "strict even Fourier loss")
    c01 = F(4, 5) * F(7, 22)**7 * F(5, 6)**3 / 4
    lower_curvature = F(1, 3_000_000)
    require(F(4, 5)**2 < F(4, 5), "sqrt(det H) lower bound")
    require(8 * 9 * (2 - even_loss) * c01 > lower_curvature, "zero-slice curvature")
    require(F(8, 80 * 243 * 1024) > lower_curvature, "half-slice curvature")
    coefficient = F(2, 9)**3 / 4
    square_operator = 40 * 16 * coefficient * (1 + HALF)
    require(coefficient < F(1, 300) and square_operator < 4,
            "full square Hessian operator bound")
    triangle_curvature = F(6595, 10**7)  # 4be79c4a, normal Hessian per unit degree.
    copies = 200_000_000_000
    require(copies * triangle_curvature > 2 * (4 + 16 / lower_curvature),
            "strict Schur complement with integral copies")
    print("even Fourier loss / C01 <=", even_loss, "< 3/5")
    print("square H22 / |k| > 1/3000000, Hessian norm / |k| < 4")
    print("sufficient copies per triangle at unit degrees:", copies)


def main():
    draws = list(schedules())
    require(len(draws) == 6, "six covering schedules")
    roots = STEPS[:4] + [Matrix.zeros(4, 1)]
    lattice_certificate(draws, roots)
    bounds()
    print("certificate passed")


if __name__ == "__main__":
    main()
