"""Exact replay of the Chapter 39 anisotropic rank-two Choi certificate."""
from itertools import product

import sympy as sp

I, Q = sp.I, sp.Rational
h = sp.symbols("h", real=True)
x = sp.symbols("x", positive=True)
pairs = list(product(range(4), repeat=2))
diagonal = [4*a+a for a in range(4)]
off_diagonal = [4*a+b for a, b in pairs if a != b]

X = sp.Matrix([[0, 1], [1, 0]])
Y = sp.Matrix([[0, -I], [I, 0]])
Z = sp.diag(1, -1)
paulis = [X, Y, Z]
kron = sp.kronecker_product
left = [kron(p, sp.eye(2)) for p in paulis]
right = [kron(sp.eye(2), p) for p in paulis]
rotation = (sp.eye(2) - I*(X+Y+Z))/2
for axis, p in enumerate(paulis):
    assert sp.simplify(rotation*p*rotation.H) == paulis[(axis+1) % 3]
G = kron(sp.eye(2), rotation)


def commutator(left_factor, matrix):
    return left_factor*matrix-matrix*left_factor


def transfer(matrix):
    return -sum(
        (coefficient*commutator(l, commutator(r, matrix))/4
         for coefficient, l, r in zip([1, 1, h], left, right)),
        sp.zeros(4),
    )


def calibrated_transfer(matrix):
    return -sum(
        (coefficient*commutator(left[i], commutator(right[(i+1) % 3], matrix))/4
         for i, coefficient in enumerate([1, 1, h])),
        sp.zeros(4),
    )


def unit(row, column):
    return sp.eye(4)[:, row]*sp.eye(4)[column, :]


def vec(matrix):
    return sp.Matrix([matrix[o, r] for r, o in pairs])


def line_projector(vector):
    return vector*vector.H/(vector.H*vector)[0]


def zero(matrix):
    return all(sp.simplify(value) == 0 for value in matrix)


def rank_two_certificate(choi_w):
    s = sp.Matrix([0, 1, -1, 0])/sp.sqrt(2)
    e1, e2, e3 = [operator*s for operator in left]
    real_frame = sp.Matrix.hstack(s, e1, e2, e3)
    v_plus = (e1+I*e2)/sp.sqrt(2)
    v_minus = (e1-I*e2)/sp.sqrt(2)
    circular_frame = sp.Matrix.hstack(s, v_plus, v_minus, e3)
    assert zero(circular_frame.H*circular_frame - sp.eye(4))

    def matrix_coordinates(frame):
        basis = sp.Matrix.hstack(*(vec(frame*unit(a, b)*frame.H) for a, b in pairs))
        return sp.simplify(basis.H*choi_w*basis)

    def coordinate(a, b):
        return sp.eye(16)[:, 4*a+b]

    expected = sp.zeros(16)
    g = [-(2+h), h, h, 2-h]
    for a, b in pairs:
        expected[4*a+a, 4*b+b] = (g[a]+g[b])/4
    for i, coefficient in enumerate([1, 1, h], start=1):
        j, k = [index for index in (1, 2, 3) if index != i]
        expected += coefficient*line_projector(coordinate(0, i)+coordinate(i, 0))
        expected -= coefficient*line_projector(coordinate(j, k)-coordinate(k, j))
    assert zero(matrix_coordinates(real_frame)-expected)

    circular_w = matrix_coordinates(circular_frame)
    diagonal_w = sp.Matrix([
        [-(2+h)/2, -Q(1, 2), -Q(1, 2), -h/2],
        [-Q(1, 2), 0, h, Q(1, 2)],
        [-Q(1, 2), h, 0, Q(1, 2)],
        [-h/2, Q(1, 2), Q(1, 2), (2-h)/2],
    ])
    assert circular_w.extract(diagonal, diagonal) == diagonal_w
    assert circular_w.extract(diagonal, off_diagonal) == sp.zeros(4, 12)
    positive_indices = [1, 2, 4, 8]
    remaining_indices = sorted(set(off_diagonal)-set(positive_indices))
    positive_block = circular_w.extract(positive_indices, positive_indices)
    assert positive_block**2 == positive_block and sp.trace(positive_block) == 2
    assert circular_w.extract(positive_indices, remaining_indices) == sp.zeros(4, 8)
    remainder = circular_w.extract(remaining_indices, remaining_indices)
    assert remainder.charpoly().as_expr().factor() == (
        remainder.charpoly().gen**5*(remainder.charpoly().gen+1)**2
        *(remainder.charpoly().gen-h)
    ).expand().factor()

    h_of_x = 2-2*x+1/(2*x)
    p = x+h
    k = -Q(1, 2)-h*x
    weight_products = (sp.Matrix([k, p, p, p/(2*x)])*
                       sp.Matrix([[k, p, p, p/(2*x)]]))/p
    weighted_diagonal_form = sp.diag(*weight_products.diagonal())-weight_products/2
    residual = x*sp.eye(4)-diagonal_w-weighted_diagonal_form
    for index in (1, 2):
        witness = sp.eye(4)[:, index]+2*x*sp.eye(4)[:, 3]
        assert zero((residual*witness).subs(h, h_of_x))
        assert sp.simplify((witness.T*(diagonal_w-x*sp.eye(4))*witness)[0]
                           .subs(h, h_of_x)) == 0
    expected_minor = sp.Matrix([
        [x+(2+h)/2-k**2/(2*p), h/4-1/(8*x)],
        [h/4-1/(8*x), (x-h)/(8*x**2)],
    ])
    assert zero((residual.extract([0, 3], [0, 3])-expected_minor).subs(h, h_of_x))

    # Exact rational implications for the entire interval.
    x_min, x_max = Q(11, 8), Q(3, 2)
    h_min, h_max = -Q(3, 5), -Q(2, 5)

    def characteristic(value, anisotropy):
        return value**2-(2-anisotropy)*value/2-Q(1, 4)

    assert characteristic(x_min, h_max) == -Q(3, 320)
    assert characteristic(x_max, h_min) == Q(1, 20)
    p_min = x_min+h_min
    k_min, k_max = -Q(1, 2)-h_max*x_min, -Q(1, 2)-h_min*x_max
    assert (p_min, k_min, k_max) == (Q(31, 40), Q(1, 20), Q(2, 5))
    assert 0 < k_min < k_max < p_min
    assert (1+h_min)*x_min > Q(1, 2)  # k < x-1.
    assert x_min+(2+h_min)/2-k_max**2/(2*p_min) > Q(19, 10)
    assert (x_min-h_max)/(8*x_max**2) > Q(9, 100)
    assert -h_min/4+1/(8*x_min) < Q(1, 4)
    assert Q(19, 10)*Q(9, 100)-Q(1, 4)**2 == Q(217, 2000)
    print("Symbolic Choi sectors, rank-two weighting identities, and interval guards verified")
    return circular_frame


def check_amplified_fixture(frame):
    h_value, slope = -Q(71, 140), Q(10, 7)
    t = Q(9, 50)
    assert h_value == 2-2*slope+1/(2*slope)
    assert 1/(4*slope) == Q(7, 40)
    normalized_floor = (1-4*t*slope)/16
    assert normalized_floor == -Q(1, 560)
    assert (1-2*(2-h_value)*t)/4 == Q(341, 14000)
    witness_columns = [G*sp.sqrt(2*slope)*frame[:, 3], G*frame[:, 1]]

    def physical_pairing(columns, scale):
        output = sp.S.Zero
        for left_column, right_column in product(columns, repeat=2):
            input_block = left_column*right_column.H
            output_block = (sp.trace(input_block)*sp.eye(4)/4
                            + scale*calibrated_transfer(input_block).subs(h, h_value))
            output += (left_column.H*output_block*right_column)[0]
        norm_sq = sum((column.H*column)[0] for column in columns)
        return sp.simplify(output/norm_sq**2)

    assert physical_pairing(witness_columns, Q(7, 40)) == 0
    assert physical_pairing(witness_columns, t) == -Q(449, 102060)
    assert physical_pairing(witness_columns+[G*frame[:, 2]], Q(7, 40)) == -Q(1421, 462400)

    # Native ceilings for all threshold values and the explicit outside control.
    ceiling = Q(2, 11)
    c, d, rho = Q(7, 25), Q(24, 25), Q(72, 125)
    assert t < ceiling < d**4/4 < rho**2
    assert 4*(2-c**2)*ceiling**2 < d**8
    print("Calibrated qubit/qutrit witnesses and native scale margins verified")


def main():
    for r, s in pairs:
        assert zero(calibrated_transfer(unit(r, s))
                    - G*transfer(G.H*unit(r, s)*G)*G.H)
    images = [transfer(unit(r, s)) for r, s in pairs]
    choi_w = -sp.Matrix(16, 16, lambda a, b:
                        images[4*pairs[a][0]+pairs[b][0]][pairs[a][1], pairs[b][1]])
    circular_frame = rank_two_certificate(choi_w)
    check_amplified_fixture(circular_frame)


if __name__ == "__main__":
    main()
