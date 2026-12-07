from contextlib import redirect_stdout
from fractions import Fraction as Q
from io import StringIO
from pathlib import Path
import runpy
import sys


def kernel_basis(rows):
    matrix = [[Q(value) for value in row] for row in rows]
    width = len(matrix[0])
    pivots = []
    for column in range(width):
        rank = len(pivots)
        pivot = next((i for i in range(rank, len(matrix)) if matrix[i][column]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        divisor = matrix[rank][column]
        matrix[rank] = [value / divisor for value in matrix[rank]]
        for i, row in enumerate(matrix):
            if i != rank:
                matrix[i] = [x - row[column] * y for x, y in zip(row, matrix[rank], strict=True)]
        pivots.append(column)

    basis = []
    for free in range(width):
        if free not in pivots:
            vector = [Q(i == free) for i in range(width)]
            for i, pivot in enumerate(pivots):
                vector[pivot] = -matrix[i][free]
            basis.append(vector)
    return basis


default = Path(__file__).resolve().parent / 'ch39-aether-cauchy.py'
source = Path(sys.argv[1]) if len(sys.argv) > 1 else default
with redirect_stdout(StringIO()):
    reduction = runpy.run_path(str(source))
columns = [reduction['column'](i, 2) for i in range(21)]
constraints = reduction['constraints']
apply = reduction['apply_symbol']


def constraint_components(vector):
    hamiltonian, momentum, curvature, rotation = constraints(vector, 2)
    return (hamiltonian, *momentum, *curvature, rotation)


identity = [[int(i == j) for i in range(21)] for j in range(21)]
constraint_rows = list(zip(*(constraint_components(vector) for vector in identity), strict=True))
basis = kernel_basis(constraint_rows)


def physical_polynomial(vector, columns):
    evolved = apply(columns, vector)
    for speed2 in (Q(1), Q(1, 2), Q(3, 11)):
        twice = apply(columns, apply(columns, evolved))
        evolved = [second - speed2 * current for second, current in zip(twice, evolved, strict=True)]
    return evolved


assert len(basis) == 13
for vector in basis:
    assert not any(constraint_components(vector))
    assert not any(constraint_components(apply(columns, vector)))
    assert not any(physical_polynomial(vector, columns))

# The unit tensor sector lies in the constrained kernel and reaches the upper speed.
plus = [Q(0)] * 21
plus[0], plus[4] = Q(1), Q(-1)
assert not any(constraint_components(plus))
assert apply(columns, apply(columns, plus)) == plus

print("The 13-dimensional constraint kernel has annihilator P(P²−I)(P²−I/2)(P²−3I/11).")
print("The unit squared speed is attained by the TT sector.")


# The full polynomial factors through the Hamiltonian and longitudinal momentum rows.
epsilon = reduction['epsilon']
for direction in range(3):
    columns = [reduction['column'](i, direction) for i in range(21)]
    hamiltonian_output = [Q(0)] * 21
    momentum_output = [Q(0)] * 21
    for i in range(3):
        hamiltonian_output[3*i+i] = Q(12740 - 16380 * (i == direction), 72171)
        for j in range(3):
            momentum_output[9+3*i+j] = -Q(1820, 8019) * epsilon(i, j, direction)
    momentum_output[18+direction] = Q(455, 8019)
    for vector in identity:
        hamiltonian, momentum, _, _ = constraints(vector, direction)
        expected = [
            hamiltonian * v + momentum[direction] * w
            for v, w in zip(hamiltonian_output, momentum_output, strict=True)
        ]
        assert physical_polynomial(vector, columns) == expected

print("The full polynomial factors through the Hamiltonian and longitudinal momentum rows.")
