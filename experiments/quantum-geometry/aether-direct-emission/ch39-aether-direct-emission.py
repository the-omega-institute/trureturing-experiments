from fractions import Fraction as Q


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def matvec(matrix, vector):
    return tuple(dot(row, vector) for row in matrix)


def det(matrix):
    (a, b), (c, d) = matrix
    return a * d - b * c


gradient = ((Q(1, 4), 0), (0, Q(3, 4)))
incoming = (Q(3, 4), 0, Q(1, 2))
outgoing = (Q(3, 4), 0, -Q(1, 2))
tensor = tuple(p - q for p, q in zip(incoming, outgoing, strict=True))
radius2 = dot(incoming, incoming)
assert radius2 == dot(outgoing, outgoing) == Q(13, 16)
assert tensor == (0, 0, 1)
assert dot(tensor, tensor) == 1

shell_matrix = ((Q(5, 2), Q(3, 2)), (Q(3, 2), Q(5, 2)))
mass2 = tuple(
    tuple(shell_matrix[i][j] - radius2 * gradient[i][j] for j in range(2))
    for i in range(2)
)
assert mass2[0][0] > 0 and det(mass2) > 0
assert 0 < gradient[0][0] < gradient[1][1] < 1
assert mass2[0][1] * (gradient[1][1] - gradient[0][0]) == Q(3, 4)

# The vectors below have common norm sqrt(2).
heavy, light = (1, 1), (1, -1)
heavy_energy, light_energy = 2, 1
assert matvec(shell_matrix, heavy) == tuple(heavy_energy**2 * x for x in heavy)
assert matvec(shell_matrix, light) == tuple(light_energy**2 * x for x in light)
assert heavy_energy - light_energy == tensor[2]
assert dot(heavy, light) == 0
off_diagonal_gradient = dot(light, matvec(gradient, heavy)) / dot(light, light)
light_gradient = dot(light, matvec(gradient, light)) / dot(light, light)

# sqrt(2) times each tensor polarization contraction.
plus = incoming[0] * outgoing[0] - incoming[1] * outgoing[1]
cross = incoming[0] * outgoing[1] + incoming[1] * outgoing[0]
assert off_diagonal_gradient * plus == -Q(9, 64)
assert off_diagonal_gradient * cross == 0
assert -1 + outgoing[2] * light_gradient / light_energy == -Q(5, 4)

c1, c2, c3, c4 = Q(1, 4), Q(1, 4), -Q(1, 4), Q(1, 4)
c13, c14, c123 = c1 + c3, c1 + c4, c1 + c2 + c3
spin2 = 1 / (1 - c13)
spin1 = (2 * c1 - c1**2 + c3**2) / (2 * c14 * (1 - c13))
spin0 = c123 * (2 - c14) / (c14 * (1 - c13) * (2 + c13 + 3 * c2))
assert (spin2, spin1, spin0) == (1, Q(1, 2), Q(3, 11))
assert (2 * c1 - c1**2 + c3**2) / (1 - c13) == Q(1, 2)
assert c14 * (2 - c14) == Q(3, 4)

print("Physical squared front speeds: 1, 1/2, 3/11, 1/4, 3/4.")
print("TT coefficient: -9/64 times kappa/sqrt(2). Radial slope: -5/4.")
