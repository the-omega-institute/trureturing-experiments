from fractions import Fraction as Q


# An oriented material map with both clock tilt and spatial shift.
# Row A is the covector dY^A. Row mu of the inverse is d(Y^-1)^mu.
material_derivative = (
    (Q(1), Q(1, 4), Q(0), Q(0)),
    (Q(1, 5), Q(1), Q(0), Q(0)),
    (Q(0), Q(0), Q(2), Q(0)),
    (Q(0), Q(0), Q(0), Q(3, 2)),
)
jacobian = (1 - Q(1, 20)) * 2 * Q(3, 2)
inverse = (
    (Q(20, 19), Q(-5, 19), Q(0), Q(0)),
    (Q(-4, 19), Q(20, 19), Q(0), Q(0)),
    (Q(0), Q(0), Q(1, 2), Q(0)),
    (Q(0), Q(0), Q(0), Q(2, 3)),
)
assert jacobian == Q(57, 20) > 0
for row in range(4):
    for column in range(4):
        assert sum(inverse[row][a] * material_derivative[a][column] for a in range(4)) == (row == column)

gradient = (Q(2, 5), Q(-3, 7), Q(4, 9), Q(1, 2))
test, volume = Q(7, 11), Q(5, 4)
matter_source = test * jacobian / volume
reference_sources = tuple(
    -matter_source * sum(inverse[mu][a] * gradient[mu] for mu in range(4))
    for a in range(4)
)
assert any(matter_source * item for item in gradient)
for nu, derivative in enumerate(gradient):
    reference = sum(reference_sources[a] * material_derivative[a][nu] for a in range(4))
    assert reference + matter_source * derivative == 0

print("The exact nonlinear reference derivative cancels all four matter Ward components.")
