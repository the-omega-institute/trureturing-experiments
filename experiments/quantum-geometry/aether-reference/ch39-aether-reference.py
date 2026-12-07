from fractions import Fraction as Q


rod_parameter, clock_speed2 = Q(1, 2), Q(1, 8)
reference_gravity_scale = Q(72, 25)
tensor_mass2 = reference_gravity_scale * rod_parameter / 4
assert (clock_speed2, rod_parameter / 2, rod_parameter) == (Q(1, 8), Q(1, 4), Q(1, 2))
assert tensor_mass2 == Q(9, 25)

# A rational unit direction. The strain energy distinguishes its transverse and longitudinal rods.
axis = (Q(0), Q(3, 5), Q(4, 5))
transverse = (Q(0), Q(-4, 5), Q(3, 5))
for vector, expected in ((axis, rod_parameter), (transverse, rod_parameter / 2)):
    strain_norm2 = sum(
        (axis[i] * vector[j] + axis[j] * vector[i])**2
        for i in range(3)
        for j in range(3)
    )
    assert rod_parameter * strain_norm2 / 4 == expected

heavy, light = Q(2), Q(1)
radius2, emitted = Q(13, 16), Q(4, 5)
matter_z = emitted / 2
transverse2 = radius2 - matter_z**2
assert transverse2 == Q(261, 400) > 0
assert emitted**2 + tensor_mass2 == (heavy - light)**2
mixed_gradient, light_gradient = Q(-1, 4), Q(1, 2)
assert mixed_gradient * transverse2 == -Q(261, 1600)
assert -matter_z * light_gradient / light - emitted / (heavy - light) == -1

print("Reference squared speeds: 1/8 clock, 1/4 transverse rods, 1/2 longitudinal rods.")
print("Tensor mass squared: 9/25. The massive emission shell has radial slope -1.")


# Shift-eliminated transverse vector stiffness.
def stiffness(clock, x):
    return clock + x / 2 - x / (1 + x)


x = Q(2, 5)
stable = stiffness(clock_speed2, x)
unstable = stiffness(Q(1, 16), x)
assert 8 * (1 + x) * stable == 4 * (x - Q(3, 8))**2 + Q(7, 16) > 0
assert unstable == -Q(13, 560)
print("Vector stiffness is positive at s²=1/8; s²=1/16 has a finite-wave-number instability.")
