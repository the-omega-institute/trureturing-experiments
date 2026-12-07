from fractions import Fraction as Q


def check_aligned_slice(scale):
    planck_sq = weight = acceleration = coupling = Q(1)
    strain_modulus, expansion = Q(1, 2), Q(1, 4)
    expansion_scale = Q(1, 2)
    gradient = 1 / scale
    inverse_square = gradient**2
    strain = inverse_square - 1
    hubble = expansion_scale * strain
    hubble_derivative = -2 * expansion_scale**2 * inverse_square * strain
    rods_density = 3 * weight * strain_modulus * strain**2 / 8
    rods_enthalpy = weight * strain_modulus * inverse_square * strain / 2
    assert 3 * planck_sq * expansion * hubble**2 == rods_density
    assert -2 * planck_sq * expansion * hubble_derivative == rods_enthalpy

    # In variables (rod velocity, aether velocity), before solving the shift.
    metric = (weight, coupling * gradient, planck_sq * acceleration)
    determinant = metric[0] * metric[2] - metric[1] ** 2
    reduced_aether_coefficient = planck_sq * acceleration * (1 - inverse_square)
    assert determinant == weight * reduced_aether_coefficient
    physical_momentum = Q(1)
    shift_hessian = planck_sq * physical_momentum**2 / 2 + weight * inverse_square
    reduced_rod_coefficient = weight * planck_sq * physical_momentum**2 / (2 * shift_hessian)
    reduced_determinant = reduced_rod_coefficient * reduced_aether_coefficient
    assert determinant < 0 and reduced_determinant < 0
    return hubble, reduced_determinant


def main():
    hubble, determinant = check_aligned_slice(Q(9, 10))
    assert (hubble, determinant) == (Q(19, 162), Q(-19, 281))
    for numerator in (4, 16, 256, 4096):
        scale = 1 - 1 / Q(numerator)
        hubble, determinant = check_aligned_slice(scale)
        print(f"b={scale}  H={hubble}  reduced transverse kinetic determinant at physical momentum 1={determinant}")


if __name__ == "__main__":
    main()
