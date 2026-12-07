from fractions import Fraction as Q


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def cross(left, right):
    return (
        left[1] * right[2] - left[2] * right[1],
        left[2] * right[0] - left[0] * right[2],
        left[0] * right[1] - left[1] * right[0],
    )


def check_flux():
    wave_velocity = (Q(1, 2), Q(-1, 3), 0)
    vector_velocity = (Q(1, 5), Q(1, 4), Q(1, 7))
    wave_normal_gradient = (Q(2, 3), Q(-1, 4), Q(1, 6))
    vector_normal_gradient = (Q(-1, 4), Q(1, 3), 0)
    normal = (0, 0, 1)
    wave_speed_sq = vector_speed_sq = Q(1, 2)
    coupling = Q(1, 4)
    energy = (
        dot(wave_velocity, wave_velocity) + dot(vector_velocity, vector_velocity)
        + wave_speed_sq * dot(wave_normal_gradient, wave_normal_gradient)
        + vector_speed_sq * dot(vector_normal_gradient, vector_normal_gradient)
    ) / 2
    flux = wave_speed_sq * dot(wave_velocity, wave_normal_gradient)
    flux += vector_speed_sq * dot(vector_velocity, vector_normal_gradient)
    flux += coupling * dot(cross(vector_velocity, wave_velocity), normal)
    assert abs(flux) < energy

    # Saturation of the speed-one energy-flux criterion is already seen by
    # orthogonal transverse unit velocities and matching normal gradients.
    wave = (1, 0, 0)
    vector = (0, 1, 0)
    saturated_energy = (2 + wave_speed_sq + vector_speed_sq) / 2
    assert wave_speed_sq + vector_speed_sq + Q(1, 2) * abs(dot(cross(vector, wave), normal)) == saturated_energy


def check_dispersion_and_matching():
    wave_speed_sq = vector_speed_sq = Q(1, 2)
    coupling = Q(1, 4)
    gap = Q(1, 4)
    length_squared = coupling**2 / gap**2
    assert length_squared == 1
    assert coupling**2 < (1 - wave_speed_sq) * (1 - vector_speed_sq)

    # The roots are (17 ± sqrt(33))/32, both strictly inside (0, 1).
    trace = wave_speed_sq + vector_speed_sq + coupling**2
    determinant = wave_speed_sq * vector_speed_sq
    discriminant = trace**2 - 4 * determinant
    assert trace == Q(17, 16) and discriminant == Q(33, 256)
    assert discriminant < trace**2 and discriminant < (2 - trace)**2

    momentum_squared = Q(1, 128)
    frequency_squared = Q(1, 512)
    shift_from_gap = vector_speed_sq * momentum_squared - frequency_squared
    exact = wave_speed_sq * momentum_squared - frequency_squared
    exact -= coupling**2 * frequency_squared * momentum_squared / (gap**2 + shift_from_gap)
    local = wave_speed_sq * momentum_squared - frequency_squared * (
        1 + length_squared * momentum_squared
    )
    remainder = length_squared * frequency_squared * momentum_squared * shift_from_gap / (
        gap**2 + shift_from_gap
    )
    assert exact - local == remainder
    assert abs(shift_from_gap) <= gap**2 / 2
    assert abs(remainder) <= (
        2 * length_squared * frequency_squared * momentum_squared * abs(shift_from_gap) / gap**2
    )


def main():
    check_flux()
    check_dispersion_and_matching()
    print("Exact interior metric-cone roots, flux fixture and low-energy Schur match verified.")


if __name__ == "__main__":
    main()
