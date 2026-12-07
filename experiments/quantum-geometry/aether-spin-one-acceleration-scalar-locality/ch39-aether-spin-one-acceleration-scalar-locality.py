from fractions import Fraction as Q


def main():
    alpha, c2, mixing = Q(1, 2), Q(2, 13), Q(1, 2)
    scalar_inertia = 2 * (2 + 3 * c2) / c2
    assert mixing**2 == 4 / (scalar_inertia * alpha)
    scalar_speed_sq = mixing**2 * (2 - alpha) / 2
    couplings = (Q(1, 2), Q(1, 2))
    masses_sq = (Q(1, 6), Q(1, 6))
    speeds_sq = (Q(1, 4), Q(9, 16))
    budget = sum(coupling**2 / mass for coupling, mass in zip(couplings, masses_sq))
    assert budget == (2 - alpha) / alpha

    psi_time, psi_normal = Q(-2, 5), Q(3, 7)
    vector, vector_time, vector_normal = (Q(2, 3), Q(2, 3)), (Q(1, 2), Q(-1, 5)), (Q(2, 7), Q(3, 8))
    combination = sum(coupling * value for coupling, value in zip(couplings, vector))
    coupled_normal = psi_normal + mixing / scalar_speed_sq * combination
    wave_energy_twice = psi_time**2 + sum(
        velocity**2 + speed * gradient**2
        for velocity, speed, gradient in zip(vector_time, speeds_sq, vector_normal)
    )
    mass_energy = sum(mass * value**2 for mass, value in zip(masses_sq, vector))
    assert combination**2 == budget * mass_energy

    original_energy_twice = wave_energy_twice + mass_energy + combination**2
    original_energy_twice += scalar_speed_sq * psi_normal**2 + 2 * mixing * psi_normal * combination
    completed_energy_twice = wave_energy_twice + scalar_speed_sq * coupled_normal**2
    completed_energy_twice += mass_energy - combination**2 / budget
    assert completed_energy_twice == original_energy_twice > 0

    flux = -scalar_speed_sq * psi_time * coupled_normal
    flux -= sum(speed * velocity * gradient
                for speed, velocity, gradient in zip(speeds_sq, vector_time, vector_normal))
    maximum_speed = Q(3, 4)
    assert maximum_speed**2 > scalar_speed_sq
    assert 2 * abs(flux) <= maximum_speed * completed_energy_twice
    print("Exact critical scalar energy, completed mass and submetric flux fixture verified.")


if __name__ == "__main__":
    main()
