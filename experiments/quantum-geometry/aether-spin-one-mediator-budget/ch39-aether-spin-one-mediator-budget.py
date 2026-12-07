from fractions import Fraction as Q


def budget(couplings, speed_squared):
    return sum(coupling**2 / (1 - speed) for coupling, speed in zip(couplings, speed_squared))


def principal_inverse(y, wave_speed_squared, couplings, speed_squared):
    return y - wave_speed_squared - y * sum(
        coupling**2 / (y - speed) for coupling, speed in zip(couplings, speed_squared)
    )


def check():
    wave_speed_squared = Q(1, 2)
    speed_squared = (Q(1, 2), Q(7, 8))
    mass_squared = (Q(1, 4), Q(9, 16))
    couplings = (Q(3, 10), Q(1, 5))
    assert budget(couplings, speed_squared) == 1 - wave_speed_squared
    assert principal_inverse(Q(1), wave_speed_squared, couplings, speed_squared) == 0

    # Choose dot A along +x, dot X_j along +y, and all normal
    # derivatives opposite their own velocities. The flux is along +z.
    vectors = tuple(coupling / (1 - speed) for coupling, speed in zip(couplings, speed_squared))
    energy = (1 + wave_speed_squared + sum(
        (1 + speed) * b**2 for speed, b in zip(speed_squared, vectors)
    )) / 2
    flux = wave_speed_squared + sum(
        speed * b**2 + coupling * b
        for speed, coupling, b in zip(speed_squared, couplings, vectors)
    )
    assert flux == energy

    larger = (couplings[0], Q(1, 4))
    assert budget(larger, speed_squared) > 1 - wave_speed_squared
    assert principal_inverse(Q(1), wave_speed_squared, larger, speed_squared) < 0
    assert principal_inverse(Q(2), wave_speed_squared, larger, speed_squared) > 0

    efficiencies = [(1 - speed) / mass for speed, mass in zip(speed_squared, mass_squared)]
    ceiling = (1 - wave_speed_squared) * max(efficiencies)
    inertia = sum(coupling**2 / mass for coupling, mass in zip(couplings, mass_squared))
    assert 0 < inertia < ceiling
    one_coupling = (Q(1, 2), Q(0))
    assert budget(one_coupling, speed_squared) == 1 - wave_speed_squared
    assert sum(coupling**2 / mass for coupling, mass in zip(one_coupling, mass_squared)) == ceiling


if __name__ == "__main__":
    check()
    print("Exact two-vector cone boundary, supermetric bracket, flux and inertia ceiling verified.")
