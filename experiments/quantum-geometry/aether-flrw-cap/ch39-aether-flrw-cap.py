from fractions import Fraction as Q


A = Q(1, 2)
D = -2


def reference_stress(scale, charge, weight):
    tau = 1 + charge / (weight * scale**3)
    strain = 1 / scale**2 - 1
    clock_density = weight * (tau**2 - 1) / 2
    clock_pressure = weight * (tau - 1)**2 / 2
    rod_density = 3 * weight * A * strain**2 / 8
    rod_pressure = -rod_density + weight * A * strain / (2 * scale**2)
    return tau, clock_density + rod_density, clock_pressure + rod_pressure


def dust_turning_ratio(scale):
    return (scale - 1) * scale**2 * (scale + 1)**2 / (scale**2 + scale + 1)


def main():
    planck_squared = Q(1)
    weight = Q(1)
    charge = -3 * weight / 4
    tau, reference_density, reference_pressure = reference_stress(Q(1), charge, weight)
    matter_density = -reference_density
    assert (tau, matter_density, reference_pressure) == (Q(1, 4), Q(15, 32), Q(9, 32))
    dust_bounce = -(reference_pressure) / (2 * planck_squared * D)
    doublet_bounce = -(reference_pressure + matter_density) / (2 * planck_squared * D)
    assert dust_bounce == Q(9, 128)
    assert doublet_bounce == Q(3, 16)

    strain_coefficient = 3 * weight * A / 8
    charge_coefficient = charge**2 / (2 * weight)
    recollapse_ratio = charge_coefficient / strain_coefficient
    assert recollapse_ratio == Q(3, 2)
    assert dust_turning_ratio(Q(3, 2)) < recollapse_ratio < dust_turning_ratio(Q(151, 100))

    for inverse_tau in (2, 4, 16, 64):
        tau_target = 1 / Q(inverse_tau)
        charge = weight * (tau_target - 1)
        tau, density, pressure = reference_stress(Q(1), charge, weight)
        assert tau == tau_target
        assert -density == weight * (1 - tau_target**2) / 2 < weight / 2
        assert pressure > 0

    print("Density supremum eta/2 is approached by future-clock bounce data.")
    print("Exact fixture: rho_m=15/32, dust Hdot=9/128, matter doublet Hdot=3/16.")
    print("For the dust fixture, 1.50 < upper turning scale < 1.51.")


if __name__ == "__main__":
    main()
