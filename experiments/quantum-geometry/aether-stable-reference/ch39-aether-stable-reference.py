from fractions import Fraction as Q


planck_mass2, eta = Q(1), Q(18, 25)
delta, c1, c2 = Q(1), Q(3, 5), Q(-2)
a, clock_speed2 = Q(1, 2), Q(1, 8)
scalar_speed2 = c2 * (2 - delta) / (delta * (2 + 3 * c2))
assert scalar_speed2 == Q(1, 2)
assert c1 / delta == Q(3, 5)

for wave in (Q(1, 20), Q(1), Q(5), Q(21)):
    y = planck_mass2 * wave**2 / eta
    H = eta - planck_mass2 * c2 * wave**2
    J = eta + planck_mass2 * delta * wave**2
    Z = planck_mass2 * (2 + 3 * c2) * wave
    assert H > eta and J > eta
    Kzz = -planck_mass2 * (6 + 9 * c2) - Z**2 / H
    Kxx = eta * (1 - eta / H)
    Kzx = Z * eta / H
    det_K = Kzz * Kxx - Kzx**2
    assert det_K == 8 * eta * planck_mass2**2 * wave**2 / H > 0
    assert Kxx > 0 and eta * planck_mass2 * delta * wave**2 / J > 0

    potential_complement = 2*a - 2*y + 4*y**2/(1+y)
    assert potential_complement == (1 - y + 2*y**2)/(1+y) > 0
    x = y / 2
    vector_stiffness = clock_speed2 + 2*c1*x - x/(1+x)
    assert vector_stiffness == clock_speed2 + x/5 + x**2/(1+x) > 0

kappa2 = 4 / planck_mass2
tensor_mass2 = eta * a * kappa2 / 4
emitted = Q(4, 5)
transverse2 = Q(13, 16) - (emitted / 2)**2
assert tensor_mass2 == Q(9, 25)
assert tensor_mass2 + emitted**2 == 1
assert transverse2 * -Q(1, 4) == -Q(261, 1600)
assert -emitted - emitted * Q(1, 2) / 2 == -1

print("Positive scalar, vector and tensor quadratic energy at each nonzero wave number.")
print("Flat physical gravity speeds squared 1, 3/5, 1/2. The massive tensor shell persists.")
