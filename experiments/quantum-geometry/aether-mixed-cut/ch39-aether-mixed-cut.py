from fractions import Fraction as Q


r2 = Q(13, 16)
C0, C1 = Q(1, 4), Q(3, 4)
mass = (
    (Q(5, 2) - r2 * C0, Q(3, 2)),
    (Q(3, 2), Q(5, 2) - r2 * C1),
)
assert mass == ((Q(147, 64), Q(96, 64)), (Q(96, 64), Q(121, 64)))
assert mass[0][0] * mass[1][1] - mass[0][1]**2 > 0
energyH, energyL = Q(2), Q(1)
mixed = (C0 - C1) / 2
diagonal = (C0 + C1) / 2
commutator = mass[0][1] * (C1 - C0)
assert energyH + energyL == 3
assert abs(mixed) * (energyH**2 - energyL**2) == commutator == Q(3, 4)
energy_derivative_over_r = diagonal / energyH + diagonal / energyL
assert energy_derivative_over_r == Q(3, 4)
coefficient_over_r5 = mixed**2 / (30 * energyH * energyL * energy_derivative_over_r)
assert coefficient_over_r5 == Q(1, 720)
assert coefficient_over_r5 * r2**2 / 4 == Q(169, 737280)

print("Mixed cut at energy 3: 169 sqrt(13) kappa²/(737280 pi).")
