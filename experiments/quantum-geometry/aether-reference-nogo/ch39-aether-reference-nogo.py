from fractions import Fraction as Q


def scalar_kinetic_determinant(planck_mass2, rod_kinetic, c2, k):
    shift = rod_kinetic - planck_mass2 * c2 * k**2
    mixing = planck_mass2 * (2 + 3 * c2) * k
    zz = -planck_mass2 * (6 + 9 * c2) - mixing**2 / shift
    xx = rod_kinetic * (1 - rod_kinetic / shift)
    zx = rod_kinetic * mixing / shift
    direct = zz * xx - zx**2
    reduced = -rod_kinetic * planck_mass2**2 * (4 + 6 * c2) * k**2 / shift
    assert direct == reduced
    return direct


mass, rod, k = Q(4, 3), Q(5, 7), Q(1, 8)
for c2 in (Q(-1, 2), Q(0), Q(1, 4), Q(3, 5)):
    assert 2 + 3 * c2 > 0
    assert scalar_kinetic_determinant(mass, rod, c2, k) < 0
assert scalar_kinetic_determinant(mass, rod, Q(-2, 3), k) == 0
assert scalar_kinetic_determinant(mass, rod, Q(-2), k) > 0

print("Exact shift-eliminated determinant changes sign with the Friedmann denominator.")
