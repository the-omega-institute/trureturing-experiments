from fractions import Fraction as Q


mass, weight = Q(4, 3), Q(18, 25)
for k in (Q(1, 10), Q(1), Q(4)):
    y = mass * k**2 / weight
    x = y / 2
    transverse = weight * x / (1 + x)
    assert 1 / transverse == 1 / weight + 2 / (mass * k**2)

    longitudinal_zeta = mass * (12 + 8*y) / (1 + 2*y)
    determinant = 8 * weight * mass * y / (1 + 2*y)
    assert longitudinal_zeta / determinant == 1 / weight + Q(3, 2) / (mass * k**2)

    clock = weight * y / (1 + y)
    assert 1 / clock == 1 / weight + 1 / (mass * k**2)

# Multiply the off-contact kernel by 16π M_P² r.
radial = (Q(3, 5), Q(4, 5), 0)
for i in range(3):
    for j in range(3):
        delta = int(i == j)
        assert 8 * delta - (delta - radial[i] * radial[j]) == 7 * delta + radial[i] * radial[j]
assert 7 + radial[0]**2 == Q(184, 25) > 0

print("Exact transverse and longitudinal rod inverse coefficients: 2 and 3/2.")
print("Off-contact rod commutator tensor: (7 I + rhat rhat^T)/(16 π M_P² r).")
