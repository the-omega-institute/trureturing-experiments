"""Exact sharp-cone and determinant checks for the drifting native readout."""

from fractions import Fraction as F
from itertools import product


def carrier_means(atoms):
    mean = tuple(sum(weight * overlap[j] for weight, _, overlap in atoms) for j in range(2))
    polarized = tuple(sum(weight * p * overlap[j] for weight, p, overlap in atoms)
                      for j in range(2))
    return mean, polarized


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cone_bound(atoms, root_ratio, tau):
    mean, weighted = carrier_means(atoms)
    margin = 1 - (tau * (root_ratio - 1) / (root_ratio + 1)) ** 2
    return dot(mean, weighted), mean[0] * weighted[0] * margin


def sign(x):
    return (x > 0) - (x < 0)


for root_ratio, factor in product((F(3, 2), F(2), F(4)), (F(1, 2), F(1), F(3, 2))):
    p_upper = F(1)
    p_lower = 1 / (root_ratio ** 2)
    tau = factor * (root_ratio + 1) / (root_ratio - 1)
    real_coordinate = 1 / (1 + tau)
    sharp_atoms = ((root_ratio / (1 + root_ratio), p_lower,
                    (real_coordinate, real_coordinate * tau)),
                   (1 / (1 + root_ratio), p_upper,
                    (real_coordinate, -real_coordinate * tau)))
    actual, bound = cone_bound(sharp_atoms, root_ratio, tau)
    assert actual == bound and sign(actual) == sign(1 - factor)
print("PASS: sharp two-edge witnesses preserve, erase and reverse orientation across the cone threshold.")


cases = 0
for root_ratio, tau, weight, first_slope, second_slope, p_signs in product(
    (F(1), F(3, 2), F(2), F(4)),
    (F(0), F(1, 2), F(2), F(4)),
    (F(1, 4), F(1, 2), F(3, 4)),
    (-1, F(-1, 2), F(1, 2), 1),
    (-1, 0, 1),
    ((0, 0), (0, 1), (1, 0), (1, 1)),
):
    # The real coordinates differ, so the X-weighted masses differ from the shot masses.
    polarizations = (1 / root_ratio ** 2, F(1))
    real_a = 1 / (1 + tau)
    real_b = real_a / 2
    atoms = ((weight, polarizations[p_signs[0]], (real_a, real_a * tau * first_slope)),
             (1 - weight, polarizations[p_signs[1]], (real_b, real_b * tau * second_slope)))
    actual, bound = cone_bound(atoms, root_ratio, tau)
    assert actual >= bound
    mu, nu = carrier_means(atoms)
    phase = (F(3, 5), -F(4, 5))
    a = ((mu[0] * phase[0] - mu[1] * phase[1]) / 2,
         (nu[0] * phase[1] + nu[1] * phase[0]) / 2)
    b = (mu[0] / 2, nu[1] / 2)
    assert b[0] * a[1] - b[1] * a[0] == actual * phase[1] / 4
    cases += 1
print(f"PASS: {cases} exact correlated shot mixtures satisfy the cone and determinant identities.")
