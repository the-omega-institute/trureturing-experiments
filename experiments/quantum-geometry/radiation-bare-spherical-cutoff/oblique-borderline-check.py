"""Replay the algebra and rational coefficients in oblique-borderline.md."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Use python3 -IB to enable assertions.")


def charge(inverse_s):
    s = F(1, inverse_s)
    conic = 3 * s**2 / 4
    L = (1 + conic) / (1 - conic)
    J = 2 * s / (1 - conic)
    nu = 1 / L
    ell = F(2, 3) * (1 - nu)
    assert L**2 == 1 + F(3, 4) * J**2
    assert ell == J**2 / (2 * L * (L + 1))
    assert 0 < ell == 4 * s**2 / (4 + 3 * s**2) <= F(1, 12)
    return J, nu, ell


a = F(1, 4)
ell_max = F(1, 12)
alpha_max = ell_max / (1 - ell_max / 2)
assert alpha_max == F(2, 23)
assert alpha_max - 1 + a == -F(61, 92)
assert F(2, 3) / ell_max == 8 and 8 * (a - 1) == -6
assert (1 + F(3, 4) * F(1, 4))**3 == F(19, 16)**3 < 2
assert 1 - 2 * a == F(1, 2)

for j in (2, 3, 4, 11):
    R = j**4
    J, nu, ell = charge(j**2)
    q_star = a * nu / ell
    assert J == F(8 * j**2, 4 * R - 3)
    assert ell == F(4, 4 * R + 3)
    assert nu / ell == R - F(3, 4)
    assert q_star == F(R, 4) - F(3, 16) > 1
    assert R > 2 and R**q_star.numerator > 2**q_star.denominator
    assert a - q_star * ell / nu == 0
    assert a - (q_star - 1) * ell / nu == 1 / (R - F(3, 4))
    assert a - (q_star + 1) * ell / nu == -1 / (R - F(3, 4))
    assert (ell * R)**-1 == 1 + F(3, 4 * R)

for j in (3, 4, 11):
    R = j**(4 * j)
    _, nu, ell = charge(j**(2 * j + 1))
    q_star = a * nu / ell
    q = (nu / ell) * (a - F(1, 2 * j))
    assert 0 < q < q_star
    assert q / q_star == 1 - F(2, j)
    assert (a - q * ell / nu) * 4 * j == 2
    assert (ell * R * j**2)**-1 == 1 + F(3, 4 * R * j**2)

# At z=1, W(z)^2=2. Denominators involving sqrt(2) stay symbolic.
lambda_zero = 1 / F(3, 2)**2
w_center = F(1, 2)
W_squared = 1 + 1**2
assert lambda_zero == F(4, 9)
assert w_center == F(1, W_squared)
assert W_squared == 2 and 4 * W_squared == 8
assert (1 + F(4, 3)) / 4 == F(7, 12)
assert lambda_zero / 2 == F(2, 9)
assert lambda_zero * (1 - w_center / 2) / 2 == F(1, 6)
assert lambda_zero / 8 == F(1, 18)
print("PASS balance powers, exact boundary bounds, and rational witnesses")
print("PASS finite Hankel and divergent-argument normalization coefficients")
