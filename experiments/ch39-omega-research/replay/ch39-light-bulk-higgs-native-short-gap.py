"""Finite rational certificate for the sharp-threshold bulk Higgs bound."""
from fractions import Fraction as F
from itertools import product


def atan_sum(x, terms):
    return sum((-1)**k * x**(2*k+1) / (2*k+1) for k in range(terms))


def exp_partial(x, degree):
    total = term = F(1)
    for k in range(1, degree+1):
        term = term * x / k
        total += term
    return total


def certify():
    # Machin's identity. Alternate truncations give a strict lower bound.
    pi_lo = 16 * atan_sum(F(1, 5), 10) - 4 * atan_sum(F(1, 239), 3)
    assert pi_lo > F("3.1415926")
    log_energy = F("27.631022")
    log_mass = F("0.12221764")
    assert exp_partial(log_energy, 100) > 10**12
    assert exp_partial(log_mass, 9) > F(113, 100)
    log_ql = F(4 * 130, 3 * 1000)  # log(1+x) <= x

    g = tuple(map(F, ("0.467453", "0.63811", "1.0583")))
    width = tuple(map(F, ("0.000027", "0.00003", "0.0030")))
    w = tuple(map(F, ("23/6", "-111/10", "109/15")))
    sm = tuple(map(F, ("41/10", "-19/6", "-7")))
    assert sum(w) == sum(u*v for u, v in zip(w, sm)) == 0
    box = [tuple(c + s*h for c, s, h in zip(g, signs, width))
           for signs in product((-1, 1), repeat=3)]
    corner_coefficient = min(-4 * sum(u/v**2 for u, v in zip(w, corner)) for corner in box)
    required = pi_lo * corner_coefficient
    assert required > F("40.06000")

    # (6Y, dim_color, dim_weak); all nontrivial factors are fundamental.
    matter = ((1, 3, 2), (-4, 3, 1), (2, 3, 1), (-3, 1, 2), (6, 1, 1))
    weights = []
    for charge, color, weak in matter:
        traces = (F(3, 5) * color * weak * F(charge, 6)**2,
                  F(color, 2) if weak == 2 else F(0),
                  F(weak, 2) if color == 3 else F(0))
        weights.append(sum(x*y for x, y in zip(w, traces)))
    q, u, d, l, e = weights
    assert weights == [F(-9), F(67, 10), F(22, 5), F(-22, 5), F(23, 10)]
    net = q + u + d
    error = u + d + e
    assert net == -l-e == F(21, 10) and error == F(134, 10)

    # A half-integer spin difference can lower the original L gap to 1/6.
    # Use |residual| <= 130/M and square to compare to sqrt(2)/10.
    residual = F(130, 10**16)
    gap = F(1, 6) - F(5, 3)*residual
    assert gap > 0 and gap**2 > F(2, 100)
    for k, half_spin in product((1, 2), (-1, 0, 1)):
        angle = -F(5*k, 3) + F(half_spin, 2)
        assert abs(angle - round(angle)) >= F(1, 6)

    prefactor = 2 / (3*pi_lo)
    trivial_class = 3 * prefactor * (net*log_ql + error*log_mass)
    other_classes = prefactor * (2*net*log_energy + 3*error*log_mass)
    bound = max(trivial_class, other_classes)
    weight_norm = sum(x for x in w if x > 0)
    spread = (required-bound)/weight_norm
    assert trivial_class < F("1.28") and other_classes < F("25.66924")
    assert weight_norm == F("11.1") and spread > F("1.29646")
    print("Required projection gain > 40.06000")
    print("Projection gain < 1.28 for k = 0 mod 3 and < 25.66924 otherwise")
    print("Inverse-coupling spread > 1.29646 for every phase and common spin structure")


if __name__ == "__main__":
    certify()
