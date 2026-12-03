"""Exact rational certificate for the two-level positive spectral-action example."""
from fractions import Fraction as F

# Each internal level has multiplicity nine. Common positive law:
# (delta_1 + 8192 delta_8)/8193. Suppress 9/8193 and spin factors.
TIMES = ((1, 1), (8, 8192))
LEVELS = ((F(1, 2), 1), (F(1, 4), 256))  # exp(-B), Y*Y


def moments(x):
    """Return v, k, -v', -k', v'', k'' at x = exp(-s)."""
    v = k = a = c = vv = kk = F(0)
    for t, weight in TIMES:
        for heat_mass, slope in LEVELS:
            z = weight * (heat_mass * x**slope)**t
            v += z / t**2
            k += z / t
            a += z * slope / t
            c += z * slope
            vv += z * slope**2
            kk += z * t * slope**2
    return v, k, a, c, vv, kk


def numerator(m):
    v, k, a, c, _, _ = m
    return 2 * v * c - k * a


def verify():
    if not __debug__:
        raise SystemExit("Run without Python optimization to check the certificate.")

    origin = moments(F(1))
    assert origin[:4] == (F(641, 512), F(305, 64), F(145, 2), F(257, 2))
    assert numerator(origin) == -F(12163, 512)

    # The interval runs forward in s as x decreases.
    hi = F(255, 256)
    lo = F(1019, 1024)
    left = moments(hi)
    right = moments(lo)
    assert -7 < numerator(left) < -6
    assert 4 < numerator(right) < 5

    # N' = k v'' - 2 v k'' - a c. Each moment decreases in s,
    # hence endpoint products bound the derivative over the whole interval.
    v_hi, k_hi, a_hi, c_hi, _, kk_hi = left
    v_lo, k_lo, _, _, vv_lo, _ = right
    lower = k_lo * vv_lo - 2 * v_hi * kk_hi - a_hi * c_hi
    assert lower > 5700

    # v and k decrease across the bracket. Use opposite endpoints for
    # the numerator and denominator to bound both vacuum ratios.
    curvature_factor = 24 * max(t for t, _ in TIMES)
    lambda_factor = F(18 * sum(weight for _, weight in TIMES), 9)
    assert 45 < curvature_factor * v_lo / k_hi
    assert curvature_factor * v_hi / k_lo < 47
    assert 862 < lambda_factor * v_lo / k_hi**2
    assert lambda_factor * v_hi / k_lo**2 < 904

    assert numerator(moments(F(1, 2))) > 0
    print("N(0) = -12163/512")
    print("N(log(256/255)) in (-7, -6)")
    print("N(log(1024/1019)) in (4, 5)")
    print("N'(s) > 5700 throughout the bracket")
    print("N(log(2)) > 0. Strict nondegenerate interior minimum certified.")
    print("45 < R*t_max < 47 and 862 < Lambda*G/pi < 904 at the minimum")


if __name__ == "__main__":
    verify()
