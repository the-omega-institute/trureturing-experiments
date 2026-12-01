#!/usr/bin/env python3
"""Exact rational certificate for the three short dual pairs and sharp thresholds."""

from fractions import Fraction as F


MU0 = 10**3
COUPLINGS = tuple(map(F, ("0.467453", "0.63811", "1.0583")))
SM_B = (F(41, 10), F(-19, 6), F(-7))
# Label, 6Y, flavor sign, weak dimension, color dimension.
FIELDS = (
    ("Q", 1, 1, 2, 3),
    ("U", -4, -1, 1, 3),
    ("D", 2, -1, 1, 3),
    ("L", -3, 1, 2, 1),
    ("E", 6, -1, 1, 1),
)
DX = (F(18, 10**16), F(22, 10**16))
DY = (F(-2, 10**16), F(2, 10**16))
D_SHIFT = (DX[0] - DY[1], DX[1] - DY[0])
DELTA = tuple(3 * value for value in D_SHIFT)
SQRT2 = (F("1.414213562373095"), F("1.414213562373096"))
REFERENCE_INTERVALS = (
    (25, ("129.4959196877", "129.4959196878"),
     ("12663112291.98", "12663112292.00")),
    (26, ("124.5586378842", "124.5586378844"),
     ("12665753268.28", "12665753268.30")),
    (27, ("119.9825188296", "119.9825188298"),
     ("12668105386.81", "12668105386.83")),
)


def linear_bounds(*terms):
    lower, upper = F(0), F(0)
    for coefficient, (lo, hi) in terms:
        left, right = coefficient * lo, coefficient * hi
        lower += min(left, right)
        upper += max(left, right)
    return lower, upper


def atan_bounds(x, terms=24):
    partial = sum((-1)**k * x**(2*k+1) / (2*k+1) for k in range(terms))
    following = partial + (-1)**terms * x**(2*terms+1) / (2*terms+1)
    return min(partial, following), max(partial, following)


def unit_log_bounds(value, terms=30):
    """Bound log(value) for 1 <= value <= 2 by its positive atanh series."""
    assert 1 <= value <= 2
    ratio = (value - 1) / (value + 1)
    partial = 2 * sum(ratio**(2*k+1) / (2*k+1) for k in range(terms))
    tail = 2 * ratio**(2*terms+1) / ((2*terms+1) * (1-ratio**2))
    return partial, partial + tail


def log_bounds(value):
    assert value > 0
    power = 0
    while value < 1:
        value *= 2
        power -= 1
    while value > 2:
        value /= 2
        power += 1
    return linear_bounds((1, unit_log_bounds(value)), (power, unit_log_bounds(F(2))))


def distance_to_integer(value):
    remainder = value % 1
    return min(remainder, 1 - remainder)


def check_phase_box(winding, pi_upper):
    assert DELTA == (F(48, 10**16), F(72, 10**16))
    assert (DX[1] - DX[0]) * (DY[1] - DY[0]) == F(16, 10**32)
    assert SQRT2[0]**2 < 2 < SQRT2[1]**2
    assert pi_upper**2 < 12  # (m/M)^2 >= sqrt(3)/pi > 1/2 on positive magnetic levels
    max_delta = DELTA[1]

    # E_v = 2(a-b/2)^2 + b^2/6; chi vanishes on the long line.
    long_error = max(map(abs, DY))
    assert distance_to_integer(F(2, 3)) - long_error > F(1, 4)
    assert F(1, 4)**2 / 6 > F(1, 100)
    assert distance_to_integer(F(4, 3)) / 2 - long_error > F(1, 7)

    additions = {}
    for name, charge, flavor, _, _ in FIELDS:
        parent_second = F(flavor, 6) - F(charge, 3)
        parent_error = long_error + abs(charge) * D_SHIFT[1]
        assert distance_to_integer(2 * parent_second) / 2 - parent_error > F(1, 7)

        slopes = []
        for orientation in (1, -1):
            # Angle along (1,-1) is center * (1 + delta).
            center = orientation * flavor * winding + F(charge, 3)
            error = abs(center) * max_delta
            if name in ("L", "E"):
                assert center.denominator == 1 and abs(center) > 0
                assert error < F(1, 10)
                slopes.append(abs(center))
            else:
                assert distance_to_integer(2 * center) / 2 - error > F(1, 7)
        if slopes:
            additions[name] = tuple(sorted(slopes))

    assert additions == {"L": (winding - 1, winding + 1), "E": (winding - 2, winding + 2)}
    # G_u >= I and G_0^{-1} >= I. Both give the Euclidean length along (1,-1).
    # Every other momentum differs from the nearest integer vector by length >= 1.
    residual_upper = SQRT2[1] * max_delta * (winding + 2)
    assert residual_upper < F(1, 2) < 1 - F(1, 10)
    return additions


def check_flux_and_stress():
    # Coordinates 12,13,14,23,24,34.
    u = (1, 0, 0, 0, 0, 0)
    v = (0, 1, -1, 1, -1, 3)
    w = tuple(-a - b for a, b in zip(u, v))
    fluxes = (u, v, w) + (u, tuple(-a for a in u)) * 3
    assert len(fluxes) == 9 and tuple(map(sum, zip(*fluxes))) == (0,) * 6
    pfaffians = tuple(a*f - b*e + c*d for a, b, c, d, e, f in fluxes)
    assert pfaffians == (0, 0, 3) + (0,) * 6
    # Each row holds the x,y coefficients of one of the four flat components.
    parent = ((0, 0), (0, 0), (1, 0), (0, 1))
    long = ((1, 0), (0, 0), (-3, 1), (0, 0))
    full = tuple(tuple(-a-b for a, b in zip(p, q)) for p, q in zip(parent, long))
    for winding, _, _ in REFERENCE_INTERVALS:
        k = 3 * winding
        positive = ((0, 0), (0, 0), (k, -k), (-k, k))
        negative = tuple(tuple(-a for a in row) for row in positive)
        flats = (parent, long, full) + (positive, negative) * 3
        assert all(tuple(map(sum, zip(*component))) == (0, 0) for component in zip(*flats))
    zero_faces = []
    for a, b, c, d, e, f in fluxes:
        faces = (a, b, c, d, e, f, -a-b-c, a-d-e, b+d-f, c+e+f)
        assert max(map(abs, faces)) < 169
        zero_faces.append(faces.count(0))
    assert zero_faces == [7, 3, 0] + [7] * 6
    weights = [149 + count**2 for count in zero_faces]
    stress = (1, -5, -4) + (1,) * 6
    assert sum(a*b for a, b in zip(weights, stress)) == 0
    assert sum((1 + 2*count**2)*factor for count, factor in zip(zero_faces, stress)) == 594


def differences(values):
    first, second, third = values
    return first - second, second - third


def check_crossing(pi_bounds, masses, higgs_bounds, crossing_bounds):
    pi_lo, pi_hi = pi_bounds
    pi_square = (pi_lo**2, pi_hi**2)
    dirac = {}
    for name, charge, _, weak, color in FIELDS:
        dirac[name] = (F(charge**2 * weak * color, 45),
                       F(2 * color, 3) if weak == 2 else F(0),
                       F(2 * weak, 3) if color == 3 else F(0))
    assert dirac["L"] == (F(2, 5), F(2, 3), F(0))
    assert dirac["E"] == (F(4, 5), F(0), F(0))

    # Each sign occurs on three lines. W_f = 6(t-s) - 3 log(product of mass ratios).
    sums = tuple(6*(left + right) for left, right in zip(dirac["L"], dirac["E"]))
    slope = differences(tuple(sm + extra for sm, extra in zip(SM_B, sums)))
    mass_slope = tuple(-value for value in differences(sums))
    a, c = slope
    b, d = mass_slope
    determinant = a*d - b*c
    assert (a, b, c, d, determinant) == (F(157, 15), F(-16, 5), F(47, 6), F(-4), F(-84, 5))
    inputs = differences(tuple(1/g**2 for g in COUPLINGS))
    log_products = {name: log_bounds(F(pair[0]*pair[1])) for name, pair in masses.items()}
    l_projected, e_projected = differences(dirac["L"]), differences(dirac["E"])
    rhs = tuple(linear_bounds((8*input_diff, pi_square), (3*left, log_products["L"]),
                              (3*right, log_products["E"]))
                for input_diff, left, right in zip(inputs, l_projected, e_projected))
    t = linear_bounds((d/determinant, rhs[0]), (-b/determinant, rhs[1]))
    s = linear_bounds((-c/determinant, rhs[0]), (a/determinant, rhs[1]))

    h_lo, h_hi = map(F, higgs_bounds)
    mu_lo, mu_hi = map(F, crossing_bounds)
    assert log_bounds(h_lo/MU0)[1] < s[0] <= s[1] < log_bounds(h_hi/MU0)[0]
    assert log_bounds(mu_lo/MU0)[1] < t[0] <= t[1] < log_bounds(mu_hi/MU0)[0]
    ratios = tuple(ratio for pair in masses.values() for ratio in pair)
    assert 0 < h_lo < h_hi <= 130
    assert MU0 < h_lo * min(ratios) <= h_hi * max(ratios) < mu_lo < mu_hi < 10**15
    kk_lo = h_lo / (SQRT2[1] * DELTA[1])
    kk_hi = h_hi / (SQRT2[0] * DELTA[0])
    assert 10**16 < kk_lo <= kk_hi < 3 * 10**16
    inverse_g3 = 1/COUPLINGS[2]**2
    a3_lo = 4*pi_lo*inverse_g3 + 7*t[0]/(2*pi_hi)
    a3_hi = 4*pi_hi*inverse_g3 + 7*t[1]/(2*pi_lo)
    assert F("29.43") < a3_lo <= a3_hi < F("29.45")
    return kk_lo, kk_hi, a3_lo, a3_hi


def main():
    if not __debug__:
        raise SystemExit("Run without Python optimization to execute the certificate")
    pi_bounds = linear_bounds((16, atan_bounds(F(1, 5))), (-4, atan_bounds(F(1, 239))))
    assert F(3) < pi_bounds[0] <= pi_bounds[1] < F(22, 7)
    check_flux_and_stress()
    for winding, h, mu in REFERENCE_INTERVALS:
        masses = check_phase_box(winding, pi_bounds[1])
        kk_lo, kk_hi, a3_lo, a3_hi = check_crossing(pi_bounds, masses, h, mu)
        if winding == 26:
            assert F("1.22") * 10**16 < kk_lo <= kk_hi < F("1.84") * 10**16
            assert F("29.44018") < a3_lo <= a3_hi < F("29.44019")
        print(f"winding {winding}: h in ({h[0]}, {h[1]}) GeV, mu in ({mu[0]}, {mu[1]}) GeV")
    print("box area = 16/10^32; all unlisted positive layers > M_KK/10 > 10^15 GeV")
    print("rank 9; traceless flux and flat lift; index 3; Wilson stress cancels")
    print("certified: winding 26 has 1.22e16 < M_KK < 1.84e16 GeV, 29.44018 < A_* < 29.44019")


if __name__ == "__main__":
    main()
