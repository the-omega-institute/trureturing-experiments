#!/usr/bin/env python3
"""Reproduce the interval and analytic cone bounds in Appendix O.2.6.1.

Run with python3 dimer-gap-certificate.py. All comparisons use exact integers
or fractions. Each band is closed. The analytic tail excludes rho = 1.
"""

from fractions import Fraction as F
from itertools import product
from math import ceil, factorial, floor

S = 10**30  # An integer pair (lo, hi) represents [lo/S, hi/S].
COS = (136822548778471459117318515793, 136822548778471459117318515794)
SIN = (990595573453547589710891061437, 990595573453547589710891061438)
ONE = (S, S)
R_LO = F("0.54368901269207636157085597180174798652520329765098")
R_HI = R_LO + F(1, 10**50)
BANDS = (  # rho endpoints, cone boundaries v and w, expected count and depth
    (".35", ".39", (4, 1), (-5, 1), 200, 3),
    (".39", ".48", (5, 2), (-5, 1), 85, 4),
    (".48", ".72", (5, 3), (-5, 1), 38, 4),
    (".72", ".85", (4, 3), (-5, 1), 16, 5),
    (".85", ".92", (5, 4), (-3, 1), 19, 6),
    (".92", ".99999999999999", (1, 2), (-1, 1), 816, 41),
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def series_bounds(term, count):
    """Bracket an alternating series of decreasing magnitudes (even count)."""
    lower = sum((-1)**j * term(j) for j in range(count))
    return lower, lower + term(count)


def check_constants():
    def cubic(r):
        return r**3 + r**2 + r - 1

    def atan_inverse(n):
        return series_bounds(lambda j: F(1, (2*j + 1) * n**(2*j + 1)), 32)

    def sine(x):
        return series_bounds(lambda j: x**(2*j + 1) / factorial(2*j + 1), 16)

    require(cubic(R_LO) < 0 < cubic(R_HI), "root bracket")
    a, b = atan_inverse(5), atan_inverse(239)
    pi_lo, pi_hi = 16*a[0] - 4*b[1], 16*a[1] - 4*b[0]
    x_lo, x_hi = pi_lo*(R_LO - F(1, 2)), pi_hi*(R_HI - F(1, 2))
    require(0 < x_lo < x_hi < F(1, 5), "sine monotonicity range")
    require(COS[0] < S*sine(x_lo)[0] < S*sine(x_hi)[1] < COS[1], "cos(theta)")
    require(SIN[0]**2 + COS[1]**2 < S*S < SIN[1]**2 + COS[0]**2, "sin(theta)")
    require(F(".13") < F(COS[0], SIN[1]) <= F(COS[1], SIN[0]) < F(".14"), "cot(theta)")
    return pi_hi


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def scale(k, x):
    lo, hi = k*x[0], k*x[1]
    return min(lo, hi), max(lo, hi)


def multiply(x, y):
    ends = [a*b for a, b in product(x, y)]
    return min(ends)//S, -((-max(ends))//S)


def divide(x, y):
    require(y[0] > 0, "positive denominator required")
    ends = [F(a*S, b) for a, b in product(x, y)]
    return floor(min(ends)), ceil(max(ends))


def matrix_product(left, right):
    def entry(row, col):
        return add(multiply(row[0], col[0]), multiply(row[1], col[1]))

    return tuple(tuple(entry(row, col) for col in zip(*right)) for row in left)


def inside_cone(matrix, v, w):
    for vector in (v, w):
        x, y = (add(scale(vector[0], a), scale(vector[1], b)) for a, b in matrix)
        left = add(scale(v[0], y), scale(-v[1], x))
        right = add(scale(w[1], x), scale(-w[0], y))
        if min(left[0], right[0]) <= 0:
            return False
    return True


def certified_depth(rho, v, w):
    rho2 = multiply(rho, rho)
    tiles = []
    for t2, sign in ((multiply(rho2, rho2), 1), (rho2, -1), (ONE, -1)):
        lower_left = divide(add(t2, scale(-1, multiply(COS, COS))), SIN)
        tiles.append(((scale(sign, COS), scale(-sign, SIN)),
                      (scale(sign, lower_left), scale(sign, COS))))
    for depth in range(42):
        if all(inside_cone(tile, v, w) for tile in tiles):
            return depth
        if any(max(-lo, hi) > 16*S for tile in tiles for row in tile for lo, hi in row):
            break
        a, b, c = tiles
        tiles = matrix_product(b, a), matrix_product(c, a), a
    return None


def cover_band(lower, upper, v, w):
    require(v[0]*w[1] > v[1]*w[0], "cone orientation")
    stack = [(int(S*F(lower)), int(S*F(upper)))]
    count, deepest = 0, 0
    while stack:
        lo, hi = stack.pop()
        depth = certified_depth((lo, hi), v, w)
        if depth is None:
            mid = (lo + hi)//2
            require(lo < mid < hi and hi-lo > S//10**23, f"unresolved [{lo}/S,{hi}/S]")
            stack.extend(((mid, hi), (lo, mid)))
        else:
            count += 1
            deepest = max(deepest, depth)
    return count, deepest


def complex_product(z, w):
    real = add(multiply(z[0], w[0]), scale(-1, multiply(z[1], w[1])))
    imag = add(multiply(z[0], w[1]), multiply(z[1], w[0]))
    return real, imag


def concatenate(u, v):
    """Compose (length, exp(2i theta length), weighted Fourier sum)."""
    n, phase_u, sum_u = u
    m, phase_v, sum_v = v
    shifted = complex_product(phase_u, sum_v)
    combined = add(sum_u[0], shifted[0]), add(sum_u[1], shifted[1])
    return n + m, complex_product(phase_u, phase_v), combined


def check_fourier():
    phase = complex_product((COS, SIN), (COS, SIN))
    tiles = [(1, phase, (scale(weight, ONE), (0, 0))) for weight in (2, 1, 0)]
    for _ in range(26):
        a, b, c = tiles
        tiles = concatenate(a, b), concatenate(a, c), a
    for name, (length, _, (real, imag)) in zip("ABC", tiles):
        unit = S*length
        require(365*unit < 1000*real[0] <= 1000*real[1] < 367*unit, f"Re D({name}_26)")
        require(-175*unit < 1000*imag[0] <= 1000*imag[1] < -172*unit, f"Im D({name}_26)")
    return tuple(tile[0] for tile in tiles)


def check_tail(pi_hi):
    q = F(".74")
    u_lo, u_hi = (1 - 1/R_LO)/2, (1 - 1/R_HI)/2
    delta0_lo, delta0_hi = 1 - R_HI, 1 - R_LO
    delta1_lo, delta1_hi = 1 - 2*R_HI, 1 - 2*R_LO
    require(R_HI < q*q and u_lo < u_hi < 0 < delta0_lo, "complex root bounds")
    real_error = max(abs(u_lo*delta0_hi - delta1_hi), abs(u_hi*delta0_lo - delta1_lo))
    imag_squared = R_LO - u_lo**2
    require(imag_squared > 0, "imaginary part of the complex root")
    amplitude_squared = delta0_hi**2 + real_error**2 / imag_squared
    require(amplitude_squared < F(".49")**2, "A-tile discrepancy")
    require(F(".49")*(1/q + 1/q**2) < F("1.56"), "B- and C-tile discrepancies")

    lengths = check_fourier()
    for _ in range(26, 42):
        a, b, c = lengths
        lengths = a+b, a+c, a
    contrast = F(1, 10**14)
    xi_max, xi_min = F(1, 500), F(1, 2000)
    require(lengths[0]*contrast/(1-contrast) < xi_max, "depth 42 at the tail boundary")

    phase_error = 4*pi_hi*F(".49")*q**26/(1-q)
    rotation = pi_hi*F("1.56")*q**42
    require(phase_error < F(".01") and rotation < F(".000016"), "deep-tile phase and rotation")
    # Enlarging the depth-26 Fourier box by .01 gives Re > .35 and -.19 < Im < -.16.
    a_max = -F(".35") + F(".14")*F(".19")
    b_max = -F(".16") - F(".13")*F(".35")
    slope = min(-4*a_max - 3*b_max - 5*F(".28"), -2*a_max)
    require(slope > F(".51"), "linear determinant margins")
    norm = 2*(1 + 2*F(".14"))
    exp_bound = 1/(1 - norm*xi_max)  # exp(x) <= 1/(1-x) for 0 <= x < 1
    quadratic = norm**2 * exp_bound/2
    require(quadratic < F("3.31"), "quadratic remainder")
    margin = (slope - 5*quadratic*xi_max)*xi_min - 5*rotation*exp_bound
    mixed_error = 5*((1+rotation)*exp_bound - 1)
    require(margin > 0 and mixed_error < F(".03"), "analytic cone inequalities")
    return phase_error, rotation, margin, mixed_error


def main():
    pi_hi = check_constants()
    total = 0
    for lo, hi, v, w, expected_count, expected_depth in BANDS:
        count, depth = cover_band(lo, hi, v, w)
        require((count, depth) == (expected_count, expected_depth),
                f"[{lo},{hi}] computed {count} intervals at maximum depth {depth}")
        print(f"[{lo},{hi}]  intervals={count}  max_depth={depth}")
        total += count
    phase, rotation, margin, mixed = check_tail(pi_hi)
    # Outward-rounded integers make these printed inequalities rigorous as well.
    units = 10**9
    print(f"total intervals={total}")
    print(f"tail in units of 1/{units}: phase error <= {ceil(units*phase)}, "
          f"rotation error <= {ceil(units*rotation)}, determinant margin >= {floor(units*margin)}, "
          f"mixed determinant error <= {ceil(units*mixed)}")


if __name__ == "__main__":
    try:
        main()
    except ValueError as error:
        raise SystemExit(f"certificate failed: {error}")
