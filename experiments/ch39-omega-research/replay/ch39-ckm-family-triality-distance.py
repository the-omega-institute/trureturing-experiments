#!/usr/bin/env python3
"""Directed 1 TeV CKM-box certificate for breaking quark-family triality."""

import json
from fractions import Fraction

from flint import acb, arb, ctx, fmpq


# The closed input box at experiment commit 5408b6505e52cedf6ddb60f9a2d3c85d2a0881bf.
BOX = (
    ("0.22622", "0.22786"),
    ("0.04233", "0.04317"),
    ("0.00369", "0.00385"),
    ("1.116", "1.162"),
    ("0.000396", "0.000404"),
)
CENTER = ("0.22704", "0.04275", "0.00377", "1.139", "0.0004")
ROWS = ("u", "c", "t")


def ball(decimal):
    rational = Fraction(decimal)
    return arb(fmpq(rational.numerator, rational.denominator))


def interval(lo, hi):
    return ball(lo).union(ball(hi))


def decimal_bounds(value, places):
    """Round the exact dyadic endpoints outwards to a decimal grid."""
    scale = 10**places
    low_mantissa, low_exponent = value.lower().man_exp()
    high_mantissa, high_exponent = value.upper().man_exp()
    low = Fraction(int(low_mantissa)) * Fraction(2) ** int(low_exponent) * scale
    high = Fraction(int(high_mantissa)) * Fraction(2) ** int(high_exponent) * scale

    def decimal_string(ticks):
        sign = "-" if ticks < 0 else ""
        whole, tail = divmod(abs(ticks), scale)
        return f"{sign}{whole}.{tail:0{places}d}"

    return [decimal_string(low.numerator // low.denominator),
            decimal_string(-(-high.numerator // high.denominator))]


def readout(theta12, theta23, theta13, delta, rho):
    s12, c12 = theta12.sin(), theta12.cos()
    s23, c23 = theta23.sin(), theta23.cos()
    s13, c13 = theta13.sin(), theta13.cos()
    phase = acb(delta.cos(), delta.sin())
    v = (
        (c12 * c13, s12 * c13, s13 * phase.conjugate()),
        (-s12 * c23 - c12 * s23 * s13 * phase,
         c12 * c23 - s12 * s23 * s13 * phase, s23 * c13),
        (s12 * s23 - c12 * c23 * s13 * phase,
         -c12 * s23 - s12 * c23 * s13 * phase, c23 * c13),
    )
    variances = []
    for row in v:
        p_d, p_s, p_b = (abs(entry)**2 for entry in row)
        variances.append(p_d * p_s * rho**2 + p_d * p_b + p_s * p_b * (1-rho)**2)
    distances = [var.sqrt() for var in variances]
    breaking = [(3 * var).sqrt() for var in variances]

    g_edges = tuple(rho * v[i][1] * acb(v[j][1]).conjugate()
                    + v[i][2] * acb(v[j][2]).conjugate()
                    for i, j in ((0, 1), (1, 2), (2, 0)))
    edge_moduli = tuple(abs(edge) for edge in g_edges)
    cubic_s = 3 * sum(edge**2 for edge in edge_moduli)
    cubic_abs_det = 6 * arb(3).sqrt() * abs((g_edges[0] * g_edges[1] * g_edges[2]).imag)
    spectral_low = cubic_s.sqrt()
    spectral_high = spectral_low + cubic_abs_det / (2 * cubic_s)
    spectral_base = spectral_low
    # The largest absolute root x satisfies x - sqrt(S) = |det| / (x (x + sqrt(S))).
    for _ in range(3):
        spectral_low = spectral_base + cubic_abs_det / (spectral_high * (spectral_high + spectral_base))
        spectral_high = spectral_base + cubic_abs_det / (spectral_low * (spectral_low + spectral_base))
    # Every diagonal approximation has the same off-diagonal column norms.
    distance_low = distances[2]
    # Removing the diagonal leaves a Hermitian matrix bounded by its max row sum.
    row_sums = (edge_moduli[0] + edge_moduli[2],
                edge_moduli[0] + edge_moduli[1],
                edge_moduli[1] + edge_moduli[2])
    distance_high = max(row.upper() for row in row_sums)
    return breaking, distances, spectral_low, spectral_high, distance_low, distance_high


def u_extrema(theta12, theta13, rho):
    x, z = theta12.sin()**2, theta13.sin()**2
    # Differentiate Var_u = (1-z)x(1-x)rho^2 + z(1-z)(1-rho*x)^2.
    derivative_x = (1-z) * ((1-2*x)*rho**2 - 2*z*rho*(1-rho*x))
    derivative_z = (1-2*z) * (1-rho*x)**2 - x*(1-x)*rho**2
    derivative_rho = 2*(1-z)*x*((1-x)*rho-z*(1-rho*x))
    if not (derivative_x > 0 and derivative_z > 0 and derivative_rho > 0):
        raise ArithmeticError("u-row endpoint extremizers were not proved")
    corners = [readout(*(ball(axis[endpoint]) for axis in BOX)) for endpoint in (0, 1)]
    return [corner[0][0] for corner in corners], [corner[1][0] for corner in corners]


def summarize(result, places):
    breaking, distances, spec_low, spec_high, dist_low, dist_high = result
    return {
        "two_character_breaking": dict(zip(ROWS, (decimal_bounds(v, places) for v in breaking))),
        "two_character_distance": dict(zip(ROWS, (decimal_bounds(v, places) for v in distances))),
        "three_character_breaking": decimal_bounds(spec_low.lower().union(spec_high.upper()), places),
        "three_character_distance": decimal_bounds(dist_low.lower().union(dist_high.upper()), places),
    }


def main():
    ctx.prec = 192
    ctx.threads = 1
    axes = [interval(*bounds) for bounds in BOX]
    whole_box = readout(*axes)
    center = readout(*(ball(value) for value in CENTER))
    u_breaking, u_distance = u_extrema(axes[0], axes[2], axes[4])
    for extrema in (u_breaking, u_distance):
        if not extrema[0] < extrema[1]:
            raise ArithmeticError("u-row extrema were not ordered")
    breaking, distances, spec_low, _, distance_low, _ = whole_box
    if not (u_breaking[0] > ball("0.0062498") and u_breaking[1] < ball("0.0067880")
            and breaking[1] > ball("0.073") and breaking[2] > ball("0.073")
            and spec_low > ball("0.073") and distance_low > u_distance[1]
            and distances[1] > u_distance[1] and distances[2] > u_distance[1]):
        raise ArithmeticError("the claimed separation failed")
    result = {
        "box": summarize(whole_box, 12),
        "center": summarize(center, 15),
        "sharp_u_breaking_extrema": [decimal_bounds(v, 15) for v in u_breaking],
        "sharp_u_distance_extrema": [decimal_bounds(v, 15) for v in u_distance],
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
