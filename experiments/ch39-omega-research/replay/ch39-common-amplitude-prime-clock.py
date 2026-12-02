#!/usr/bin/env python3
"""Certify the common-diagonal-amplitude obstruction on two CKM boxes."""

from fractions import Fraction as Q
from itertools import product

from flint import acb, arb, ctx


# Table 2, arXiv:2510.01312v2, at 1 TeV, as Cartesian marginal intervals.
# The angles are exactly the box in ee6bce472's three-character certificate.
ANGLE_BOX = tuple(tuple(map(Q, pair)) for pair in (
    (".22622", ".22786"), (".04233", ".04317"),
    (".00369", ".00385"), ("1.116", "1.162"),
))
MODEL_RHO = (Q(".000396"), Q(".000404"))
MASS_BOX = tuple(tuple(map(Q, pair)) for pair in (
    (".0000133", ".0000137"), (".000265", ".000271"), (".01392", ".01410"),
))
LABELS = ("u", "c", "t")
DENOMINATOR_BOUNDS = (
    ("1.29e-5", "1.54e-5"), (".00178", ".00187"), (".00176", ".00185"),
)
MODEL_WHOLE = (
    ("-.001648", "-.0004482"), (".00000508", ".00001435"),
    (".00001324", ".00002191"),
)
MODEL_REFINED = (
    ("-.001238", "-.000783"), ("7.86e-6", "1.124e-5"),
    ("1.60e-5", "1.887e-5"),
)
TABLE_REFINED = (
    ("-.001134", "-.000633"), ("7.16e-6", "1.097e-5"),
    ("1.412e-5", "1.774e-5"),
)


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def rational(value):
    return arb(value.numerator) / value.denominator


def enclosure(lo, hi):
    center = rational((lo + hi) / 2)
    radius = rational((hi - lo) / 2)
    return center + arb(0, radius.upper())


def subdivision(bounds, count):
    lo, hi = bounds
    return [
        enclosure(lo + (hi - lo) * i / count, lo + (hi - lo) * (i + 1) / count)
        for i in range(count)
    ]


def strict_bounds(value, limits, label):
    lo, hi = map(arb, limits)
    require(lo < value < hi, f"{label}: {value} outside {limits}")


def mass_ratios():
    (dlo, dhi), (slo, shi), (blo, bhi) = MASS_BOX
    require(0 < dlo < dhi < slo < shi < blo < bhi, "ordered Yukawa intervals")
    light_max = dhi**2 / (blo**2 - dhi**2)
    # rho increases with y_s and decreases with y_b and y_d.
    rho_min = (slo**2 - dhi**2) / (bhi**2 - dhi**2)
    rho_max = (shi**2 - dlo**2) / (blo**2 - dlo**2)
    require(light_max == Q(18769, 19376621231), "exact light-mass bound")
    require(light_max < Q("9.687e-7"), "outward light-mass bound")
    require(0 < Q(".00035228") < rho_min <= rho_max < Q(".00037811") < MODEL_RHO[0],
            "mass-table rho interval separated from model rho")
    print(f"lambda1/Delta <= {light_max} < 9.687e-7")
    print(f"table rho in [{rho_min}, {rho_max}]")
    return light_max, (rho_min, rho_max)


def target(angle12, angle23, angle13, phase, rho):
    """G = rho v_s v_s^* + v_b v_b^*, in the standard CKM convention."""
    s12, c12 = angle12.sin_cos()
    s23, c23 = angle23.sin_cos()
    s13, c13 = angle13.sin_cos()
    e = acb(0, phase).exp()
    v = (acb(s12 * c13), c12 * c23 - s12 * s23 * s13 * e,
         -c12 * s23 - s12 * c23 * s13 * e)
    w = (s13 * e.conjugate(), acb(s23 * c13), acb(c23 * c13))
    return [[rho * v[i] * v[j].conjugate() + w[i] * w[j].conjugate()
             for j in range(3)] for i in range(3)]


def squared_magnitude(value):
    return value.real**2 + value.imag**2


def certify(name, rho_box, subdivisions, beta_bounds, light_max):
    require(0 < rho_box[0] <= rho_box[1] < 1, "nondegenerate shifted mass spectrum")
    for lo, hi in ANGLE_BOX:
        require(0 < rational(lo) < rational(hi) < arb.pi() / 2, "angle rectangle")
    cells = product(*(subdivision(bounds, subdivisions) for bounds in (*ANGLE_BOX, rho_box)))
    count = 0
    for cell in cells:
        matrix = target(*cell)
        for i in range(3):
            require(matrix[i][i].real > 0 and matrix[i][i].imag.contains(0),
                    "positive target diagonal")
            for k in range(i + 1, 3):
                require(squared_magnitude(matrix[i][k]) > 0, "nonzero off-diagonal")
        for j in range(3):
            i, k = (h for h in range(3) if h != j)
            a = squared_magnitude(matrix[i][j])
            b = squared_magnitude(matrix[j][k])
            denominator = b - a
            strict_bounds(denominator, DENOMINATOR_BOUNDS[j], f"B-A for middle {LABELS[j]}")
            beta = (b * matrix[i][i].real - a * matrix[k][k].real) / denominator
            strict_bounds(beta, beta_bounds[j], f"beta for middle {LABELS[j]}")
            if j == 0:
                require(beta + rational(light_max) < 0, "negative physical d0")
            else:
                require(beta > 0, "PSD obstruction")
        count += 1
    require(count == subdivisions**5, "complete Cartesian cover")
    print(f"{name}: {count} closed boxes; every diagonal and off-diagonal magnitude positive")
    for label, denom, beta in zip(LABELS, DENOMINATOR_BOUNDS, beta_bounds, strict=True):
        print(f"middle {label}: B-A in {denom}; beta in {beta}")
    print("all six permutations excluded with nonnegative d0")


def main():
    ctx.prec, ctx.threads = 192, 1
    light_max, table_rho = mass_ratios()
    certify("model rho, whole box", MODEL_RHO, 1, MODEL_WHOLE, light_max)
    certify("model rho, refined", MODEL_RHO, 4, MODEL_REFINED, light_max)
    certify("table rho, refined", table_rho, 4, TABLE_REFINED, light_max)


if __name__ == "__main__":
    main()
