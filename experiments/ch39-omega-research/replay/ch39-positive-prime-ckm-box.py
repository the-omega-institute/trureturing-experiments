#!/usr/bin/env python3
"""Certify retuned positive two-clock amplitudes on the full CKM reference box."""

from decimal import Decimal
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, acb_series, arb, ctx


SOURCE = Path(__file__).with_name("ch39-frozen-prime-amplitude-holdouts.py")
DIVISIONS = (2, 2, 2, 2, 2)
RADII = ("0.005", "0.017")


def input_cells(central, widths):
    """Form the exact rational subdivision before converting endpoints to Arb."""
    for indices in product(*(range(n) for n in DIVISIONS)):
        middle, half_widths = [], []
        for c, w, j, n in zip(central, widths, indices, DIVISIONS, strict=True):
            half = Fraction(w) / n
            middle.append(Fraction(c) + (2 * j + 1 - n) * half)
            half_widths.append(half)
        yield indices, middle, half_widths


def columns(matrix, parameters):
    v, _, _ = matrix(parameters)
    scale = parameters[-1].sqrt()
    return tuple(acb(row[1]) * scale for row in v), tuple(acb(row[2]) for row in v)


def parameter_derivative(matrix, parameters, axis, point, eta):
    # Differentiate along one real coordinate, including conjugated factors.
    inputs = tuple(acb_series([value, int(i == axis)]) for i, value in enumerate(parameters))
    v, _, _ = matrix(inputs)
    scale = inputs[-1].sqrt()
    z = acb(*point)
    q, derivative = [], []
    for row in v:
        x, y = scale * row[1], row[2]
        a = x - z.conjugate() * y
        b = y + z * x
        q.append(b[0] * a[0].conjugate())
        derivative.append(b[1] * a[0].conjugate() + b[0] * a[1].conjugate())
    return tuple(((derivative[i] * q[0].conjugate() + q[i] * derivative[0].conjugate())
                  * eta.conjugate()**i).imag for i in (1, 2))


def point_inverse(jacobian):
    (a, b), (c, d) = jacobian
    determinant = a * d - b * c
    if determinant.contains(0):
        raise ArithmeticError("singular midpoint Jacobian enclosure")
    return tuple(tuple((entry / determinant).mid() for entry in row)
                 for row in ((d, -b), (-c, a)))


def matvec(matrix, vector):
    return tuple(sum(a * b for a, b in zip(row, vector, strict=True)) for row in matrix)


def near_root(equations, seed):
    point = tuple(arb(value).mid() for value in seed)
    for _ in range(5):
        values, jacobian = equations(point)
        step = matvec(point_inverse(jacobian), [value.imag for value in values])
        point = tuple((p - d).mid() for p, d in zip(point, step, strict=True))
    return point


def decimal_bound(value, upper, places=12):
    scaled = value * 10**places
    bound = scaled.upper().ceil() if upper else scaled.lower().floor()
    return format(Decimal(int(bound.unique_fmpz())).scaleb(-places), "f")


def certify(central, ckm, eta):
    require = central["require"]
    exact = ckm["exact_decimal"]
    matrix = ckm["matrix"]
    radii = tuple(map(exact, RADII))
    root_displacement = tuple(arb(0, r.upper()) for r in radii)
    equations = central["phase_equations"]

    for indices, middle, half_widths in input_cells(ckm["CENTRAL"], ckm["HALF_WIDTHS"]):
        center = tuple(map(exact, middle))
        interval = tuple(exact(c - w).union(exact(c + w))
                         for c, w in zip(middle, half_widths, strict=True))
        center_data = central["polynomial_data"](*columns(matrix, center))

        def point_equations(z):
            return equations(z, center_data, eta)

        point = near_root(point_equations, central["CENTER"])
        inverse = point_inverse(point_equations(point)[1])
        (a, b), (c, d) = inverse
        require(not (a * d - b * c).contains(0), f"invertible preconditioner {indices}")

        x, y = columns(matrix, interval)
        data = central["polynomial_data"](x, y)
        box = tuple(p + d for p, d in zip(point, root_displacement, strict=True))
        _, jacobian = equations(box, data, eta)
        preconditioned_columns = [matvec(inverse, column) for column in zip(*jacobian, strict=True)]
        defect = tuple(tuple(int(i == j) - val for j, val in enumerate(row))
                       for i, row in enumerate(zip(*preconditioned_columns, strict=True)))
        contraction = max(sum(abs(entry).upper() for entry in row).upper() for row in defect)
        # Bound the preconditioned parameter drift before summing over the five axes.
        nominal = matvec(inverse, [value.imag for value in point_equations(point)[0]])
        gradients = [matvec(inverse, parameter_derivative(matrix, interval, axis, point, eta))
                     for axis in range(len(interval))]
        input_displacement = tuple(arb(0, exact(w).upper()) for w in half_widths)
        variation = matvec(tuple(zip(*gradients, strict=True)), input_displacement)
        linear = matvec(defect, root_displacement)
        image = tuple(p - f + dp + dz for p, f, dp, dz
                      in zip(point, nominal, variation, linear, strict=True))
        ratios = tuple(abs(k - p) / r for k, p, r in zip(image, point, radii, strict=True))
        require(all(ratio < 1 for ratio in ratios) and contraction < 1,
                f"Krawczyk cell {indices}: image/radius={ratios}, contraction={contraction}")

        channels, _ = equations(image, data, eta)
        _, _, A, B = central["amplitudes"](x, y, acb(*image))
        require(all(value.real > 0 for value in channels), f"positive phase channels {indices}")
        require(all(amplitude > 0 for amplitude in (*A, *B)), f"positive amplitudes {indices}")
        yield image, ratios, contraction, tuple(value.real for value in channels), (*A, *B)


def main():
    ctx.prec, ctx.threads, ctx.cap = 192, 1, 2
    central = run_path(str(SOURCE))
    ckm, phase = (central["source"](*record) for record in central["SOURCES"])
    outer, inner = (phase["load_source"](*record) for record in phase["SOURCES"])
    n = 8_533_062_591
    central["require"](central["TRAIN"] == n, "published calibration ordinal")
    record, = (item for item in inner["WITNESSES"] if item[2] == n)
    height = central["ordinate"](
        record, inner["DYADIC_DENOMINATOR"], outer["hardy_sign"], phase["zero_height"]
    )
    eta = central["relative_phase"](height)
    print(f"  eta={eta.str(28)}", flush=True)

    records = tuple(certify(central, ckm, eta))
    roots, ratios, contractions, channels, amplitudes = zip(*records, strict=True)
    root_bounds = [(decimal_bound(min(v.lower() for v in axis), False),
                    decimal_bound(max(v.upper() for v in axis), True))
                   for axis in zip(*roots, strict=True)]
    ratio_bounds = [decimal_bound(max(r.upper() for r in axis), True)
                    for axis in zip(*ratios, strict=True)]
    lower_channels = [decimal_bound(min(v.lower() for v in axis), False)
                      for axis in zip(*channels, strict=True)]
    lower_amplitudes = [decimal_bound(min(v.lower() for v in axis), False)
                        for axis in zip(*amplitudes, strict=True)]
    print(f"Closed cells: {len(records)} on grid {DIVISIONS}, root radii {RADII}")
    print(f"Root coordinate bounds: {root_bounds}")
    print(f"Image displacement/radius upper bounds: {ratio_bounds}")
    print(f"Contraction upper bound: {decimal_bound(max(contractions), True)}")
    print(f"Positive phase-channel lower bounds: {lower_channels}")
    print(f"Amplitude lower bounds (A, then B): {lower_amplitudes}")


if __name__ == "__main__":
    main()
