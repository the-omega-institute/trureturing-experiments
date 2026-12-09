"""Certify shear and phase from three tidal readings with a common gain."""

from collections import defaultdict
from fractions import Fraction as Q
from math import comb
from pathlib import Path
from runpy import run_path


def translate_shear(reading, offset):
    translated = []
    for polynomial in reading:
        result = defaultdict(Q)
        for (a, b), coefficient in polynomial.items():
            for k in range(a+1):
                result[k, b] += comb(a, k)*coefficient*offset**(a-k)
        translated.append(result)
    return tuple(translated)


def combine(first, second, weight):
    return tuple({key: a.get(key, Q(0))+factor*b.get(key, Q(0))
                  for key in a.keys() | b.keys()}
                 for a, b, factor in zip(first, second, (weight, abs(weight))))


def polynomial_product(left, right, shear_radius, phase_radius):
    """Keep the lower-degree signed product and bound the omitted terms."""
    left_center, left_errors = left
    right_center, right_errors = right

    def norm(polynomial):
        return sum(abs(value)*shear_radius**a*phase_radius**b
                   for (a, b), value in polynomial.items())

    left_norm, right_norm = norm(left_center), norm(right_center)
    left_error, right_error = norm(left_errors), norm(right_errors)
    product = defaultdict(Q)
    tail = left_norm*right_norm
    for (a, b), x in left_center.items():
        if a+b > 3:
            continue
        for (c, d), y in right_center.items():
            if a+b+c+d <= 3:
                product[a+c, b+d] += x*y
                tail -= abs(x*y)*shear_radius**(a+c)*phase_radius**(b+d)
    assert tail >= 0
    error = tail + left_error*right_norm + right_error*left_norm + left_error*right_error
    return product, {(0, 0): error}


def quotient_gradient(numerator, denominator, column_shift, radii, phase):
    def gradients(reading):
        de, dh = (tuple(phase["differentiate"](p, axis) for p in reading) for axis in (0, 1))
        return combine(de, dh, column_shift), dh

    d_low, d_high = phase["readout_interval"](denominator, *radii)
    assert d_low > 0
    reciprocal_squared = (1/d_high**2, 1/d_low**2)
    denominator_squared = polynomial_product(denominator, denominator, *radii)
    output = []
    for dn, dd in zip(gradients(numerator), gradients(denominator)):
        forward = polynomial_product(denominator, dn, *radii)
        backward = polynomial_product(numerator, dd, *radii)
        # Subtract the two signed polynomials before bounding their variation.
        numerator_polynomial = combine(forward, backward, -1)
        center = numerator_polynomial[0][0, 0]/denominator_squared[0][0, 0]
        residual = combine(numerator_polynomial, denominator_squared, -center)
        bounds = phase["readout_interval"](residual, *radii)
        lower, upper = phase["product_interval"](bounds, reciprocal_squared)
        output.append((center+lower, center+upper))
    return tuple(output)


def main():
    folder = Path(__file__).resolve().parent
    continuum = run_path(str(folder / "ch39-retarded-continuum-certificate.py"))
    phase = run_path(str(folder / "ch39-retarded-shear-phase.py"))
    radius = 40
    phases = (Q(-5, 16), Q(7, 16), Q(-1, 8))
    # The shear coordinate is centered at 1/2000, so e covers [0, 1/1000].
    shear_center = Q(1, 2000)
    radii = (shear_center, Q(1, 1000))
    assert min(phases)-Q(1, radius-1)-2*shear_center-radii[1] > -1
    assert max(phases)+2*shear_center+radii[1] < 1
    denominator, first, second = (translate_shear(reading, shear_center)
                                  for reading in phase["reading_polynomials"](radius, phases, continuum))
    anchor = phase["readout_interval"](denominator, *radii)
    assert anchor[0] > 265
    column_shift = Q(1723652, 10**9)
    ratio_weight = Q(-103032629, 10**7)
    contrast = combine(second, first, -ratio_weight)
    gradients = [quotient_gradient(numerator, denominator, column_shift, radii, phase)
                 for numerator in (first, contrast)]
    determinant = phase["determinant_interval"](gradients)
    assert Q("0.0002388") < determinant[0] <= determinant[1] < Q("0.07777")

    # Cramer's rule for the averaged gradient after both constant transformations.
    phase_magnitudes = [max(map(abs, row[1])) for row in gradients]
    inverse_bound = (phase_magnitudes[1] + (1+abs(ratio_weight))*phase_magnitudes[0])/determinant[0]
    separation = 2*shear_center/inverse_bound
    assert separation > Q("0.00000000688")

    numerator_magnitudes = [max(map(abs, phase["readout_interval"](reading, *radii)))
                            for reading in (first, second)]
    ratio_magnitude = max(numerator_magnitudes)/anchor[0]
    assert ratio_magnitude < Q("1.73")
    gain_floor = Q(1, 2)
    raw_error = Q(15, 10**8)
    reference_floor = gain_floor*anchor[0]-raw_error
    assert reference_floor > 0
    ratio_error = raw_error*(1+ratio_magnitude)/reference_floor
    assert 2*ratio_error < separation
    print("anchor interval", tuple(map(float, anchor)))
    print("transformed gradient intervals", [[tuple(map(float, entry)) for entry in row]
                                             for row in gradients])
    print("averaged determinant interval", tuple(map(float, determinant)))
    print("ratio-set separation exceeds 6.88e-9 across the two shear values")
    print("gain >= 1/2 and raw per-reading error <= 1.5e-7 preserve separation")


if __name__ == "__main__":
    main()
