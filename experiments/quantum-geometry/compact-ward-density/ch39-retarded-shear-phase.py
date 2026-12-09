"""Certify shear and common time offset from two continuum tidal readings."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial
from pathlib import Path
from runpy import run_path


def reading_polynomials(radius, phases, continuum):
    """Enclose each exact parameter coefficient in a rational center and radius."""
    degree = continuum["DEGREE"]
    bump = continuum["bump_polynomials"]()
    evaluate = continuum["evaluate"]
    kernels = [continuum["kernel_expansion"](radius, k, 16, 14) for k in range(degree-1)]
    spatial_bounds = [sum(map(abs, row)) for row in bump[:4]]
    readings = tuple((defaultdict(Q), defaultdict(Q)) for _ in phases)

    @cache
    def moment(delay_power, axial_power, dx, dy):
        terms, remainder = kernels[delay_power]
        axial_factor = (Q(0),)*axial_power
        shifted = [(n, scale, axial_factor+axial) for n, scale, axial in terms]
        return continuum["integrated_kernel"](shifted, dx, dy), remainder

    for dx, dy, offset, factor in continuum["STRESS_TERMS"]:
        order = 2+offset
        volume_bound = 8*spatial_bounds[dx]*spatial_bounds[dy]
        for time_power in range(degree+1-order):
            # The normalized tide is minus one half the second time derivative.
            derivatives = [Q(-factor, 2)*evaluate(bump[order+time_power], u)
                           for u in phases]
            for delay_power in range(time_power+1):
                for axial_power in range(time_power-delay_power+1):
                    phase_power = time_power-delay_power-axial_power
                    # Expand (h - delay - shear*x1)**time_power / time_power!.
                    multinomial = Q((-1)**(delay_power+axial_power),
                                    factorial(delay_power)*factorial(axial_power)
                                    *factorial(phase_power))
                    value, error = moment(delay_power, axial_power, dx, dy)
                    for chain_power in range(offset+1):
                        key = (axial_power+chain_power, phase_power)
                        chain = comb(offset, chain_power)
                        for (centers, errors), derivative in zip(readings, derivatives):
                            scale = derivative*multinomial*chain
                            centers[key] += scale*value
                            errors[key] += abs(scale)*volume_bound*error
    return readings


def differentiate(polynomial, axis):
    result = {}
    for powers, coefficient in polynomial.items():
        if powers[axis]:
            shifted = tuple(power-(i == axis) for i, power in enumerate(powers))
            result[shifted] = powers[axis]*coefficient
    return result


def readout_interval(reading, shear_radius, phase_radius):
    centers, errors = reading
    nominal = centers.get((0, 0), Q(0))
    variation = sum(abs(value)*shear_radius**a*phase_radius**b
                    for (a, b), value in centers.items() if (a, b) != (0, 0))
    uncertainty = sum(error*shear_radius**a*phase_radius**b
                      for (a, b), error in errors.items())
    return nominal-variation-uncertainty, nominal+variation+uncertainty


def at_shear(reading, shear):
    def substitute(polynomial, value):
        result = defaultdict(Q)
        for (a, b), coefficient in polynomial.items():
            result[0, b] += coefficient*value**a
        return result
    centers, errors = reading
    return substitute(centers, shear), substitute(errors, abs(shear))


def product_interval(left, right):
    products = [a*b for a in left for b in right]
    return min(products), max(products)


def gradient_intervals(reading, shear_radius, phase_radius):
    return tuple(readout_interval(tuple(differentiate(poly, axis) for poly in reading),
                                  shear_radius, phase_radius)
                 for axis in (0, 1))


def determinant_interval(gradients):
    a, b = product_interval(gradients[0][0], gradients[1][1])
    c, d = product_interval(gradients[0][1], gradients[1][0])
    return a-d, b-c


def main():
    path = Path(__file__).resolve().with_name("ch39-retarded-continuum-certificate.py")
    continuum = run_path(str(path))
    radius = 40
    phases = (Q(1, 32), Q(25, 64))
    maximum_shear = maximum_phase = Q(1, 1000)
    assert min(phases)-Q(1, radius-1)-maximum_shear-maximum_phase > -1
    assert max(phases)+maximum_shear+maximum_phase < 1
    first, second = reading_polynomials(radius, phases, continuum)
    origin = tuple(gradient_intervals(reading, Q(0), Q(0)) for reading in (first, second))
    determinant = determinant_interval(origin)
    assert Q("27.50828") < determinant[0] <= determinant[1] < Q("27.50830")
    ratio = second[0][0, 1]/first[0][0, 1]
    calibrated = Q(round(ratio*10**9), 10**9)
    contrast = (
        {key: second[0][key]-calibrated*first[0][key] for key in second[0]},
        {key: second[1][key]+abs(calibrated)*first[1][key] for key in second[1]},
    )
    assert calibrated == Q(-901241549, 10**9)
    assert max(map(abs, gradient_intervals(contrast, Q(0), Q(0))[1])) < Q("0.000003")
    narrow_phase = Q(1, 10000)
    no_shear = readout_interval(at_shear(contrast, Q(0)), Q(0), narrow_phase)
    with_shear = readout_interval(at_shear(contrast, maximum_shear), Q(0), narrow_phase)
    assert Q("-99.873736360") < no_shear[0] <= no_shear[1] < Q("-99.873735814")
    assert Q("-99.873731321") < with_shear[0] <= with_shear[1] < Q("-99.873730563")
    assert with_shear[0]-no_shear[1] > Q("0.00000449")
    contrast_noise = (1+abs(calibrated))*Q(1, 10**6)
    threshold = Q("-99.8737335")
    assert no_shear[1]+contrast_noise < threshold < with_shear[0]-contrast_noise

    gradients = tuple(gradient_intervals(reading, maximum_shear, maximum_phase)
                      for reading in (first, contrast))
    stable_determinant = determinant_interval(gradients)
    assert Q("6.17") < stable_determinant[0] <= stable_determinant[1] < Q("48.93")
    phase_bounds = tuple(max(map(abs, gradient[1])) for gradient in gradients)
    # Cramer's rule for a Jacobian averaged along the segment between parameters.
    inverse_bound = (phase_bounds[1] + (1+abs(calibrated))*phase_bounds[0])/stable_determinant[0]
    separation = maximum_shear/inverse_bound
    assert separation > Q("0.00000077")
    assert 2*Q(3, 10**7) < separation
    print("origin matrix", [[float(reading[0][p]) for p in ((1, 0), (0, 1))]
                            for reading in (first, second)])
    print("determinant at origin", tuple(map(float, determinant)))
    print("rational contrast ratio", calibrated)
    print("contrast ranges", tuple(map(float, no_shear)), tuple(map(float, with_shear)))
    print("contrast gap", float(with_shear[0]-no_shear[1]))
    print("box determinant", tuple(map(float, stable_determinant)))
    print("certified raw separation in max norm", float(separation))
    print("bounded reading errors preserve both separation decisions")


if __name__ == "__main__":
    main()
