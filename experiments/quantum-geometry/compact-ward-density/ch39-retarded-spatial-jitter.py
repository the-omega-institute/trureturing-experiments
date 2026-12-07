"""Rational continuum bounds for a delay field shared across signed tidal taps."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial, isqrt
from pathlib import Path
from runpy import run_path


def multiply(left, right):
    product = [Q(0)]*(len(left)+len(right)-1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            product[i+j] += a*b
    return tuple(product)


def divide_bump(terms, power):
    """Remove (1-x*x)**power from a bump derivative and expand the quotient."""
    degree = max(linear+2*(remaining-power) for _, linear, remaining in terms)
    result = [Q(0)]*(degree+1)
    for coefficient, linear, remaining in terms:
        assert remaining >= power
        for i in range(remaining-power+1):
            result[linear+2*i] += coefficient*(-1)**i*comb(remaining-power, i)
    return tuple(result)


@cache
def weighted_moment(order, power, left=Q(-1), right=Q(1)):
    """Integrate x**order * (1-x*x)**power over a rational interval."""
    total = Q(0)
    for i in range(power+1):
        exponent = order+2*i+1
        total += (-1)**i * comb(power, i) * (right**exponent-left**exponent)/exponent
    return total


def integrate(polynomial, power, left=Q(-1), right=Q(1)):
    return sum(coefficient*weighted_moment(i, power, left, right)
               for i, coefficient in enumerate(polynomial))


@cache
def transverse_integral(radial_power, polynomial):
    return sum(
        comb(radial_power, j) * integrate((Q(0),)*(2*j) + polynomial, 6)
        * weighted_moment(2*(radial_power-j), 8)
        for j in range(radial_power+1)
    )


def build_density(radius, phases, weights, argument_bound, continuum, terms):
    """Return the factored polynomial density and an L1 approximation error."""
    series_order = 6
    axial_order = 8
    kernels = [continuum["kernel_expansion"](radius, k, series_order, axial_order)
               for k in range(series_order+1)]
    derivatives = continuum["bump_polynomials"]()
    evaluate = continuum["evaluate"]
    space = [sum(abs(coefficient) for coefficient, _, _ in terms(order))
             for order in range(4)]
    temporal = [sum(abs(coefficient)*argument_bound**i for i, coefficient in enumerate(row))
                for row in derivatives]
    delay = Q(1, radius-1)
    signed_temporal = [sum(w*evaluate(row, u) for w, u in zip(weights, phases))
                       for row in derivatives]
    x_factors = [divide_bump(terms(order), 5) for order in range(4)]
    y_factors = {order: divide_bump(terms(order), 6) for order in (0, 2)}
    grouped = defaultdict(lambda: [Q(0)]*(len(x_factors[0])+axial_order))
    error = Q(0)
    for dx, dy, offset, factor in continuum["STRESS_TERMS"]:
        first = 3+offset
        # Taylor remainder in the extra delay, multiplied by R/distance.
        omitted = first+series_order+1
        tail = (Q(radius, radius-1)*sum(map(abs, weights))*temporal[omitted]
                * delay**(series_order+1)/factorial(series_order+1))
        for k, (kernel, kernel_error) in enumerate(kernels):
            derivative = signed_temporal[first+k]/factorial(k)
            tail += abs(derivative)*kernel_error
            for n, scale, axial in kernel:
                coefficient = Q(-factor*(-1)**k, 2)*derivative*scale
                for i, value in enumerate(multiply(x_factors[dx], axial)):
                    grouped[n, dy][i] += coefficient*value
        # Volume 8 and the tidal factor 1/2.
        error += 4*abs(factor)*space[dx]*space[dy]*tail
    return (tuple((n, tuple(axial), y_factors[dy]) for (n, dy), axial in grouped.items()),
            error)


def square_root_upper(value, scale=10**6):
    assert value >= 0
    scaled_floor = value.numerator*scale**2 // value.denominator
    return Q(isqrt(scaled_floor)+1, scale)


def density_bounds(density, error):
    """Bound the L1 norm by signed axial slab integrals and weighted Cauchy."""
    linear = [(axial, transverse_integral(n, transverse))
              for n, axial, transverse in density]
    square = []
    for i, (n, axial, transverse) in enumerate(density):
        for j, (m, other_axial, other_transverse) in enumerate(density[:i+1]):
            coefficient = (1 if i == j else 2) * transverse_integral(
                n+m, multiply(transverse, other_transverse))
            square.append((multiply(axial, other_axial), coefficient))
    lower = upper = signed = Q(0)
    signs = []
    cuts = tuple(Q(i, 8) for i in range(-8, 9))
    for left, right in zip(cuts, cuts[1:]):
        slab = sum(coefficient*integrate(poly, 5, left, right) for poly, coefficient in linear)
        norm_squared = sum(coefficient*integrate(poly, 5, left, right)
                           for poly, coefficient in square)
        mass = weighted_moment(0, 5, left, right) * weighted_moment(0, 6) * weighted_moment(0, 8)
        signed += slab
        lower += abs(slab)
        signs.append("-" if slab < 0 else "+")
        upper += square_root_upper(mass*norm_squared)
    return lower-error, upper+error, signed, "".join(signs)


def main():
    folder = Path(__file__).resolve().parent
    continuum = run_path(str(folder / "ch39-retarded-continuum-certificate.py"))
    retarded = run_path(str(folder / "ch39-tracefree-retarded.py"))
    jitter_replay = run_path(str(folder / "ch39-retarded-tidal-jitter.py"))
    terms = retarded["bump_derivative_terms"]
    radius = 40
    phases = (Q(3, 32), Q(1, 8), Q(5, 32))
    weights = (Q(1, 2), Q(-1), Q(1, 3))
    jitter = Q(1, 10**6)
    argument_bound = Q(1, 6)
    assert min(phases)-jitter-Q(1, radius-1) > 0
    assert max(phases)+jitter < argument_bound

    density, error = build_density(radius, phases, weights, argument_bound, continuum, terms)
    lower, upper, signed, signs = density_bounds(density, error)
    assert abs(signed-Q("276.028850591110")) < error
    fourth_stress_bound = jitter_replay["stress_envelope"](4, argument_bound, terms)
    curvature_bound = Q(4*radius, radius-1)*sum(map(abs, weights))*fourth_stress_bound
    quadratic = curvature_bound*jitter*jitter/2
    assert error < Q("0.08113")
    assert Q("1159.31") < lower <= upper < Q("1259.40")
    assert quadratic < Q("0.00007572")
    assert Q("0.00108359") < jitter*lower-quadratic <= jitter*upper+quadratic < Q("0.00133512")
    print("polynomial L1 approximation error < 0.08113")
    print("first-order continuum norm in (1159.31, 1259.40)")
    print(f"slab signs of the argument-shift witness for the lower bound {signs}")
    print("quadratic remainder < 0.00007572")
    print("worst-case absolute score change in (0.00108359, 0.00133512)")


if __name__ == "__main__":
    main()
