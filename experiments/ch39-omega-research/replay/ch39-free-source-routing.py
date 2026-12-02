"""Exact arithmetic for the nineteen-state routing criterion and finite examples."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, factorial, prod


MULTIPLICITIES = (7, 6, 6)
# A row specifies x_b(j) = -24 log(base_b(j)). The row widths are < 3/2.
BASES = (
    (Fraction(1), Fraction(33, 32), Fraction(32, 33)),
    (Fraction(34, 35), Fraction(35, 34), Fraction(1)),
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def arctan_partial(x, terms):
    return sum((-1)**k * x**(2*k + 1) / (2*k + 1) for k in range(terms))


def band_certificate():
    pi_upper = 16 * arctan_partial(Fraction(1, 5), 3)
    pi_upper -= 4 * arctan_partial(Fraction(1, 239), 2)
    require(pi_upper < Fraction(22, 7), "Machin alternating upper bound")
    require(Fraction(7, 4)**2 > 3, "square-root upper bound")

    width_bound = Fraction(7, 4) * 2 * Fraction(22, 7) * Fraction(17, 125)
    require(width_bound == Fraction(187, 125) < Fraction(3, 2), "Wilson band width")

    t = Fraction(3, 2)
    degree = 6
    polynomial = sum(t**k / factorial(k) for k in range(degree + 1))
    tail_upper = t**(degree + 1) / factorial(degree + 1) / (1 - t / (degree + 2))
    exponential_upper = polynomial + tail_upper
    require(exponential_upper < Fraction(9, 2), "Taylor exponential upper bound")

    secant_upper = (Fraction(9, 2) - 1) / t
    contraction = Fraction(21, 4 * 29) * t**2 * secant_upper
    require(contraction == Fraction(441, 464) < 1, "strict contraction")
    print(f"pi < {pi_upper} < 22/7")
    print(f"spectral width < {width_bound} < 3/2")
    print(f"exp(3/2) <= {exponential_upper} < 9/2; contraction <= {contraction}")


def trace_product(column_exponents):
    """A positive exponent L represents a Gibbs factor base_b(j)**L."""
    size = sum(MULTIPLICITIES)
    return prod(
        sum(m * prod(BASES[b][j]**exponent for b, exponent in enumerate(column))
            for j, m in enumerate(MULTIPLICITIES)) / size
        for column in column_exponents
    )


def route_type(labels, receivers, marks):
    return tuple(
        tuple(labels[start:start + marks].count(a) for a in range(receivers))
        for start in range(0, len(labels), marks)
    )


def compare_routes(receivers, marks):
    sources = len(BASES)
    require(24 % marks == 24 % receivers == 0, "integer fixture exponents")
    exact_uniform = trace_product([(24 // receivers,) * sources] * receivers)**marks
    labels = product(range(receivers), repeat=sources * marks)
    routes = [route_type(route, receivers, marks) for route in labels]
    types = Counter(routes)
    total = receivers**(sources * marks)
    require(sum(types.values()) == total, "microstate count")
    type_bound = comb(marks + receivers - 1, receivers - 1)**sources
    require(len(types) == type_bound, "exact routing type count")

    uniform_types = 0
    weights = {}
    type_sum = Fraction(0)
    for counts, multiplicity in types.items():
        exponents = (tuple(k * (24 // marks) for k in column) for column in zip(*counts))
        weight = trace_product(exponents)**marks
        uniform = all(receivers * k == marks for row in counts for k in row)
        uniform_types += uniform
        entropy_factor = prod(Fraction(receivers * k, marks)**k
                              for row in counts for k in row if k > 0)
        compare = weight / entropy_factor
        require(compare == exact_uniform if uniform else compare < exact_uniform,
                "strict type objective away from uniform")
        require(weight >= exact_uniform, "column Jensen sign")

        formula_count = prod(factorial(marks) // prod(factorial(k) for k in row)
                             for row in counts)
        require(formula_count == multiplicity, "direct enumeration versus multinomial")
        require(Fraction(multiplicity, total) * entropy_factor <= 1, "type probability cap")
        weights[counts] = weight
        type_sum += Fraction(formula_count, total) * weight

    require(uniform_types == (marks % receivers == 0), "uniform routing lattice membership")
    partition = sum(weights[counts] for counts in routes) / total
    require(partition == type_sum, "exact microscopic versus type partition")
    require(1 < partition / exact_uniform <= type_bound, "strict finite Jensen and finite type bound")
    print(f"r={receivers} N={marks}: {total} routes, {len(types)} types, "
          f"{uniform_types} uniform type, 1 < partition ratio <= {type_bound}")


def main():
    band_certificate()
    for bases in BASES:
        # log t < t-1 for t>1, and here the extreme entries are reciprocal.
        require(48 * (max(bases) - 1) <= Fraction(3, 2), "fixture spectral width")
    for receivers, marks in ((2, 2), (2, 3), (2, 4), (3, 2), (3, 3)):
        compare_routes(receivers, marks)

    # With the routing entropy removed, equal columns lose even for this small spectrum.
    uniform = trace_product([(12, 12), (12, 12)])
    concentration = trace_product([(24, 24), (0, 0)])
    require(concentration > uniform, "zero-entropy unequal routing control")
    print("Zero-entropy control: putting both sources in one receiver lowers the shell free energy.")


if __name__ == "__main__":
    main()
