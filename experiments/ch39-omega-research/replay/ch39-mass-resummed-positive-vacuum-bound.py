"""Exact finite and rational checks for the grounded-shell positive spectral action."""

import json
from fractions import Fraction
from itertools import product
from math import comb, factorial


def grounded_shell():
    radius_squared = 867
    pole = (17, 17, 17)
    sites = [point for point in product(range(30), repeat=3)
             if sum(value * value for value in point) == radius_squared]
    assert len(sites) == 19 and pole in sites
    adjacency = [
        [int(x != y and sum((a - b) ** 2 for a, b in zip(x, y)) <= 804)
         for y in sites]
        for x in sites
    ]
    degrees = [sum(row) for row in adjacency]
    pole_index = sites.index(pole)
    assert sum(degrees) == 270 and degrees[pole_index] == 18
    keep = [i for i in range(len(sites)) if i != pole_index]
    matrix = [[(degrees[i] if i == j else 0) - adjacency[i][j] for j in keep]
              for i in keep]
    assert len(matrix) == 18 and all(sum(row) == 1 for row in matrix)
    return matrix


def trace_powers(matrix, degree):
    rank = len(matrix)
    columns = list(zip(*matrix))
    power = matrix
    traces = [rank]
    for exponent in range(1, degree + 1):
        traces.append(sum(power[i][i] for i in range(rank)))
        if exponent < degree:
            power = [[sum(a * b for a, b in zip(row, column))
                      for column in columns] for row in power]
    return traces


def check_characteristic_polynomial(traces):
    coefficients = [1]
    for degree in range(1, traces[0] + 1):
        total = -sum(coefficients[degree - k] * traces[k]
                     for k in range(1, degree + 1))
        coefficient, remainder = divmod(total, degree)
        assert remainder == 0
        coefficients.append(coefficient)

    cubic = [1, -41, 537, -2201]
    factors = [[1, -1], [1, -28, 191], cubic, cubic]
    factors.extend([1, -root] for root in (11, 17, 19) for _ in range(3))
    expected = [1]
    for factor in factors:
        expanded = [0] * (len(expected) + len(factor) - 1)
        for i, a in enumerate(expected):
            for j, b in enumerate(factor):
                expanded[i + j] += a * b
        expected = expanded
    assert coefficients == expected
    return coefficients


def check_sphere_coefficients():
    # On the unit S^4 use k=n+2. Both signs together have multiplicity
    # (4/3)(k^3-k). Each integral of x^j exp(-u*x^2) contributes
    # 1/2 to its respective inverse power of u for j=1 and j=3.
    for n in range(16):
        k = n + 2
        assert 8 * comb(n + 3, 3) == Fraction(4, 3) * (k**3 - k)
    sphere_volume_over_pi_squared = Fraction(8, 3)
    leading_heat_factor = Fraction(4, 3) / 2
    a0 = 16 * leading_heat_factor / sphere_volume_over_pi_squared
    a2_over_R = -16 * leading_heat_factor / sphere_volume_over_pi_squared / 12
    assert (a0, a2_over_R) == (4, Fraction(-1, 3))
    v_times_pi_squared = a0 / 16
    k_times_pi_squared = -a2_over_R / 16
    ratio_over_pi = v_times_pi_squared / (32 * k_times_pi_squared**2)
    assert ratio_over_pi == 18
    return {
        "a0": str(a0),
        "a2_over_R": str(a2_over_R),
        "V_pi_squared_over_prefactor_M4_m2": str(v_times_pi_squared),
        "K_pi_squared_over_prefactor_M2_m1": str(k_times_pi_squared),
        "ratio_factor_over_pi": str(ratio_over_pi),
    }


def heat_interval(traces, z):
    # For x>=0 the Taylor remainder of exp(-x) has sign (-1)^(degree+1).
    # Apply to each nonnegative eigenvalue and sum, in exact arithmetic.
    terms = [(-z)**k * trace / factorial(k) for k, trace in enumerate(traces)]
    lower, upper = sum(terms[:-1]), sum(terms)
    assert 0 < lower <= upper <= traces[0]
    return lower, upper


def ratio_interval(traces, mass_squared_ratio, atoms):
    assert sum(probability for _, probability in atoms) == 1
    assert all(time > 0 and probability > 0 for time, probability in atoms)
    weighted_heat = [
        (time, probability, heat_interval(traces, time * mass_squared_ratio))
        for time, probability in atoms
    ]
    m1 = [sum(probability * heat[side] / time
              for time, probability, heat in weighted_heat) for side in (0, 1)]
    m2 = [sum(probability * heat[side] / time**2
              for time, probability, heat in weighted_heat) for side in (0, 1)]
    return 18 * m2[0] / m1[1]**2, 18 * m2[1] / m1[0]**2


def certificate():
    traces = trace_powers(grounded_shell(), 26)
    coefficients = check_characteristic_polynomial(traces)
    assert traces[:5] == [18, 252, 3930, 64164, 1079442]
    half = Fraction(1, 2)
    one = [(1, Fraction(1))]
    two = [(1, half), (2, half)]
    rho = Fraction(1, 16)
    exact = ratio_interval(traces, Fraction(0), one)
    spread = ratio_interval(traces, Fraction(0), two)
    massive = ratio_interval(traces, rho, one)
    mixture = ratio_interval(traces, rho, two)
    early = ratio_interval(traces, rho, [(Fraction(1, 10**6), Fraction(1))])
    assert exact == (1, 1)
    assert spread == (Fraction(10, 9), Fraction(10, 9))
    assert massive[0] > 1 and mixture[0] > massive[1]
    assert 1 < early[0] <= early[1] < 1 + Fraction(1, 10**6)
    return {
        "rank": traces[0],
        "grounded_trace_powers_0_to_4": traces[:5],
        "characteristic_polynomial_coefficients": coefficients,
        "sphere_and_action_constants": check_sphere_coefficients(),
        "Lambda_cos_G_over_pi_at_unit_prefactor": {
            "massless_single_time": [str(x) for x in exact],
            "massless_equal_mixture_times_1_and_2": [str(x) for x in spread],
            "mass_ratio_squared_1_over_16_time_1_approx": [float(x) for x in massive],
            "mass_ratio_squared_1_over_16_times_1_and_2_approx": [float(x) for x in mixture],
            "fixed_positive_mass_time_1e_minus_6_strict_bounds": ["1", "1000001/1000000"],
        },
    }


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
