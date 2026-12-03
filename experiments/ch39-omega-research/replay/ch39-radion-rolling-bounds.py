"""Replay the marked T4 radion calculations using the Python standard library."""

from fractions import Fraction as Q
from itertools import combinations
from math import atanh, exp, isqrt, sqrt
import json


def require(condition, explanation):
    if not condition:
        raise ValueError(explanation)


def duration_interval(s_squared, a_squared, digits=15):
    # After pairing +/-x and rescaling x=s*u, integrate the two geometric series.
    ratio = 9 * s_squared / a_squared
    require(0 < s_squared < ratio < 1, "window must lie below the limiting fixed point")
    coefficient = Q(1)
    partial = coefficient
    terms = 64
    for order in range(1, terms):
        coefficient = s_squared * coefficient + ratio**order
        partial += coefficient / (2 * order + 1)
    tail = ratio**terms / (1 - ratio)
    precision = 10**30
    prefactor_squared = 4 * s_squared / a_squared
    lower_integer = isqrt(prefactor_squared.numerator * precision**2 // prefactor_squared.denominator)
    lower = (Q(lower_integer, precision) * partial * 10**digits).__floor__()
    upper = (Q(lower_integer + 1, precision) * (partial + tail) * 10**digits).__ceil__()
    require(upper == lower + 1, "rational enclosure must round to adjacent endpoints")

    def decimal(integer):
        return f"{integer // 10**digits}.{integer % 10**digits:0{digits}d}"

    slope = sqrt(a_squared)
    edge = sqrt(s_squared)
    closed_form = 2 * (3 * atanh(3 * edge / slope) - slope * atanh(edge)) / (9 - a_squared)
    require(lower / 10**digits - 1e-15 < closed_form < upper / 10**digits + 1e-15,
            "antiderivative and rational integration disagree")
    return [decimal(lower), decimal(upper)]


def power_law(exponent):
    # V is proportional to b^-exponent. Solve exponents and amplitudes without square roots.
    radius_power = Q(2, exponent)
    einstein_power = 6 * radius_power**2
    potential_amplitude = 3 * einstein_power**2 - 6 * radius_power**2
    require(potential_amplitude > 0, "positive-potential power law")
    require(12 * radius_power * (3 * einstein_power - 1) == exponent * potential_amplitude,
            "radion equation residual")
    # U/b^2 and W/b^2 are the external/internal expansion rates times Einstein time.
    u = einstein_power - 2 * radius_power
    v = radius_power
    theta = 3 * u + 4 * v
    lambda_coefficient, flux_coefficient = ((potential_amplitude, 0) if exponent == 4
                                           else (0, potential_amplitude))
    require(3 * u**2 + 12 * u * v + 6 * v**2 == lambda_coefficient + flux_coefficient,
            "eight-dimensional Hamiltonian residual")
    for rate, source in ((u, lambda_coefficient - flux_coefficient),
                         (v, lambda_coefficient + 2 * flux_coefficient)):
        require(3 * rate * (2 * radius_power - 1 + theta) == source,
                "eight-dimensional spatial Ricci residual")
    require(3 * (u * (2 * radius_power - 1) + u**2) + 4 * (v * (2 * radius_power - 1) + v**2)
            == (lambda_coefficient - flux_coefficient) / 3, "eight-dimensional time Ricci residual")
    return {"a_power": str(einstein_power), "b_power": str(radius_power),
            "w": str(-1 + Q(2, 3) / einstein_power),
            "V_t_squared_over_M_P_squared": str(potential_amplitude)}


def integrate_cosmic_time(flux_fraction):
    # Independently integrate (log b, d(log b)/dt, H, N) with M_P=1 and H(0)=1.
    # Start at the uphill edge x=-1/sqrt(20), and interpolate the downhill event.
    edge = sqrt(1 / 20)
    initial_potential = 3 * (1 - edge**2)
    flux = flux_fraction * initial_potential
    bulk = (1 - flux_fraction) * initial_potential

    def rhs(state):
        sigma, speed, hubble, _ = state
        flux_energy = flux * exp(-8 * sigma)
        bulk_energy = bulk * exp(-4 * sigma)
        return speed, (2 * flux_energy + bulk_energy) / 3 - 3 * hubble * speed, -6 * speed**2, hubble

    def shift(state, derivative, amount):
        return tuple(value + amount * rate for value, rate in zip(state, derivative))

    state = (0.0, -edge / sqrt(2), 1.0, 0.0)
    step = 2e-4
    for _ in range(10000):
        a = rhs(state)
        b = rhs(shift(state, a, step / 2))
        c = rhs(shift(state, b, step / 2))
        d = rhs(shift(state, c, step))
        new = tuple(value + step * (i + 2 * j + 2 * k + ell) / 6
                    for value, i, j, k, ell in zip(state, a, b, c, d))
        # This event function avoids division by H.
        event = sqrt(2) * new[1] - edge * new[2]
        require(new[2] > 0, "sample left the expanding branch before the event")
        if event >= 0:
            old_event = sqrt(2) * state[1] - edge * state[2]
            return state[3] + (new[3] - state[3]) * (-old_event) / (event - old_event)
        state = new
    raise ValueError("downhill edge was not reached")


def marked_torus():
    indices = range(4)
    pairs = list(combinations(indices, 2))
    inverse_metric = [[int(i == j) + 1 for j in indices] for i in indices]
    metric = [[int(i == j) - Q(1, 5) for j in indices] for i in indices]
    u = (1, 0, 0, 0, 0, 0)
    v = (0, 1, -1, 1, -1, 3)
    hodge_pairing = [v[5], -v[4], v[3], v[2], -v[1], v[0]]
    require(hodge_pairing == [inverse_metric[i][0] * inverse_metric[j][1]
                              - inverse_metric[i][1] * inverse_metric[j][0] for i, j in pairs],
            "v must be sqrt(5) times the Hodge dual of u")

    def skew(coefficients):
        matrix = [[0 for _ in indices] for _ in indices]
        for (i, j), value in zip(pairs, coefficients):
            matrix[i][j], matrix[j][i] = value, -value
        return matrix

    def contract(curvature, i, j):
        return sum(curvature[i][p] * inverse_metric[p][q] * curvature[j][q]
                   for p in indices for q in indices)

    first = (-1, 2, 1, -2, 0)
    second = (-1, 0, 0, 0, 1)
    require(sum(first) == sum(second) == 0, "SU(5) determinant flux")
    curvatures = [tuple(a * x + b * y for x, y in zip(u, v)) for a, b in zip(first, second)]
    matrices = [skew(curvature) for curvature in curvatures]
    contraction = [[sum(contract(matrix, i, j) for matrix in matrices) for j in indices] for i in indices]
    norm_squared_full = sum(inverse_metric[i][j] * contraction[i][j] for i in indices for j in indices)
    require(norm_squared_full == 120, "standard-trace contraction")
    require(all(contraction[i][j] == norm_squared_full * metric[i][j] / 4 for i in indices for j in indices),
            "full pointwise internal stress must vanish")
    for a, vector in ((u, (0, 0, 1, 0)), (v, (1, -1, 0, 0))):
        matrix = skew(a)
        require(all(sum(matrix[i][j] * vector[j] for j in indices) == 0 for i in indices),
                "Wilson twist direction must be in the magnetic kernel")
        require(Q(vector[0] + vector[2], 4) == Q(1, 4), "quarter holonomy on kernel direction")
    twist_weights = (0, 1, 1, 1, -3)
    require(sum(twist_weights) == 0 and all(weight % 4 for weight in twist_weights[1:]),
            "determinant twist and absence of neutral kernel holonomy for rank-two lines")
    chern = [a * f - b * e + c * d for a, b, c, d, e, f in curvatures]
    require(chern == [3, 0, 0, 0, 0], "line indices on marked T4")
    return {"indices": chern, "trace_F_mn_F_mn_in_period_units": norm_squared_full,
            "nonzero_internal_stress_components": 0, "twist_weights": twist_weights}


def main():
    light_bound = duration_interval(Q(1, 20), 2)
    flux_bound = duration_interval(Q(1, 20), 8)
    acceleration_bound = duration_interval(Q(1, 3), 8)
    samples = [integrate_cosmic_time(ratio) for ratio in (0, 0.000001, 0.5, 1, 1.000001, 1.5)]
    require(samples[0] > samples[1] > samples[2] > samples[3] > samples[4] > samples[5],
            "cosmic-time comparison across both signs")
    for index, bound in ((0, light_bound), (3, flux_bound)):
        require(abs(samples[index] - float(bound[0])) < 1e-7, "cosmic-time and analytic durations disagree")
        require(abs(samples[index] - samples[index + 1]) < 1e-6,
                "mixed samples must approach the sharp reference crossing")
    result = {
        "e_folds_for_minus_one_to_minus_0p9": {"positive_bulk": light_bound, "nonpositive_bulk": flux_bound},
        "acceleration_e_folds_nonpositive_bulk": acceleration_bound,
        "exact_power_laws": {"pure_positive_bulk": power_law(4), "pure_flux": power_law(8)},
        "cosmic_time_samples": dict(zip(("0", "0.000001", "0.5", "1", "1.000001", "1.5"),
                                        [f"{value:.9f}" for value in samples])),
        "symmetry_compatible_SU5": marked_torus(),
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
