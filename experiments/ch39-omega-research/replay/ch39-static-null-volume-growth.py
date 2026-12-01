"""用精确有理数复算光学零收敛、Jacobi 比较的算例和两个词球计数。"""

import json
from fractions import Fraction as Q
from math import comb


def require(condition, case):
    if not condition:
        raise ArithmeticError(case)


def conformal_flat_ricci(value, gradient, hessian):
    """从 g 的坐标二阶 jet 计算 Ricci，坐标顺序为 t, x, y, z。"""
    signs = (-1, 1, 1, 1)
    indices = range(len(signs))

    def metric_grad(i, j, axis):
        return (i == j) * signs[i] * (-2 * gradient[axis] / value**3)

    def metric_hess(i, j, axis, other):
        scale = 6 * gradient[axis] * gradient[other] / value**4
        scale -= 2 * hessian[axis][other] / value**3
        return (i == j) * signs[i] * scale

    gamma = {}
    gamma_grad = {}
    for upper in indices:
        inverse = signs[upper] * value**2
        for i in indices:
            for j in indices:
                numerator = (
                    metric_grad(j, upper, i)
                    + metric_grad(i, upper, j)
                    - metric_grad(i, j, upper)
                )
                gamma[upper, i, j] = inverse * numerator / 2
                for axis in indices:
                    inverse_grad = 2 * signs[upper] * value * gradient[axis]
                    numerator_grad = (
                        metric_hess(j, upper, i, axis)
                        + metric_hess(i, upper, j, axis)
                        - metric_hess(i, j, upper, axis)
                    )
                    gamma_grad[upper, i, j, axis] = (
                        inverse_grad * numerator + inverse * numerator_grad
                    ) / 2

    ricci = {}
    for i in indices:
        for j in indices:
            derivative = sum(
                gamma_grad[a, i, j, a] - gamma_grad[a, i, a, j]
                for a in indices
            )
            product = sum(
                gamma[a, a, b] * gamma[b, i, j]
                - gamma[a, j, b] * gamma[b, i, a]
                for a in indices
                for b in indices
            )
            ricci[i, j] = derivative + product
    return ricci


def verify_conformal_identity():
    x, y, z = Q(1, 4), Q(-1, 3), Q(1, 2)
    value = 2 + x*x + 2*x*y + 3*y*y + 2*z*z
    gradient = (Q(0), 2*x + 2*y, 2*x + 6*y, 4*z)
    hessian = (
        (0, 0, 0, 0),
        (0, 2, 2, 0),
        (0, 2, 6, 0),
        (0, 0, 0, 4),
    )
    ricci = conformal_flat_ricci(value, gradient, hessian)
    laplacian = sum(hessian[i][i] for i in range(1, 4))
    gradient_norm = sum(component**2 for component in gradient[1:])
    scalar = laplacian / value - 3 * gradient_norm / value**2
    signs = (-1, 1, 1, 1)
    for (i, j), actual in ricci.items():
        expected = 2 * hessian[i][j] / value + scalar * signs[i] * (i == j)
        require(actual == expected, ("Ricci", i, j, actual, expected))

    null_vectors = (
        (1, 1, 0, 0),
        (1, 0, 1, 0),
        (1, 0, 0, 1),
        (1, Q(3, 5), Q(4, 5), 0),
    )
    contractions = []
    for vector in null_vectors:
        require(
            sum(sign * component**2 for sign, component in zip(signs, vector)) == 0,
            ("null vector", vector),
        )
        actual = sum(value_ij * vector[i] * vector[j] for (i, j), value_ij in ricci.items())
        hessian_value = sum(
            hessian[i][j] * vector[i] * vector[j]
            for i in range(1, 4)
            for j in range(1, 4)
        )
        require(actual == 2 * hessian_value / value > 0, ("null Ricci", vector, actual))
        contractions.append(str(actual))
    return {"v": str(value), "null_contractions": contractions}


def verify_spherical_rays():
    amplitude = Q(1, 2)
    rows = []
    for parameter in (Q(0), Q(1, 3), Q(1, 2), Q(1), Q(2), Q(3)):
        denominator = 1 + parameter**2
        sine = 2 * parameter / denominator
        cosine = (1 - parameter**2) / denominator
        # 对有理参数微分，再乘 dt/dr。
        parameter_prime = denominator / 2
        sine_prime = 2 * (1 - parameter**2) / denominator**2 * parameter_prime
        cosine_prime = -4 * parameter / denominator**2 * parameter_prime
        value = 1 + amplitude * cosine
        value_prime = amplitude * cosine_prime
        value_second = -amplitude * sine_prime
        jacobi_second = cosine_prime
        optical_curvature = 2 + 2 * value_second / value
        wronskian = sine_prime * value - sine * value_prime
        wronskian_prime = jacobi_second * value - sine * value_second
        require(sine**2 + cosine**2 == 1, ("half-angle", parameter))
        require(Q(1, 2) <= value <= Q(3, 2), ("lapse bounds", parameter, value))
        require(optical_curvature == 2 / value > 0, ("spherical T", parameter))
        require(wronskian == cosine + amplitude, ("spherical W", parameter))
        require(wronskian_prime == -sine <= 0, ("spherical W prime", parameter))
        rows.append([str(component) for component in (parameter, value, wronskian, wronskian_prime)])

    cut_jacobi, cut_jacobi_prime = Q(0), Q(-1)
    cut_wronskian = cut_jacobi_prime * (1 - amplitude) - cut_jacobi * 0
    require(cut_wronskian == Q(-1, 2), ("spherical first cut", cut_wronskian))
    return {"rows_t_v_W_Wprime": rows, "first_cut_j_W": [str(cut_jacobi), str(cut_wronskian)]}


def verify_noncompact_example():
    rows = []
    for inverse_warp in (Q(1, 4), Q(1, 2), Q(1), Q(2), Q(4)):
        warp = 1 / inverse_warp
        radial_sectional = -warp / warp
        tangent_sectional = (-1 - warp**2) / warp**2
        log_derivative = 1 + inverse_warp**2 / 2
        log_second = -inverse_warp**2
        radial = 2 * radial_sectional + 2 * (log_second + log_derivative**2)
        tangent = radial_sectional + tangent_sectional + 2 * log_derivative
        require(radial == inverse_warp**4 / 2 > 0, ("noncompact radial T", inverse_warp))
        require(tangent == 0, ("noncompact tangential T", inverse_warp))
        rows.append([str(component) for component in (inverse_warp, radial, tangent)])
    return rows


def verify_word_balls(radius):
    free_ball = {()}
    free_shell = {()}
    lattice_ball = {(0, 0, 0)}
    lattice_shell = {(0, 0, 0)}
    lattice_steps = ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))
    rows = [[0, 1, 1]]
    for length in range(1, radius + 1):
        free_shell = {
            word + (symbol,)
            for word in free_shell
            for symbol in (1, -1, 2, -2)
            if not word or word[-1] != -symbol
        }
        free_ball.update(free_shell)
        lattice_shell = {
            (x + dx, y + dy, z + dz)
            for x, y, z in lattice_shell
            for dx, dy, dz in lattice_steps
        } - lattice_ball
        lattice_ball.update(lattice_shell)
        require(len(free_ball) == 2 * 3**length - 1, ("free ball", length))
        lattice_count = sum(comb(3, j) * 2**j * comb(length, j) for j in range(4))
        require(len(lattice_ball) == lattice_count, ("lattice ball", length))
        rows.append([length, len(free_ball), len(lattice_ball)])
    return rows


if __name__ == "__main__":
    result = {
        "conformal_coordinate_jet": verify_conformal_identity(),
        "sphere": verify_spherical_rays(),
        "noncompact_rows_e_minus_z_T_radial_T_tangent": verify_noncompact_example(),
        "word_balls_radius_F2_Z3": verify_word_balls(6),
    }
    print(json.dumps(result, sort_keys=True))
