"""Exact known-center phase-cone and complete readout checks."""

from fractions import Fraction as F
from itertools import product


def cossin(half_angle_tangent):
    t = half_angle_tangent
    return (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)


def means(atoms):
    mu = tuple(sum(w * v[i] for w, _, v in atoms) for i in range(2))
    nu = tuple(sum(w * p * v[i] for w, p, v in atoms) for i in range(2))
    return mu, nu


def outcome_probabilities(phase, mu, nu, imaginary, central_sign):
    x, y = phase
    result = {}
    for index, weight in enumerate((0, 1, 0, -1)):
        marginal = (1 + weight * x) / 4
        real, imag = ((x + weight) / 4, 0) if weight else (0, y / 4)
        moment = -(nu[0] * imag + nu[1] * real) if imaginary else mu[0] * real - mu[1] * imag
        for path_sign in (-1, 1):
            result[index, path_sign] = (marginal + path_sign * central_sign * moment) / 2
    assert min(result.values()) >= 0 and sum(result.values()) == 1
    return result


def score_mean(phase, mu, nu, coeffs):
    return sum(
        (coeffs[axis] / 2) * (-2 * central_sign * path_sign) * probability
        for axis, central_sign in product((0, 1), (-1, 1))
        for (index, path_sign), probability in outcome_probabilities(
            phase, mu, nu, axis, central_sign
        ).items()
        if index in (0, 2)
    )


phases = ((F(0), F(1)), (F(3, 5), F(4, 5)), (F(-5, 13), F(-12, 13)),
          (F(1), F(0)), (F(-1), F(0)))
examples = 0
for u, w, relative_width in product(
    (F(1, 12), F(1, 6), F(1, 5)), (F(1, 13), F(1, 7), F(1, 4)),
    (F(1, 2), F(1), F(3, 2))
):
    cos_a, sin_a = cossin(u)
    cos_b, sin_b = cossin(w)
    assert cos_a * cos_b > sin_a * sin_b
    threshold_ratio = cos_a * cos_b / (sin_a * sin_b)
    k = relative_width * threshold_ratio
    p_floor, p_ceiling = F(1, 2 * k), F(1, 2)
    assert p_floor < p_ceiling
    lower, upper = (cos_a, -sin_a), (-sin_b, cos_b)
    if relative_width >= 1:
        prob_upper = sin_a / (sin_a + cos_b)
        p_upper = p_floor * threshold_ratio
        assert p_floor <= p_upper <= p_ceiling
        mu, nu = means(((1 - prob_upper, p_floor, lower), (prob_upper, p_upper, upper)))
        assert mu[1] == nu[0] == 0
        for (x, y), axis, central_sign in product(phases, (0, 1), (-1, 1)):
            positive = outcome_probabilities((x, y), mu, nu, axis, central_sign)
            negative = outcome_probabilities((x, -y), mu, nu, axis, central_sign)
            assert positive == negative
    else:
        edge_total = p_floor * cos_a + p_ceiling * sin_b
        angular_total = sin_a + cos_b
        total = edge_total + angular_total
        coeffs = edge_total / total, angular_total / total
        edge_margin = (p_floor * cos_a * cos_b - p_ceiling * sin_a * sin_b) / total
        assert coeffs[1] * p_floor * cos_a - coeffs[0] * sin_a == edge_margin
        assert coeffs[0] * cos_b - coeffs[1] * p_ceiling * sin_b == edge_margin
        for p, gamma in product((p_floor, p_ceiling), (lower, upper, (1, 0), (0, 1))):
            assert coeffs[0] * gamma[1] + coeffs[1] * p * gamma[0] > 0
        mu, nu = means(((F(2, 5), p_floor, lower), (F(3, 5), p_ceiling, upper)))
        for phase in phases:
            assert score_mean(phase, mu, nu, coeffs) == phase[1] * (
                coeffs[0] * mu[1] + coeffs[1] * nu[0]
            )
    examples += 1
print(f"PASS: {examples} known cones give either the certified score or exact conjugate-phase equality.")


mu, nu = means(((F(2, 3), F(1, 4), (F(7, 25), F(24, 25))),
                (F(1, 3), F(1), (F(7, 25), F(-24, 25)))))
assert sum(x * y for x, y in zip(mu, nu)) < 0
coeffs = F(1, 33), F(32, 33)
assert score_mean((F(0), F(1)), mu, nu, coeffs) > 0
print("PASS: the calibrated-center score preserves orientation on an exact determinant reversal.")
