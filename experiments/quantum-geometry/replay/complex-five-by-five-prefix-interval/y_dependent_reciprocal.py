"""Exact checks for the variable reciprocal and closed-interval estimates."""

from fractions import Fraction as Q


def require(label, condition):
    if not condition:
        raise ValueError(label)


def evaluate(coefficients, y):
    value = Q(0)
    for coefficient in reversed(coefficients):
        value = value * y + coefficient
    return value


def derivative(coefficients):
    return tuple(power * coefficient for power, coefficient in enumerate(coefficients) if power)


def convex_floor(coefficients, left, right, anchor=None):
    first = derivative(coefficients)
    second = derivative(first)
    require("closed interval and concave second derivative", left < right and second[2] < 0)
    curvature = min(evaluate(second, left), evaluate(second, right))
    require("positive curvature", curvature > 0)
    if anchor is None:
        require("decreasing through the right endpoint", evaluate(first, right) < 0)
        return evaluate(coefficients, right)
    require("anchor inside the interval", left < anchor < right)
    return evaluate(coefficients, anchor) - evaluate(first, anchor)**2 / (2 * curvature)


def check_cutoff(cutoff):
    A = 3 - cutoff / 5
    B = Q(50, 3) * A**2
    gamma, s = Q(25, 24), Q(57, 200)
    lower_y, upper_y = Q(11, 80), Q(833, 2000)
    lower_R, upper_R = Q(3383, 20000), Q(9, 20)
    b, t2, k, theta = Q(1, 25), Q(49, 50), Q(31, 125), Q(5, 8)
    h = 1 - A - s

    require("cutoff and crossing ranges", 0 < cutoff < Q(7177, 500) < 15 and 0 < s < Q(1, 2))
    require("crossing count", 2 < 3 - A - A / s and 3 + A * (1 / s - 1) < 4)
    initial_v = Q(27, 125)
    require("preliminary reciprocal cap", 0 < initial_v <= Q(1, 4) and 6 * initial_v**2 > B)
    initial_K = 6 / (3 + 2 * initial_v)
    initial_cs = (2 + initial_K / 54) * s
    center = initial_cs / (2 * gamma)
    slack = B - initial_cs * h + gamma * center**2
    require("preliminary center", 0 < lower_y < center < upper_y < 4 * A)
    for endpoint in (lower_y, upper_y):
        require(f"preliminary y exclusion at {endpoint}", gamma * (endpoint - center)**2 > slack)

    require("lower R bound", h - upper_y > lower_R)
    require("upper R bound", (B - gamma * lower_y**2) / initial_cs < upper_R)
    require("sorted comparison ranges", 0 < 2 * b < lower_R < upper_R < 2 * t2 - 1 < 1)
    require("second mode exclusion", 2 * (1 - t2) * (t2 - upper_R) > slack)

    v_star = Q(7, 40)
    v_max = v_star / 2 + B / (12 * v_star)
    require("variable reciprocal range", B == gamma * (4 * A)**2 and 0 < v_star / 2 < v_max < Q(1, 4))
    D0, D2 = 3 + 2 * v_max, gamma / (6 * v_star)
    require("denominator bound", D0 - D2 * (4 * A)**2 > 3)

    def scaled_polynomial(constant, linear, latitude_constant, latitude_linear):
        # (D0 - D2*y**2) * (constant + linear*y + gamma*y**2) plus the latitude term.
        return (
            D0 * constant + latitude_constant / 9,
            D0 * linear + latitude_linear / 9,
            D0 * gamma - D2 * constant,
            -D2 * linear,
            -D2 * gamma,
        )

    fifth = scaled_polynomial(
        2 * s * h + 2 * b * (h - b) - B, -2 * (s + b), s * h, -s,
    )
    fifth_floor = convex_floor(fifth, lower_y, upper_y, Q(317, 1000))
    require("fifth mode exclusion", fifth_floor > 0)

    require("separation from the fifth mode", min(s, lower_R - b) > b)
    require("off-diagonal weight floor", min(s * lower_R, k / 2) > s * b)
    require("two larger off-diagonal weights", t2**2 * min(s, lower_R - b) > k / 2)
    require("principal minor weights", 0 < theta < 1 and theta * t2**2 * (s + lower_R - b) > k)
    penalty = theta / (1 - theta) * 2 * (Q(1, 4) + 1 - t2)
    require("principal minor error penalty", penalty == Q(9, 10))
    rho_max = Q(5, 27)
    require("marginal spread absorption", Q(5, 6) > rho_max * k / (10 * lower_y))
    require("fifth mode absorption", 2 * (lower_R - b) > rho_max * (s + k / 4 + penalty))

    switch = h - k / (2 * s)
    require("closed branch coverage", lower_y < switch < upper_y)
    constant_branch = scaled_polynomial(
        2 * s * h - B, -2 * s, s * h + 5 * (k * (1 - A) / 4 + k / 2), -s - 5 * k / 4,
    )
    descending_branch = scaled_polynomial(
        2 * s * h - B, -2 * s, s * h + 5 * (k * (1 - A) / 4 + s * h), -s - 5 * (k / 4 + s),
    )
    require("branch agreement", evaluate(constant_branch, switch) == evaluate(descending_branch, switch))
    constant_floor = convex_floor(constant_branch, lower_y, switch)
    descending_floor = convex_floor(descending_branch, switch, upper_y, Q(38, 125))
    require("positive excess on both branches", min(constant_floor, descending_floor) > 0)


if __name__ == "__main__":
    cutoff = Q(28707, 2000)
    check_cutoff(cutoff)
    print(f"PASS: no feasible trace >= {cutoff}")
