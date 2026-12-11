"""Exact replay of the complex five-mode bound with interval-specific minor weights."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


landed = run_path(str(Path(__file__).with_name("y_dependent_reciprocal.py")))
require = landed["require"]
evaluate = landed["evaluate"]
derivative = landed["derivative"]
convex_floor = landed["convex_floor"]


def closed_floor(polynomial, left, right):
    first = derivative(polynomial)
    second = derivative(first)
    require("closed interval and positive curvature",
            left < right and second[2] < 0
            and min(evaluate(second, left), evaluate(second, right)) > 0)
    if evaluate(first, left) >= 0:
        return evaluate(polynomial, left)
    if evaluate(first, right) <= 0:
        return evaluate(polynomial, right)
    return convex_floor(polynomial, left, right, (left + right) / 2)


def check_cutoff(cutoff):
    require("cutoff improves the merged bound", 0 < cutoff < Q(28707, 2000))
    A = 3 - cutoff / 5
    B = Q(50, 3) * A**2
    gamma, s, b, t2 = Q(25, 24), Q(7, 25), Q(47, 1000), Q(97, 100)
    h = 1 - A - s
    lower_y, upper_y = Q(1, 8), Q(43, 100)
    require("crossing ranges", 0 < s < Q(1, 2) and 2 < 3 - A - A / s
            and 3 + A * (1 / s - 1) < 4)

    initial_v = Q(11, 50)
    require("preliminary reciprocal cap", 0 < initial_v <= Q(1, 4) and 6 * initial_v**2 > B)
    initial_K = 6 / (3 + 2 * initial_v)
    initial_cs = (2 + initial_K / 54) * s
    center = initial_cs / (2 * gamma)
    slack = B - initial_cs * h + gamma * center**2
    require("preliminary y window", 0 < lower_y < center < upper_y < 4 * A)
    for endpoint in (lower_y, upper_y):
        require(f"preliminary y exclusion at {endpoint}", gamma * (endpoint - center)**2 > slack)
    upper_R = (B - gamma * lower_y**2) / initial_cs
    require("sorted comparison ranges", 0 < 2 * b < h - upper_y < upper_R < 2 * t2 - 1 < 1)
    require("second mode exclusion", 2 * (1 - t2) * (t2 - upper_R) > slack)

    v_star = Q(7, 40)
    v_max = v_star / 2 + B / (12 * v_star)
    require("variable reciprocal range",
            B == gamma * (4 * A)**2 and 0 < v_star / 2 < v_max < Q(1, 4))
    D0, D2 = 3 + 2 * v_max, gamma / (6 * v_star)
    require("positive denominator", D0 - D2 * (4 * A)**2 > 3)

    def scaled(constant, linear, latitude_constant, latitude_linear):
        # Multiply the excess by D(y) = D0 - D2*y**2.
        return (
            D0 * constant + latitude_constant / 9,
            D0 * linear + latitude_linear / 9,
            D0 * gamma - D2 * constant,
            -D2 * linear,
            -D2 * gamma,
        )

    fifth = scaled(2 * s * h + 2 * b * (h - b) - B, -2 * (s + b), s * h, -s)
    fifth_floor = convex_floor(fifth, lower_y, upper_y, Q(317, 1000))
    require("fifth mode exclusion", fifth_floor > 0)
    print(f"Fifth-mode exclusion floor after scaling: {fifth_floor}")

    # Each row gives a closed interval, a combined weight, and a retained share.
    intervals = (
        (Q(1, 8), Q(29, 100), Q(411, 1000), Q(41, 50)),
        (Q(29, 100), Q(63, 200), Q(191, 500), Q(4, 5)),
        (Q(63, 200), Q(67, 200), Q(181, 500), Q(79, 100)),
        (Q(67, 200), Q(37, 100), Q(319, 1000), Q(3, 4)),
        (Q(37, 100), Q(43, 100), Q(213, 1000), Q(63, 100)),
    )
    previous = lower_y
    all_floors = []
    for left, right, k, theta in intervals:
        require("closed interval coverage", previous == left < right <= upper_y)
        previous = right
        R_floor = h - right
        rho_cap = Q(5, 9) / (D0 - D2 * right**2)
        require("separation from the fifth mode", min(s, R_floor - b) > b)
        require("small off-diagonal weight", min(s * R_floor, k / 2) > s * b)
        require("two larger off-diagonal weights", t2**2 * min(s, R_floor - b) >= k / 2)
        require("two principal minor weights", 0 < theta < 1
                and theta * t2**2 * (s + R_floor - b) >= k)
        penalty = theta / (1 - theta) * (Q(1, 2) + 2 * (1 - t2))
        require("marginal spread absorption", Q(5, 6) > rho_cap * k / (10 * left))
        require("fifth mode absorption", 2 * (R_floor - b) > rho_cap * (s + k / 4 + penalty))

        switch = h - k / (2 * s)
        constant = scaled(2 * s * h - B, -2 * s,
                          s * h + 5 * (k * (1 - A) / 4 + k / 2), -s - 5 * k / 4)
        descending = scaled(2 * s * h - B, -2 * s,
                            s * h + 5 * (k * (1 - A) / 4 + s * h), -s - 5 * (k / 4 + s))
        require("branch agreement", evaluate(constant, switch) == evaluate(descending, switch))
        pieces = ((constant, left, min(right, switch)),
                  (descending, max(left, switch), right))
        floor = min(closed_floor(polynomial, start, end)
                    for polynomial, start, end in pieces if start < end)
        require(f"positive excess throughout [{left}, {right}]", floor > 0)
        all_floors.append(floor)
        print(f"Scaled excess on [{left}, {right}]: {floor}")
    require("upper endpoint coverage", previous == upper_y)
    print(f"Minimum scaled excess: {min(all_floors)}")
    print(f"Uniform unscaled excess: {min(all_floors) / D0}")


if __name__ == "__main__":
    cutoff = Q(14351, 1000)
    check_cutoff(cutoff)
    print(f"PASS: no feasible trace >= {cutoff}")
