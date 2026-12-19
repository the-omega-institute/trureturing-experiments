#!/usr/bin/env python3
"""Replay the nonlinear outgoing Riccati expansion for W=k, d=exp(-t)/k²."""

import math


def square(coefficients, degree):
    result = [0j] * (degree + 1)
    for left, left_value in enumerate(coefficients[:degree + 1]):
        for right, right_value in enumerate(coefficients[:degree - left + 1]):
            result[left + right] += left_value * right_value
    return result


def outgoing_series(k, degree):
    # Substitute S = sum_n s[n] exp(-n t) directly into the Riccati ODE.
    result = [0j] * (degree + 1)
    for n in range(1, degree + 1):
        convolution = sum(result[p] * result[n - 1 - p] for p in range(n))
        result[n] = (int(n == 1) - convolution) / (k**2 * (-n - 2j * k))
    return result


def endpoint_step(k, endpoint):
    degree = 2 * (len(endpoint) - 1) + 1
    quadratic = square(endpoint, degree - 1)
    padded = endpoint + [0j] * (degree + 1 - len(endpoint))
    defect = [0j] * (degree + 1)
    for n in range(1, degree + 1):
        defect[n] = (-n - 2j * k) * padded[n] + (quadratic[n - 1] - int(n == 1)) / k**2
    return [value + error / (2j * k) for value, error in zip(padded, defect)]


def evaluate(coefficients, x):
    result = 0j
    for coefficient in reversed(coefficients):
        result = result * x + coefficient
    return result


def main():
    x = math.exp(-0.5)
    momenta = (4, 8, 16, 32)
    errors = {order: [] for order in range(5)}
    for k in momenta:
        # |s[n]| <= (1/4)^n by the coefficient recurrence for k >= 4.
        # Thus at x <= 1 a degree-40 truncation has tail below 2^-80.
        exact = evaluate(outgoing_series(k, 40), x)
        assert abs(exact - evaluate(outgoing_series(k, 24), x)) < 2e-16
        endpoint = [0j]
        for order in errors:
            error = abs(exact - evaluate(endpoint, x))
            scaled = error * k ** (order + 3) * 2 ** (order + 1) / x
            errors[order].append(scaled)
            if order < max(errors):
                endpoint = endpoint_step(k, endpoint)

    for order, scales in errors.items():
        assert all(0.95 < scale < 1.05 for scale in scales), (order, scales)
        assert abs(scales[-1] - 1.0) < 2e-4, (order, scales)
        print(f"order {order}: k^{order + 3} residual / leading coefficient = {scales[-1]:.8f}")


if __name__ == "__main__":
    main()
