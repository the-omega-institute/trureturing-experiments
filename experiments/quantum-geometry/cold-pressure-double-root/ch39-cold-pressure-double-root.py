"""Exact coefficients and split-pair replay at the cold-pressure threshold."""

from fractions import Fraction as Q


def evaluate(coefficients, value):
    result = 0
    for coefficient in reversed(coefficients):
        result = result * value + coefficient
    return result


def newton(coefficients, initial):
    derivative = tuple(j * coefficient for j, coefficient in enumerate(coefficients) if j)
    root = initial
    for _ in range(12):
        root -= evaluate(coefficients, root) / evaluate(derivative, root)
    assert abs(evaluate(coefficients, root)) < 1e-12
    return root


def oscillator_coefficients(epsilon):
    # The real polynomial before continuation: take zeta=i(1+epsilon*x).
    # Its scalar factor after dividing by i*epsilon^2 has rational coefficients.
    return (-3, -3 * epsilon, -3 + Q(9, 2) * epsilon**2,
            -epsilon + 6 * epsilon**3, Q(3, 2) * epsilon**4)


def check_exact_normalizations():
    # The oscillator fixture has r=1, c_s=1/3, sigma^2=3 and kappa_0=2.
    scalar_speed = Q(1, 3)
    coupling = 2
    assert coupling / (6 * scalar_speed) == 1
    for epsilon in (Q(1, 4), Q(1, 16), Q(1, 32)):
        for x in (Q(-7, 3), Q(0), Q(5, 2)):
            y = 1 + epsilon * x
            original = -y**3 + 3*y - 2
            original += epsilon**2 * y**2 * (y**2 - 3) / (2 * scalar_speed)
            assert original == epsilon**2 * evaluate(oscillator_coefficients(epsilon), x)

    # The conditional diagonal fixture has Delta=6. The predicted shift 1+i
    # has square 2i, verified componentwise.
    delta = 6
    real_part = imaginary_part = 1
    assert real_part**2 - imaginary_part**2 == 0
    assert 2 * real_part * imaginary_part == Q(delta, 3)


def check_split_pairs():
    for resolution in (8, 16, 32, 64):
        small_parameter = Q(1, resolution)
        oscillator_roots = [
            1j * newton(oscillator_coefficients(small_parameter), -sign * 1j)
            for sign in (-1, 1)
        ]
        for sign, root in zip((-1, 1), oscillator_roots):
            assert abs(root - sign) < float(small_parameter)

        # Substitution zeta=i(1+delta*x), epsilon=delta^2, in
        # f(zeta)-6*epsilon*zeta^2 and division by epsilon.
        delta = float(small_parameter)
        diagonal_coefficients = (
            6, 12*delta, 6*delta**2 - 3j, -1j*delta
        )
        diagonal_roots = [
            1j * newton(diagonal_coefficients, sign * (1 - 1j))
            for sign in (-1, 1)
        ]
        for sign, root in zip((-1, 1), diagonal_roots):
            assert abs(root - sign * (1 + 1j)) < 4 * delta

        print(f"resolution={resolution:2d}  "
              f"oscillator Re(offset)={oscillator_roots[1].real:.9f}  "
              f"diagonal Re(scaled offset)={diagonal_roots[1].real:.9f}")


if __name__ == "__main__":
    check_exact_normalizations()
    check_split_pairs()
    print("Exact coefficient signs and both critical split pairs verified.")
