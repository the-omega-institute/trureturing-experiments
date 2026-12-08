"""Check the exact standing tensor curvature and its homogeneous shear force."""

from decimal import Decimal as D, localcontext
from fractions import Fraction


def geometry(beta, amplitude, sine, cosine):
    """Contract the Christoffel symbols of the unit-volume diagonal metric."""
    metric = ((-2 * beta).exp(), (beta + amplitude * cosine).exp(),
              (beta - amplitude * cosine).exp())
    rate = (D(0), -amplitude * sine, amplitude * sine)
    rate_derivative = (D(0), -amplitude * cosine, amplitude * cosine)
    derivative = [value * first for value, first in zip(metric, rate)]
    second = [
        value * (first**2 + next_first)
        for value, first, next_first in zip(metric, rate, rate_derivative)
    ]

    def connection(upper, left, right):
        numerator = (derivative[upper] if left == 0 and right == upper else 0)
        numerator += (derivative[upper] if right == 0 and left == upper else 0)
        numerator -= (derivative[left] if upper == 0 and left == right else 0)
        return numerator / (2 * metric[upper])

    def connection_derivative(upper, left, right):
        numerator = (second[upper] if left == 0 and right == upper else 0)
        numerator += (second[upper] if right == 0 and left == upper else 0)
        numerator -= (second[left] if upper == 0 and left == right else 0)
        return numerator / (2 * metric[upper]) - rate[upper] * connection(upper, left, right)

    curvature = D(0)
    for axis in range(3):
        ricci = connection_derivative(0, axis, axis)
        ricci -= sum(
            connection(left, axis, right) * connection(right, axis, left)
            for left in range(3)
            for right in range(3)
        )
        curvature += ricci / metric[axis]
    return curvature


def radiation_energy(momentum_sq):
    # Unit background m0=3, s=4. Invert x=y/(1-y)^(2/3).
    target = momentum_sq / 16
    speed_sq = target
    one_third = D(1) / 3
    for _ in range(8):
        one_minus = 1 - speed_sq
        inverse_factor = (-(2 * one_third) * one_minus.ln()).exp()
        slope = inverse_factor * (1 + 2 * one_third * speed_sq / one_minus)
        speed_sq -= (speed_sq * inverse_factor - target) / slope
    return 3 * (1 + speed_sq / 3) * (-one_third * (1 - speed_sq).ln()).exp()


def trace_residual(beta, amplitude, sine, cosine, quartic):
    scale = (2 * beta).exp()
    t2 = -scale * sine**2 / 8
    t2_dx = -scale * sine * cosine / 4
    t2_dxx = -scale * (cosine**2 - sine**2) / 4
    trace = -3 + amplitude**2 * t2
    trace_dx = amplitude**2 * t2_dx
    if quartic:
        trace += amplitude**4 * (t2**2 / 6 - scale * t2_dx**2 / 36)
        trace_dx += amplitude**4 * (t2 * t2_dx / 3 - scale * t2_dx * t2_dxx / 18)
    curvature = geometry(beta, amplitude, sine, cosine)
    assert abs(curvature + scale * amplitude**2 * sine**2 / 2) < D("1e-58")
    pressure = radiation_energy(4 * scale * trace_dx**2 / 9)
    return abs(-trace**2 / 3 - curvature / 2 + pressure)


def exact_means():
    sin_sq = Fraction(1, 2)
    sin_fourth = Fraction(3, 8)
    sin_cos_sq = Fraction(1, 8)
    # At beta=0, the quartic pieces carry powers two and three of e^(2 beta).
    quadratic_h = sin_sq / 4
    quartic_trace_square = -2 * sin_fourth / (64 * 6)
    quartic_pressure = 2 * sin_cos_sq / (16 * 36)
    quartic_h = quartic_trace_square + quartic_pressure
    quadratic_force = 2 * quadratic_h
    quartic_force = 4 * quartic_trace_square + 6 * quartic_pressure
    assert (quadratic_h, quartic_h, quadratic_force, quartic_force) == (
        Fraction(1, 8), Fraction(-7, 4608), Fraction(1, 4), Fraction(-1, 192)
    )
    print(f"Hamiltonian mean coefficients {quadratic_h}, {quartic_h}.")
    print(f"Shear derivatives of the same coefficients {quadratic_force}, {quartic_force}.")


def main():
    exact_means()
    with localcontext() as context:
        context.prec = 70
        for beta in (D("-0.2"), D(0), D("0.15")):
            for sine, cosine in ((D(3) / 5, D(4) / 5), (D(5) / 13, D(12) / 13)):
                large = D(1) / 80
                small = large / 2
                ratios = []
                for quartic, power in ((False, 4), (True, 6)):
                    ratio = (
                        trace_residual(beta, large, sine, cosine, quartic)
                        / trace_residual(beta, small, sine, cosine, quartic)
                    )
                    assert abs(ratio / (2**power) - 1) < D("0.006")
                    ratios.append(float(ratio))
                print(f"beta={beta}, sin(x)={sine:.4f}, residual halving ratios "
                      f"{ratios[0]:.6f}, {ratios[1]:.6f}.")


if __name__ == "__main__":
    main()
