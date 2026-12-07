from fractions import Fraction as Q
from math import pi, sqrt


def dimensionless_coefficients(reference_ratio):
    gyro_squared = reference_ratio / (1 + 2 * reference_ratio)
    potential_aether = Q(3, 5) + reference_ratio / 8 - gyro_squared
    potential_rod = (1 + 2 * reference_ratio) / 4
    return potential_aether, potential_rod, gyro_squared


def rod_covariance(potential_aether, potential_rod, gyro_squared):
    sum_frequencies = sqrt(potential_aether) + sqrt(potential_rod)
    return sum_frequencies / (2 * sqrt(potential_rod) * sqrt(sum_frequencies**2 + gyro_squared))


def rod_covariance_integral(potential_aether, potential_rod, gyro_squared):
    def integrand(parameter):
        # Substitute Fourier frequency nu = parameter / (1 - parameter).
        numerator_aether = parameter**2 + potential_aether * (1 - parameter)**2
        numerator_rod = parameter**2 + potential_rod * (1 - parameter)**2
        return numerator_aether / (
            numerator_aether * numerator_rod + gyro_squared * parameter**2 * (1 - parameter)**2
        )

    intervals = 512
    weighted = sum((4 if i % 2 else 2) * integrand(i / intervals) for i in range(1, intervals))
    return (integrand(0) + weighted + integrand(1)) / (3 * intervals * pi)


def main():
    # omega_a^2/k^2 > 1/10 and omega_r^2/k^2 > 1/4.
    # The sum of the square roots exceeds 1/sqrt(2).
    assert Q(1, 10) > Q(1, 4)**2
    assert (Q(1, 4) + Q(1, 2))**2 > Q(1, 2)
    potentials = dimensionless_coefficients(Q(1, 2))
    assert potentials == (Q(33, 80), Q(1, 2), Q(1, 4))
    first, second, gyro = potentials
    assert first + second + gyro == Q(93, 80)
    assert first * second == Q(33, 160)
    stable_covariance = rod_covariance(*potentials)
    independent_covariance = rod_covariance_integral(*(float(x) for x in potentials))
    assert abs(stable_covariance - independent_covariance) < 1e-10

    print("For k=M_P=1, detected the sharp lower limit of mu_T² Var(material shear).")
    for reference_ratio in (Q(1, 2), Q(1, 16), Q(1, 256), Q(1, 4096), Q(1, 65536)):
        finite_gap_product = (1 + 2 * reference_ratio) * rod_covariance(
            *dimensionless_coefficients(reference_ratio)
        ) / 2
        assert finite_gap_product > 0.5
        print(f"eta = {float(reference_ratio):.8f}, mass² times variance = {finite_gap_product:.9f}")


if __name__ == "__main__":
    main()
