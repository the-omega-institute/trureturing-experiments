from fractions import Fraction as Q
from math import isclose, sqrt


def spectral_moments(reference_weight):
    # Exact transverse coefficients for one normalized real oscillator,
    # with k=M_P=1 and a=1/2.
    rod_kinetic = reference_weight / (1 + 2 * reference_weight)
    aether_potential = Q(3, 5) + reference_weight / 8 - rod_kinetic
    rod_potential = (1 + 2 * reference_weight) / 4
    trace = aether_potential + rod_potential + rod_kinetic
    determinant = aether_potential * rod_potential
    discriminant = sqrt(trace**2 - 4 * determinant)
    frequency_sq_high = (float(trace) + discriminant) / 2
    frequency_sq_low = (float(trace) - discriminant) / 2

    high_residue = (frequency_sq_high - float(aether_potential)) / discriminant
    low_residue = (float(aether_potential) - frequency_sq_low) / discriminant
    frequencies = (sqrt(frequency_sq_high), sqrt(frequency_sq_low))
    weights = tuple(
        residue / (2 * float(rod_kinetic) * frequency)
        for residue, frequency in zip((high_residue, low_residue), frequencies)
    )
    assert all(weight > 0 for weight in weights)
    vacuum_variance = sum(weights)
    first_moment = sum(weight * frequency for weight, frequency in zip(weights, frequencies))
    second_moment = sum(weight * frequency**2 for weight, frequency in zip(weights, frequencies))
    exact_first_moment = 1 / (2 * rod_kinetic)
    assert isclose(first_moment, float(exact_first_moment), rel_tol=1e-12)
    return vacuum_variance, first_moment, second_moment


def main():
    variance_cap = Q(1, 4)
    sharp_coefficient = 1 / (16 * variance_cap)
    print("One normalized shear mode with k=M_P=1 and target variance 1/4.")
    for reference_weight in (Q(1, 2), Q(1, 16), Q(1, 256), Q(1, 4096), Q(1, 65536)):
        tensor_mass_sq = reference_weight / 2
        kinetic = reference_weight / (1 + 2 * reference_weight)
        assert tensor_mass_sq / (2 * kinetic) == (1 + 2 * reference_weight) / 4
        vacuum_variance, first_moment, second_moment = spectral_moments(reference_weight)
        assert vacuum_variance > variance_cap
        lower_energy = first_moment / (4 * variance_cap) - second_moment / (2 * first_moment)
        squeeze_ratio = float(variance_cap) / vacuum_variance
        occupation = (squeeze_ratio + 1 / squeeze_ratio - 2) / 4
        upper_energy = occupation * first_moment / vacuum_variance
        assert lower_energy <= upper_energy
        scaled = float(tensor_mass_sq)
        print(f"eta={float(reference_weight):.8f}  {scaled * lower_energy:.9f} <= mu_T² E_min <= {scaled * upper_energy:.9f}")
    assert abs(scaled * lower_energy - float(sharp_coefficient)) < 1e-5
    assert abs(scaled * upper_energy - float(sharp_coefficient)) < 1e-5


if __name__ == "__main__":
    main()
