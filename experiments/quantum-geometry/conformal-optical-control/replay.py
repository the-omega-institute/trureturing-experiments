"""Bound the finite conformal stress correction and integrate the timelike observables."""
from fractions import Fraction
from math import expm1, sqrt


EPSILON = Fraction(1, 10000)
DETECTOR = 10
ENERGY = 2


def dominant_energy_margin():
    """Lower bound for 8π exp(2φ) (ρ − max(|p_r|, |p_t|)) on 2 ≤ r ≤ 6."""
    # The orthonormal Hessian entries and squared gradient in the original metric.
    h_time = EPSILON / 48
    h_radial = EPSILON * (Fraction(3, 2) + Fraction(1, 32))
    h_angular = EPSILON / 2
    gradient_sq = EPSILON**2
    density_error = 2 * h_radial + 4 * h_angular + gradient_sq
    radial_error = 2 * h_time + 4 * h_angular + 3 * gradient_sq
    angular_error = 2 * (h_time + h_radial + h_angular) + gradient_sq
    initial_margin = Fraction(6, 512) * Fraction(11, 12)
    return initial_margin - density_error - max(radial_error, angular_error)


def transit_differences(energy, intervals):
    """Matched-energy transit differences through the perturbed annulus on both legs."""
    if energy <= 1 or intervals <= 0 or intervals % 2:
        raise ValueError("Use an unbound orbit and a positive even Simpson panel count.")
    step = 4 / intervals
    coordinate_time = 0.0
    radial_action = 0.0
    for i in range(intervals + 1):
        r = 2 + i * step
        f = 1 - r*r / 256
        lapse = (3/4)**0.75 * f**(-0.25)
        radial_scale = 1 / sqrt(f)
        x = (r - 2) / 4
        bump = 64 * x**3 * (1 - x)**3
        ratio = (lapse / energy)**2
        delta = ratio * expm1(2 * float(EPSILON) * bump)
        original = sqrt(1 - ratio)
        deformed = sqrt(1 - ratio - delta)
        weight = 1 if i in (0, intervals) else (4 if i % 2 else 2)
        # Rationalize both differences to retain the small conformal signal.
        common = weight * radial_scale / lapse * delta / (original + deformed)
        coordinate_time += common / (original * deformed)
        radial_action -= energy * common
    scale = 2 * step / 3
    return scale * coordinate_time, scale * radial_action


def main():
    bound = dominant_energy_margin()
    assert bound > Fraction(9, 1000)
    print(f"Exact DEC lower bound on the annulus: {bound} = {float(bound):.11f}")
    coarse = transit_differences(ENERGY, 256)
    fine = transit_differences(ENERGY, 512)
    assert all(abs(a-b) < 1e-12 for a, b in zip(coarse, fine))
    coordinate_time, action = fine
    proper_time = sqrt(1 - 2/DETECTOR) * coordinate_time
    assert proper_time > 0 and action < 0
    energy_step = 0.00001
    above = transit_differences(ENERGY + energy_step, 512)[1]
    below = transit_differences(ENERGY - energy_step, 512)[1]
    assert abs((above-below)/(2*energy_step) - coordinate_time) < 5e-13
    print(f"External proper transit-time difference: {proper_time:.12g} GM/c³")
    print(f"Reduced radial action difference: {action:.12g} GM/c per unit mass")


if __name__ == "__main__":
    main()
