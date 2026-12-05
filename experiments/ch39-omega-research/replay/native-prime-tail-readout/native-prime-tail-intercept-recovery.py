"""Enclose the Gaussian zero-tail moment and intercept recovery constants."""

from math import factorial

from flint import arb, ctx


def exponential_moment(power, rate):
    return arb(factorial(power)) / rate**(power + 1)


def main():
    ctx.prec = 160
    inv_z = arb("0.001")
    inv_log_density = arb(1)/16
    max_d = arb("0.00001")
    remainder_factor = 2*arb.pi()*max_d
    count_error_ratio = arb("0.75")

    def weighted_moment_bound(power, rate):
        def smooth_moment(index):
            return exponential_moment(index, rate)

        denominator = (
            1/arb(rate) - inv_z/rate**2
            - remainder_factor*(
                count_error_ratio*(2 + inv_z/rate)
                + inv_z*inv_log_density*(1/arb(rate) + 2*inv_z/rate**2)
            )
        )
        assert denominator > 0
        derivative_integral = (
            power*smooth_moment(power - 1) + rate*smooth_moment(power)
            + rate*inv_z*smooth_moment(power + 1)
        )
        derivative_first_moment = (
            power*smooth_moment(power) + rate*smooth_moment(power + 1)
            + rate*inv_z*smooth_moment(power + 2)
        )
        numerator = (
            smooth_moment(power) + inv_z*inv_log_density*smooth_moment(power + 1)
            + remainder_factor*(
                count_error_ratio*derivative_integral
                + inv_z*inv_log_density*derivative_first_moment
            )
        )
        return numerator/denominator

    first_moment = weighted_moment_bound(1, 1)
    second_moment = weighted_moment_bound(2, 2)
    coefficient_error = arb("0.01")
    max_envelope = 1 + coefficient_error
    derivative = first_moment + coefficient_error*second_moment.sqrt()
    assert derivative < max_envelope

    offset = arb("0.34")
    min_sample_center = -coefficient_error + arb("0.99")*offset
    max_sample_center = arb("1.02") + arb("1.01")*offset
    assert min_sample_center > 0
    max_sample_argument = max_sample_center + arb("1.01")*arb.pi()*inv_z/2 + arb("0.002")*inv_z
    assert max_sample_argument < arb("2.03")

    def absolute_envelope_slope(s):
        return s / ((1+s*s)*(1+s*s).sqrt())

    slope_floor = min(
        absolute_envelope_slope(min_sample_center),
        absolute_envelope_slope(max_sample_center),
    )
    assert slope_floor > arb("0.28")

    sqrt_two = arb(2).sqrt()
    transform_remainder = arb("0.00126")
    transform_error = 2*transform_remainder/(1-transform_remainder)
    quadrature_loss = max_envelope*(1-(arb.pi()*coefficient_error/2).cos())
    envelope_motion = derivative*arb("1.01")*arb.pi()*inv_z/2
    timing_error = sqrt_two*max_envelope/500
    amplitude_error = transform_error + coefficient_error + quadrature_loss + envelope_motion + timing_error
    intercept_error = amplitude_error/slope_floor + offset*coefficient_error
    assert intercept_error < arb("0.065")
    amplitude_floor = 1/(1+max_sample_center**2).sqrt()
    carrier_phase_error = (amplitude_error/amplitude_floor).asin()
    assert carrier_phase_error < arb("0.03")

    separate_perturbation_error = (
        transform_error + sqrt_two*(coefficient_error + first_moment/500)
        + first_moment*arb("1.01")*arb.pi()*inv_z/2
        + (1-(arb.pi()*coefficient_error/2).cos())
    )
    separate_intercept_error = separate_perturbation_error/slope_floor + offset*coefficient_error
    assert separate_intercept_error < arb("0.08")


    additive_error = arb("0.001")
    phase_model_error = transform_error + coefficient_error
    unperturbed_amplitude_floor = 1/(1+arb("2.03")**2).sqrt()
    envelope_floor = unperturbed_amplitude_floor-phase_model_error
    quadrature_error = timing_error + envelope_motion + quadrature_loss + sqrt_two*additive_error
    assert envelope_floor > 0
    assert (quadrature_error/envelope_floor).asin() < arb("0.015")
    assert (phase_model_error/unperturbed_amplitude_floor).asin() < arb("0.03")
    assert derivative/envelope_floor < arb("2.4")

    intercept_with_amplitude_error = intercept_error+sqrt_two*additive_error/slope_floor
    assert intercept_with_amplitude_error < arb("0.07")
    min_grid_radius = 1-2*inv_z
    phase_drift_error = arb("0.16")
    assert 1+arb("1.01")*3*arb(3).sqrt()/8 < 2
    assert arb("0.01")*(1+2*inv_z)+phase_drift_error < arb.pi()
    assert phase_drift_error*(1+2*(1+2*inv_z)/(1-2*inv_z)) < arb.pi()
    gain_error_factor = phase_drift_error/(2*min_grid_radius*(1-2*inv_z))
    assert gain_error_factor < arb("0.081")

    center_amplitude_floor = 1/(1+arb("1.02")**2).sqrt()
    center_phase_error = (
        (amplitude_error+sqrt_two*additive_error)/center_amplitude_floor
    ).asin()
    assert center_phase_error < arb("0.027")
    cross_carrier_error = arb("0.054")
    assert arb("0.515")+cross_carrier_error < arb.pi()
    assert 3*cross_carrier_error < arb.pi()
    phase_drift_with_improved_intercept = arb("0.09")+cross_carrier_error*inv_z
    assert phase_drift_with_improved_intercept < arb("0.091")
    joint_gain_error_factor = arb("0.091")/(2*min_grid_radius*(1-2*inv_z))
    assert joint_gain_error_factor < arb("0.046")
    assert (2*cross_carrier_error+arb("0.046"))/arb("0.99") < arb("0.156")
    assert arb("2.7") < arb.pi()
    assert (arb("0.09")+arb("2.7")*inv_z)/(2*min_grid_radius*(1-2*inv_z)) < arb("0.047")
    assert arb("2.7")*(1+inv_z)+arb("0.027") < arb.pi()
    narrow_band_gain_error = (arb("0.09")+arb("0.027")*inv_z)/(2*min_grid_radius*(1-2*inv_z))
    assert narrow_band_gain_error < arb("0.0453")
    assert (2*arb("0.027")+arb("0.0453"))/arb("0.99") < arb("0.101")



    narrow_band_phase_jump = 2*(arb("0.0031")*arb.pi()).sin()
    compensation_radius = arb("1.6")
    assert narrow_band_phase_jump*(compensation_radius/2+arb(1)/4).sqrt() < arb("0.02")
    assert narrow_band_phase_jump*(-compensation_radius).exp()/2 < arb("0.002")

    pilot_radius = arb("0.071")
    adaptive_modulus = 1 / (1 + pilot_radius**2).sqrt()
    coarse_phase = arb("0.0145")
    timing_per_reading = max_envelope / 500
    coarse_error = coefficient_error + sqrt_two * (additive_error + timing_per_reading)
    assert (coarse_error / adaptive_modulus).asin() < coarse_phase
    single_reading_error = coefficient_error + additive_error + timing_per_reading
    refined_error = (
        single_reading_error + (1 - adaptive_modulus) * coarse_phase.sin()
    ) / coarse_phase.cos()
    adaptive_phase = arb("0.0131")
    assert refined_error < adaptive_phase
    adaptive_range = arb("0.0084")
    assert arb.pi() * inv_z / (2 * arb("0.99")) < arb("0.01")
    assert pilot_radius + 2 * adaptive_phase < arb.pi()
    assert 6 * adaptive_phase < arb.pi()
    assert (1 + inv_z) * 2 * adaptive_phase / adaptive_range + adaptive_phase < arb.pi()
    intercept_prediction = adaptive_phase + arb("0.99") * arb("0.081")
    assert (1 + inv_z) * intercept_prediction + arb("0.027") < arb.pi()

    whole_line_range = arb("0.0075")
    whole_line_phase = arb.pi() * whole_line_range / (1 + whole_line_range / 2) - arb("0.004")
    capped_amplitude = arb("0.01948")
    assert 2 * (whole_line_phase / 2).sin() < capped_amplitude
    assert capped_amplitude * (compensation_radius / 2 + arb(1) / 4).sqrt() < arb("0.02")
    assert capped_amplitude * (-compensation_radius).exp() / 2 < arb("0.002")

    fixed_window_range = arb("0.0077")
    fixed_window_phase = arb.pi() * fixed_window_range / (1 + fixed_window_range / 2) - arb("0.004")
    fixed_window_amplitude = arb("0.0201")
    c0, c1, c2 = map(arb, ("0.9011", "-0.4139", "-0.07386"))
    assert fixed_window_phase < fixed_window_amplitude
    assert fixed_window_amplitude * (c0**2 + c1**2 + c2**2).sqrt() < arb("0.02")
    envelope_bound = arb("0.09949")
    assert fixed_window_amplitude * envelope_bound < arb("0.002")
    p0 = 8 - 8 * c0
    p1 = -12 + 16 * c0 + 4 * c1
    p2 = 6 - 10 * c0 - 6 * c1 - 2 * c2
    p3 = -1 + 2 * (c0 + c1 + c2)
    q0 = 64 * envelope_bound**2 - p0**2
    q1 = 112 * envelope_bound**2 + 2 * p0 * p2 - p1**2
    q2 = 60 * envelope_bound**2 - p2**2 + 2 * p1 * p3
    q3 = 13 * envelope_bound**2 - p3**2
    assert q2 > 0 and q1**2 < 4 * q0 * q2 and q3 > 0

    for rate, powers, z_bound, d_bound in ((1, (0,), "1.2", "31"), (2, range(5), "7", "46")):
        for power in powers:
            def integral_derivative(extra_power):
                degree = power + extra_power
                integral = (rate + 2) * exponential_moment(degree, rate)
                integral += rate * inv_z * exponential_moment(degree + 1, rate)
                if power:
                    integral += power * exponential_moment(degree - 1, rate)
                return integral

            gaussian_error = arb(rate) / 2 * exponential_moment(power + 2, rate)
            assert integral_derivative(2) / 32 + gaussian_error < arb(z_bound)
            assert 10 * (integral_derivative(0) + inv_z * integral_derivative(1)) < arb(d_bound)

    finite_scale = arb("0.00000001")
    E1 = (arb("1.2") + 31) * finite_scale
    E2 = (arb(7) + 46) * finite_scale
    assert 2 / (1 - E1) < 3 and arb("2.5") / (arb(".5") - E2) < 6
    assert fixed_window_phase + arb(".004") * finite_scale < fixed_window_amplitude
    assert (2 * arb.pi() + arb(".004")) * arb("1.002") < arb("6.4")
    monomial_norm = abs(c0 + c1 + c2) + abs(-2 * c1 - 4 * c2) + abs(2 * c2)
    assert monomial_norm < arb("1.685") and 6 * monomial_norm < 11 and 6 * monomial_norm**2 < 18
    assert fixed_window_amplitude * (c0**2 + c1**2 + c2**2 + 18 * E2).sqrt() < arb(".02")
    finite_residual = (
        fixed_window_amplitude * envelope_bound + arb("6.4") * finite_scale
        + fixed_window_amplitude * (3 * E1 + 11 * E2)
    )
    assert finite_residual < arb(".002")
    freeze = max_envelope * (arb("1.01") + arb(".081")) * arb.pi() / (2 * arb(".99"))
    assert freeze < 2
    finite_phase_error = 3 * E1 + 2 * finite_scale
    assert ((coarse_error + finite_phase_error) / adaptive_modulus).asin() < coarse_phase
    assert refined_error + finite_phase_error / coarse_phase.cos() < adaptive_phase

    print("Weighted first moment for the strict Gaussian tail", first_moment)
    print("Weighted second moment for the squared Gaussian weights", second_moment)
    print("Derivative bound for the perturbed complex envelope", derivative)
    print("Minimum slope of the real amplitude on the selected window", slope_floor)
    print("Upper bound for the intercept estimation error", intercept_error)
    print("Upper bound for the carrier phase error in radians", carrier_phase_error)
    print("Intercept error with separate perturbations per reading", separate_intercept_error)
    print("Gain error multiplied by z with timing and additive error", gain_error_factor)
    print("Joint gain error multiplied by z with multiple cutoffs", joint_gain_error_factor)
    print("Narrow-band joint gain error multiplied by z", narrow_band_gain_error)

    print("Adaptive limiting phase error bound", refined_error)
    print("Certified bandwidth divided by z for adaptive recovery", adaptive_range)
    print("Certified indistinguishable bandwidths on the full line and fixed window",
          whole_line_range, fixed_window_range)

    print("Finite-window residual at explicit cutoff", finite_residual)


if __name__ == "__main__":
    main()
