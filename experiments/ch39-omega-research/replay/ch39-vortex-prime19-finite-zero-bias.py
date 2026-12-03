"""Verify the prime-19 vortex harmonic bounds using exact fractions and Arb."""

from fractions import Fraction
import json

from flint import __FLINT_VERSION__, __version__, acb, arb, ctx


PRIME = 19
POWER = PRIME**3
SINC_SCALE = 14000
BANDWIDTH = Fraction(4, SINC_SCALE)
VERIFIED_LINE_HEIGHT = 2**40
CHECK_HEIGHT = 2048
CHECK_COUNT = 1561


def ball(value):
    fraction = Fraction(value)
    return arb(fraction.numerator) / fraction.denominator


def decimal_interval(lower, upper, places):
    scale = 10**places
    first = int((lower * scale).lower().floor().unique_fmpz())
    last = int((upper * scale).upper().ceil().unique_fmpz())
    return {"endpoint_integers": [first, last], "unit": f"10^-{places}"}


def fourth_moment_tail(exponent):
    height = 2**exponent
    log_upper = Fraction(7 * exponent, 10)
    count_error = Fraction(2, 5) * log_upper + 10
    integral = (log_upper - Fraction(17, 12)) / 18
    count_term = (Fraction(7, 3) * count_error + Fraction(8, 45)) / height
    return (integral + count_term) / height**3


def direct_low_check(frequency):
    assert arb(CHECK_HEIGHT).zeta_nzeros() == CHECK_COUNT
    zeros = acb.zeta_zeros(1, CHECK_COUNT + 1)
    assert len(zeros) == CHECK_COUNT + 1
    assert all(zero.real == arb(1) / 2 for zero in zeros)
    heights = [zero.imag for zero in zeros]
    assert heights[0] > 14 and heights[0] < 15
    assert all(left < right for left, right in zip(heights, heights[1:]))
    assert heights[-2] < CHECK_HEIGHT < heights[-1]

    phase_sum = acb(0)
    paired_sum = arb(0)
    for ordinate in heights[:-1]:
        argument = ordinate / SINC_SCALE
        weight = (argument.sin() / argument)**4
        phase = frequency * ordinate
        phase_sum += weight * acb(0, phase).exp()
        paired_sum += 2 * weight * phase.cos()
    assert paired_sum.overlaps(2 * phase_sum.real)
    assert paired_sum < 0
    return {
        "height": CHECK_HEIGHT,
        "number_of_directly_summed_positive_ordinates": CHECK_COUNT,
        "first_excluded_height": heights[-1].str(36, more=True),
        "positive_orientation_real": phase_sum.real.str(36, more=True),
        "positive_orientation_imaginary": phase_sum.imag.str(36, more=True),
        "paired_real_sum": paired_sum.str(36, more=True),
    }


def verify():
    ctx.prec = 160
    ctx.threads = 1
    pi = arb.pi()
    assert 3 < pi < 4
    assert ball(Fraction(2, 3)) < arb(2).log() < ball(Fraction(7, 10))
    assert arb(6).log() > ball(Fraction(7, 4))
    assert VERIFIED_LINE_HEIGHT < 3 * 10**12

    frequency = arb(POWER).log()
    assert frequency.overlaps(3 * arb(PRIME).log())
    assert all(PRIME % divisor for divisor in range(2, 5))
    assert Fraction(2, POWER + 2) > BANDWIDTH
    assert POWER - 1 == 2 * 3 * 1143 and POWER + 1 == 2 * 5 * 686
    rational_left = ball(Fraction(8833030, 10**6))
    rational_right = ball(Fraction(8833604, 10**6))
    left = frequency - ball(BANDWIDTH)
    right = frequency + ball(BANDWIDTH)
    assert arb(POWER - 2).log() < rational_left < left < right
    assert right < rational_right < arb(POWER + 2).log()

    square_root = arb(POWER).sqrt()
    assert square_root < 83
    half_scale = arb(1) / (2 * SINC_SCALE)
    assert half_scale.cosh() < 2
    pole = (square_root + 1 / square_root) * (half_scale.sinh() / half_scale)**4
    prime_signal = SINC_SCALE * arb(PRIME).log() / (3 * square_root)
    arch_lower = -(-left / 2).exp() / (1 - (-2 * left).exp())
    arch_upper = -(-right / 2).exp() / (1 - (-2 * right).exp())
    assert arch_lower < arch_upper < 0
    infinite_lower = pole - prime_signal + arch_lower
    infinite_upper = pole - prime_signal + arch_upper

    strip_factor = 16 * 83
    strip_tail = 2 * SINC_SCALE**4 * strip_factor * fourth_moment_tail(40)
    assert strip_tail < Fraction(12, 10**17)

    cutoffs = {}
    for exponent in (17, 18):
        height = 2**exponent
        total_tail = 2 * SINC_SCALE**4 * fourth_moment_tail(exponent) + strip_tail
        lower = infinite_lower - ball(total_tail)
        upper = infinite_upper + ball(total_tail)
        assert upper < -63
        count = arb(height).zeta_nzeros().unique_fmpz()
        assert count is not None
        cutoffs[str(height)] = {
            "positive_zero_count": int(count),
            "absolute_tail_upper": decimal_interval(ball(total_tail), ball(total_tail), 12),
            "paired_raw_sum": decimal_interval(lower, upper, 6),
            "paired_pole_and_arch_corrected_signal": decimal_interval(
                prime_signal - ball(total_tail), prime_signal + ball(total_tail), 6
            ),
        }

    bradlow_max = Fraction(1, 2**21)
    phi_bound = 6 * 320 * bradlow_max
    density_error = 4 * phi_bound / (1 - 4 * phi_bound)
    assert density_error < Fraction(1, 250)
    assert (-3 * pi / 2).exp() > ball(Fraction(1, 120))
    assert Fraction(1, 120) - Fraction(1, 250) == Fraction(13, 3000)

    return {
        "arithmetic": {"python_flint": __version__, "flint": __FLINT_VERSION__, "precision_bits": ctx.prec},
        "prime": PRIME,
        "isolated_prime_power": POWER,
        "relative_smoothing_support": ["-1/3500", "1/3500"],
        "positive_packet_rational_enclosure": ["8.833030", "8.833604"],
        "sinc_scale": SINC_SCALE,
        "frequency": frequency.str(36, more=True),
        "pole": pole.str(36, more=True),
        "prime_signal_magnitude": prime_signal.str(36, more=True),
        "archimedean_term": decimal_interval(arch_lower, arch_upper, 12),
        "full_paired_sum": decimal_interval(infinite_lower, infinite_upper, 9),
        "finite_critical_line_verification_used_through": VERIFIED_LINE_HEIGHT,
        "full_strip_tail_upper": "1.2e-16",
        "cutoffs": cutoffs,
        "uniform_marked_real_coefficient": {
            "max_C": str(bradlow_max),
            "density_L1_error_upper": str(density_error),
            "real_coefficient_per_mean_lower": "13/3000",
        },
        "direct_low_height_check": direct_low_check(frequency),
    }


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
