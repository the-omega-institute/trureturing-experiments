"""Certify the finite Behrend site-return bias and its Guinand–Weil comparison."""

from fractions import Fraction
import json

from flint import __FLINT_VERSION__, __version__, acb, arb, ctx


PRIME = 19
CENTER = 1024
SCALE = 128
BANDWIDTH = Fraction(4, SCALE)
CUTOFFS = {2048: 1561, 8192: 8049}
LINE_HEIGHT = 2**40  # Within Platt–Trudgian's published verification.
PLACES = 15


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def enclosure(value):
    require(value.is_finite(), "nonfinite enclosure")
    scaled = value * 10**PLACES
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def window(t):
    return ((t - CENTER) / SCALE).sinc()**4 + ((t + CENTER) / SCALE).sinc()**4


def central_spline(x):
    return (32 - 12*x**2 + 3*x**3) / 96


def outer_spline(x):
    return (4 - x)**3 / 96


def arch_multiplier(v):
    return (v / 2).exp() / (2 * v.sinh())


def integral(integrand, intervals):
    result = sum((acb.integral(integrand, left, right, abs_tol=arb(2)**-100,
                               rel_tol=arb(2)**-100)
                  for left, right in intervals), acb(0))
    require(result.is_finite() and result.imag.contains(0)
            and result.real.rad() < arb(2)**-85, "archimedean quadrature")
    return result.real


def explicit_formula(frequency):
    mass = arb(2 * SCALE) / 3
    prime = mass * frequency / arb(PRIME).sqrt()
    pole_window = (2 * window(acb(0, ball("0.5")))).real
    pole_harmonic = pole_window * (frequency / 2).cosh()

    delta = arb(2)**-40

    def window_integrand(spline):
        def evaluate(x, _analytic):
            difference = arb(1) / 3 - spline(x) * (CENTER*x / SCALE).cos()
            return 4 * arch_multiplier(x / SCALE) * difference
        return evaluate

    compact_window = integral(window_integrand(central_spline), [(delta, 2)])
    compact_window += integral(window_integrand(outer_spline), [(2, 4)])
    removed_budget = 3000 * delta**2
    # The omitted integral is nonnegative. This symmetric ball is conservative.
    compact_window += arb(0, removed_budget)
    y = (-ball(BANDWIDTH) / 2).exp()
    arch_window = mass * (ball("0.25").digamma() - arb.pi().log()
                         + 2*(y.atanh() + y.atan())) + compact_window

    def harmonic_integrand(spline):
        def evaluate(x, _analytic):
            shifted = (arch_multiplier(frequency + x / SCALE)
                       + arch_multiplier(frequency - x / SCALE))
            return -2 * spline(x) * (CENTER*x / SCALE).cos() * shifted
        return evaluate

    arch_harmonic = integral(harmonic_integrand(central_spline), [(0, 2)])
    arch_harmonic += integral(harmonic_integrand(outer_spline), [(2, 4)])

    full_window = pole_window + arch_window
    full_harmonic = pole_harmonic + arch_harmonic - prime
    require(full_window > 0 and full_harmonic < 0, "signs of the complex-point sums")
    require(pole_harmonic + arch_harmonic > 0, "sign of the non-prime contribution")
    terms = {
        "pole_window": pole_window,
        "pole_harmonic": pole_harmonic,
        "arch_window_including_log_pi": arch_window,
        "arch_harmonic": arch_harmonic,
        "negative_prime_term": -prime,
        "complex_point_window_sum": full_window,
        "complex_point_harmonic_sum": full_harmonic,
    }
    return prime, terms, removed_budget


def fourth_moment_bound(height):
    """Bound the sum of gamma^(-4) over positive ordinates gamma > height."""
    exponent = height.bit_length() - 1
    require(height == 2**exponent and exponent >= 11, "dyadic tail height")
    log_upper = Fraction(7, 10) * exponent
    count_error = Fraction(2, 5) * log_upper + 10
    main = (log_upper - Fraction(17, 12)) / 18
    error = (Fraction(7, 3) * count_error + Fraction(8, 45)) / height
    return (main + error) / height**3


def real_tail(height):
    shift = 1 + Fraction(height, height - CENTER)**4
    return 2 * SCALE**4 * shift * fourth_moment_bound(height)


def zero_prefixes(frequency):
    zeros = acb.zeta_zeros(1, max(CUTOFFS.values()) + 1)
    require(len(zeros) == max(CUTOFFS.values()) + 1, "zero box count")
    require(all(z.real == ball("0.5") and z.imag.is_finite() for z in zeros),
            "critical-line boxes")
    heights = [z.imag for z in zeros]
    require(14 < heights[0] < 15 and
            all(left < right for left, right in zip(heights, heights[1:])),
            "disjoint ordered ordinate boxes")

    endpoints = {}
    for cutoff, count in CUTOFFS.items():
        require(arb(cutoff).zeta_nzeros() == count, f"total zero count at {cutoff}")
        require(heights[count-1] < cutoff < heights[count], f"cutoff boxes at {cutoff}")
        endpoints[count] = (cutoff, heights[count-1], heights[count])

    by_cutoff = {}
    weight_sum, harmonic_sum = arb(0), arb(0)
    for ordinal, ordinate in enumerate(heights[:-1], 1):
        weight = 2 * window(ordinate)
        require(weight > 0, f"weight at zero {ordinal}")
        weight_sum += weight
        harmonic_sum += weight * (frequency * ordinate).cos()
        if ordinal in endpoints:
            cutoff, last, following = endpoints[ordinal]
            by_cutoff[cutoff] = weight_sum, harmonic_sum, last, following
    return by_cutoff


def verify():
    ctx.prec = 192
    ctx.threads = 1
    frequency = arb(PRIME).log()
    require(all(PRIME % divisor for divisor in (2, 3, 4)), "prime 19")
    require(Fraction(1, 20) > BANDWIDTH and frequency > 2 * ball(BANDWIDTH),
            "single positive-frequency atom")
    require(arb(6).log() > ball("1.75") and arb(2).log() < ball("0.7")
            and arb.pi() > 3, "constants for zero-count tail")
    require((ball(BANDWIDTH) / 2).exp() < 2, "small-frequency kernel bound")
    require((ball("0.5") / SCALE).cosh()**4 < 2
            and (frequency / 2).cosh() < 3, "strip bounds")
    require(LINE_HEIGHT < 3_000_175_332_800, "published line verification")

    prime, terms, removed_budget = explicit_formula(frequency)
    full_window = terms["complex_point_window_sum"]
    full_harmonic = terms["complex_point_harmonic_sum"]
    base = ball(Fraction(145, 162))
    amplitude = ball(Fraction(17, 162))

    # The absolute bound in the critical strip is twice the real majorant
    # for W and six times it for W cos. On the line the factor is one.
    remote_tail = ball(real_tail(LINE_HEIGHT))
    real_window_sum = full_window + arb(0, 3 * remote_tail)
    real_harmonic_sum = full_harmonic + arb(0, 7 * remote_tail)
    real_bias = amplitude * real_harmonic_sum / real_window_sum

    cutoffs = {}
    for cutoff, (weight, harmonic, last, following) in zero_prefixes(frequency).items():
        require(weight > 0 and harmonic < 0, f"finite bias sign at {cutoff}")
        bias = amplitude * harmonic / weight
        tail = ball(real_tail(cutoff))
        count_bound = tail + 6 * remote_tail
        window_missing = full_window - weight
        require(window_missing > 0 and window_missing < tail + 2 * remote_tail,
                f"window tail at {cutoff}")
        mass_bound = window_missing + 8 * remote_tail
        require(mass_bound > 0 and mass_bound < count_bound,
                f"positive-mass improvement at {cutoff}")
        corrected = terms["pole_harmonic"] + terms["arch_harmonic"] - harmonic
        require(abs(corrected - prime) < mass_bound, f"prime comparison at {cutoff}")

        # A direct error budget with no critical-line assumption beyond this cutoff.
        formula_weight = full_window + arb(0, 2 * tail)
        formula_harmonic = full_harmonic + arb(0, 6 * tail)
        require(formula_weight > 0 and formula_harmonic < 0,
                f"formula-only finite sign at {cutoff}")
        formula_bias = amplitude * formula_harmonic / formula_weight
        require(formula_bias.contains(bias), f"independent formula enclosure at {cutoff}")
        cutoffs[str(cutoff)] = {
            "positive_zero_count": CUTOFFS[cutoff],
            "last_included_ordinate": enclosure(last),
            "first_excluded_ordinate": enclosure(following),
            "paired_window_sum": enclosure(weight),
            "paired_harmonic_sum": enclosure(harmonic),
            "finite_bias_from_zeros": enclosure(bias),
            "finite_return_mean": enclosure(base + bias),
            "finite_bias_from_explicit_formula_and_strip_bound": enclosure(formula_bias),
            "pole_and_arch_corrected_prime_magnitude": enclosure(corrected),
            "corrected_magnitude_minus_exact_prime": enclosure(corrected - prime),
            "tail_bound_via_count_and_finite_line_verification": enclosure(count_bound),
            "tail_bound_via_positive_window_mass": enclosure(mass_bound),
        }

    return {
        "arithmetic": {"python_flint": __version__, "flint": __FLINT_VERSION__,
                       "precision_bits": ctx.prec},
        "enclosure_unit": f"10^-{PLACES}",
        "shell_commit": "25d395cd3faf22201aeae71fa98057a7de286c45",
        "window": {"centers": [-CENTER, CENTER], "sinc_scale": SCALE,
                   "sinc_power": 4, "angular_half_width": str(BANDWIDTH)},
        "positive_prime_side": {"window": [], "harmonic": [PRIME]},
        "full_formula": {name: enclosure(value) for name, value in terms.items()},
        "archimedean_small_interval_error_upper": "3000 * 2^-80",
        "archimedean_quadrature_component_radius_upper": "2^-85",
        "finite_line_verification_used_through": LINE_HEIGHT,
        "real_window_tail_at_line_height_bound": str(real_tail(LINE_HEIGHT)),
        "full_real_ordinate_bias": enclosure(real_bias),
        "cutoffs": cutoffs,
    }


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
