"""Replay the marked real cubic trace at height 2048 with python-flint 0.9.0."""

import json

import flint
from flint import acb, arb, ctx

PIN = "7ae6603ce787cdae5de1ce94f308bb7e39c05231"
PRIME = 19
HEIGHT = 2048
ZERO_COUNT = 1561


def decimal_endpoints(value, places):
    """Return enclosing integer endpoints, in units of 10**(-places)."""
    scaled = value * 10**places
    lower = int(scaled.lower().floor().fmpz())
    upper = int(scaled.upper().ceil().fmpz())
    assert arb(lower) < scaled < arb(upper)
    return [lower, upper]


def certify_ranking(one, three):
    assert three < one < 0
    threshold = 18 / (one - three)
    assert threshold > 9 / (-three)
    return {
        "N1": decimal_endpoints(one, 12),
        "N3": decimal_endpoints(three, 12),
        "eta_threshold_1e-8": decimal_endpoints(threshold, 8),
    }


def main():
    ctx.prec = 160
    assert arb(HEIGHT).zeta_nzeros() == ZERO_COUNT
    zeros = acb.zeta_zeros(1, ZERO_COUNT + 1)
    assert len(zeros) == ZERO_COUNT + 1
    assert all(zero.real == arb(1) / 2 for zero in zeros)
    assert 0 < zeros[0].imag
    assert all(left.imag < right.imag for left, right in zip(zeros, zeros[1:]))
    assert zeros[-2].imag < HEIGHT < zeros[-1].imag

    first_sum, third_sum = acb(0), acb(0)
    direct_cubes = {1: arb(0), 3: arb(0)}
    pi = arb.pi()
    log_prime = arb(PRIME).log()
    for zero in zeros[:-1]:
        theta = zero.imag * log_prime
        phase = acb(0, -theta).exp()
        first_sum += phase
        third_sum += phase**3
        for flux in direct_cubes:
            direct_cubes[flux] += sum(
                ((2 * pi * j - theta) / flux).cos()**3
                for j in range(flux)
            ) / flux

    # Keep the pin's 2/T weighting on the positive-ordinate sum.
    cubic_one = (-3 * pi / 2).exp()
    cubic_three = (-pi / 2).exp()
    pure_one = cubic_one * third_sum.real / (2 * HEIGHT)
    mixed_one = 3 * cubic_one * first_sum.real / (2 * HEIGHT)
    marked_one = pure_one + mixed_one
    marked_three = cubic_three * first_sum.real / (2 * HEIGHT)
    for flux, attenuation, expected in (
        (1, cubic_one, marked_one), (3, cubic_three, marked_three)
    ):
        assert (2 * attenuation * direct_cubes[flux] / HEIGHT).overlaps(expected)
    assert mixed_one < pure_one < 0
    assert (mixed_one / marked_three).overlaps(3 * (-pi).exp())
    return {
        "model_pin": PIN,
        "python_flint": flint.__version__,
        "flint": flint.__FLINT_VERSION__,
        "prime": PRIME,
        "height": HEIGHT,
        "positive_zero_count": ZERO_COUNT,
        "working_precision_bits": ctx.prec,
        "trace_endpoint_unit": "1e-12",
        "phase_sum_endpoint_unit": "1e-12",
        "last_included_ordinate_1e-12": decimal_endpoints(zeros[-2].imag, 12),
        "first_excluded_ordinate_1e-12": decimal_endpoints(zeros[-1].imag, 12),
        "phase_sums_exp_minus_i_theta": {
            "frequency_1": [decimal_endpoints(first_sum.real, 12),
                            decimal_endpoints(first_sum.imag, 12)],
            "frequency_3": [decimal_endpoints(third_sum.real, 12),
                            decimal_endpoints(third_sum.imag, 12)],
        },
        "N1_marked_pure": decimal_endpoints(pure_one, 12),
        "N1_marked_mixed": decimal_endpoints(mixed_one, 12),
        "marked": certify_ranking(marked_one, marked_three),
        "all_other_positive_fluxes": "identically zero",
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(json.dumps(main(), indent=2))
