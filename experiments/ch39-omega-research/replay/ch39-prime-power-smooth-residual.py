"""Certify the same-index Taylor residual of fixed prime-weighted characters."""

import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
OUTPUT_SCALE = 10**8


def native_polynomials(t, a, b, shape):
    """Return each real polynomial and its height derivative in closed form."""
    x, y = (a * t).sin()**2, (b * t).sin()**2
    dx, dy = a * (2 * a * t).sin(), b * (2 * b * t).sin()
    area = shape * x * y
    darea = shape * (dx * y + x * dy)
    return {
        "carrier": (arb(1), arb(0)),
        "P12": (2 * area, 2 * darea),
        "P15": (8 * area * (x - area), 8 * (darea * (x - 2 * area) + area * dx)),
        "total": (
            8 * area * (1 + 2 * (x + y) - 4 * area),
            8 * (darea * (1 + 2 * (x + y) - 8 * area) + 2 * area * (dx + dy)),
        ),
    }


def direct_prefixes(samples, counts, carrier, a, b, shape, names):
    totals = {name: (acb(0), acb(0), acb(0)) for name in names}
    prefixes = {}
    for index, (gamma, g, delta) in enumerate(samples, 1):
        at_zero = native_polynomials(gamma, a, b, shape)
        at_smooth = native_polynomials(g, a, b, shape)
        actual_phase = acb(0, carrier * gamma).exp()
        smooth_phase = acb(0, carrier * g).exp()
        for name in names:
            actual, smooth, linear = totals[name]
            value, derivative = at_smooth[name]
            totals[name] = (
                actual + actual_phase * at_zero[name][0],
                smooth + smooth_phase * value,
                linear + delta * smooth_phase * (derivative + acb(0, carrier * value)),
            )
        if index in counts:
            prefixes[index] = totals.copy()
    return prefixes


def character_prefixes(samples, counts, frequency):
    actual = smooth = linear = quadratic = acb(0)
    prefixes = {}
    for index, (gamma, g, delta) in enumerate(samples, 1):
        smooth_phase = acb(0, frequency * g).exp()
        shift = frequency * delta
        actual += acb(0, frequency * gamma).exp()
        smooth += smooth_phase
        linear += acb(0, shift) * smooth_phase
        quadratic -= shift**2 * smooth_phase / 2
        if index in counts:
            prefixes[index] = actual, smooth, linear, quadratic
    return prefixes


def height_moments(samples, counts):
    second = third = arb(0)
    moments = {}
    for index, (_, _, delta) in enumerate(samples, 1):
        second += delta**2
        third += abs(delta)**3
        if index in counts:
            moments[index] = second, third
    return moments


def measure(samples, cutoffs, polynomials, m, prime, a, b, shape, moments, grid):
    carrier = arb(m).log()
    modes = {mode for coefficients in polynomials.values() for mode in coefficients}
    frequencies = {(i, j): carrier + 2 * i * a + 2 * j * b for i, j in sorted(modes)}
    assert all(frequency > 0 or frequency < 0 for frequency in frequencies.values())
    assert frequencies[-2, -2] < 0
    counts = set(cutoffs.values())
    direct = direct_prefixes(samples, counts, carrier, a, b, shape, polynomials)
    characters = {
        mode: character_prefixes(samples, counts, frequency)
        for mode, frequency in frequencies.items()
    }
    atom = arb(0) if prime is None else -arb(prime).log() / (2 * arb.pi() * arb(m).sqrt())

    result = {}
    for cutoff, count in cutoffs.items():
        rows = {}
        for name, coefficients in polynomials.items():
            totals = [
                sum(weight * characters[mode][count][column] for mode, weight in coefficients.items())
                for column in range(4)
            ]
            assert all(
                via_modes.overlaps(via_values)
                for via_modes, via_values in zip(totals[:3], direct[count][name], strict=True)
            )
            actual, smooth, linear, quadratic = (value / cutoff for value in totals)
            difference = actual - smooth
            remainder = difference - linear
            after_quadratic = remainder - quadratic
            moment2, moment3 = moments[count]
            bound2 = moment2 * sum(
                abs(weight) * frequencies[mode]**2 for mode, weight in coefficients.items()
            ) / (2 * cutoff)
            bound3 = moment3 * sum(
                abs(weight) * abs(frequencies[mode])**3 for mode, weight in coefficients.items()
            ) / (6 * cutoff)
            assert abs(remainder) < bound2
            assert abs(after_quadratic) < bound3
            main_term = atom * coefficients.get((0, 0), 0)
            rows[name] = {
                "actual_1e8": [grid(actual.real), grid(actual.imag)],
                "smooth_1e8": [grid(smooth.real), grid(smooth.imag)],
                "difference_1e8": [grid(difference.real), grid(difference.imag)],
                "linear_1e8": [grid(linear.real), grid(linear.imag)],
                "remainder_1e8": [grid(remainder.real), grid(remainder.imag)],
                "remainder_modulus_1e8": grid(abs(remainder)),
                "remainder_upper_1e8": grid(bound2)[1],
                "quadratic_1e8": [grid(quadratic.real), grid(quadratic.imag)],
                "after_quadratic_1e8": [grid(after_quadratic.real), grid(after_quadratic.imag)],
                "after_quadratic_modulus_1e8": grid(abs(after_quadratic)),
                "after_quadratic_upper_1e8": grid(bound3)[1],
                "rh_main_term_1e8": grid(main_term),
                "difference_main_term_error_1e8": grid(abs(difference - main_term)),
                "linear_main_term_error_1e8": grid(abs(linear - main_term)),
            }
        result[cutoff] = rows
    return result


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    ctx.prec = 192
    ctx.threads = 1
    published = run_path(str(HERE / "ch39-prime-weighted-arc-characters.py"))
    rank = run_path(str(HERE / "ch39-prime-weighted-spectral-rank.py"))
    midpoint = run_path(str(HERE / "ch39-smooth-midpoints-global-shell.py"))
    frequency_file = published["FREQUENCY_CERT"]
    published["certified_bytes"](frequency_file, published["FREQUENCY_SHA"])
    harmonic = run_path(str(HERE / frequency_file))["harmonics"]
    channels = published["CHANNELS"]
    cutoffs = rank["CUTOFFS"]
    assert tuple(channels) == rank["CHANNELS"]

    shape = published["SHAPE"]
    total = published["fourier"](harmonic)
    plaquettes = rank["harmonics"](harmonic, shape)
    exact_polynomials = {
        "carrier": {(0, 0): 1},
        "P12": {mode: c[0] for mode, c in plaquettes.items() if c[0]},
        "P15": {mode: c[1] for mode, c in plaquettes.items() if c[1]},
        "total": total,
    }
    means = {name: str(coefficients[(0, 0)]) for name, coefficients in exact_polynomials.items()}
    ball = published["ball"]
    polynomials = {
        name: {mode: ball(weight) for mode, weight in coefficients.items()}
        for name, coefficients in exact_polynomials.items()
    }
    reference, long_one, long_two = [(1 - arb(d) / 1734).acos() for d in (244, 724, 804)]
    a, b = long_one - reference, long_two - reference
    heights = rank["certified_heights"](published)
    smooth = [midpoint["first_midpoint"]()]
    for index in range(2, len(heights) + 2):
        smooth.append(midpoint["control"]["smooth"](index))
    while smooth[-1] < max(cutoffs):
        smooth.append(midpoint["control"]["smooth"](len(smooth) + 1))
    assert smooth[-1] > max(cutoffs)
    assert all(left < right for left, right in zip(smooth[:-1], smooth[1:], strict=True))
    samples = [(gamma, g, gamma - g) for gamma, g in zip(heights, smooth[:len(heights)], strict=True)]
    moments = height_moments(samples, set(cutoffs.values()))

    def grid(value):
        return published["grid_bounds"](value, OUTPUT_SCALE)

    results = {}
    for cutoff, count in cutoffs.items():
        assert all(g < cutoff or g > cutoff for g in smooth)
        moment2, moment3 = moments[count]
        results[cutoff] = {
            "actual_count": count,
            "smooth_own_cutoff_count": sum(g < cutoff for g in smooth),
            "height_delta_square_sum_1e8": grid(moment2),
            "height_delta_square_sum_over_T_1e8": grid(moment2 / cutoff),
            "height_delta_cube_abs_sum_1e8": grid(moment3),
            "height_rms_1e8": grid((moment2 / count).sqrt()),
            "channels": {},
        }
    for m, prime in channels.items():
        rows = measure(samples, cutoffs, polynomials, m, prime, a, b, ball(shape), moments, grid)
        for cutoff, row in rows.items():
            results[cutoff]["channels"][m] = row

    print(json.dumps({
        "height_table_sha256": published["HEIGHT_SHA"],
        "frequency_certificate_sha256": published["FREQUENCY_SHA"],
        "haar_means": means,
        "cutoffs": results,
    }, indent=2))


if __name__ == "__main__":
    main()
