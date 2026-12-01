"""Arb replay of two native Wilson plaquettes at three fixed cutoffs."""

from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
CUTOFFS = {512: 278, 1024: 668, 2048: 1561}
CHANNELS = (16, 17, 18)
PLAQUETTES = ((1, 2), (1, 5))
COLUMN_PAIRS = tuple(combinations(CHANNELS, 2))
HEIGHT_BITS = (8, 9, 10, 11)
READOUT_BITS = (0, 1, 2, 4, 5, 6, 7, 8)
OUTPUT_SCALE = 10**8


def certified_heights(published):
    data = published["certified_bytes"](published["HEIGHT_CERT"], published["HEIGHT_SHA"])
    assert len(data) == 72152 * 12
    for cutoff, count in CUTOFFS.items():
        assert arb(cutoff).zeta_nzeros() == count

    heights = []
    for index, zero in enumerate(acb.zeta_zeros(1, max(CUTOFFS.values()) + 1)):
        code = int.from_bytes(data[12*index:12*(index + 1)], "big")
        height = (arb(code) + arb(0, arb(1) / 2)) / 2**80
        assert zero.real == arb(1) / 2 and height.contains(zero.imag)
        heights.append(height)
    assert len(heights) == max(CUTOFFS.values()) + 1
    assert 0 < heights[0]
    assert all(left < right for left, right in zip(heights[:-1], heights[1:], strict=True))
    for cutoff, count in CUTOFFS.items():
        assert heights[count - 1] < cutoff < heights[count]
    return heights[:-1]


def loop_actions(a_squared, b_squared, shape):
    area = shape * a_squared * b_squared
    return 2 * area, 8 * area * (a_squared - area)


def check_plaquettes(published, height, a, b, shape):
    su, cu = (height*a).sin_cos()
    sv, cv = (height*b).sin_cos()
    u = cu, su, arb(0), arb(0)
    v = cv, sv * (1 - shape).sqrt(), sv * shape.sqrt(), arb(0)
    inverse, commutator = (published[name] for name in ("inverse", "commutator"))
    links = u, v, inverse(u), inverse(v), inverse(commutator(u, v))
    first, second = loop_actions(su**2, sv**2, shape)
    for (i, j), formula in zip(PLAQUETTES, (first, second), strict=True):
        assert (1 - commutator(links[i - 1], links[j - 1])[0]).overlaps(formula)
    third = loop_actions(sv**2, su**2, shape)[1]
    assert published["wilson_trace"](height*a, height*b, shape).overlaps(
        4 * first + 2 * second + 2 * third
    )


def harmonics(h, shape):
    coefficients = {}
    for i, j in product(range(-2, 3), repeat=2):
        coefficients[i, j] = (
            2*shape*h(1, i)*h(1, j),
            8*shape*h(2, i)*(h(1, j) - shape*h(2, j)),
        )
    mean = coefficients[0, 0]
    assert mean == (shape/2, 3*shape/2 - Fraction(9, 8)*shape**2)
    assert all(value > 0 for value in mean)
    # The first loop has no fourth harmonic in the first clock.
    assert coefficients[2, 0] == (0, shape*(4 - 3*shape)/16)
    assert coefficients[2, 0][1] > 0
    return coefficients


def carrier(frequency, heights):
    return sum(acb(0, frequency*t).exp() for t in heights)


def direct_readings(heights, a, b, shape):
    """Keep the fixed index sets and accumulate each prefix in the same units."""
    columns = {m: [] for m in CHANNELS}
    values = [loop_actions((a*t).sin()**2, (b*t).sin()**2, shape) for t in heights]
    for m in CHANNELS:
        logm = arb(m).log()
        for t, actions in zip(heights, values, strict=True):
            phase = acb(0, logm*t).exp()
            columns[m].append(tuple(phase * action for action in actions))

    readings = {}
    for cutoff, count in CUTOFFS.items():
        readings[cutoff] = {}
        for m, column in columns.items():
            scale = -2 * arb.pi() * arb(m).sqrt() / cutoff
            readings[cutoff][m] = tuple(
                scale * sum(row) for row in zip(*column[:count], strict=True)
            )
    return readings


def check_fourier(heights, cutoff, readings, a, b, coefficients, ball):
    means = tuple(map(ball, coefficients[0, 0]))
    contrasts = {}
    for m in CHANNELS:
        logm = arb(m).log()
        scale = -2 * arb.pi() * arb(m).sqrt() / cutoff
        modes = {
            (i, j): scale * carrier(logm + 2*i*a + 2*j*b, heights)
            for i, j in coefficients
        }
        residues = [
            sum(ball(c[row]) * modes[key] for key, c in coefficients.items() if key != (0, 0))
            for row in range(2)
        ]
        for row in range(2):
            assert readings[m][row].overlaps(means[row]*modes[0, 0] + residues[row])
        ratio = means[1] / means[0]
        contrasts[m] = residues[1] - ratio * residues[0]
        assert contrasts[m].overlaps(readings[m][1] - ratio * readings[m][0])
    return contrasts


def minors(readings):
    return {
        f"{m},{n}": readings[m][0]*readings[n][1] - readings[m][1]*readings[n][0]
        for m, n in COLUMN_PAIRS
    }


def singular_values(readings, determinants):
    norm_squared = sum(
        value.real**2 + value.imag**2 for column in readings.values() for value in column
    )
    area_squared = sum(value.real**2 + value.imag**2 for value in determinants.values())
    discriminant = norm_squared**2 - 4*area_squared
    assert discriminant > 0 and area_squared > 0
    sigma_one = ((norm_squared + discriminant.sqrt()) / 2).sqrt()
    return sigma_one, area_squared.sqrt() / sigma_one


def nearest_code(value, bits):
    code = (value * 2**bits + arb(1) / 2).floor().unique_fmpz()
    assert code is not None
    return int(code)


def height_cells(heights, bits):
    code_centers = [arb(nearest_code(t, bits)) / 2**bits for t in heights]
    cells = [center + arb(0, arb(1) / 2**(bits + 1)) for center in code_centers]
    assert all(cell.contains(t) for cell, t in zip(cells, heights, strict=True))
    return cells


def quantized_readouts(readings, bits):
    codes = {
        m: tuple(acb(nearest_code(z.real, bits), nearest_code(z.imag, bits)) for z in column)
        for m, column in readings.items()
    }
    half_step = arb(0, arb(1) / 2**(bits + 1))
    cells = {
        m: tuple(
            acb(code.real / 2**bits + half_step, code.imag / 2**bits + half_step) for code in col
        )
        for m, col in codes.items()
    }
    assert all(cells[m][row].contains(readings[m][row]) for m in CHANNELS for row in range(2))
    dets = minors(codes)
    rank = int(any(z != 0 for col in codes.values() for z in col))
    if any(det != 0 for det in dets.values()):
        rank = 2
    return cells, {
        "rank_at_code_centers": rank,
        "minor_numerators_at_code_centers": {
            pair: [int(det.real.unique_fmpz()), int(det.imag.unique_fmpz())] for pair, det in dets.items()
        },
    }


def robust_bounds(readings, sigma_one, sigma_two, cells, bound):
    # Bound the perturbation from the actual matrix and also use the boxed minors.
    radius = sum(
        (cells[m][row].real - readings[m][row].real).abs_upper()**2
        + (cells[m][row].imag - readings[m][row].imag).abs_upper()**2
        for m in CHANNELS for row in range(2)
    ).sqrt()
    upper = (sigma_one + radius).upper()
    minor_lower = {pair: value.abs_lower() for pair, value in minors(cells).items()}
    exterior_lower = sum(lower**2 for lower in minor_lower.values()).sqrt() / upper
    lower = max((sigma_two - radius).lower(), exterior_lower.lower())
    return {
        "frobenius_radius_upper_1e8": bound(radius)[1],
        "sigma_two_lower_1e8": max(0, bound(lower)[0]),
        "sigma_one_upper_1e8": bound(upper)[1],
        "minor_modulus_lower_1e8": {
            pair: max(0, bound(lower)[0]) for pair, lower in minor_lower.items()
        },
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions")
    ctx.prec = 192
    ctx.threads = 1
    published = run_path(str(HERE / "ch39-prime-weighted-arc-characters.py"))
    published["certified_bytes"](published["FREQUENCY_CERT"], published["FREQUENCY_SHA"])
    frequency_certificate = run_path(str(HERE / published["FREQUENCY_CERT"]))
    ball = published["ball"]

    def bound(value):
        return published["grid_bounds"](value, OUTPUT_SCALE)

    def complex_bound(value):
        return bound(value.real), bound(value.imag)

    shape = ball(published["SHAPE"])
    coefficients = harmonics(frequency_certificate["harmonics"], published["SHAPE"])
    reference, long_one, long_two = [(1 - arb(d) / 1734).acos() for d in (244, 724, 804)]
    a, b = long_one - reference, long_two - reference
    heights = certified_heights(published)
    for index in (1, 35, *CUTOFFS.values()):
        check_plaquettes(published, heights[index - 1], a, b, shape)

    readings_by_cutoff = direct_readings(heights, a, b, shape)
    height_quantized = {
        bits: direct_readings(height_cells(heights, bits), a, b, shape) for bits in HEIGHT_BITS
    }
    results = {}
    for cutoff, count in CUTOFFS.items():
        readings = readings_by_cutoff[cutoff]
        contrasts = check_fourier(heights[:count], cutoff, readings, a, b, coefficients, ball)
        determinants = minors(readings)
        assert all(abs(value) > 0 for value in determinants.values())
        s1, s2 = singular_values(readings, determinants)
        readout_rounding = {}
        for bits in READOUT_BITS:
            cells, exact_codes = quantized_readouts(readings, bits)
            readout_rounding[bits] = exact_codes | robust_bounds(readings, s1, s2, cells, bound)
        results[cutoff] = {
            "zero_count": count,
            "readings_1e8": {m: [complex_bound(value) for value in col] for m, col in readings.items()},
            "contrast_1e8": {m: complex_bound(value) for m, value in contrasts.items()},
            "minor_1e8": {pair: complex_bound(value) for pair, value in determinants.items()},
            "minor_modulus_1e8": {pair: bound(abs(value)) for pair, value in determinants.items()},
            "singular_values_1e8": [bound(s1), bound(s2)],
            "height_rounding": {
                bits: robust_bounds(readings, s1, s2, intervals[cutoff], bound)
                for bits, intervals in height_quantized.items()
            },
            "readout_rounding": readout_rounding,
        }

    for lo, hi in ((2048, 1024), (1024, 512)):
        assert results[lo]["singular_values_1e8"][1][1] < results[hi]["singular_values_1e8"][1][0]
    for result in results.values():
        assert result["height_rounding"][9]["sigma_two_lower_1e8"] > 0
        assert result["readout_rounding"][2]["rank_at_code_centers"] == 2
        assert result["readout_rounding"][5]["sigma_two_lower_1e8"] > 0
    print(json.dumps({
        "plaquettes": PLAQUETTES, "channels": CHANNELS,
        "haar_constants": [str(value) for value in coefficients[0, 0]],
        "height_table_sha256": published["HEIGHT_SHA"], "cutoffs": results,
    }, indent=2))


if __name__ == "__main__":
    main()
