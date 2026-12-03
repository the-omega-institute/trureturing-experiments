"""Certify the bare Regge average and the correlated-cutoff bound."""
import json
import struct
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from io import StringIO
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from flint import acb, arb, ctx

RAW = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
PACKAGE = "experiments/ch39-omega-research"
PINS = (
    ("4c266e926d0d54246296dd8eaa7aae0e52ff6aff", "ch39-regge-all-actual-zeros/replay.py",
     "regge.py", "7a22fcadc55283652aba8c761efd4dc18d53a8ad26e7287a3818eeba1ffdfabf"),
    ("31a3360bbac4e72767b4f10b344f66482c8b2904", "ch39-grounded-site-prime19-window/certificate.json",
     "return.json", "6ff1d6cd804cb1352f389c223e918a52c12273fe69bdc03fa2be4ad8d5b33fc6"),
    ("9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb", "ch39-grounded-return-smooth-hypercharge/heights.u64be",
     "heights.u64be", "0fd7547e4476c8091581f315f4b3b96a5a68fc2b92048ffeea060e8ecab243b0"),
    ("5e4ed143878eca989ef57b31f850d7e9e16f9584", "ch39-common-charged-resolution/replay.py",
     "census.py", "a608947cd90de1f0c30bff1257cdae5f6acb693a6b592ba0db4fec2000c0b360"),
)
CUTS = {2048: 1561, 8192: 8049}
CENTER = 1024
SCALE = 128
HEIGHT_DENOMINATOR = 2**48
OUTPUT_DENOMINATOR = 10**15
CLOCK_SHIFT = Fraction(1823, 60)
BARE_FACTOR_CAP = Fraction(1, 50_000_000)
MP = "1.22089e19"


def ball(rational):
    return arb(rational.numerator) / rational.denominator


def grid_interval(endpoints, denominator):
    left, right = (ball(Fraction(n, denominator)) for n in endpoints)
    return left.union(right)


def enclosure(value):
    """Return closed endpoints in units of 10^-15."""
    lo = (value.lower() * OUTPUT_DENOMINATOR).floor().unique_fmpz()
    hi = (value.upper() * OUTPUT_DENOMINATOR).ceil().unique_fmpz()
    return [int(lo), int(hi)]


def source_inputs(directory):
    for commit, path, name, digest in PINS:
        with urlopen(f"{RAW}/{commit}/{PACKAGE}/standalone/{path}", timeout=30) as response:
            data = response.read()
        assert sha256(data).hexdigest() == digest, name
        (directory / name).write_bytes(data)
    regge = run_path(str(directory / "regge.py"))
    regge["verify_inputs"](directory, offline=False)
    return regge, run_path(str(directory / "census.py"))


def verify_model(directory, regge, census):
    graph = run_path(str(directory / "ch39-weighted-arc-zero-phase.py"))
    hierarchy = run_path(str(directory / "ch39-shell-zero-mass-hierarchy.py"))
    heat = run_path(str(directory / "supertrace.py"))
    scalar_source = directory / "ch39-locking-scalar-spectrum.py"

    _, inputs, fit = hierarchy["parameters"]()
    assert all((value - 4 * arb.pi() / arb(g)**2).contains(0)
               for value, g in zip(inputs, (".467453", ".63811", "1.0583"), strict=True))
    epsilon, whole_response = regge["verify_response"](graph)
    low, v, _, g5, g10 = fit(whole_response, arb(1), inputs)
    assert arb(".618") < low < arb(".621")
    assert 0 < v < arb("7.63e14")
    assert 0 < g5 < arb("1.242") and 0 < g10 < arb("1.242")

    # The source checker writes its census diagnostic. Keep stdout for JSON only.
    with redirect_stdout(StringIO()):
        scalar_count, scalar_trace, _ = census["scalar_census"](scalar_source)
        unbroken, broken, _, _ = census["vector_census"]()

    assert (scalar_count, scalar_trace, unbroken, broken) == (299, 1506, 12, 111)
    field_counts = (
        (heat["SCALAR"], scalar_count), (heat["GAUGE"], unbroken),
        (heat["PROCA"], broken), (heat["WEYL"], 45), (heat["DIRAC"], 30),
    )
    assert tuple(kind for kind, _ in field_counts) == ((1, 1), (2, -4), (3, -3), (-2, 1), (-4, 2))
    vacuum_positive = sum(g * n for (g, _), n in field_counts if g > 0)
    vacuum_negative = sum(-g * n for (g, _), n in field_counts if g < 0)
    six_a_plus = sum(a * n for (_, a), n in field_counts if a > 0)
    six_a_minus = sum(-a * n for (_, a), n in field_counts if a < 0)
    assert (vacuum_positive, vacuum_negative, six_a_plus, six_a_minus) == (656, 210, 404, 381)

    # Read the pinned vector row coefficients and expand the trace exactly.
    # Fit inputs in this check are arbitrary rational squares, not model data.
    proca = heat["PROCA"]
    for a, b in ((1, 1), (1, 2), (2, 1)):
        rows = heat["heat_rows"](arb(1), arb(a), arb(b), arb(0), arb(0), arb(1), [], False)
        vectors = [(n, mass) for kind, n, mass in rows if kind == proca]
        assert [n for n, _ in vectors] == [12, 12, 12, 75]
        assert (sum(n * mass for n, mass in vectors) - (72 * a*a + 99 * b*b)).contains(0)

    mp = arb(MP)
    bare_factor = (2 * arb.pi() / (3 * arb(5).sqrt() / 2)) * (v / (mp * low))**2
    assert 0 < bare_factor < ball(BARE_FACTOR_CAP)
    # Use separate proved upper caps, independent of height, for the cutoff bound.
    vector_cap = arb("1.242")
    trace_cap = (1506 + 3 * (72 + 99) * vector_cap**2) * (arb("7.63e14") / mp)**2
    beta = (vacuum_positive - vacuum_negative) // 2
    x_cap = trace_cap / beta
    k_cap = (arb(max(six_a_plus, six_a_minus)) / 6) * x_cap / (2 * arb.pi())
    assert beta == 223 and trace_cap < arb("8.973e-6") and k_cap < arb("4.4e-7")

    def bare(gamma):
        u = 1 - 1 / (2 * (gamma**2 + arb(1) / 4))
        local_low, local_v, *_ = fit(epsilon(u), arb(1), inputs)
        clock = gamma**2 + ball(CLOCK_SHIFT)
        ratio = local_v / local_low
        return ratio, (2 * arb.pi() / (3 * arb(5).sqrt() / 2)) * clock * (ratio / mp)**2

    return bare, {
        "scalar_count": scalar_count,
        "scalar_trace_over_v_squared": scalar_trace,
        "massive_vector_trace_g5_squared_and_g10_squared": [72, 99],
        "vacuum_weights_positive_and_negative_magnitude": [vacuum_positive, vacuum_negative],
        "six_times_einstein_weights_positive_and_negative_magnitude": [six_a_plus, six_a_minus],
        "quadratic_vacuum_lower_coefficient": beta,
        "uniform_bare_factor_upper_rational": str(BARE_FACTOR_CAP),
        "trace_cap_D_enclosure": enclosure(trace_cap),
        "mean_x_cap_enclosure": enclosure(x_cap),
        "absolute_induced_Newton_cap_enclosure": enclosure(k_cap),
    }


def archive_and_origins(data):
    numbers = [actual for actual, _ in struct.iter_unpack(">QQ", data)]
    assert len(numbers) == max(CUTS.values())
    assert all(a + 1 < b for a, b in zip(numbers, numbers[1:]))
    zeros = acb.zeta_zeros(1, len(numbers) + 1)
    assert len(zeros) == len(numbers) + 1
    assert all(z.real == arb(1) / 2 and z.imag.is_finite() for z in zeros)
    fresh = [z.imag for z in zeros]
    assert all(a < b for a, b in zip(fresh, fresh[1:])) and fresh[0] > 14
    for cutoff, count in CUTS.items():
        assert arb(cutoff).zeta_nzeros() == count
        assert fresh[count - 1] < cutoff < fresh[count]
    boxes = []
    for lower, zero in zip(numbers, fresh[:-1], strict=True):
        assert ball(Fraction(lower, HEIGHT_DENOMINATOR)) < zero
        assert zero < ball(Fraction(lower + 1, HEIGHT_DENOMINATOR))
        boxes.append(grid_interval((lower, lower + 1), HEIGHT_DENOMINATOR))
    for cutoff, count in CUTS.items():
        assert boxes[count - 1] < cutoff
        if count < len(boxes):
            assert cutoff < boxes[count]
    return boxes, fresh


def moments(heights, bare):
    denom_w, numer_w = arb(0), arb(0)
    denom_return, numer_return = arb(0), arb(0)
    ratio_min, ratio_max = None, None
    frequency = arb(19).log()
    prefixes, controls = {}, {}
    for n, height in enumerate(heights, 1):
        weight = ((height - CENTER) / SCALE).sinc()**4 + ((height + CENTER) / SCALE).sinc()**4
        p19 = (145 + 17 * (height * frequency).cos()) / 162
        assert weight > 0 and 0 < p19 <= 1
        returned_weight = weight * p19
        ratio, b = bare(height)
        assert b > 0
        ratio_min = ratio.lower() if ratio_min is None else min(ratio_min, ratio.lower())
        ratio_max = ratio.upper() if ratio_max is None else max(ratio_max, ratio.upper())
        denom_w += weight
        numer_w += weight * b
        denom_return += returned_weight
        numer_return += returned_weight * b
        if n in CUTS.values():
            prefixes[n] = (denom_w, numer_w, denom_return, numer_return, ratio_min, ratio_max)
        if n in (7003, 7004):
            controls[n] = (height, b)
    return prefixes, controls


def reciprocal_moment_bound(cutoff, power):
    """An exact rational bound for sum_(gamma>T) gamma^(-power)."""
    exponent = cutoff.bit_length() - 1
    assert cutoff == 2**exponent and exponent >= 11
    log_upper = Fraction(7 * exponent, 10)
    count_error = Fraction(2, 5) * log_upper + 10
    main = (log_upper - Fraction(7, 4) + Fraction(1, power - 1)) / (6 * (power - 1))
    error = 2 * count_error + Fraction(2, 5 * power)
    return main / cutoff**(power - 1) + error / cutoff**power


def tail_bounds(cutoff):
    assert arb.pi() > 3 and arb(6).log() > ball(Fraction(7, 4))
    assert arb(2).log() < ball(Fraction(7, 10))
    majorant = SCALE**4 * (1 + Fraction(cutoff, cutoff - CENTER)**4)
    second, fourth = (reciprocal_moment_bound(cutoff, p) for p in (2, 4))
    return majorant * fourth, majorant * BARE_FACTOR_CAP * (second + CLOCK_SHIFT * fourth)


def verify():
    ctx.prec = 192
    ctx.threads = 1
    with TemporaryDirectory() as temporary:
        directory = Path(temporary)
        regge, census = source_inputs(directory)
        bare, model = verify_model(directory, regge, census)
        heights, fresh = archive_and_origins((directory / "heights.u64be").read_bytes())
        source = json.loads((directory / "return.json").read_bytes())

    assert source["window"]["centers"] == [-CENTER, CENTER]
    assert source["window"]["sinc_scale"] == SCALE and source["window"]["sinc_power"] == 4
    assert source["positive_prime_side"] == {"window": [], "harmonic": [19]}
    archive, controls = moments(heights, bare)
    regenerated, regenerated_controls = moments(fresh[:-1], bare)
    summaries = {}
    for cutoff, count in CUTS.items():
        cutoff_source = source["cutoffs"][str(cutoff)]
        assert cutoff_source["positive_zero_count"] == count
        for key, t in (("last_included_ordinate", fresh[count - 1]),
                       ("first_excluded_ordinate", fresh[count])):
            assert grid_interval(cutoff_source[key], OUTPUT_DENOMINATOR).contains(t)
        for a, b in zip(archive[count][:4], regenerated[count][:4], strict=True):
            assert a.contains(b), (cutoff, a, b)
        d_w, n_w, d_p, n_p, ratio_min, ratio_max = archive[count]
        assert ratio_min <= regenerated[count][4] <= regenerated[count][5] <= ratio_max
        assert (2 * d_w).overlaps(grid_interval(cutoff_source["paired_window_sum"], OUTPUT_DENOMINATOR))
        assert (d_p / d_w).overlaps(grid_interval(cutoff_source["finite_return_mean"], OUTPUT_DENOMINATOR))
        d_tail, n_tail = tail_bounds(cutoff)
        summaries[str(cutoff)] = {
            "positive_zero_count": count,
            "last_included_ordinate": enclosure(heights[count - 1]),
            "first_excluded_ordinate": enclosure(fresh[count]),
            "v_over_g_low_range_GeV": [enclosure(ratio_min)[0], enclosure(ratio_max)[1]],
            "mean_P19_under_W": enclosure(d_p / d_w),
            "tail_over_either_weight_denominator_upper_rational": str(d_tail),
            "tail_over_either_weight_numerator_upper_rational": str(n_tail),
        }
        for label, denom, numer in (("W", d_w, n_w), ("W_P19", d_p, n_p)):
            finite = numer / denom
            lower = numer / (denom + ball(d_tail))
            upper = (numer + ball(n_tail)) / denom
            assert arb(".019") < lower and upper < arb(".022")
            assert upper + arb("4.4e-7") < 1
            summaries[str(cutoff)][label] = {
                "positive_ordinate_weight_sum": enclosure(denom),
                "positive_ordinate_weighted_b_sum": enclosure(numer),
                "finite_mean_b": enclosure(finite),
                "all_positive_mean_b": [enclosure(lower)[0], enclosure(upper)[1]],
            }

    lo, hi = (controls[n][1] for n in (7003, 7004))
    assert lo < 1 < hi
    for ordinal in controls:
        assert all(a.contains(b) for a, b in zip(controls[ordinal], regenerated_controls[ordinal], strict=True))
    return {
        "enclosure_unit": "10^-15",
        "archived_height_denominator": HEIGHT_DENOMINATOR,
        "regenerated_actual_zero_boxes": len(fresh),
        "model": model,
        "cutoffs": summaries,
        "two_height_control": {
            "b_at_7003": enclosure(lo),
            "b_at_7004": enclosure(hi),
            "fitted_probability_on_7004_for_mean_b_equal_to_one": enclosure((1 - lo) / (hi - lo)),
        },
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the certificate without -O or PYTHONOPTIMIZE")
    print(json.dumps(verify(), indent=2))
