"""Certify the variance of the pinned bare Regge coefficient under two zero windows."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
from struct import Struct
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from flint import __FLINT_VERSION__, __version__, acb, arb, ctx
from sympy import Poly, fraction


ROOT = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
EXPERIMENT = "experiments/ch39-omega-research"
WINDOW_PIN = "31a3360bbac4e72767b4f10b344f66482c8b2904"
HEIGHT_PIN = "9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb"
REGGE_PIN = "4c266e926d0d54246296dd8eaa7aae0e52ff6aff"
IMPLEMENTATION_PIN = "8a5804de60e7dc26277c3913c9654073b1be9847"
DATA = "heights.u64be"
GRAPH = "ch39-weighted-arc-zero-phase.py"
MATCH = "ch39-shell-zero-mass-hierarchy.py"
SOURCES = {
    DATA: "0fd7547e4476c8091581f315f4b3b96a5a68fc2b92048ffeea060e8ecab243b0",
    GRAPH: "9005c16302fcc2d34361f9b0dcd34ad4a89cc0f7ec9e0453e77dd461e11ad77b",
    MATCH: "cadfaa0a49e8d6004e059c90a49295494532941b0f7a2d39847783ecda1c2ed4",
    "ch39-locking-coupling-match.py": "3c8f7b5cc639dff7b014e71538ff011d0fe38dcd3a398b6d6797941adb53bee1",
    "ch39-locking-scalar-spectrum.py": "d07d965364faed1229fc7a4853ccbc8aa4dfcd32f73e5db7c7b7913ba4056bb1",
}
CUTS = {2048: 1561, 8192: 8049}
CENTER, SCALE = 1024, 128
PLACES = 12


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def enclosure(value, places=PLACES):
    require(value.is_finite(), "nonfinite output")
    scaled = value * 10**places
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def source_url(name):
    if name == DATA:
        return f"{ROOT}/{HEIGHT_PIN}/{EXPERIMENT}/standalone/ch39-grounded-return-smooth-hypercharge/{name}"
    return f"{ROOT}/{IMPLEMENTATION_PIN}/{EXPERIMENT}/replay/{name}"


def verify_sources(directory, download):
    for name, digest in SOURCES.items():
        path = directory / name
        if download:
            with urlopen(source_url(name), timeout=30) as response:
                data = response.read()
        else:
            data = path.read_bytes()
        require(sha256(data).hexdigest() == digest, f"source checksum for {name}")
        if download:
            path.write_bytes(data)


def height_balls(directory):
    # The first word of each big-endian pair is the actual ordinate's dyadic lower endpoint.
    table = (directory / DATA).read_bytes()
    record = Struct(">QQ")
    count = max(CUTS.values())
    require(len(table) == count * record.size, "height table length")
    heights = [arb((2 * lower + 1, -49), (1, -49))
               for lower, _smooth in record.iter_unpack(table)]
    zeros = acb.zeta_zeros(1, count + 1)
    require(len(zeros) == count + 1, "zero box count")
    require(all(z.real == arb(1) / 2 and z.imag.is_finite() for z in zeros),
            "critical-line ordinate balls")
    require(14 < heights[0] < 15 and all(a < b for a, b in zip(heights, heights[1:])),
            "disjoint height boxes")
    for n, (height, zero) in enumerate(zip(heights, zeros[:-1], strict=True), 1):
        require(height.contains(zero.imag), f"dyadic enclosure of zero {n}")
    for cutoff, prefix in CUTS.items():
        require(heights[prefix - 1] < cutoff < zeros[prefix].imag,
                f"cutoff separation at {cutoff}")
        require(arb(cutoff).zeta_nzeros() == prefix, f"total multiplicity at {cutoff}")
    return heights


def bare_coefficient(directory):
    graph = run_path(str(directory / GRAPH))
    graph["graph_blocks"]()
    _, _, fit = run_path(str(directory / MATCH))["parameters"]()
    u = graph["U"]
    numerator, denominator = fraction(graph["response"](3))
    derivative = numerator.diff(u) * denominator - numerator * denominator.diff(u)
    den_poly = Poly(denominator, u)
    derivative_poly = Poly(derivative, u)
    require(den_poly.eval(0) * den_poly.eval(1) > 0 and den_poly.count_roots(0, 1) == 0,
            "cubic response has no poles on [0,1]")
    require(derivative_poly.eval(0) > 0 and derivative_poly.eval(1) > 0
            and derivative_poly.count_roots(0, 1) == 0, "cubic response is increasing")

    def epsilon(arg):
        return graph["evaluated"](numerator, arg) / graph["evaluated"](denominator, arg)

    require(0 < epsilon(arb(0)) < epsilon(arb(1)), "positive cubic response")
    shift = 30 + arb(1) / 4 + arb(2) / 15
    planck_mass = arb(122089 * 10**14)
    kappa = 2 * arb.pi() / (3 * arb(5).sqrt() / 2)
    kappa /= planck_mass**2
    g_low, vev, *_ = fit(epsilon(arb(1)), arb(1))
    leading = kappa * (vev / g_low)**2

    def evaluate(height):
        phase = 1 - 1 / (2 * (height**2 + arb(1) / 4))
        low, v, *_ = fit(epsilon(phase), arb(1))
        return kappa * (v / low)**2 * (height**2 + shift)

    return evaluate, leading, shift


def inverse_power_tail(cutoff, power):
    """Upper bound for the sum of gamma**(-power) over gamma > cutoff."""
    t = arb(cutoff)
    error = 2 * t.log() / 5 + 10
    main = ((t / (2 * arb.pi())).log() + arb(1) / (power - 1))
    main /= 2 * arb.pi() * (power - 1) * t**(power - 1)
    return main + (2 * error + arb(2) / (5 * power)) / t**power


def raw_tail(cutoff, power, moment, leading, shift):
    window_bound = SCALE**power * ((arb(cutoff) / (cutoff - CENTER))**power + 1)
    coefficient = leading * (1 + shift / cutoff**2)
    return window_bound * coefficient**moment * inverse_power_tail(cutoff, power - 2 * moment)


def moments(rows, power, cutoff, leading, shift):
    totals = [arb(0) for _ in range(8)]
    for left, right, values in rows:
        weight = left**power + right**power
        for j, value in enumerate(values):
            totals[j] += weight * value
    normalizer, first, second, return_mass, first_return, second_return, p_squared, gamma4 = totals
    require(normalizer > return_mass > 0, "positive total and return mass")
    mean = first / normalizer
    variance = second / normalizer - mean**2
    return_mean = return_mass / normalizer
    conditional_mean = first_return / return_mass
    conditional_variance = second_return / return_mass - conditional_mean**2
    require(variance > 0 and conditional_variance > 0, "positive finite variances")
    result = {
        "window_mass_positive_heights": enclosure(normalizer),
        "gamma4_weight_sum_positive_heights": enclosure(gamma4, 2),
        "mean_b": enclosure(mean),
        "variance_b": enclosure(variance),
        "mean_site_return": enclosure(return_mean),
        "variance_site_return_probability": enclosure(p_squared / normalizer - return_mean**2),
        "covariance_b_site_return_probability": enclosure(first_return / normalizer - mean * return_mean),
        "mean_b_given_return": enclosure(conditional_mean),
        "variance_b_given_return": enclosure(conditional_variance),
    }
    tail_mass = raw_tail(cutoff, power, 0, leading, shift)
    d_infinite = normalizer + arb(0).union(tail_mass)
    r_infinite = return_mass + arb(0).union(tail_mass)
    if power == 4:
        numerator = leading**2 * 3 * SCALE**4 / (8 * arb.pi())
        result["variance_b_T_log_T_coefficient"] = enclosure(numerator / d_infinite, 18)
        result["variance_b_given_return_T_log_T_coefficient"] = enclosure(
            numerator * (arb(145) / 162) / r_infinite, 18)
    else:
        first_tail = arb(0).union(raw_tail(cutoff, power, 1, leading, shift))
        second_tail = arb(0).union(raw_tail(cutoff, power, 2, leading, shift))
        result["variance_b_infinite"] = enclosure(
            (second + second_tail) / d_infinite - ((first + first_tail) / d_infinite)**2)
        result["variance_b_given_return_infinite"] = enclosure(
            (second_return + second_tail) / r_infinite -
            ((first_return + first_tail) / r_infinite)**2)
    return result


def replay(directory):
    ctx.prec = 192
    ctx.threads = 1
    b, leading, shift = bare_coefficient(directory)
    heights = height_balls(directory)
    require(arb(".999937737642") < b(heights[7002]) < arb(".999937737643")
            and arb("1.000165777188") < b(heights[7003]) < arb("1.000165777190"),
            "bare coefficient matches the two pinned gap witnesses")
    rows = []
    frequency = arb(19).log()
    for height in heights:
        value = b(height)
        p = (145 + 17 * (height * frequency).cos()) / 162
        values = [1, value, value**2, p, value * p, value**2 * p, p**2, height**4]
        rows.append((((height - CENTER) / SCALE).sinc(),
                     ((height + CENTER) / SCALE).sinc(), values))
    return {
        "arithmetic": {"python_flint": __version__, "flint": __FLINT_VERSION__, "bits": ctx.prec},
        "source_commits": {"window_and_site": WINDOW_PIN, "zero_pairs": HEIGHT_PIN,
                           "bare_regge": REGGE_PIN, "bare_regge_inputs": IMPLEMENTATION_PIN},
        "input_sha256": SOURCES,
        "total_zero_counts": CUTS,
        "default_endpoint_unit": "1e-12",
        "endpoint_unit_overrides": {"gamma4_weight_sum_positive_heights": "1e-2",
                                    "leading_b_over_gamma_squared": "1e-22",
                                    "gamma4_sum_T_log_T_coefficient": "1e-6",
                                    "variance_b_T_log_T_coefficient": "1e-18",
                                    "variance_b_given_return_T_log_T_coefficient": "1e-18"},
        "leading_b_over_gamma_squared": enclosure(leading, 22),
        "gamma4_sum_T_log_T_coefficient": enclosure(3 * SCALE**4 / (8 * arb.pi()), 6),
        "sinc_4": {t: moments(rows[:n], 4, t, leading, shift) for t, n in CUTS.items()},
        "sinc_6": {t: moments(rows[:n], 6, t, leading, shift) for t, n in CUTS.items()},
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="directory of the five immutable inputs")
    args = parser.parse_args()
    if args.pins:
        verify_sources(args.pins, download=False)
        result = replay(args.pins)
    else:
        with TemporaryDirectory() as temporary:
            directory = Path(temporary)
            verify_sources(directory, download=True)
            result = replay(directory)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
