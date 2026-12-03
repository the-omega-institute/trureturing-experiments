"""Reproduce the finite-box TT residue, cumulants and real-ordinate tail bounds."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
from struct import iter_unpack
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from flint import __FLINT_VERSION__, __version__, acb, arb, ctx
from sympy import Poly, fraction

ROOT = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
PACKAGE = "experiments/ch39-omega-research"
BARE = "4c266e926d0d54246296dd8eaa7aae0e52ff6aff"
WINDOW = "31a3360bbac4e72767b4f10b344f66482c8b2904"
HEIGHTS = "9bd5bcfd6bb658fb7e0073b43ed64951e22b86bb"
BRIDGE = "8a5804de60e7dc26277c3913c9654073b1be9847"
PINS = {
    "regge.py": (BARE, "standalone/ch39-regge-all-actual-zeros/replay.py",
                 "7a22fcadc55283652aba8c761efd4dc18d53a8ad26e7287a3818eeba1ffdfabf"),
    "window.py": (WINDOW, "standalone/ch39-grounded-site-prime19-window/replay.py",
                  "c639aeee3ba283888c7df7c432c7071c7aa9f5ba9f679fc17bf3b5811728d0ba"),
    "heights.u64be": (HEIGHTS, "standalone/ch39-grounded-return-smooth-hypercharge/heights.u64be",
                     "0fd7547e4476c8091581f315f4b3b96a5a68fc2b92048ffeea060e8ecab243b0"),
}
BRIDGE_CHECKER = "ch39-weighted-arc-zero-phase.py"
MASS_CHECKER = "ch39-shell-zero-mass-hierarchy.py"
T = 8192
COUNT = 8049
LINE_HEIGHT = 2**40
PLACES = 15


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def input_files(directory, offline, pins):
    for name, (oid, path, digest) in pins.items():
        target = directory / name
        if offline:
            data = target.read_bytes()
        else:
            with urlopen(f"{ROOT}/{oid}/{PACKAGE}/{path}", timeout=20) as response:
                data = response.read(250_000)
        require(sha256(data).hexdigest() == digest, name)
        if not offline:
            target.write_bytes(data)


def source_models(directory, offline):
    input_files(directory, offline, PINS)
    regge = run_path(str(directory / "regge.py"))
    bridge_sources = {
        name: (BRIDGE, f"replay/{name}", regge["SOURCES"][name])
        for name in (BRIDGE_CHECKER, MASS_CHECKER, "ch39-locking-coupling-match.py",
                     "ch39-locking-scalar-spectrum.py")
    }
    input_files(directory, offline, bridge_sources)
    return regge, run_path(str(directory / "window.py"))


def bare_coefficients(directory, regge):
    graph = run_path(str(directory / BRIDGE_CHECKER))
    epsilon, _ = regge["verify_response"](graph)
    numerator, denominator = fraction(graph["response"](3))
    u = graph["U"]
    as_arb = lambda c: arb(int(c.p)) / int(c.q)
    num = [as_arb(c) for c in Poly(numerator, u).all_coeffs()]
    den = [as_arb(c) for c in Poly(denominator, u).all_coeffs()]

    def horner(coefficients, x):
        value = coefficients[0]
        for coefficient in coefficients[1:]:
            value = value * x + coefficient
        return value

    _, inputs, fit = run_path(str(directory / MASS_CHECKER))["parameters"]()
    mp = arb(regge["MP"])
    epsilon_inf = epsilon(arb(1))
    low, v, *_ = fit(epsilon_inf, arb(1), inputs)
    coeff_inf = (v / (mp * low))**2 * (4 * arb.pi()) / (3 * arb(5).sqrt())
    shift = arb(1823) / 60  # 30 + 1/4 + 2/15

    def coefficient(gamma):
        phase = 1 - 1 / (2 * (gamma**2 + arb(1) / 4))
        response = horner(num, phase) / horner(den, phase)
        return (gamma**2 + shift) * coeff_inf * (
            (response / epsilon_inf).log() * (arb(520) / 7)
        ).exp()

    def source_check(gamma):
        phase = 1 - 1 / (2 * (gamma**2 + arb(1) / 4))
        source = (regge["bare_scale"](fit, gamma, epsilon(phase), inputs) / mp)**2
        require(coefficient(gamma).overlaps(source), "bare Regge scale and response")

    require(arb(0) < coeff_inf, "positive upper prefactor")
    return coefficient, source_check, coeff_inf, shift


def actual_heights(directory):
    zeros = acb.zeta_zeros(1, COUNT + 1)
    require(len(zeros) == COUNT + 1 and all(z.real == arb(1) / 2 for z in zeros),
            "critical-line isolation")
    heights = [z.imag for z in zeros]
    require(14 < heights[0] < 15 and all(a < b for a, b in zip(heights, heights[1:])),
            "strictly ordered zero boxes")
    require(heights[-2] < T < heights[-1] and arb(T).zeta_nzeros() == COUNT,
            "total zero count with multiplicity")
    table = list(iter_unpack(">QQ", (directory / "heights.u64be").read_bytes()))
    require(len(table) == COUNT, "published table length")
    for h, (lo, _) in zip(heights[:-1], table, strict=True):
        require(arb(lo) / 2**48 < h < arb(lo + 1) / 2**48, "published dyadic height box")
    return heights[:-1]


def zero_tail(power):
    """Upper bound for the positive-ordinate sum above T of gamma**(-power)."""
    t = arb(T)
    count_error = (arb(2) / 5) * t.log() + 10
    m = power - 1
    main = (t / (2 * arb.pi())).log() + arb(1) / m
    return main / (2 * arb.pi() * m * t**m) + (
        2 * count_error + arb(2) / (5 * power)
    ) / t**power


def packed(value):
    require(value.is_finite(), "finite enclosure")
    scaled = value * 10**PLACES
    return [str(scaled.lower().floor().unique_fmpz()), str(scaled.upper().ceil().unique_fmpz())]


def readings(sums, weight):
    mean_b, mean_r, mean_r2, phi, phi_sqrt2 = [value / weight for value in sums]
    variance_r = mean_r2 - mean_r**2
    gap = phi_sqrt2 - phi**2
    require(mean_r > 1 / mean_b and variance_r > 0 and gap > 0, "strict mixture tests")
    return {
        "mean_b": mean_b,
        "mean_inverse_b": mean_r,
        "mean_inverse_b_squared": mean_r2,
        "inverse_mean_b": 1 / mean_b,
        "jensen_gap": mean_r - 1 / mean_b,
        "jensen_relative_excess": mean_b * mean_r - 1,
        "variance_inverse_b": variance_r,
        "fourth_cumulant": 3 * variance_r,
        "excess_kurtosis": 3 * variance_r / mean_r**2,
        "phi_at_quarter": phi,
        "phi_at_sqrt2_over_four": phi_sqrt2,
        "characteristic_gap": gap,
    }


def verify(directory, offline):
    ctx.prec = 192
    ctx.threads = 1
    regge, window_source = source_models(directory, offline)
    coefficient, source_check, coeff_inf, shift = bare_coefficients(directory, regge)
    window = window_source["window"]
    heights = actual_heights(directory)
    for h in (heights[0], heights[7002], heights[7003], heights[-1], arb(T)):
        source_check(h)

    sums = [arb(0) for _ in range(5)]
    weight = arb(0)
    for h in heights:
        w, b = window(h), coefficient(h)
        require(w > 0 and b > 0, "positive window and bare coefficient")
        r = 1 / b
        phi = (-r / 32).exp()
        weight += w
        for i, value in enumerate((b, r, r**2, phi, phi**2)):
            sums[i] += w * value
    finite = readings(sums, weight)

    # The source sums both signs and evaluates the complex zero parameters.
    # Its comparison uses genuine real ordinates and counts both signs beyond 2**40.
    complex_sum = window_source["explicit_formula"](arb(19).log())[1]["complex_point_window_sum"]
    tail_budget = window_source["ball"](window_source["real_tail"](LINE_HEIGHT))
    require(LINE_HEIGHT < 3_000_175_332_800 and (arb(1) / 256).cosh()**4 < 2,
            "finite-line height and strip bound")
    full_weight = (complex_sum + arb(0, 3 * tail_budget)) / 2
    tail_weight = full_weight - weight

    envelope = 128**4 * (1 + (arb(T) / (T - 1024))**4)
    b_t = coefficient(arb(T))
    lower_b_prefactor = b_t / (T**2 + shift)
    b_tail_upper = envelope * coeff_inf * (zero_tail(2) + shift * zero_tail(4))
    r_tail_upper = min(envelope * zero_tail(6) / lower_b_prefactor, tail_weight / b_t)
    r2_tail_upper = min(envelope * zero_tail(8) / lower_b_prefactor**2, tail_weight / b_t**2)

    require(0 < tail_weight < envelope * zero_tail(4), "positive real tail mass")
    require(0 < b_t * tail_weight < b_tail_upper, "tail first-moment bounds")
    tail = [
        (b_t * tail_weight).union(b_tail_upper),
        arb(0).union(r_tail_upper),
        arb(0).union(r2_tail_upper),
        (tail_weight * (-1 / (32 * b_t)).exp()).union(tail_weight),
        (tail_weight * (-1 / (16 * b_t)).exp()).union(tail_weight),
    ]
    full = readings([left + right for left, right in zip(sums, tail, strict=True)], full_weight)
    # An independently transcribed range for the existing source's finite denominator.
    require(arb("434.145574718349512") < 2 * weight < arb("434.145574718349513"),
            "pinned paired finite denominator")

    uniform_sinc_floor = (1 - abs(arb(16).cos()))**2 / 2
    require(uniform_sinc_floor > 0, "uniform lower bound for paired sine fourth powers")
    return {
        "arithmetic": {"python_flint": __version__, "flint": __FLINT_VERSION__, "bits": ctx.prec},
        "enclosure_unit": f"10^-{PLACES}",
        "finite_height": T,
        "finite_positive_zero_count": COUNT,
        "line_verified_to_at_least": LINE_HEIGHT,
        "finite": {key: packed(val) for key, val in finite.items()},
        "all_positive_actual_ordinates": {key: packed(val) for key, val in full.items()},
        "tails_above_finite_height": {
            "finite_weight_sum": packed(weight),
            "full_weight_sum": packed(full_weight),
            "tail_weight_sum": packed(tail_weight),
            "tail_probability": packed(tail_weight / full_weight),
            "unnormalized_b_moment": packed(tail[0]),
            "unnormalized_inverse_b_moment_upper": packed(r_tail_upper)[1],
            "unnormalized_inverse_b_squared_moment_upper": packed(r2_tail_upper)[1],
        },
        "bare_at_first_zero": packed(coefficient(heights[0])),
        "bare_at_finite_cutoff": packed(b_t),
        "limiting_b_over_height_squared": packed(coeff_inf),
        "uniform_paired_sine_floor": packed(uniform_sinc_floor),
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="directory with all seven verified inputs")
    args = parser.parse_args()
    if args.pins:
        certificate = verify(args.pins.resolve(), offline=True)
    else:
        with TemporaryDirectory() as temporary:
            certificate = verify(Path(temporary), offline=False)
    print(json.dumps(certificate, indent=2))
