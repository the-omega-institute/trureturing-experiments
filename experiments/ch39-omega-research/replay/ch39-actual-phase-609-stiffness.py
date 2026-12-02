#!/usr/bin/env python3
"""Certify the actual fixed-prime force and stiffness for four 609 witnesses."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

from flint import acb, arb, arb_poly, ctx


HERE = Path(__file__).resolve().parent
TRIAL = ("ch39-routed-actual-zero-trial.py",
         "304ca5086b82e639bd7426455423d953a688a1edfe4845e049a6b675280272eb")
RESTORING = ("ch39-two-fixed-mass-short-line-restoring-force.py",
             "6b5bf4167ce96c2ca53f914e6de37fb9bedd71982a7d0bd2cda28a40080356e4")
CURVATURE = ("ch39-two-fixed-mass-cross-background-angle-cost.py",
             "d7fc8ca7d4a6c8dfd6f9ca82c3c524832945ad916a36bebc36e8eccebb9fc8ed")
CKM = ("ch39-independent-prime-clock-ckm.py",
       "dac4d7102cc9b677c4af145c04ab5928b14928145a6064c0906332468b33a492")
BISECTIONS = 44
FLOOR = "0.0163715754425"
WALL_D_FLOORS = {
    11261467729: "4.1e-8",
    17407131733: "2.0e-8",
    8533062591: "6.5e-8",
    9246927185: "6.5e-8",
}


def load_source(name, digest):
    path = HERE / name
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ArithmeticError(f"source digest: {name}")
    return run_path(str(path))


def refined(trial, phase):
    outer, pairs = (phase["load_source"](*entry) for entry in phase["SOURCES"])
    hardy = outer["hardy_sign"]
    pi = arb.pi()
    angles = [(1 - arb(j) / 1734).acos() for j in (244, 724, 804)]
    first, difference = [(b - a) / (2 * pi) for a, b in zip(angles, angles[1:])]
    for _, _, ordinal, lift, numerators, bounds, _ in pairs["WITNESSES"]:
        denominator = pairs["DYADIC_DENOMINATOR"]
        count_box = tuple(arb(j) / denominator for j in numerators)
        left, right = count_box
        sign = hardy(left)
        for _ in range(BISECTIONS):
            midpoint = (left + right) / 2
            trial["require"](midpoint.is_exact(), "exact Hardy midpoint")
            if hardy(midpoint) == sign:
                left = midpoint
            else:
                right = midpoint
        height = phase["zero_height"](ordinal, count_box, (left, right), hardy)
        u = first * height
        u -= trial["integer"](u.floor())
        d = lift - difference * height
        trial["require"](arb(bounds[0]) < d < arb(bounds[1]), "published Wilson angle box")
        trial["require"](min(abs(u), abs(u - arb(1) / 2), abs(u - 1)) > arb("0.005"),
                         "stable first-clock branch")
        dyadic = denominator * 2**BISECTIONS
        yield ordinal, height, u, d, dyadic, [
            trial["integer"](endpoint * dyadic) for endpoint in (left, right)
        ]


def moments(xi, g, marks, senders, receivers):
    """Positive load polynomial and its first two directional derivatives."""
    n = senders * marks
    omega = acb(-arb(1) / 2, arb(3).sqrt() / 2)
    rotations = (acb(1), omega, omega.conjugate())
    factors = [((r * xi).real / marks).exp() for r in rotations]
    projections = [(r * g).real for r in rotations]
    quadratures = [(-acb(0, 1) * r * g).real for r in rotations]
    weights = [arb(7), arb(6), arb(6)]
    poisson, rate = arb(1), arb(n) / receivers
    values, slopes, second, quadrature = [], [], [], []
    for j in range(n + 1):
        total = sum(weights)
        value = poisson * (total / 19)**marks
        mean = sum(a * r for a, r in zip(weights, projections, strict=True)) / total
        variance = sum(a * (r - mean)**2
                       for a, r in zip(weights, projections, strict=True)) / total
        values.append(value)
        slopes.append(value * j * mean)
        second.append(value * j**2 * (mean**2 + variance / marks))
        quadrature.append(value * j * sum(a * r for a, r in
                                           zip(weights, quadratures, strict=True)) / total)
        weights = [a * b for a, b in zip(weights, factors, strict=True)]
        poisson *= rate / (j + 1)

    def mul(a, b):
        return (a * b).truncate(n + 1)

    one = arb_poly(values)
    power = arb_poly([1])
    factor, exponent = one, receivers - 2
    while exponent:
        if exponent % 2:
            power = mul(power, factor)
        exponent //= 2
        if exponent:
            factor = mul(factor, factor)
    remainder = mul(power, one)

    def coeff(poly, vector):
        return sum(poly[n - j] * value for j, value in enumerate(vector))

    positive = coeff(remainder, values)
    if not positive > 0:
        raise ArithmeticError("positive routed trace coefficient")
    norm = receivers / positive
    mean = norm * coeff(remainder, slopes) / n
    mean_imag = norm * coeff(remainder, quadrature) / n
    slope_square = mul(arb_poly(slopes), arb_poly(slopes))
    raw_second = norm * (coeff(remainder, second)
                         + (receivers - 1) * coeff(power, slope_square.coeffs())) / n**2
    log_z = (positive.log() + arb(n + 1).lgamma() - n * arb(n).log()) / n
    return log_z, mean, mean_imag, raw_second


def enclosed_moments(xi, g, marks, senders, receivers):
    xi_center, g_center = xi.mid(), g.mid()
    trace, mean, imag, second = moments(xi_center, g_center, marks, senders, receivers)
    delta_xi = abs(xi - xi_center).abs_upper()
    delta_g = abs(g - g_center).abs_upper()
    amplitude = abs(g_center).abs_upper()
    # The normalized Gibbs density ratio is between exp(-2N delta_xi)
    # and exp(2N delta_xi). Every microscopic complex charge has modulus <= 1.
    n = marks * senders
    density_error = (2 * n * delta_xi).expm1()
    mean_error = delta_g + amplitude * density_error
    second_error = delta_g * (2 * amplitude + delta_g) + amplitude**2 * density_error
    return (trace + arb(0, delta_xi.abs_upper()),
            mean + arb(0, mean_error.abs_upper()),
            imag + arb(0, mean_error.abs_upper()),
            second + arb(0, second_error.abs_upper()))


def positive_two_source_ckm(z2, z3, real, require, outward):
    """Certify an exact full-support two-source factorization at central CKM."""
    ckm = load_source(*CKM)
    angles, exponents = ckm["ANGLES"], ckm["CHARACTERS"]
    factor = ckm["gram_factor"](ckm["ckm"](tuple(map(real, angles))))
    center = tuple(real(seed).mid() for seed in ckm["SEED"])
    eta = z3 * z2.conjugate()
    _, offset, _, _, _, _, _ = ckm["certify_box"](center, real("2e-6"), factor, eta)
    center = tuple((c + offset[i, 0]).mid() for i, c in enumerate(center))
    box, offset, _, norm, _, _, _ = ckm["certify_box"](
        center, real("2e-8"), factor, eta)
    require(norm < real("0.00001"), "strict CKM contraction constant")
    root = tuple(c + offset[i, 0] for i, c in enumerate(center))
    require(all(outer.contains(inner) for outer, inner in zip(box, root, strict=True)),
            "interval image inside CKM root box")
    z = acb(*root)
    normalizer = (1 + abs(z)**2).sqrt()
    a_amplitudes = [abs(factor[j, 0] - z.conjugate() * factor[j, 1]) / normalizer
                    for j in exponents]
    b_amplitudes = [abs(factor[j, 1] + z * factor[j, 0]) / normalizer for j in exponents]
    require(all(x > real("0.0001") for x in (*a_amplitudes, *b_amplitudes)),
            "all six CKM source amplitudes strictly positive")
    return {
        "ordinal": ckm["ORDINAL"],
        "central_inputs": [*angles, "0.0004"],
        "primes": [2, 3],
        "common_character_exponents": list(exponents),
        "amplitude_denominator": 10**10,
        "source_2_amplitude_ticks": [outward(x, 10**10) for x in a_amplitudes],
        "source_3_amplitude_ticks": [outward(x, 10**10) for x in b_amplitudes],
        "parameter_denominator": 10**12,
        "z_real_ticks": outward(root[0], 10**12),
        "z_imag_ticks": outward(root[1], 10**12),
        "contraction_lipschitz_strict_upper": "0.00001",
    }


def certificate():
    ctx.prec, ctx.threads = 256, 1
    trial = load_source(*TRIAL)
    routed, phase = (trial["load_source"](*record) for record in trial["SOURCES"])
    require, real, outward = (trial[name] for name in ("require", "real", "outward"))
    marks, senders, receivers = (trial[name] for name in ("MARKS", "SOURCES_COUNT", "RECEIVERS"))
    n = marks * senders
    lam, pi = real(trial["LAMBDA"]), arb.pi()
    require((marks, senders, receivers) == (609, 21, 29)
            and (routed["SENDERS"], routed["RECEIVERS"]) == (senders, receivers)
            and routed["LAMBDA"] == trial["LAMBDA"], "original 609 inputs")
    shell = routed["load"]("ch39-berend-c3-all-temperature.py")
    require(shell["shell_multiplicities"]() == (7, 6), "shell multiplicities 7,6,6")
    variation = shell["load_source"](*shell["VARIATION"])["variation"]
    uniform = variation(arb("93.49e-9"), pi, 2214, 40518)
    require(uniform < arb("2.46e-8"), "published uniform curvature variation")
    load_source(*RESTORING)["main"]()
    load_source(*CURVATURE)["main"]()
    wall = trial["wall_bounds"](routed)

    # Along the optimized profile w(t)=1, the direction is cos(pi*t), since
    # the absolute phase is retuned. At w=1 the fixed-phase transverse mean
    # also vanishes by conjugation. Check both conventions at the same point.
    reference = sum(routed["ANGLES"]) / 2
    reference_t = real(reference) / 10**9
    x = routed["tilt"](reference)
    sine, cosine = (pi * reference_t).sin_cos()
    trace, mean, imag, second = enclosed_moments(acb(x), acb(1), marks, senders, receivers)
    old_trace, old_mean, old_slope = routed["at_609"](reference, curvature=True)
    tolerance = arb("1e-28")
    require(abs(trace - old_trace) < tolerance and abs(mean - old_mean) < tolerance
            and abs(imag) < tolerance and abs(n * (second - mean**2) - old_slope) < tolerance,
            "aligned trace and moments agree with the original replay")
    for sign in (-1, 1):
        _, fixed_mean, _, _ = enclosed_moments(
            acb(x), acb(cosine, sign * sine), marks, senders, receivers)
        require(abs(fixed_mean - cosine * old_mean) < tolerance,
                "aligned fixed-phase force agrees with the original replay")

    rows = []
    ckm_witness = None
    for ordinal, height, u, d, dyadic, height_ticks in refined(trial, phase):
        t, sign = abs(d), 1 if d > 0 else -1
        z2, z3 = ((acb(0, height * arb(p).log())).exp() for p in (2, 3))
        w = (z2 + z3) * acb(0, pi * sign * (t + arb(1) / 2)).exp() / 2
        sine, cosine = (pi * t).sin_cos()
        xi = 2 * sine * w / lam
        g = w * acb(cosine, sign * sine)
        _, mean, imag, second = enclosed_moments(xi, g, marks, senders, receivers)
        force = 2 * pi * lam * mean
        required = force / t
        drift = variation(t.upper(), pi, 2214, 40518)
        chi_needed = required + arb(0, drift.abs_upper())
        wall_radial = wall(t.upper()) * t - force
        wall_signed = sign * wall_radial
        statistical_second = (2 * pi)**2 * (n * (second - mean**2) - sign * lam * imag)
        hypothetically_stationary_second = (
            required + arb(0, (2 * drift).abs_upper()) - statistical_second)
        require(wall_radial > arb(WALL_D_FLOORS[ordinal]), f"strict wall slope bound {ordinal}")
        if ordinal == 11261467729:
            require(required < 0 and arb(FLOOR) > 0, "all allowed smooth A excluded")
        else:
            require(arb("4.2566196") < required < arb("33.888472"), "within uniform range")
        require(hypothetically_stationary_second < arb("-0.49"),
                f"any stationary point has negative short-line curvature {ordinal}")
        if ordinal == 8533062591:
            ckm_witness = positive_two_source_ckm(z2, z3, real, require, outward)
        print(f"{ordinal} d={d.str(18)} K_req={required.str(19)} "
              f"chi_A={chi_needed.str(16)} H'_wall(d)={wall_signed.str(18)} "
              f"H'' if stationary={hypothetically_stationary_second.str(16)}",
              file=sys.stderr, flush=True)
        rows.append({
            "ordinal": ordinal,
            "height_dyadic_denominator": dyadic,
            "height_dyadic_ticks": height_ticks,
            "u_ticks": outward(u, 10**18),
            "d_ticks": outward(d, 10**26),
            "z2_ticks": [outward(z2.real, 10**18), outward(z2.imag, 10**18)],
            "z3_ticks": [outward(z3.real, 10**18), outward(z3.imag, 10**18)],
            "statistical_force_ticks": outward(force, 10**23),
            "required_stiffness_ticks": outward(required, 10**14),
            "chi_A_necessary_ticks": outward(chi_needed, 10**14),
            "wall_signed_derivative_ticks": outward(wall_signed, 10**23),
            "wall_abs_derivative_strict_lower": WALL_D_FLOORS[ordinal],
            "stationary_total_second_derivative_ticks": outward(
                hypothetically_stationary_second, 10**14),
        })

    require(ckm_witness is not None and len(rows) == 4, "all four witnesses and focal CKM")
    return {
        "focal_positive_ckm": ckm_witness,
        "arb_bits": ctx.prec,
        "hardy_bisections": BISECTIONS,
        "marks_and_shells": marks,
        "sources": senders,
        "receivers": receivers,
        "lambda": str(trial["LAMBDA"]),
        "M0_GeV": 2 * 10**16,
        "signed_angle_denominator": 10**26,
        "phase_readout_denominator": 10**18,
        "derivative_denominator": 10**23,
        "curvature_denominator": 10**14,
        "uniform_smooth_restoring_floor": FLOOR,
        "uniform_curvature_drift_strict_upper": "2.46e-8",
        "witnesses": rows,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--compare", type=Path)
    args = parser.parse_args()
    with redirect_stdout(sys.stderr):
        result = certificate()
    if args.compare and result != json.loads(args.compare.read_text()):
        raise ArithmeticError("published certificate differs")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
