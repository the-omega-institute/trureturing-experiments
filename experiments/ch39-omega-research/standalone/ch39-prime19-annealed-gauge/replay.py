"""Replay the split gauge bound and actual-zero certificates from fixed inputs."""

import argparse
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
from subprocess import check_output
from tempfile import TemporaryDirectory

from flint import acb, arb, ctx
from sympy import fraction


ROOT = "experiments/ch39-omega-research"
WINDOW = "31a3360bbac4e72767b4f10b344f66482c8b2904"
CHARGED = "a96ad9f9abc5ed2239fe8ef0ec86e855974a0b1e"
BRIDGE = "595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed"
FLOW = "987b6b67a8148502f80564f6b235b60e1e407d8a"
INPUTS = {
    BRIDGE: [
        "ch39-bridge-magnetic-mass.py",
        "ch39-locking-coupling-match.py",
        "ch39-locking-scalar-spectrum.py",
        "ch39-shell-clock-holonomy.py",
        "ch39-unit-shell-rational-bandwidth.py",
        "ch39-weighted-arc-zero-phase.py",
        "ch39-shell-zero-mass-hierarchy.py",
    ],
    FLOW: [
        "ch39-cubic-bridge-coupled-light-flow.py",
        "ch39-cubic-bridge-light-two-loop.py",
    ],
}
PLACES = 9


def load_inputs(repository, scratch):
    def extract(pin, remote_path, local_path):
        local_path.write_bytes(check_output(
            ["git", "-C", str(repository), "show", f"{pin}:{ROOT}/{remote_path}"]
        ))

    for pin, files in INPUTS.items():
        for name in files:
            extract(pin, f"replay/{name}", scratch / name)
    window_path = "standalone/ch39-grounded-site-prime19-window"
    extract(WINDOW, f"{window_path}/replay.py", scratch / "site_window.py")
    extract(WINDOW, f"{window_path}/certificate.json", scratch / "site_window.json")


def real(number):
    number = Fraction(number)
    return arb(number.numerator) / number.denominator


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def enclosure(value, places=PLACES):
    scaled = value * 10**places
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def bridge_and_light(scratch):
    bridge = run_path(str(scratch / "ch39-bridge-magnetic-mass.py"))
    spectral_receipt = bridge["verify"](scratch)
    indices = [tuple(map(Fraction, row)) for row in spectral_receipt["indices"]]
    projection = (115, -333, 218)
    assert sum(projection) == dot(projection, bridge["BETA"]) == 0
    assert [dot(projection, row) for row in indices] == [201, -270, 69]
    exponents = tuple(Fraction(dot(projection, col), 402) for col in indices)
    assert exponents == (Fraction(1, 2), Fraction(-45, 67), Fraction(23, 134))
    assert sum(exponents) == 0

    bandwidth = run_path(str(scratch / "ch39-unit-shell-rational-bandwidth.py"))
    _, upper_x = bandwidth["BOUNDS"][-4]
    lower_c, _ = bridge["PHYSICAL_Y_BOUNDS"][1]
    _, upper_e = bridge["PHYSICAL_Y_BOUNDS"][6]
    log_cap = dot(map(real, exponents), [real(n).log() for n in (upper_x, lower_c, upper_e)])
    cap = log_cap.exp()
    assert cap < real("7.740")

    light = run_path(str(scratch / "ch39-cubic-bridge-coupled-light-flow.py"))
    benchmark = light["source"]("ch39-cubic-bridge-light-two-loop.py")
    low_scale, high_scale = benchmark["MATCHING_SCALES"]
    times = [(arb(scale) / 1000).log() for scale in (low_scale, high_scale)]
    flow = light["LightFlow"](benchmark)
    light_low, light_high = flow.run(times, (256, 1))
    assert real("0.66057874") < light_low < light_high < real("0.66064915")

    cubic = light["source"]("ch39-weighted-arc-zero-phase.py")
    response = cubic["response"](3)
    numerator, denominator = fraction(response)
    phase = cubic["U"]
    cubic["positive_on_unit_interval"](denominator**2)
    cubic["positive_on_unit_interval"](
        numerator.diff(phase) * denominator - numerator * denominator.diff(phase)
    )
    endpoints = [real(str(response.subs(phase, u))) for u in (0, 1)]
    assert 0 < endpoints[0] < endpoints[1]
    epsilon = endpoints[0].union(endpoints[1])
    model = run_path(str(scratch / "ch39-shell-zero-mass-hierarchy.py"))
    number, _, fit = model["parameters"]()
    low, scale, log_x, g5, g10 = fit(epsilon, number(1))
    assert real(".618") < low < real(".621") and g5**2 < arb.pi() and g10**2 < arb.pi()
    assert low_scale < scale < high_scale and scale * log_x.exp() * epsilon > 1000
    ratio = 1 / epsilon
    assert real("21698.4758") < ratio < real("21698.4838")

    deficit_floor = 2 * (-endpoints[1].log() - log_cap) / arb.pi() - light_high
    assert deficit_floor > real("4.393")
    factor = Fraction(201, 115)
    variance_floor = real(factor) * deficit_floor
    assert variance_floor > real("7.67")
    high_y = real(bandwidth["BOUNDS"][2][0])
    proxy_log_cap = (real(upper_x).log() - high_y.log()) / 2
    old_proxy_floor = 2 * (-endpoints[1].log() - proxy_log_cap) / arb.pi() - light_high
    assert old_proxy_floor > real("3.61752158")

    recorded = {
        "6Y": spectral_receipt["hypercharges_6Y"],
        "dynkin_indices": spectral_receipt["indices"],
        "L_dot_indices": [dot(projection, row).numerator for row in indices],
        "fixed_cubic_target_mass_ratio": enclosure(ratio),
        "split_mass_ratio_upper_cap": enclosure(cap),
        "light_displacement_at_matching_endpoints": [
            enclosure(light_low, 13), enclosure(light_high, 13),
        ],
        "matching_window_GeV": [low_scale, high_scale],
        "physical_split_gap_floor": enclosure(deficit_floor),
        "unsplit_q2_proxy_gap_floor": enclosure(old_proxy_floor),
        "pure_hypercharge_tadpole_variance_floor": enclosure(variance_floor),
        "pure_hypercharge_tadpole_sd_floor": enclosure(variance_floor.sqrt()),
        "equal_posterior_two_point_tadpole_separation_floor": enclosure(2 * variance_floor.sqrt()),
    }
    return recorded, cubic, (numerator, denominator)


def clock_angles(radius):
    reference = (1 - arb(244) / (2 * radius)).acos()
    return [(1 - arb(chord) / (2 * radius)).acos() - reference for chord in (724, 804)]


def shell_symmetries(sites, edges):
    rotation = [sites.index((y, z, x)) for x, y, z in sites]
    reflection = [sites.index((y, x, z)) for x, y, z in sites]
    for (i, j), (a, b, (x, y)) in edges.items():
        assert edges[rotation[i], rotation[j]] == (a, b, (x, y))
        assert edges[reflection[i], reflection[j]] == (a, b, (x, -y))


def full_trace_derivative(height, edges, angles):
    # A unit-charge graph source adds f to the positive 724-clock link
    # phases, and -f to their reverses. Its conjugate background has -height
    # and conjugate Berry phases. This source tests graph orientation.
    transport = {}
    for (i, j), (a, b, (x, y)) in edges.items():
        berry = acb(x, arb(3).sqrt() * y) / arb(x*x + 3*y*y).sqrt()
        transport[i, j] = berry * acb(0, height * dot((a, b), angles)).exp()
    trace_prime = arb(0)
    for i, j, k in combinations(range(19), 3):
        walk = ((i, j), (j, k), (k, i))
        if all(edge in edges for edge in walk):
            holonomy = transport[walk[0]] * transport[walk[1]] * transport[walk[2]]
            trace_prime -= 6 * sum(edges[edge][0] for edge in walk) * holonomy.imag
    return trace_prime


def finite_zero_certificate(scratch, cubic, polynomials):
    window = run_path(str(scratch / "site_window.py"))
    stored = json.loads((scratch / "site_window.json").read_text())
    frequency = arb(window["PRIME"]).log()
    cutoff = 2048
    count = window["CUTOFFS"][cutoff]
    zeros = acb.zeta_zeros(1, count + 1)
    assert len(zeros) == count + 1 and all(z.real == real("0.5") for z in zeros)
    heights = [z.imag for z in zeros]
    assert 0 < heights[0] and all(left < right for left, right in zip(heights, heights[1:]))
    assert heights[-2] < cutoff < heights[-1] and arb(cutoff).zeta_nzeros() == count
    weights = [window["window"](height) for height in heights[:-1]]
    assert all(w > 0 for w in weights)
    weight_sum = sum(weights)
    harmonic_sum = sum(w * (frequency*h).cos() for w, h in zip(weights, heights))

    shell = run_path(str(scratch / "ch39-shell-clock-holonomy.py"))
    sites, edges, _ = shell["build"]()
    shell_symmetries(sites, edges)
    directed_triangle = (0, 7, 2, 0)
    clock_traversal, _ = shell["transport"](directed_triangle, edges)
    assert clock_traversal == (1, -1)
    angles = clock_angles(shell["R"])
    pole = sites.index(shell["POLE"])
    site = sites.index((13, 13, 23))
    assert len(sites) == 19 and all((pole, j) in edges for j in range(19) if j != pole)
    assert all((site, j) in edges for j in range(19) if j != site)
    # B*1 = 1 and B*e_site = 19*e_site - 1, using unit conductances.
    constant_weight = Fraction(1, 18)
    other_weight = 1 - constant_weight
    baseline = constant_weight**2 + other_weight**2
    modulation = 2 * constant_weight * other_weight
    assert (baseline, modulation) == (Fraction(145, 162), Fraction(17, 162))
    harmonic_mean = harmonic_sum / weight_sum
    site_shift = real(modulation) * harmonic_mean
    assert site_shift < 0

    numerator, denominator = polynomials
    samples = []
    for h in heights[:2]:
        u = 1 - 1 / (2 * (h*h + real("0.25")))
        assert 0 < u < 1
        evaluate = cubic["evaluated"]
        ratio = evaluate(denominator, u) / evaluate(numerator, u)
        derivative = full_trace_derivative(h, edges, angles)
        loop_separation = 2 * abs((h * dot(clock_traversal, angles)).sin())
        assert not derivative.contains(0) and loop_separation > 0
        samples.append({
            "height": enclosure(h, 12),
            "site_return": enclosure(real(baseline) + real(modulation) * (h*frequency).cos(), 12),
            "cubic_target_mass_ratio": enclosure(ratio),
            "oriented_full_graph_trace_A_cubed_derivative": enclosure(derivative),
            "triangle_holonomy_separation_from_opposite_height": enclosure(loop_separation),
        })
    measured = {
        "two_sided_weight_sum": enclosure(2 * weight_sum, 15),
        "two_sided_harmonic_sum": enclosure(2 * harmonic_sum, 15),
        "site_return_bias": enclosure(site_shift, 15),
        "mean_site_return": enclosure(real(baseline) + site_shift, 15),
    }
    old = stored["cutoffs"][str(cutoff)]
    for key, original in (
        ("two_sided_weight_sum", "paired_window_sum"),
        ("two_sided_harmonic_sum", "paired_harmonic_sum"),
        ("site_return_bias", "finite_bias_from_zeros"),
        ("mean_site_return", "finite_return_mean"),
    ):
        assert measured[key] == old[original], (key, measured[key], old[original])
    return {
        "cutoff": cutoff,
        "positive_zero_count": count,
        "harmonic_mean": enclosure(harmonic_mean, 15),
        "window_at_2048": measured,
        "first_two_zero_witnesses": samples,
    }


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path("."), help="Git repository holding the pinned inputs")
    args = parser.parse_args()
    ctx.prec = 192
    ctx.threads = 1
    with TemporaryDirectory(prefix="ch39-annealed-gauge-") as directory:
        scratch = Path(directory)
        load_inputs(args.repo, scratch)
        bounds, cubic, polynomials = bridge_and_light(scratch)
        ctx.prec = 192
        zeros = finite_zero_certificate(scratch, cubic, polynomials)
    print(json.dumps({
        "pins": {"site_window": WINDOW, "charged_origin": CHARGED, "split_bridge": BRIDGE, "coupled_light_flow": FLOW},
        "intervals": "integer endpoints at 1e-9, except light endpoints 1e-13, zero heights and individual returns 1e-12, and window measurements and harmonic mean 1e-15",
        "bounds": bounds,
        "zeros": zeros,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
