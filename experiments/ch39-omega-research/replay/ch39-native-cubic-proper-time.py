"""Replay the native 19-site cubic path bounds and the conditional prime-19 scale."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
MODEL_PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
MODEL_INPUTS = {
    "ch39-shell-clock-holonomy.py": "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84",
    "ch39-arc-relative-determinant.py": "cc2bf7bac23a83d664c5e67c74ccc696ee489912a90ba901c946e4cf1e08059b",
    "ch39-prime-cubic-flux-selector.json": "70c2ee882f43e54413642c8599874b32c9697148205c7bd6df4b8d6ad4af7f70",
    "ch39-flux-origin-integral.json": "3360b2cdcb9128e94195c5bf699b9a6269f4208a7943ff5ceeff30f4910268fd",
    "ch39-vortex-flux-selection.md": "cb3ca49a5b7c55635364e8226ddfeccc497ae0398bc4606a08d862254cd3c69c",
}
HARMONICS = ((1, 0), (0, 1), (1, -1))
HEIGHT = 2048
ZEROS = 1561
UNITS = 10**9


def endpoints(ball, units=UNITS):
    scaled = ball * units
    return [int(scaled.lower().floor().fmpz()), int(scaled.upper().ceil().fmpz())]


def rational_ball(value):
    return arb(value.numerator) / value.denominator


def site_data(shell, dated):
    sites, edges, _ = shell["build"]()
    neighbors = [{j for a, j in edges if a == i} for i in range(19)]
    degrees = [len(row) for row in neighbors]
    assert len(sites) == 19 and len(edges) == 270
    assert sites == dated["sites"]
    for i, j, chord, dated_phase in dated["edges"]:
        a, b, (real, imag) = edges[i, j]
        assert (a, b) == (int(chord == 724), int(chord == 804))
        phase = acb(real, arb(3).sqrt() * imag) / arb(real**2 + 3 * imag**2).sqrt()
        assert (phase - dated_phase).contains(0)
    low = set(range(9))
    diagonal = []
    matrix = dated["matrix"](0, {})
    for i, site in enumerate(sites):
        total = sum(site)
        potential = 20000 * (total - 35) * (total - 49)**2 - 6 - Fraction(2 * (total - 35), 7)
        entry = potential + degrees[i]
        assert (matrix[i, i].real - rational_ball(entry)).contains(0)
        diagonal.append(entry)
    assert min(diagonal) == 4
    assert all(diagonal[i] == len(neighbors[i] & low) for i in low)
    assert all(diagonal[i] - len(neighbors[i] - low) > 900000 for i in range(9, 19))
    spokes = [(0, 6), (1, 6), (2, 7), (3, 7), (4, 8), (5, 8)]
    assert all(edge in edges for edge in spokes)
    clock, (real, imag) = shell["transport"]((6, 7, 8, 6), edges)
    assert clock == (0, 0) and (real, imag) == (-40392, -1225)
    assert real < 0 and 4 * real**2 > real**2 + 3 * imag**2
    cross = sum(len(neighbors[i] - low) for i in low)
    assert cross == 66 and Fraction(cross, 900000) < Fraction(1, 15)
    return edges, degrees


def triangles(shell, edges):
    counts = Counter()
    coefficients = Counter()
    for i, j, k in combinations(range(19), 3):
        if any(edge not in edges for edge in ((i, j), (j, k), (k, i))):
            continue
        clock, (real, imag) = shell["transport"]((i, j, k, i), edges)
        phase = acb(real, arb(3).sqrt() * imag) / arb(real**2 + 3 * imag**2).sqrt()
        if clock != (0, 0) and clock not in HARMONICS:
            clock = tuple(-v for v in clock)
            phase = phase.conjugate()
        counts[clock] += 1
        coefficients[clock] += phase
    assert counts == {(0, 0): 433, (1, 0): 42, (0, 1): 42, (1, -1): 12}
    total = {h: 6 * coefficients[h].real / 19 for h in HARMONICS}
    assert all(c > 0 for c in total.values())
    # Under (i,j,k) -> a reflected coordinate triangle, the canonical
    # oriented contribution pairs with its conjugate. Check enclosure too.
    assert all(coefficients[h].imag.contains(0) for h in HARMONICS)
    return counts, total


def zero_means(dated):
    assert arb(HEIGHT).zeta_nzeros() == ZEROS
    zeros = acb.zeta_zeros(1, ZEROS + 1)
    assert all(z.real == arb(1) / 2 for z in zeros)
    assert 0 < zeros[0].imag and all(l.imag < r.imag for l, r in zip(zeros, zeros[1:]))
    assert zeros[-2].imag < HEIGHT < zeros[-1].imag
    a, b = dated["a"], dated["b"]
    frequencies = (a, b, a - b)
    return {
        h: sum(acb(0, w * z.imag).exp() for z in zeros[:-1]) / ZEROS
        for h, w in zip(HARMONICS, frequencies)
    }


def main():
    for name, digest in MODEL_INPUTS.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    shell = run_path(str(HERE / "ch39-shell-clock-holonomy.py"))
    dated = run_path(str(HERE / "ch39-arc-relative-determinant.py"))
    ctx.prec = 192
    edges, degrees = site_data(shell, dated)
    counts, coefficients = triangles(shell, edges)
    means = zero_means(dated)
    poisson_max = 9 * arb(-3).exp() / 2
    path_max = poisson_max / 4**3
    universal_span = sum(counts[h] for h in HARMONICS) * 12 * path_max / 19
    finite_span = sum(counts[h] * abs(means[h]) for h in HARMONICS) * 12 * path_max / 19
    assert finite_span < universal_span < 1
    zero_weight = Fraction(2 * ZEROS, HEIGHT)
    prime = json.loads((HERE / "ch39-prime-cubic-flux-selector.json").read_bytes())
    thermal = json.loads((HERE / "ch39-flux-origin-integral.json").read_bytes())
    assert (prime["prime"], prime["height"], prime["positive_zeros"]) == (19, HEIGHT, ZEROS)
    assert (thermal["prime"], thermal["height"], thermal["zeros"]) == (19, HEIGHT, ZEROS)
    thresholds = {
        name: (report["minimum_coupling_open"], 10**6)
        for name, report in prime["finite"].items()
    }
    thresholds["thermal_beta_1"] = (
        next(row["strict_threshold_times_10000"] for row in thermal["thresholds"]
             if row["inverse_temperature"] == "1"), 10**4
    )
    eta_max = poisson_max / (4 * rational_ball(zero_weight))
    amplitudes = {
        name: [endpoints(arb(value) / units / eta_max, units=1000) for value in interval]
        for name, (interval, units) in thresholds.items()
    }
    return {
        "model_pin": MODEL_PIN,
        "vertices": len(degrees),
        "undirected_edges": len(edges) // 2,
        "degrees": degrees,
        "triangles_by_clock_character": {str(h): counts[h] for h in ((0, 0), *HARMONICS)},
        "minimum_diagonal_at_u_zero": 4,
        "unclocked_low_triangle_primitive": [-40392, -1225],
        "low_block_spectral_lower_bound": "1/15",
        "high_block_spectral_lower_bound": 900000,
        "cross_block_squared_frobenius_norm": 66,
        "height": HEIGHT,
        "positive_zeta_zeros": ZEROS,
        "endpoints_in_units": "1e-9",
        "normalized_cubic_moment_cosine_coefficients": {
            str(h): endpoints(coefficients[h]) for h in HARMONICS
        },
        "empirical_native_clock_means": {
            str(h): {"real": endpoints(z.real), "imag": endpoints(z.imag), "modulus": endpoints(abs(z))}
            for h, z in means.items()
        },
        "three_hop_arbitrary_clock_span_bound": endpoints(universal_span),
        "three_hop_common_shift_span_bound_on_actual_zeros": endpoints(finite_span),
        "bare_gap_flux_3_minus_1": 18,
        "full_heat_span_upper_per_action_amplitude": 1,
        "raw_zero_weight_2M_over_T": str(zero_weight),
        "conditional_projected_cubic_eta_upper_per_action_amplitude": endpoints(eta_max),
        "conditional_projected_amplitude_threshold_endpoint_balls_in_units_1e_3": amplitudes,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(json.dumps(main(), indent=2))
