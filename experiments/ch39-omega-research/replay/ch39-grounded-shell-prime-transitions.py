"""Reproduce the grounded-shell spectrum, prime-power windows and finite-zero bounds."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import __version__, acb, arb, ctx, fmpz_mat, fmpz_poly


GRAPH = "ch39-shell-clock-holonomy.py"
READOUT = "ch39-shell-prime-resolution.py"
TAIL = "ch39-vortex-prime19-finite-zero-bias.py"
SOURCES = {
    GRAPH: {
        "commit": "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8",
        "sha256": "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84",
    },
    READOUT: {
        "commit": "55d382ed704ef9f71cd74110e169f018deec4b92",
        "sha256": "96bd73e03543e3c6bf78263eca6380e075052a24a580cfc298c91d56dd39d038",
    },
    TAIL: {
        "commit": "dea01a679b0e75338f8f84a88a9c60a84a47ade2",
        "sha256": "9f468e871ea274a3c00f3f46b99a415a0638f1222b00e8da9becd63fb6240d9b",
    },
}
DIGITS = 12
CUTOFF = 2**23
LINE_HEIGHT = 2**40
DIRECT_CUTOFF = 4096
DIRECT_COUNT = 3573


def enclosure(lower, upper=None):
    """Outward integer endpoints in units of 10**(-DIGITS)."""
    if upper is None:
        upper = lower
    unit = 10**DIGITS
    lo = (lower * unit).lower().floor().unique_fmpz()
    hi = (upper * unit).upper().ceil().unique_fmpz()
    assert lo is not None and hi is not None and lo <= hi
    return [int(lo), int(hi)]


def grounded_spectrum(shell):
    sites, edges, _ = shell["build"]()
    pole, = [i for i, site in enumerate(sites) if len(set(site)) == 1]
    assert sites[pole] == shell["POLE"] == (17, 17, 17)
    assert len(sites) == 19 and len(edges) == 270
    assert all(i != j and (j, i) in edges for i, j in edges)
    degrees = Counter(i for i, _ in edges)
    interior = [i for i in range(len(sites)) if i != pole]
    laplacian = fmpz_mat([
        [degrees[i] if i == j else -int((i, j) in edges) for j in interior]
        for i in interior
    ])
    assert len(interior) == 18 and laplacian == laplacian.transpose()

    x = fmpz_poly([0, 1])
    quadratic = x**2 - 28*x + 191
    cubic = x**3 - 41*x**2 + 537*x - 2201
    polynomial = laplacian.charpoly()
    assert polynomial == (x-1) * quadratic * cubic**2 * ((x-11)*(x-17)*(x-19))**3

    levels = [(arb(n), m, n) for n, m in ((1, 1), (11, 3), (17, 3), (19, 3))]
    for factor, multiplicity in ((quadratic, 1), (cubic, 2)):
        roots = factor.complex_roots()
        assert len(roots) == factor.degree()
        for root, simple in roots:
            assert root.imag.is_zero() and simple == 1
            levels.append((root.real, multiplicity, None))
    levels.sort(key=lambda level: level[0].mid())
    assert len(levels) == 9 and levels[0][0] == 1 and levels[-1][0] == 19
    assert all(left[0] < right[0] for left, right in zip(levels, levels[1:]))
    return pole, polynomial, levels


def prime_powers_through(limit):
    powers = {}
    for prime in range(2, limit + 1):
        if any(prime % divisor == 0 for divisor in range(2, isqrt(prime) + 1)):
            continue
        power = prime
        while power <= limit:
            powers[power] = prime
            power *= prime
    return powers


def gamma_multiplier(v):
    return (-v/2).exp() / (1-(-2*v).exp())


def direct_weighted_ordinates(a):
    zeros = acb.zeta_zeros(1, DIRECT_COUNT + 1)
    assert len(zeros) == DIRECT_COUNT + 1
    assert arb(DIRECT_CUTOFF).zeta_nzeros() == DIRECT_COUNT
    assert all(z.real == arb(1)/2 for z in zeros)
    heights = [z.imag for z in zeros]
    assert 0 < heights[0] and heights[-2] < DIRECT_CUTOFF < heights[-1]
    assert all(left < right for left, right in zip(heights, heights[1:]))
    return [(height, 2*((a*height).sin()/(a*height))**4) for height in heights[:-1]]


def certificate():
    assert __version__ == "0.9.0"
    for name, record in SOURCES.items():
        assert sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() == record["sha256"], name
    shell, readout, tail = [run_path(str(Path(__file__).with_name(name))) for name in SOURCES]
    ctx.prec, ctx.threads = 192, 1
    a = arb(1)/readout["SCALE"]
    assert a == arb(2)**(-17)
    width = 4*a
    pole, polynomial, levels = grounded_spectrum(shell)

    # Every positive packet lies between 0 and log(20). Scan all prime powers there.
    max_center = arb(19).log()
    assert max_center + width < arb(20).log()
    powers = prime_powers_through(19)
    log_powers = {q: arb(q).log() for q in powers}

    cosh_half = (a/2).cosh()
    assert cosh_half < 2 and (max_center/2).cosh() < 3
    assert LINE_HEIGHT == tail["VERIFIED_LINE_HEIGHT"] < 3 * 10**12
    fourth_moment_tail = tail["fourth_moment_tail"]
    assert 3 < arb.pi() < 4 and arb(6).log() > arb(7)/4 and arb(2).log() < arb(7)/10
    tail_rational = 2 * readout["SCALE"]**4 * (fourth_moment_tail(23) + 48*fourth_moment_tail(40))
    error = arb(tail_rational.numerator)/tail_rational.denominator
    assert error < arb(815746)/10**6
    positive_count = arb(CUTOFF).zeta_nzeros().unique_fmpz()
    assert positive_count == 17495678
    direct_ordinates = direct_weighted_ordinates(a)

    windows = []
    hit_dimensions = Counter()
    same_level_dimension = sum(m*m for _, m, _ in levels)
    off_level_dimension = 0
    corrected_finite_rank = 0
    largest_midpoint_error = 0
    smallest_prime_lower = None

    for (i, (low, m, low_integer)), (j, (high, n, high_integer)) in combinations(enumerate(levels, 1), 2):
        ratio = high/low
        center = ratio.log()
        left, right = center-width, center+width
        assert 0 < left < right < arb(20).log()

        hits = []
        for q, log_q in log_powers.items():
            if left < log_q < right:
                hits.append(q)
            else:
                assert log_q < left or log_q > right, (i, j, q)

        prime_magnitude = arb(0)
        exact_magnitude = "0"
        if hits:
            q, = hits
            # This exact equality uses the linear factors, independently of the Arb bracket.
            assert low_integer == 1 and high_integer == q == powers[q]
            prime_magnitude = arb(q).log() / (3*a*arb(q).sqrt())
            exact_magnitude = f"2^17*log({q})/(3*sqrt({q}))"
            hit_dimensions[q] += 2*m*n

        pole_term = 2*(center/2).cosh()*((a/2).sinh()/(a/2))**4
        arch_lower, arch_upper = -gamma_multiplier(left), -gamma_multiplier(right)
        assert arch_lower < arch_upper < 0
        midpoint_error = error + (arch_upper - arch_lower)/2
        assert midpoint_error < 1
        if hits:
            assert prime_magnitude - midpoint_error > 1
            prime_lower, _ = enclosure(prime_magnitude-midpoint_error)
            smallest_prime_lower = prime_lower if smallest_prime_lower is None else min(prime_lower, smallest_prime_lower)
            corrected_finite_rank += 2*m*n
        largest_midpoint_error = max(largest_midpoint_error, enclosure(midpoint_error)[1])

        off_level_dimension += 2*m*n
        direct = sum(weight*(center*height).cos() for height, weight in direct_ordinates)
        windows.append({
            "levels": [i, j],
            "dimension_per_direction": m*n,
            "ratio": enclosure(ratio),
            "positive_frequency_window": enclosure(left, right),
            "prime_power": hits[0] if hits else None,
            "exact_prime_magnitude": exact_magnitude,
            "prime_magnitude": enclosure(prime_magnitude),
            "pole_P": enclosure(pole_term),
            "archimedean_A": enclosure(arch_lower, arch_upper),
            "raw_S4096_direct": enclosure(direct),
            "raw_ST": enclosure(pole_term+arch_lower-prime_magnitude-error,
                                pole_term+arch_upper-prime_magnitude+error),
            "corrected_P_plus_A_minus_ST": enclosure(prime_magnitude-error, prime_magnitude+error),
            "corrected_P_plus_arch_midpoint_minus_ST": enclosure(
                prime_magnitude-midpoint_error, prime_magnitude+midpoint_error),
            "arch_midpoint_corrected_error_upper": enclosure(midpoint_error)[1],
        })

    assert (len(windows), same_level_dimension, off_level_dimension) == (36, 42, 282)
    assert hit_dimensions == {11: 6, 17: 6, 19: 6}
    exact_rank = sum(hit_dimensions.values())
    assert exact_rank == corrected_finite_rank == 18
    return {
        "evidence": "exact integer spectrum, written explicit-formula proof, Arb interval replay",
        "python_flint": __version__,
        "precision_bits": ctx.prec,
        "input_sources": SOURCES,
        "interval_endpoint_units": f"1e-{DIGITS}",
        "graph": {"vertices": 19, "edges": 135, "grounded_pole": list(shell["POLE"]),
                  "grounded_pole_index_in_graph_source": pole, "grounded_dimension": 18,
                  "characteristic_polynomial_ascending": [int(k) for k in polynomial.coeffs()]},
        "levels": [{"level": i, "value": enclosure(value), "integer": integer, "multiplicity": m}
                   for i, (value, m, integer) in enumerate(levels, 1)],
        "sinc_scale": readout["SCALE"],
        "sinc_power": 4,
        "frequency_half_width": "1/32768",
        "possible_prime_powers": powers,
        "finite_height": CUTOFF,
        "positive_zero_count": int(positive_count),
        "direct_height": DIRECT_CUTOFF,
        "direct_positive_zero_count": DIRECT_COUNT,
        "line_bound_height": LINE_HEIGHT,
        "tail_upper_rational": str(Fraction(tail_rational)),
        "tail_upper": enclosure(error)[1],
        "arch_midpoint_corrected_error_upper": largest_midpoint_error,
        "arch_midpoint_corrected_active_lower": smallest_prime_lower,
        "ranks": {
            "end_dimension": 18**2,
            "excluded_same_level_dimension": same_level_dimension,
            "different_level_projection": off_level_dimension,
            "exact_prime_by_power": dict(sorted(hit_dimensions.items())),
            "exact_prime": exact_rank,
            "exact_prime_kernel_dimension": 18**2-exact_rank,
            "exact_prime_kernel_dimension_on_different_levels": off_level_dimension-exact_rank,
            "finite_abs_threshold": 1,
            "finite_thresholded": corrected_finite_rank,
            "finite_unthresholded_rank_bounds_from_this_certificate": [exact_rank, off_level_dimension],
        },
        "windows": windows,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions must be enabled")
    # A compact row per block keeps all 36 directed-pair results in one table.
    result = certificate()
    windows = result.pop("windows")
    print(json.dumps(result, indent=2)[:-2] + ',\n  "windows": [')
    print(",\n".join("    " + json.dumps(row) for row in windows))
    print("  ]\n}")
