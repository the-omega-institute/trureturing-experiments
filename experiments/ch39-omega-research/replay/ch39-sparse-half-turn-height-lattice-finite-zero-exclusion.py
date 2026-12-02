"""Certify the first 32768 half-turn heights and count the excluded zero ordinals."""

from hashlib import sha256
import json
from pathlib import Path

from flint import __FLINT_VERSION__, __version__, acb, arb, ctx


HERE = Path(__file__).resolve().parent
BASELINE = "ab213f6a2ff2aae3d13d4604dbabff40f1ca3252"
SOURCE_HASHES = {
    "ch39-fixed-energy-half-turn-rigidity-all-smooth-phases.md":
        "e5ce351d26ae8d993becf51f11bc91b24b140724d7dfcf28290a762cfc18d676",
    "ch39-two-surviving-ordinals-quaternionic-doublet-splitting.md":
        "908512906085fb88d42edc1295dad4525ed2c0d4552f507518ae3d3f4ca52576",
    "ch39-actual-ordinal-cover-of-unknown-fixed-scale-phase.md":
        "90c4b6298690ec037ad9e2c1d62095525972503e83607afe883f635a9c139706",
    "ch39-native-first-257-spin-gauge-arc-audit.md":
        "6b9091d4a995b7c20ae2ff65be8ef0406e29015200ec6fc45f45bc7c8daa1ecf",
}
INITIAL_BLOCK_SIZE = 8192
BLOCK_SIZE = 32768
RADIUS_DENOMINATOR = 10**8
GEOMETRY_PRECISION = 160
ZETA_PRECISION = 96
CUTOFF_SCALE = 2**48
ROW_SCALE = 10**18
FINITE_RH_BOUND = 3 * 10**12
INITIAL_EULER_CUTOFF = 10**6
INITIAL_CAUCHY_BOUND = 30000
EULER_CUTOFF = 4 * 10**6
CAUCHY_BOUND = 71000


def json_line(record):
    return (json.dumps(record, separators=(",", ":"), sort_keys=True) + "\n").encode("ascii")


def ticks(ball, scale):
    """Round a ball outward to integer ticks on the indicated grid."""
    assert ball.is_finite(), ball
    scaled = ball * scale
    lower = int(scaled.lower().floor().unique_fmpz())
    upper = int(scaled.upper().ceil().unique_fmpz())
    return lower, upper


def full_strip_count(height):
    assert height.is_exact(), height
    count = height.zeta_nzeros()
    assert count.is_exact(), (height, count)
    return int(count.unique_fmpz())


def count_bracket(height):
    lo, hi = ticks(height, CUTOFF_SCALE)
    left, right = arb(lo) / CUTOFF_SCALE, arb(hi) / CUTOFF_SCALE
    assert left < height < right, (left, height, right)
    return {"height_ticks": (lo, hi),
            "full_strip_counts": (full_strip_count(left), full_strip_count(right))}


def ordinal_bracket(n):
    zero = acb.zeta_zero(n)
    assert zero.real == arb(1) / 2, (n, zero)
    bracket = count_bracket(zero.imag)
    assert bracket["full_strip_counts"] == (n - 1, n), (n, bracket)
    return {"ordinal": n, **bracket}


def zeta_at_height(height):
    with ctx.workprec(ZETA_PRECISION):
        result = acb(arb(1) / 2, height).zeta()
    assert result.is_finite(), height
    return result


def certify_height(m, height, epsilon, cauchy_radius, cauchy_bound):
    value = zeta_at_height(height)
    modulus = abs(value)
    assert modulus > 0, (m, value)

    variation = cauchy_bound * epsilon / cauchy_radius
    method = "cauchy"
    if not modulus > variation:
        quotient = (zeta_at_height(height + epsilon) - value) / epsilon
        # The secant and the radius-epsilon Taylor remainder each cost
        # B * epsilon^2 / r^2 in the bound on the variation.
        variation = abs(quotient) * epsilon + 2 * cauchy_bound * (epsilon / cauchy_radius)**2
        method = "secant"
    margin = modulus - variation
    assert margin > 0, (m, modulus, variation)
    return {
        "m": m,
        "height": ticks(height, ROW_SCALE),
        "real": ticks(value.real, ROW_SCALE),
        "imag": ticks(value.imag, ROW_SCALE),
        "modulus": ticks(modulus, ROW_SCALE),
        "closed_interval_modulus_lower": ticks(margin, ROW_SCALE)[0],
        "method": method,
    }


def main():
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    ctx.threads = 1
    ctx.prec = GEOMETRY_PRECISION
    epsilon = arb(1) / RADIUS_DENOMINATOR
    cauchy_radius = arb(1) / 8
    pi = arb.pi()
    angle = (1 - arb(804) / 1734).acos() - (1 - arb(724) / 1734).acos()
    assert angle > 0
    first = pi / angle
    last = (2 * BLOCK_SIZE - 1) * first
    cutoff = last + epsilon
    assert first - epsilon - cauchy_radius > 1
    for size, euler_cutoff, cauchy_bound in (
        (INITIAL_BLOCK_SIZE, INITIAL_EULER_CUTOFF, INITIAL_CAUCHY_BOUND),
        (BLOCK_SIZE, EULER_CUTOFF, CAUCHY_BOUND),
    ):
        last_height = (2 * size - 1) * first
        assert last_height + epsilon + arb(1) / 2 + cauchy_radius < euler_cutoff
        assert 79**8 * euler_cutoff**5 < (15 * cauchy_bound)**8
    assert cutoff + 1 < FINITE_RH_BOUND
    assert first > epsilon  # Disjoint intervals and cutoff below the next midpoint.
    angular_gap = angle * epsilon / (2 * pi)
    residual = 230000 * angular_gap**2
    assert 0 < angular_gap < arb(1) / 4000 and residual < arb("0.02")

    digest = sha256()
    closest = None
    next_modulus_lower = None
    min_interval_lower = None
    secant_count = 0
    for m in range(BLOCK_SIZE):
        cauchy_bound = INITIAL_CAUCHY_BOUND if m < INITIAL_BLOCK_SIZE else CAUCHY_BOUND
        row = certify_height(m, (2 * m + 1) * first, epsilon, cauchy_radius, cauchy_bound)
        digest.update(json_line(row))
        if m == 0:
            first_row = row
        lower = row["modulus"][0]
        if closest is None:
            closest = row
        elif lower < closest["modulus"][0]:
            next_modulus_lower = closest["modulus"][0]
            closest = row
        elif next_modulus_lower is None or lower < next_modulus_lower:
            next_modulus_lower = lower
        interval_lower = row["closed_interval_modulus_lower"]
        if min_interval_lower is None or interval_lower < min_interval_lower:
            min_interval_lower = interval_lower
        secant_count += row["method"] == "secant"
        if m == INITIAL_BLOCK_SIZE - 1:
            initial_rows_digest = digest.hexdigest()
            initial_cutoff = count_bracket((2 * m + 1) * first + epsilon)
            assert initial_cutoff["full_strip_counts"][0] == initial_cutoff["full_strip_counts"][1]
    assert min_interval_lower > 0
    assert closest["modulus"][1] < next_modulus_lower, (closest, next_modulus_lower)

    cutoff_bracket = count_bracket(cutoff)
    n, right_count = cutoff_bracket["full_strip_counts"]
    assert n == right_count
    below, above = ordinal_bracket(n), ordinal_bracket(n + 1)
    lo, hi = cutoff_bracket["height_ticks"]
    assert below["height_ticks"][1] < lo < hi < above["height_ticks"][0]

    print(json_line({
        "angular_gap_lower_ticks": ticks(angular_gap, 10**36)[0],
        "angular_residual_scale": 10**36,
        "baseline": BASELINE,
        "closest": closest,
        "cutoff": cutoff_bracket,
        "cutoff_scale": CUTOFF_SCALE,
        "epsilon_denominator": RADIUS_DENOMINATOR,
        "excluded_ordinals": [1, n],
        "finite_rh_bound": FINITE_RH_BOUND,
        "first": first_row,
        "flint": __FLINT_VERSION__,
        "geometry_bits": GEOMETRY_PRECISION,
        "initial_block": {
            "cutoff": initial_cutoff,
            "m_range": [0, INITIAL_BLOCK_SIZE - 1],
            "rows_sha256": initial_rows_digest,
        },
        "last": row,
        "last_included": below,
        "first_excluded_from_count": above,
        "m_range": [0, BLOCK_SIZE - 1],
        "min_closed_interval_modulus_lower_ticks": min_interval_lower,
        "next_modulus_lower_ticks": next_modulus_lower,
        "python_flint": __version__,
        "residual_lower_ticks": ticks(residual, 10**36)[0],
        "row_scale": ROW_SCALE,
        "rows_sha256": digest.hexdigest(),
        "secant_intervals": secant_count,
        "threads": ctx.threads,
        "zeta_bits": ZETA_PRECISION,
    }).decode("ascii"), end="")


if __name__ == "__main__":
    main()
