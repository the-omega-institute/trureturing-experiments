"""Replay the signed vortex-density trace in the fixed square comparator."""

from hashlib import sha256
import json
from pathlib import Path

from flint import __FLINT_VERSION__, __version__, acb, arb, ctx


MODEL_PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
MODEL_INPUTS = {
    "ch39-three-condensate-vortex-shape.md":
        "5e126cd7feb6e7d68014cb7a891841bc1e3dfc5f684a2c15340b782d7797031d",
    "ch39-vortex-flux-selection.md":
        "cb3ca49a5b7c55635364e8226ddfeccc497ae0398bc4606a08d862254cd3c69c",
    "ch39-vortex-zeta-holonomy.md":
        "bd8d5234c055fcec371095e09c6a6eb7aa4e51c2b553780b8eb8676f198162f6",
    "ch39-prime-cubic-flux-selector.md":
        "70734fd9fcf81e3dd3f8f9f3eb4f8667a7b7e17c43cb1ef6d6b8fc14952752f5",
}
DECIMAL_PLACES = 12
HARMONIC_CUTOFF = 8
SUPREMUM_H = 384


def endpoints(value):
    scaled = value * 10**DECIMAL_PLACES
    return [int(scaled.lower().floor().fmpz()), int(scaled.upper().ceil().fmpz())]


def residue_coefficient(harmonic):
    remainder = harmonic % 3
    if remainder == 0:
        return acb(1)
    imaginary = arb(3).sqrt() / 4
    return acb(arb(1) / 4, -imaginary if remainder == 1 else imaginary)


def trace_at_threshold(flux, angle):
    decay = 2 * arb.pi() * abs(flux) / 3
    sign = 1 if flux > 0 else -1
    trace = arb(1)
    for harmonic in range(1, HARMONIC_CUTOFF + 1):
        wave = acb(0, harmonic * angle).exp()
        weight = (-decay * harmonic**2).exp()
        trace += 2 * weight * (residue_coefficient(sign * harmonic) * wave).real
    first_omitted = HARMONIC_CUTOFF + 1
    tail = 2 * (-decay * first_omitted**2).exp()
    tail /= 1 - (-decay * (2 * first_omitted + 1)).exp()
    assert tail < arb(10)**-70
    return trace + arb(0, tail)


def residue_trace_direct(flux, angle):
    """Unfold the two independent Gaussian form factors before taking the trace."""
    magnitude = abs(flux)
    density_degree = 3 * magnitude
    shift = angle / (2 * arb.pi() * flux)
    total = arb(0)
    for probe_residue in range(magnitude):
        probe_center = arb(probe_residue) / magnitude
        diagonal = arb(1)
        for wave_number in range(1, HARMONIC_CUTOFF * magnitude + 1):
            density_factor = (-arb.pi() * wave_number**2 / (2 * density_degree)).exp()
            probe_factor = (-arb.pi() * wave_number**2 / (2 * magnitude)).exp()
            average = arb(0)
            for density_residue in (0, 1):
                density_center = arb(density_residue) / density_degree - shift
                average += (2 * arb.pi() * wave_number * (probe_center - density_center)).cos()
            diagonal += density_factor * probe_factor * average
        total += diagonal
    # This comparison concerns finite sums. The omitted nonmultiples cancel
    # in the trace and the remaining tail is bounded in trace_at_threshold.
    return total / magnitude


def certify():
    for name, digest in MODEL_INPUTS.items():
        if sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"upstream bytes changed: {name}")

    ctx.prec = 384
    zero, next_zero = acb.zeta_zeros(1, 2)
    assert zero.real == next_zero.real == arb(1) / 2
    assert 14 < zero.imag < 15 < next_zero.imag
    assert arb(14).zeta_nzeros() == 0 and arb(15).zeta_nzeros() == 1
    theta = zero.imag * arb(19).log()
    assert arb(7) / 10 < -theta.sin() < arb(71) / 100
    decay = 2 * arb.pi() / 3
    residual_after_first = 4 * (-3 * decay).exp() / (1 - (-5 * decay).exp())
    assert residual_after_first < arb(7) * arb(3).sqrt() / 10
    higher_flux_deviation = 2 * (-2 * decay).exp() / (1 - (-6 * decay).exp())
    assert higher_flux_deviation < arb(31) / 1000

    co_translated = {}
    marked = {}
    for magnitude in (1, 2, 3):
        matched_positive = trace_at_threshold(magnitude, arb(0))
        matched_negative = trace_at_threshold(-magnitude, arb(0))
        assert matched_positive.overlaps(matched_negative)
        assert matched_positive.overlaps(residue_trace_direct(magnitude, arb(0)))

        positive = trace_at_threshold(magnitude, theta)
        negative = trace_at_threshold(-magnitude, theta)
        assert negative.overlaps(trace_at_threshold(magnitude, -theta))
        assert positive.overlaps(residue_trace_direct(magnitude, theta))
        assert negative.overlaps(residue_trace_direct(-magnitude, theta))
        assert positive < negative
        if magnitude == 1:
            assert positive < 1 - arb(31) / 1000
            assert negative > 1 + arb(31) / 1000
        co_translated[str(magnitude)] = endpoints(matched_positive)
        marked[str(magnitude)] = {
            "positive_trace": endpoints(positive),
            "negative_trace": endpoints(negative),
            "positive_minus_negative": endpoints(positive - negative),
        }

    # Bounds for the analytic extension to actual positive condensate density.
    pi = arb.pi()
    assert 1 + 2 * (-3 * pi / 4).exp() / (1 - (-6 * pi).exp()) < 2
    assert 192 * arb(3).sqrt() < SUPREMUM_H
    assert (-4 * pi**2).exp() < arb(1) / 100
    assert (1 + arb(2) / 99)**4 < 2
    c_max = arb(10)**-11
    assert 24 * SUPREMUM_H * c_max < 1
    per_trace_error = 64 * SUPREMUM_H**2 * c_max
    finite_difference = (
        trace_at_threshold(3, theta) - trace_at_threshold(-3, theta)
        + arb(0, 2 * per_trace_error)
    )
    assert -arb(25) / 10000 < finite_difference < -arb(2) / 1000

    return {
        "source": MODEL_PIN,
        "evidence": "written proof and outward-rounded arithmetic",
        "python_flint": __version__,
        "flint": __FLINT_VERSION__,
        "precision_bits": ctx.prec,
        "integer_interval_units": "1e-12",
        "prime": 19,
        "actual_positive_zero_index": 1,
        "zero_ordinate": endpoints(zero.imag),
        "relative_angle_unwrapped_radians": endpoints(theta),
        "residue_weights_modulo_three": ["1/2", "1/2", "0"],
        "trace_harmonic_cutoff": HARMONIC_CUTOFF,
        "all_nonzero_fluxes_at_their_own_bradlow_thresholds": {
            "positive_trace_below_reflected_negative": True,
            "unique_minimum_signed_flux": 1,
            "unique_maximum_signed_flux": -1,
        },
        "co_translated_threshold_trace_by_flux_magnitude": co_translated,
        "externally_marked_threshold_comparison_by_flux_magnitude": marked,
        "externally_marked_positive_condensate_magnitude_three": {
            "common_C_range": "(0, 1e-11]",
            "positive_minus_negative": endpoints(finite_difference),
        },
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(json.dumps(certify(), indent=2))
