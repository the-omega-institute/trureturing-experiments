"""Replay separate marked prime-19 window sums and signed-curvature thresholds."""

from hashlib import sha256
import json
from pathlib import Path

from flint import __FLINT_VERSION__, __version__, acb, arb, ctx


MODEL_PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
MODEL_INPUTS = {
    "ch39-prime-cubic-flux-selector.md":
        "70734fd9fcf81e3dd3f8f9f3eb4f8667a7b7e17c43cb1ef6d6b8fc14952752f5",
    "ch39-prime-cubic-flux-selector.json":
        "70c2ee882f43e54413642c8599874b32c9697148205c7bd6df4b8d6ad4af7f70",
    "ch39-vortex-flux-selection.md":
        "cb3ca49a5b7c55635364e8226ddfeccc497ae0398bc4606a08d862254cd3c69c",
    "ch39-vortex-zeta-holonomy.md":
        "bd8d5234c055fcec371095e09c6a6eb7aa4e51c2b553780b8eb8676f198162f6",
}


def bounds(value, places):
    """Return strict integer bounds in units of 10**(-places)."""
    scale = 10**places
    lower = int((value * scale).lower().floor().fmpz())
    upper = int((value * scale).upper().ceil().fmpz())
    assert arb(lower) / scale < value < arb(upper) / scale
    return [lower, upper]


def sample(ordinates, width):
    harmonic = {}
    log_prime = arb(19).log()
    for strength in (1, 3):
        phases = [strength * log_prime * ordinate for ordinate in ordinates]
        forward = sum((acb(0, -angle).exp() for angle in phases), acb(0))
        reverse = sum((acb(0, angle).exp() for angle in phases), acb(0))
        flux = 3 // strength
        prefactor = (-3 * arb.pi() / (2 * flux)).exp() / width
        oriented = 2 * prefactor * forward
        paired = prefactor * (forward + reverse)
        assert reverse.overlaps(forward.conjugate())
        assert paired.imag.contains(0) and paired.real.overlaps(oriented.real)
        harmonic[flux] = oriented
    return harmonic


def certify():
    for name, digest in MODEL_INPUTS.items():
        assert sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() == digest

    ctx.prec = 160
    first_count, last_count = (1561, 3573)
    assert arb(2048).zeta_nzeros() == first_count
    assert arb(4096).zeta_nzeros() == last_count
    zeros = acb.zeta_zeros(1, last_count + 1)
    assert len(zeros) == last_count + 1 and all(zero.real == arb(1) / 2 for zero in zeros)
    heights = [zero.imag for zero in zeros]
    assert heights[0] > 0
    assert all(left < right for left, right in zip(heights, heights[1:]))
    for boundary, count in ((2048, first_count), (4096, last_count)):
        assert heights[count - 1] < boundary < heights[count]

    old = json.loads(Path(__file__).with_name("ch39-prime-cubic-flux-selector.json").read_bytes())
    old_marked = old["finite"]["marked"]
    assert old["prime"] == 19 and old["height"] == 2048 and old["positive_zeros"] == first_count

    windows = []
    gaps = []
    quadratures = []
    for lo, hi, start, end in ((0, 2048, 0, first_count), (2048, 4096, first_count, last_count)):
        harmonic = sample(heights[start:end], hi - lo)
        one, three = harmonic[1], harmonic[3]
        assert three.real < one.real < 0
        gap = one.real - three.real
        curvature = -2 * three.real
        assert curvature > gap > 0
        threshold = 18 / gap
        if lo == 0:
            for label, value, places in (
                ("flux_1", one.real, 9),
                ("flux_3", three.real, 9),
                ("minimum_coupling_open", threshold, 6),
            ):
                lower, upper = old_marked[label]
                assert arb(lower) / 10**places < value < arb(upper) / 10**places
        windows.append({
            "height_window": "[0,2048]" if lo == 0 else "(2048,4096]",
            "first_and_last_zero_indices_inclusive": [start + 1, end],
            "count": end - start,
            "first_and_last_ordinate_endpoints_times_1e9": [
                bounds(heights[start], 9), bounds(heights[end - 1], 9)
            ],
            "signed_data_endpoints_times_1e15": {
                str(flux): {
                    "paired_real": bounds(value.real, 15),
                    "forward_imaginary": bounds(value.imag, 15),
                }
                for flux, value in harmonic.items()
            },
            "gap_endpoints_times_1e15": bounds(gap, 15),
            "second_difference_per_coupling_endpoints_times_1e15": bounds(curvature, 15),
            "zero_source_threshold_endpoints_times_1e9": bounds(threshold, 9),
        })
        gaps.append(gap)
        quadratures.append(one.imag - three.imag)

    first, holdout = gaps
    assert 0 < holdout < first
    assert quadratures[0] < 0 < quadratures[1]
    assert 405 < 18 / first < 406 < 18 / holdout < 410
    assert first * 406 > 18 > holdout * 406
    budget_410 = 410 * holdout / 2 - 9
    assert arb("0.015127") < budget_410 < arb("0.015128")
    assert 820 * holdout > 36
    return {
        "model_pin": MODEL_PIN,
        "model_inputs_sha256": MODEL_INPUTS,
        "software": {"python-flint": __version__, "FLINT": __FLINT_VERSION__, "precision_bits": ctx.prec},
        "prime": 19,
        "origin_radians": 0,
        "cutoff_neighbors_endpoints_times_1e9": {
            str(cutoff): {str(index): bounds(heights[index - 1], 9)
                          for index in (count, count + 1)}
            for cutoff, count in ((2048, first_count), (4096, last_count))
        },
        "windows": windows,
        "common_worst_window": "(2048,4096]",
        "sharp_common_condition_for_unique_three_and_one_runner_up": (
            "|h| <= 9 and eta * min(gap_1, gap_2) > 2*(9+|h|)"
        ),
        "strict_complete_ranking_additional_condition": "|h| < 9",
        "source_radius_for_eta_410_open_endpoints_times_1e9": bounds(budget_410, 9),
        "required_coupling_for_closed_bounded_below_source_strip_endpoints_times_1e9":
            bounds(36 / holdout, 9),
        "all_real_sources_possible": False,
        "active_positive_fluxes": [1, 3],
        "evidence": "analytic sector comparison with finite Arb enclosures",
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(json.dumps(certify(), indent=2))
