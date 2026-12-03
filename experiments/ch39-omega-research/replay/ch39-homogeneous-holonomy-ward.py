"""Replay exact finite Ward identities for magnetic hops and marked sources."""

from hashlib import sha256
import json
from math import gcd
from pathlib import Path


MODEL_PIN = "7ae6603ce787cdae5de1ce94f308bb7e39c05231"
MODEL_INPUTS = {
    "ch39-prime-cubic-flux-selector.md": "70734fd9fcf81e3dd3f8f9f3eb4f8667a7b7e17c43cb1ef6d6b8fc14952752f5",
    "ch39-prime-cubic-flux-selector.json": "70c2ee882f43e54413642c8599874b32c9697148205c7bd6df4b8d6ad4af7f70",
    "ch39-five-step-wilson-current.md": "400da76290abf090e2d1a3a31d59467231a04f10bc7482aa775ec4a30aefaddb",
    "ch39-five-step-weyl-phase.md": "dba6cde99c05934b8c1d388a460a6770a1b3d4fa3a4ef0132b1b9b4f76900842",
    "ch39-three-family-flux-proton-remnant-mass-obstruction.md": "9a666d3e1b655105b3edf1cdd48fd3d464634f2b8d84a7db5e70a56a8af74571",
    "ch39-vortex-flux-selection.md": "cb3ca49a5b7c55635364e8226ddfeccc497ae0398bc4606a08d862254cd3c69c",
    "ch39-three-condensate-vortex-shape.md": "5e126cd7feb6e7d68014cb7a891841bc1e3dfc5f684a2c15340b782d7797031d",
}

PERIODS = (2, 3, 4, 5, 8, 13, 16)
FLUXES = (-17, -3, -1, 0, 1, 2, 3, 4, 13, 16, 19)
CHARGES = (-4, -3, -1, 0, 1, 2, 3, 6)
FLAT_NUMERATORS = (0, 1, -3)


def hops(period, flux, charge, flat_numerator):
    """Rows are (column, exponent) for roots of unity of order period**2."""
    modulus = period**2
    x_rows, y_rows, gauge_rows = [], [], []
    for x in range(period):
        for y in range(period):
            site = x * period + y
            x_phase = charge * flux * y * period if x == period - 1 else 0
            x_rows.append((((x + 1) % period) * period + y, x_phase % modulus))
            y_phase = -charge * (flux * x + flat_numerator)
            y_rows.append((x * period + (y + 1) % period, y_phase % modulus))
            gauge_rows.append((site, (charge * y * period) % modulus))
    return tuple(x_rows), tuple(y_rows), tuple(gauge_rows)


def compose(left, right, modulus):
    return tuple(
        (right[dest][0], (phase + right[dest][1]) % modulus)
        for dest, phase in left
    )


def inverse(matrix, modulus):
    result = [None] * len(matrix)
    for site, (dest, phase) in enumerate(matrix):
        result[dest] = (site, -phase % modulus)
    return tuple(result)


def check_magnetic_hops(period):
    modulus = period**2
    cases = 0
    for flux in FLUXES:
        for charge in CHARGES:
            for numerator in FLAT_NUMERATORS:
                shift, y_hop, gauge = hops(period, flux, charge, numerator)
                _, translated_y, _ = hops(period, flux, charge, numerator + flux)
                _, gauge_y, _ = hops(period, flux, charge, numerator + period)
                assert compose(translated_y, shift, modulus) == compose(shift, y_hop, modulus)
                assert compose(gauge_y, gauge, modulus) == compose(gauge, y_hop, modulus)
                assert compose(shift, gauge, modulus) == compose(gauge, shift, modulus)

                # The first two factors act on the other torus and commute with shift.
                fifth = inverse(compose(shift, y_hop, modulus), modulus)
                translated_fifth = inverse(compose(shift, translated_y, modulus), modulus)
                gauge_fifth = inverse(compose(shift, gauge_y, modulus), modulus)
                assert compose(translated_fifth, shift, modulus) == compose(shift, fifth, modulus)
                assert compose(gauge_fifth, gauge, modulus) == compose(gauge, fifth, modulus)
                cases += 1
    return cases


def check_marked_multiplier(period):
    modulus = period**2
    shift, _, gauge = hops(period, 3, 1, 0)
    shift_inverse = inverse(shift, modulus)
    marks = (-3, -1, 0, 1, 3)
    for k in marks:
        multiplier = tuple(
            (site, (k * (site // period) * period) % modulus)
            for site in range(period**2)
        )
        shifted = tuple((dest, (phase - k * period) % modulus) for dest, phase in multiplier)
        conjugated = compose(shift_inverse, compose(multiplier, shift, modulus), modulus)
        assert conjugated == shifted
        assert compose(multiplier, gauge, modulus) == compose(gauge, multiplier, modulus)
    return len(marks)


def check_fifth_gradient(period):
    def translate(site, axes, distance):
        return tuple(
            (coordinate + distance) % period if axis in axes else coordinate
            for axis, coordinate in enumerate(site)
        )

    def field(site):
        a, b, c, d = site
        return a * (b + 3 * d) - 7 * c + b * c * d

    from itertools import product

    count = 0
    for site in product(range(period), repeat=4):
        fifth_dest = translate(site, range(4), -1)
        path_sum = 0
        for axis in range(4):
            prefix = translate(fifth_dest, range(axis), 1)
            end = translate(prefix, (axis,), 1)
            path_sum += field(end) - field(prefix)
        assert -path_sum == field(fifth_dest) - field(site)
        count += 1
    return count


def check_harmonics(period):
    checks = 0
    for flux in FLUXES:
        orbit = {(step * flux) % period for step in range(period)}
        for h in range(-32, 33):
            allowed = all(h * step % period == 0 for step in orbit)
            assert allowed == (h % (period // gcd(period, flux)) == 0)
            checks += 1
        for h in (-3, -1, 0, 1, 3):
            for r, s in ((0, 0), (3, 0), (0, 3), (2, 1), (1, 2)):
                spectral_phase = (h * flux) % period
                source_phase = (s - r) % period
                assert (spectral_phase == source_phase) == ((h * flux + r - s) % period == 0)
                checks += 1
    return checks


def main():
    for name, digest in MODEL_INPUTS.items():
        if sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Pinned input differs for {name}")

    probe = json.loads(Path(__file__).with_name("ch39-prime-cubic-flux-selector.json").read_bytes())
    check_counts = {
        "magnetic_and_large_gauge_hop_cases": sum(check_magnetic_hops(period) for period in PERIODS),
        "marked_multiplier_cases": sum(check_marked_multiplier(period) for period in PERIODS),
        "fifth_gradient_sites": sum(check_fifth_gradient(period) for period in PERIODS),
        "harmonic_conditions": sum(check_harmonics(period) for period in PERIODS),
    }
    probe_pairs = []
    for flux in range(1, 20):
        if 3 % flux:
            continue
        harmonic = -3 // flux
        assert harmonic * flux + 3 == 0
        allowed = [period for period in PERIODS if harmonic * flux % period == 0]
        assert allowed == [3]
        assert all((harmonic * flux + 3) % period == 0 for period in PERIODS)
        probe_pairs.append({
            "N": flux,
            "signed_h": harmonic,
            "unmarked_allowed_periods_among_tested": allowed,
        })
    assert [(pair["N"], pair["signed_h"]) for pair in probe_pairs] == [(1, -3), (3, -1)]
    return {
        "model_pin": MODEL_PIN,
        "model_inputs_sha256": MODEL_INPUTS,
        "periodic_spin": True,
        "periods": PERIODS,
        "fluxes": FLUXES,
        "charges": CHARGES,
        "checks": check_counts,
        "cubic_probe_pairs": probe_pairs,
        "prime_probe_pinned_data": {
            "prime": probe["prime"],
            "height": probe["height"],
            "positive_zeros": probe["positive_zeros"],
            "marked_coupling_bounds_in_units": probe["coupling_integer_endpoints_in_units"],
            "marked_coupling_bounds": probe["finite"]["marked"]["minimum_coupling_open"],
        },
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(json.dumps(main(), indent=2, allow_nan=False))
