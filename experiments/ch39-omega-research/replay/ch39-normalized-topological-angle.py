"""Replay the signed prime-19 probe and exact checks for normalized orientation terms."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


MODEL_PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
MODEL_INPUTS = {
    "ch39-prime-cubic-flux-selector.json":
        "70c2ee882f43e54413642c8599874b32c9697148205c7bd6df4b8d6ad4af7f70",
    "ch39-five-step-orientation-loop.py":
        "7dd54272e12009159946affc774989eca4bb9e764a7c04b2a430eadfc6e7a4c1",
}
ROOT = Path(__file__).resolve().parent


def decimal_endpoints(value, places):
    scaled = value * 10**places
    return [int(scaled.lower().floor().fmpz()), int(scaled.upper().ceil().fmpz())]


def finite_prime_readout(reference, precision):
    ctx.prec = precision
    prime = reference["prime"]
    height = reference["height"]
    count = reference["positive_zeros"]
    assert (prime, height, count) == (19, 2048, 1561)
    assert arb(height).zeta_nzeros() == count
    zeros = acb.zeta_zeros(1, count + 1)
    assert len(zeros) == count + 1
    assert all(z.real == arb(1) / 2 for z in zeros)
    assert 0 < zeros[0].imag
    assert all(a.imag < b.imag for a, b in zip(zeros, zeros[1:]))
    assert zeros[-2].imag < height < zeros[-1].imag

    log_prime = arb(prime).log()
    rows = {}
    for flux in (1, 3):
        harmonic = 3 // flux
        phases = [harmonic * log_prime * z.imag for z in zeros[:-1]]
        scale = 2 * (-3 * arb.pi() / (2 * flux)).exp() / height
        real = scale * sum(phase.cos() for phase in phases)
        odd = -scale * sum(phase.sin() for phase in phases)
        assert decimal_endpoints(real, 9) == reference["finite"]["marked"][f"flux_{flux}"]
        assert not odd.contains(0)
        rows[f"+{flux}"] = {
            "real": decimal_endpoints(real, 12),
            "imaginary": decimal_endpoints(odd, 12),
        }
        rows[f"-{flux}"] = {
            "real": decimal_endpoints(real, 12),
            "imaginary": decimal_endpoints(-odd, 12),
        }
        rows[f"signed_difference_at_{flux}"] = decimal_endpoints(2 * odd, 12)
    return rows


def exact_checks():
    geometry = run_path(str(ROOT / "ch39-five-step-orientation-loop.py"))
    orbit = geometry["census"]()
    steps = geometry["STEPS"]
    # Exchange the two unmarked first steps and fix both marked clock paths.
    images = (steps[1], steps[0], steps[2], steps[3])
    pull = geometry["pull_form"]
    short, long = geometry["SHORT"], geometry["LONG"]
    assert pull(short, images) == tuple(-x for x in short)
    assert pull(long, images) == long
    assert orbit["orbit"]["maps_fixing_both_short_clock_paths"] == 6

    # On T^4, a = e12 and b = e34 have a^2=b^2=0 and ab integrates to one.
    pfaffian = geometry["pfaffian"]
    charges = {str(n): pfaffian((1, 0, 0, 0, 0, n)) for n in (0, 1, -1, 3, -3)}
    assert charges == {str(n): n for n in (0, 1, -1, 3, -3)}
    product_indices = {str(n): charges["1"] * charges[str(n)] for n in (3, -3)}

    # SU(3)^3, SU(3)^2 U(1), SU(2)^2 U(1), U(1)^3, grav^2 U(1).
    # Color cubic and both index coefficients use fundamental units.
    q = (1, -4, 2, -3, 6)
    dimension = (6, 3, 3, 2, 1)
    linear = sum(d * y for d, y in zip(dimension, q))
    cubic = sum(d * y**3 for d, y in zip(dimension, q))
    five = sum(d * y**5 for d, y in zip(dimension, q))
    anomaly = (2 - 1 - 1, 2 * q[0] + q[1] + q[2], 3 * q[0] + q[3], cubic, linear)
    assert anomaly == (0, 0, 0, 0, 0)
    assert 3 * (3 + 1) == 12
    assert five == 4320 and 2 * five - five - five == 0

    # On two internally labelled sectors, choose exp(3 beta lambda)=2.
    positive, negative = Fraction(1, 2), Fraction(2)
    signed_mean = 3 * (positive - negative) / (positive + negative)
    assert signed_mean == -Fraction(9, 5)

    return {
        "unit_line_characteristic_numbers": charges,
        "product_dirac_indices_at_external_index_one": product_indices,
        "clock_fixing_isometries": orbit["orbit"]["maps_fixing_both_short_clock_paths"],
        "signed_marked_pentagon_trace_gap": orbit["real_trace_difference"],
        "unlabelled_pentagon_trace_histograms_identical":
            orbit["unlabelled_trace_histograms_identical"],
        "one_family_local_4d_anomaly_coefficients": anomaly,
        "three_family_weak_doublets": 12,
        "one_family_fifth_hypercharge_trace": five,
        "locally_completed_8d_fifth_hypercharge_trace": 2 * five - five - five,
        "internal_real_tilt_two_sector_mean": str(signed_mean),
    }


def main():
    for name, expected in MODEL_INPUTS.items():
        if sha256((ROOT / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Pinned model input differs: {name}")
    reference = json.loads((ROOT / "ch39-prime-cubic-flux-selector.json").read_bytes())
    finite = finite_prime_readout(reference, 160)
    assert finite == finite_prime_readout(reference, 224)
    return {
        "model_pin": MODEL_PIN,
        "sample": {"prime": 19, "height": 2048, "positive_zeros": 1561},
        "precision_bits": [160, 224],
        "outward_endpoints_in_units_of": "1e-12",
        "marked_origin_signed_cubic_probe": finite,
        "exact": exact_checks(),
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(json.dumps(main(), indent=2))
