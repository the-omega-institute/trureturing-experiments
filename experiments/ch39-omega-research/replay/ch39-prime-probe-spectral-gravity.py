"""Replay the two leading local gravitational coefficients on the fixed prime probe."""

from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


MODEL_PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
SPLITTING = "ch39-prime-holonomy-vortex-zero-mode-splitting.py"
CUBIC = "ch39-prime-cubic-flux-selector.json"
MODEL_INPUTS = {
    SPLITTING: "31f873404f0f296b7a0fd2b7bbd922fe500435e1e338c7c8801ac874190b10f2",
    CUBIC: "70c2ee882f43e54413642c8599874b32c9697148205c7bd6df4b8d6ad4af7f70",
}
COLOR_COPIES = (3, 3, 1, 1, 3, 3, 1)


def bounds(value, places=9):
    scale = 10**places
    scaled = value * scale
    lower = int(scaled.lower().floor().unique_fmpz())
    upper = int(scaled.upper().ceil().unique_fmpz())
    assert upper - lower <= 2
    assert arb(lower) < scaled < arb(upper)
    return [lower, upper]


def heat_trace(masses_squared, time):
    return sum((-time * mass_squared).exp() for mass_squared in masses_squared)


def moments_and_bound(masses_squared):
    trace_at_one = heat_trace(masses_squared, 1)
    trace_at_two = heat_trace(masses_squared, 2)
    a = arb.pi() * 18
    sharp_bound = a / trace_at_one
    # Equal probability at t=1 and t=2, with Q=m. Both coefficients
    # retain the same mass spectrum and the same cutoff weights.
    j0 = (trace_at_one + trace_at_two) / 2
    j1 = (trace_at_one + trace_at_two / 2) / 2
    j2 = (trace_at_one + trace_at_two / 4) / 2
    assert j0 * j2 > j1**2
    assert 0 < trace_at_two < trace_at_one < len(masses_squared)
    mixed = a * j2 / j1**2
    assert mixed > a / j0 > sharp_bound > a / len(masses_squared)
    # Direct coefficient matching for the normalized single atom t=1.
    # Compare volume/(32 pi * curvature_coefficient^2), not two fitted inputs.
    cutoff, mass_unit = 2, 2
    curvature_coefficient = cutoff**2 * trace_at_one / (48 * arb.pi()**2)
    volume = cutoff**4 * trace_at_one / (4 * arb.pi()**2)
    assert (volume / (32 * arb.pi() * curvature_coefficient**2) - sharp_bound).contains(0)
    radial_rescaling = arb(7) / 3
    rescaled_trace = heat_trace(
        masses_squared, ((mass_unit * radial_rescaling) / (cutoff * radial_rescaling))**2
    )
    assert (rescaled_trace - trace_at_one).contains(0)
    return {
        "trace_dimension": len(masses_squared),
        "sharp_infimum_at_unrestricted_relative_cutoff": bounds(a / len(masses_squared)),
        "heat_trace_at_relative_time_one": bounds(trace_at_one),
        "sharp_minimum_when_relative_time_at_least_one": bounds(sharp_bound),
        "equal_mixture_at_relative_times_one_and_two": bounds(mixed),
    }


def main():
    root = Path(__file__).resolve().parent
    for name, digest in MODEL_INPUTS.items():
        assert sha256((root / name).read_bytes()).hexdigest() == digest, name

    model = run_path(str(root / SPLITTING))
    original = model["main"]()
    assert original["zero_index"] == 11431 and original["prime"] == 19
    assert original["full_critical_strip_counts_at_ordinate_interval_endpoints"] == [11430, 11431]
    ctx.prec = 192
    left, right = map(arb, original["ordinate_interval"])
    gamma = left.union(right)
    shell_phase = gamma * ((1 - arb(724)/1734).acos() - (1 - arb(244)/1734).acos())
    phase = shell_phase - gamma * arb(19).log() / 3
    all_masses_squared = []
    color_masses_squared = []
    for row, colors in zip(original["weights"], COLOR_COPIES, strict=True):
        k = row["k"]
        amplitude = (-2 * arb.pi() / (3 * arb(16 + k*k).sqrt())).exp()
        singular = sorted(abs(amplitude * (phase + 2*arb.pi()*j/3).cos()) for j in range(3))
        for value, (lo, hi) in zip(singular, row["ascending_singular_value_intervals"], strict=True):
            assert arb(lo) < value < arb(hi)
        masses_squared = [value**2 for value in singular]
        assert (sum(masses_squared) - 3*amplitude**2/2).contains(0)
        all_masses_squared.extend(masses_squared)
        color_masses_squared.extend(masses_squared * colors)
    assert (len(all_masses_squared), len(color_masses_squared)) == (21, 45)

    # The signed flux selector retains a phase that disappears in D_N^* D_N.
    cubic = json.loads((root / CUBIC).read_bytes())
    assert (cubic["prime"], cubic["height"], cubic["positive_zeros"]) == (19, 2048, 1561)
    signed = cubic["finite"]["marked"]
    assert signed["flux_3"][1] < signed["flux_1"][0] < 0
    cubic_probe_bound = 6 * arb.pi() * (-(arb.pi()/3)).exp().exp()
    return {
        "model_pin": MODEL_PIN,
        "source_sha256": MODEL_INPUTS,
        "evidence": "written proof and rigorous Arb intervals",
        "bounds_open_integer_endpoints_in_units": "1e-9",
        "zero_index": original["zero_index"],
        "ordinate_interval": original["ordinate_interval"],
        "prime": original["prime"],
        "per_weight_trace": moments_and_bound(all_masses_squared),
        "trace_with_color_multiplicity": moments_and_bound(color_masses_squared),
        "flux_three_complex_probe_sharp_minimum_at_relative_time_one": bounds(cubic_probe_bound),
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without Python optimization to enable checks.")
    print(json.dumps(main(), ensure_ascii=False, indent=2))
