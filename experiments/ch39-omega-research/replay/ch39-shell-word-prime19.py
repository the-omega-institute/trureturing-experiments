"""Replay the exact shell inputs and a finite witness for the phase comparison."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from json import dumps
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

MODEL_PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
MODEL_INPUTS = {
    "ch39-arc-relative-determinant.py": "cc2bf7bac23a83d664c5e67c74ccc696ee489912a90ba901c946e4cf1e08059b",
    "ch39-shell-clock-holonomy.py": "47747b46cdfcc7ea4af120042b2fd9a99de3b5bbd317c71cd944bff5c9daab84",
}


def interval_milli(value):
    """Bound a real ball by consecutive exact integer multiples of 1/1000."""
    scaled = value * 1000
    lower = int(scaled.mid().floor().unique_fmpz())
    assert lower < scaled < lower + 1
    return [lower, lower + 1]


def certificate():
    root = Path(__file__).resolve().parent
    for name, expected in MODEL_INPUTS.items():
        assert sha256((root / name).read_bytes()).hexdigest() == expected, name
    clocks = run_path(str(root / "ch39-arc-relative-determinant.py"))
    geometry = run_path(str(root / "ch39-shell-clock-holonomy.py"))
    ctx.prec = 192

    radius_squared = clocks["R"]
    chords = (244, 724, 804)
    phases = []
    for chord in chords:
        assert chord % 2 == 0
        real_numerator = radius_squared - chord // 2
        radicand = radius_squared**2 - real_numerator**2
        assert 0 < real_numerator < radius_squared
        assert (2 * real_numerator) % radius_squared != 0
        assert isqrt(radicand)**2 != radicand
        assert (clocks["theta"](chord).cos() - arb(real_numerator) / radius_squared).contains(0)
        trace = Fraction(2 * real_numerator, radius_squared)
        phases.append({"chord_squared": chord, "real_numerator": real_numerator,
                       "imaginary_radicand": radicand, "trace": str(trace)})
    for first, second in combinations(phases, 2):
        product = first["imaginary_radicand"] * second["imaginary_radicand"]
        assert isqrt(product)**2 != product

    vertices, edges, _ = geometry["build"]()
    assert clocks["sites"] == vertices and len(vertices) == 19 and len(edges) == 270
    assert {(i, j): d for i, j, d, _ in clocks["edges"]} == {
        (i, j): 2 * (radius_squared - geometry["dot"](vertices[i], vertices[j]))
        for i, j in edges if i < j
    }
    native = geometry["certificate"]()
    assert native["primitive_triangle_numerators"] == [(816, 23), (816, -23)]
    assert geometry["transport"](native["square_walk"], edges) == ((2, -2), (1, 0))
    assert all(geometry["transport"](path, edges)[0] == (1, -1)
               for path in native["triangle_walks"])

    # The indexed zero ball is used only for an independent finite witness.
    ordinate = acb.zeta_zero(1).imag
    assert 14 < ordinate < 15
    values = clocks["phases"](ordinate)
    difference_clock = values[724] * values[804].conjugate()
    prime_clock = acb(0, ordinate * arb(19).log()).exp()
    return {
        "source_commit": MODEL_PIN,
        "radius_squared": radius_squared,
        "stations": len(vertices),
        "undirected_arcs": len(edges) // 2,
        "algebraic_phase_inputs": phases,
        "coherent_difference_paths": native["triangle_walks"],
        "pure_doubled_difference_path": native["square_walk"],
        "finite_witness": {
            "positive_zero_index": 1,
            "units": "open intervals in multiples of 1/1000",
            "ordinate": interval_milli(ordinate),
            "chord_distance_s_vs_prime19": interval_milli(abs(difference_clock - prime_clock)),
            "chord_distance_s_squared_vs_prime19": interval_milli(abs(difference_clock**2 - prime_clock)),
        },
    }


if __name__ == "__main__":
    print(dumps(certificate(), indent=2, allow_nan=False))
