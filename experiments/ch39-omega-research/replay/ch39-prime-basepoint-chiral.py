#!/usr/bin/env python3
"""Actual-zero quadrature certificate for a fixed split one-mode connection."""
from decimal import Decimal
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

import flint
from flint import acb, arb, ctx

PIN = "3fe22eea6099225a20ea2fc370eff51c66c4ae90"
SOURCES = {
    "ch39-two-clocks-prime-phases.md": "6d2b2957854da5f8575f4194c12abb6fe7364b0540a0c059b9ccbd46bb5b4f31",
    "ch39-averaged-traces-chiral-index.md": "e32fcf8a57292990c2a154d5bc4094190fb6276e4463a5564776885dfedc46e7",
    "ch39-smooth-holonomy-small-energy.md": "225c36e6be1ccdb2db8cc4d7a7782a30a66e0478a3620ff7d1a12c0b734608f3",
    "ch39-raw-return-alias-density.md": "cdfacf87d432d08b951ff1d36ce89063dd9f9a57601694e10f7f6e445bf7d16b",
    "ch39-averaged-traces-chiral-index.py": "e297ea3a23f9a4359c78dc0600c224103c34ecbd33ea2e2ce3629f93357997c6",
    "ch39-five-step-orientation-loop.py": "7dd54272e12009159946affc774989eca4bb9e764a7c04b2a430eadfc6e7a4c1",
    "ch39-yang-mills-flux-lift-gap.py": "193fbda34016d8414843da69637e81a3735657cd08249dffb41aacf60e93796f",
    "ch39-smooth-holonomy-small-energy.py": "d8773c15cadbca96328dadbdd148a9b3ea3c1cae12ccfb0d5241496e5a0576db",
}
PRIMES = (2, 3, 5, 7)
COUNT = 8
DYADIC_SCALE = 2**100
DECIMALS = 24
DECIMAL_SCALE = 10**DECIMALS
FRAME = ((1, 0, 0, 0, 0, 0), (0, 1, -1, 1, -1, 3),
         (-1, -1, 1, -1, 1, -3), (1, 0, 0, 0, 0, 0),
         (-1, 0, 0, 0, 0, 0))
PAIRS = tuple(combinations(range(1, 5), 2))
POWERS = (0, 1, 2, 3, 4, -3, -2, -1)


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def center(value):
    scaled = (value.mid() * DECIMAL_SCALE + arb(1) / 2).floor()
    integer = scaled.unique_fmpz()
    require(integer is not None, "decimal center")
    require(abs(value - arb(integer) / DECIMAL_SCALE) < arb(1) / DECIMAL_SCALE,
            f"strict decimal radius for {value}")
    return format(Decimal(int(integer)).scaleb(-DECIMALS), "f")


def complex_center(value):
    return [center(value.real), center(value.imag)]


def upper(value):
    integer = (value.upper() * DECIMAL_SCALE).ceil().unique_fmpz()
    require(integer is not None, "upper-bound integer")
    bound = int(integer) + 1
    require(value < arb(bound) / DECIMAL_SCALE, "strict rational upper bound")
    return bound


def hardy_sign(height):
    theta = acb(arb(1) / 4, height / 2).lgamma().imag - height * arb.pi().log() / 2
    value = (acb(0, theta).exp() * acb(arb(1) / 2, height).zeta()).real
    require(value > 0 or value < 0, f"Hardy Z sign at {height}")
    return 1 if value > 0 else -1


def actual_basepoint(n):
    # zeta_zero proposes a bracket. The full-strip counts and signs certify it.
    proposal = acb.zeta_zero(n).imag
    lower = (proposal * DYADIC_SCALE).floor().unique_fmpz()
    require(lower is not None, f"dyadic proposal {n}")
    left, right = arb(lower) / DYADIC_SCALE, arb(lower + 1) / DYADIC_SCALE
    require(left.is_exact() and right.is_exact() and left < proposal < right,
            f"exact dyadic bracket {n}")
    counts = left.zeta_nzeros(), right.zeta_nzeros()
    require(all(value.is_exact() for value in counts) and counts == (n - 1, n),
            f"full-strip multiplicity counts {n}: {counts}")
    signs = hardy_sign(left), hardy_sign(right)
    require(signs[0] == -signs[1], f"opposite Hardy signs {n}")
    height = left.union(right)
    angles = [height * arb(p).log() for p in PRIMES]
    phases = []
    for angle in angles:
        turns = angle / (2 * arb.pi())
        integer = turns.floor().unique_fmpz()
        require(integer is not None, f"unambiguous fractional part {n}")
        phases.append(center(turns - arb(integer)))
    return {
        "n": n,
        "height_dyadic_numerators": [int(lower), int(lower + 1)],
        "full_strip_counts": [n - 1, n],
        "hardy_signs": signs,
        "height": center(height),
        "basepoint_turns": phases,
        "prime_characters": [complex_center(acb(0, angle).exp()) for angle in angles],
    }, angles


def trace_certificate(k, pair, angles, amplitude, exact_target):
    # P^k Q_pair; pair=None denotes P^k. Exact target from flux areas 1/8, 1/4.
    index = PAIRS.index(pair) if pair is not None else None
    exponents = [k * sum(line) + (2 * line[index] if index is not None else 0)
                 for line in FRAME]
    cyclotomic = [0, 0, 0, 0]
    for h in exponents:
        cyclotomic[h % 4] += 1 if h % 8 < 4 else -1
    require(tuple(cyclotomic) == exact_target, "target matches pinned 55-word replay")
    characters = [acb(0, arb.pi() * (h % 8) / 4).exp() for h in exponents]
    target = sum(characters) / 5
    require(exponents[0] == exponents[3], "identical short lines")
    sine_coeff = arb(k) / 2 + int(pair == (1, 2))
    cosine_coeff = arb(k) / arb.pi()
    amplitude_angle = 2 * arb.pi() * amplitude
    radius = amplitude_angle * (sine_coeff**2 + cosine_coeff**2).sqrt()
    # cos(0) and J_0(0) are both 1. Perturbations cancel their first variation.
    haar = target + characters[0] * (radius.bessel_j(0) - 1) * 2 / 5
    sampled = []
    for angle in angles:
        sine, cosine = angle[0].sin_cos()
        phase = amplitude_angle * (sine_coeff * sine + cosine_coeff * cosine)
        sampled.append(target + characters[0] * (phase.cos() - 1) * 2 / 5)
    mean = sum(sampled) / COUNT
    sample_error = abs(mean - target)
    quadrature_error = abs(mean - haar)
    combined = upper(sample_error) + upper(quadrature_error)
    require(combined < DECIMAL_SCALE // 10**11, f"55-word transfer bound {k}, {pair}")
    return {
        "target": complex_center(target),
        "sampled_traces": [complex_center(value) for value in sampled],
        "empirical_mean": complex_center(mean),
        "haar_mean": complex_center(haar),
        "finite_target_error_upper_numerator": upper(sample_error),
        "quadrature_error_upper_numerator": upper(quadrature_error),
        "combined_error_upper_numerator": combined,
        "quadrature_error_strictly_above_1e-14": quadrature_error > arb(1) / 10**14,
    }


def main():
    ctx.prec, ctx.threads = 192, 1
    root = Path(__file__).resolve().parent
    for name, digest in SOURCES.items():
        require(sha256((root / name).read_bytes()).hexdigest() == digest, f"pinned source {name}")
    old_replay = run_path(str(root / "ch39-averaged-traces-chiral-index.py"))["certificate"]()
    require(old_replay["inferred_index"] == 3 and old_replay["energy"]["strict_upper"] == 82,
            "pinned index and energy criterion")
    exact_targets = old_replay["target_trace_numerators_zeta_basis"]
    basepoints, angles = zip(*(actual_basepoint(n) for n in range(1, COUNT + 1)))
    amplitude = arb(1) / 5_000_000
    words = {}
    for k in POWERS:
        if k:
            words[f"P^{k}"] = trace_certificate(k, None, angles, amplitude, exact_targets[f"P^{k}"])
        for pair in PAIRS:
            name = f"P^{k}Q{pair[0]}{pair[1]}"
            words[name] = trace_certificate(k, pair, angles, amplitude, exact_targets[name.replace("Q", "Q_")])
    require(len(words) == 55, "55 distinct words")
    require(words["P^0Q12"]["quadrature_error_strictly_above_1e-14"],
            "non-Haar finite Wilson average")
    probes = {}
    for character in ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0),
                      (0, 0, 0, 1), (1, -1, 0, 0)):
        mean = sum(acb(0, sum(k * angle for k, angle in zip(character, row))).exp()
                   for row in angles) / COUNT
        require(abs(mean) > arb(1) / 100, f"non-Haar character {character}")
        probes[",".join(map(str, character))] = {
            "empirical_mean": complex_center(mean), "haar_mean": ["0", "0"],
            "abs_strict_lower": "0.01",
        }
    energy = 42 + 12 * arb.pi()**2 * amplitude**2
    require(energy < 82, "split-field energy")
    max_combined = max(word["combined_error_upper_numerator"] for word in words.values())
    print(json.dumps({
        "public_source_commit": PIN,
        "source_sha256": SOURCES,
        "frozen_rh": {
            "commit": "93394d06a301dd998426a4ae852714d756ead3f8",
            "declaration": "D5/S3/Zeros/GRH.riemannHypothesis",
            "statement": "riemannHypothesis : RiemannHypothesis",
        },
        "arithmetic": {"python_flint": flint.__version__, "precision_bits": ctx.prec,
                       "threads": ctx.threads, "dyadic_height_denominator": DYADIC_SCALE,
                       "decimal_center_strict_radius": "1e-24",
                       "error_upper_bound_denominator": DECIMAL_SCALE},
        "primes_in_marked_coordinate_order": PRIMES,
        "sample": "first eight positive actual zeta zeros, counted with multiplicity",
        "basepoints": basepoints,
        "probe_characters": probes,
        "field": {"amplitude": "1/5000000", "c1_frame": FRAME,
                  "perturbed_lines": [1, 4], "energy": center(energy),
                  "energy_strictly_below_82": True},
        "exact_target_cross_checks": len(exact_targets),
        "words": words,
        "maximum_combined_error_upper_numerator": max_combined,
        "threshold": "1e-11",
        "index_from_55_Haar_test": 3,
        "physical_contact_calibration": "none claimed; prescribed torus basepoints",
    }, indent=2))


if __name__ == "__main__":
    main()
