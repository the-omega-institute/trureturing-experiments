"""Verify the positive TT spectra with exact rational arithmetic."""
import json
import sys
from fractions import Fraction as Q
from math import factorial, prod
from pathlib import Path


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def numerator(w, static, frequencies):
    return (static - w) * prod(w * w + frequency**2 for frequency in frequencies)


def replay(data):
    gamma = Q(data["gamma"])
    static = Q(data["static_w"])
    extra = Q(data["extra_w"])
    limit = Q(data["shift_upper"])
    residue = Q(data["massless_residue_per_tt_polarization"])
    frequencies = data["imaginary_frequencies_positive"]
    check((gamma, static, extra, limit, residue, frequencies)
          == (Q(3, 10), Q(10, 3), Q(5), Q(1, 2), 20, [1, 2, 3]), "probe and spectral inputs")
    check(data["contact_coefficients"] == ["0", "0"], "common zero contact")
    check(static * gamma - 1 == 0 and extra * gamma - 1 == Q(1, 2), "static and zone edge")

    def signed_spectrum(shift):
        nodes = [Q(0)] + [j + shift for j in range(1, 8)]
        common_scale = residue / numerator(0, static, frequencies)
        other_nodes = [
            prod(nodes[k] for k in range(1, 8) if k != j) for j in range(1, 8)
        ]
        weights = [residue] + [
            (-1)**j * common_scale * other_nodes[j - 1]
            * numerator(-nodes[j], static, frequencies)
            / (factorial(j - 1) * factorial(7 - j))
            for j in range(1, 8)
        ]
        return nodes, weights, common_scale * prod(nodes[1:])

    # For a monic denominator of degree 8 in w, the cross-multiplied
    # equality has degree at most 7 in w and 19 in the uniform shift.
    # Exact values on this grid determine the entire polynomial.
    for step in range(20):
        nodes, weights, scale = signed_spectrum(limit * step / 19)
        for w in range(1, 9):
            common_numerator = sum(
                weight * prod(w + node for k, node in enumerate(nodes) if j != k)
                for j, weight in enumerate(weights)
            )
            check(common_numerator == scale * numerator(w, static, frequencies), "polynomial grid")

    endpoints = []
    for shift in (Q(0), limit):
        nodes, weights, scale = signed_spectrum(shift)
        check(all((-1)**j * weight > 0 for j, weight in enumerate(weights)), "positive partition")
        check(sum(weights) == -scale, "unequal continuum spectral totals")
        check(sum(weight / (1 + gamma * node) for node, weight in zip(nodes, weights)) == 0,
              "equal total transfer weights")
        if shift == 0:
            check(data["positive_mass_thresholds_m2_over_M2"] ==
                  {"A": str(gamma * nodes[2]), "B": str(gamma * nodes[1])}, "mass thresholds")
        models = [
            [(nodes[j], abs(weights[j])) for j in range(parity, 8, 2)]
            for parity in (0, 1)
        ]

        def spectral_reads(model):
            raw = [
                [sum(a * x / (x*x + s*s) for x, a in model),
                 sum(-a * s / (x*x + s*s) for x, a in model)]
                for s in frequencies
            ]
            filtered = [
                [sum(a * s*s / ((x*x + 9) * (x*x + s*s)) for x, a in model),
                 sum(-a * s * x / ((x*x + 9) * (x*x + s*s)) for x, a in model)]
                for s in (1, 2)
            ]
            check(filtered[1][0] > filtered[0][0], "strictly above TT saturation")
            return raw, filtered, sum(a / (static + x) for x, a in model)

        raw, filtered, static_value = spectral_reads(models[0])
        check((raw, filtered, static_value) == spectral_reads(models[1]), "seven common points and filter")
        difference = sum(weight / (extra + node) for node, weight in zip(nodes, weights))
        check(difference == scale * numerator(extra, static, frequencies) / prod(extra + x for x in nodes),
              "additional Euclidean read")
        endpoints.append({
            "shift": str(shift),
            "raw_atoms": [[[str(x), str(a)] for x, a in model] for model in models],
            "G_i_2i_3i": [list(map(str, pair)) for pair in raw],
            "R_I": [list(map(str, pair)) for pair in filtered],
            "G_at_static": str(static_value),
            "G_A_minus_G_B_at_5": str(difference),
        })

    upper, lower = (Q(row["G_A_minus_G_B_at_5"]) for row in endpoints)
    check(lower < upper < 0, "strict Euclidean separator bounds")
    check(endpoints == data["finite_endpoints"], "archived terminal data")
    return {
        "cross_multiplied_polynomial_checks": 160,
        "common_points": ["i", "-i", "2i", "-2i", "3i", "-3i", str(static)],
        "A_massless_residue_per_tt_polarization": str(residue),
        "positive_mass_thresholds_m2_over_M2": data["positive_mass_thresholds_m2_over_M2"],
        "strict_mean_difference_bounds_at_w_5": [str(lower), str(upper)],
        "finite_endpoints": endpoints,
    }


if __name__ == "__main__":
    path = Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).with_suffix(".json")
    if len(sys.argv) > 2:
        raise SystemExit("usage: python3 ch39-seven-frequency-gravity-spectra.py [data.json]")
    print(json.dumps(replay(json.loads(path.read_text(encoding="utf-8"))), indent=2))
