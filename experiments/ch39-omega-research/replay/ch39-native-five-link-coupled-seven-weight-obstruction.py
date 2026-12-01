"""Exact checks for seven chiral kernels on the native five-step torus."""

import hashlib
import json
import runpy
from fractions import Fraction
from itertools import product
from math import isqrt
from pathlib import Path


SOURCE = Path(__file__).with_name("ch39-three-family-cartan-native-metric-discriminant.py")
SOURCE_HASH = "83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247"


def check_seven_weights():
    # Coefficients in (lambda, rho) for V, W_+, W_-.
    v, w_plus, w_minus = (-1, 0), (1, 1), (2, -1)
    weights = (
        tuple(a + b for a, b in zip(v, w_plus)),
        tuple(a + b for a, b in zip(v, w_minus)),
        tuple(-a for a in w_minus),
        tuple(-a for a in w_plus),
        tuple(2 * a for a in v),
        tuple(-a for a in v),
        tuple(a + b for a, b in zip(w_plus, w_minus)),
    )
    assert weights == ((0, 1), (1, -1), (-2, 1), (-1, -1), (-2, 0), (1, 0), (3, 0))
    rows = [(a * a, b * b, a * b) for a, b in weights]
    # The u^c, Q_+, Q_- rows minus the d^c row.
    assert tuple(tuple(a - b for a, b in zip(rows[i], rows[5])) for i in (4, 0, 1)) == (
        (3, 0, 0), (-1, 1, 0), (0, 1, -1)
    )

    widths = set()
    for quark, lepton in product((-1, 1), repeat=2):
        coefficients = (-2 * quark, quark, 3 * lepton)
        assert min(coefficients) < 0 < max(coefficients)
        width = max(coefficients) - min(coefficients)
        assert width > 3
        widths.add(width)

    rho_pairings = {
        tuple(sorted(values))
        for values in product(range(-3, 4), repeat=3)
        if sum(values) == 0 and sum(map(abs, values)) <= 3
    }
    assert rho_pairings == {(0, 0, 0), (-1, 0, 1)}
    return sorted(widths), sorted(rho_pairings)


def check_native_metric(source):
    identity = source["IDENTITY"]
    inverse = tuple(tuple(value + 1 for value in row) for row in identity)
    metric = source["inverse"](inverse)
    assert metric == tuple(tuple(value - Fraction(1, 5) for value in row) for row in identity)
    assert source["determinant"](inverse) == 5
    assert all(inverse[i][i] % 2 == 0 for i in range(4))
    star = source["rational_star"](metric)
    assert all(value.denominator == 1 for row in star for value in row)
    assert source["multiply"](star, star) == tuple(
        tuple(5 * int(i == j) for j in range(6)) for i in range(6)
    )
    assert isqrt(5) ** 2 != 5
    # Each positive binary block determinant would divide 5 and be 0 or 3 mod 4.
    residues = {(-b * b) % 4 for b in range(4)}
    assert residues == {0, 3}
    assert all(divisor % 4 not in residues for divisor in (1, 5))
    return metric, inverse, star


def check_counterexample(source, metric, inverse, star):
    apply = source["apply"]
    u = (1, 0, 0, 0, 0, 0)
    v = tuple(map(int, apply(star, u)))
    assert v == (0, 1, -1, 1, -1, 3)
    assert apply(star, v) == tuple(5 * value for value in u)
    forms = (u, v, tuple(-a - b for a, b in zip(u, v)))
    assert tuple(map(sum, zip(*forms))) == (0,) * 6
    line_indices = tuple(map(source["index"], forms))
    assert line_indices == (0, 0, 3)
    assert source["flux_gram"](source["transpose"]((u, v))) == ((0, 3), (3, 0))

    stresses = [sum(source["stress"](metric, inverse, form), ()) for form in forms]
    assert all(any(tensor) for tensor in stresses)
    assert tuple(5 * a + b for a, b in zip(*stresses[:2])) == (0,) * 16
    assert any(map(sum, zip(*stresses)))  # Standard trace contracts all three lines.

    quarter = Fraction(1, 4)
    phase_u, phase_v = (0, 0, quarter, 0), (quarter, 0, 0, 0)
    phases = (phase_u, phase_v, tuple(-a - b for a, b in zip(phase_u, phase_v)))
    assert tuple(map(sum, zip(*phases))) == (0,) * 4
    lower_bounds = []
    for form, phase, cycle in zip(forms, phases, ((0, 0, 1, 0), (1, -1, 0, 0))):
        for sign in (-1, 1):
            bare, turns, distance = source["null_cycle_phase"](
                tuple(sign * a for a in form), tuple(sign * a for a in phase), cycle
            )
            assert (bare, turns, distance) == (0, (sign * quarter) % 1, quarter)
        norm_squared = sum(a * b for a, b in zip(cycle, apply(metric, cycle)))
        lower_bounds.append(4 * quarter**2 / norm_squared)
    assert lower_bounds == [Fraction(5, 16), Fraction(1, 8)]
    assert source["determinant"](source["skew"](forms[2])) == 9
    return {
        "fluxes": forms,
        "line_indices": tuple(map(int, line_indices)),
        "stress_contraction": ((5, 0), (0, 1)),
        "null_line_D_squared_lower_over_pi_squared": list(map(str, lower_bounds)),
    }


def main():
    if not __debug__:
        raise SystemExit("Run without -O so assertions are evaluated.")
    if hashlib.sha256(SOURCE.read_bytes()).hexdigest() != SOURCE_HASH:
        raise ValueError(f"Use {SOURCE.name} from fe82fa6cd4333c2c3ac336bc130f57335867de47.")
    source = runpy.run_path(str(SOURCE))
    source["check_stress_cross_basis"]()
    source["check_general_discriminant"]()
    widths, rho_pairings = check_seven_weights()
    metric, inverse, star = check_native_metric(source)
    result = check_counterexample(source, metric, inverse, star)
    result["singlet_coefficient_widths"] = widths
    result["rho_pairings"] = rho_pairings
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
