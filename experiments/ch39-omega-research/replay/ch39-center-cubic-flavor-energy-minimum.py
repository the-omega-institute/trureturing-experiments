"""Exact rational replay of the center-invariant cubic flavor response."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from operator import mul
from pathlib import Path
import runpy


BASE = "74e4e30da23bff786ff160f495e13a66706b6b98"
NATIVE = "ch39-native-five-link-coupled-seven-weight-obstruction.py"
NATIVE_HASH = "3cad83c388278e34ae55e1587b33777dfa7cf6966f3e9b0579dbf19db0838a55"


def load_pinned(path, expected_hash):
    if sha256(path.read_bytes()).hexdigest() != expected_hash:
        raise ValueError(f"Use {path.name} from {BASE}.")
    return runpy.run_path(str(path))


def check_flux(algebra, native):
    metric, inverse, star = native["check_native_metric"](algebra)
    witness = native["check_counterexample"](algebra, metric, inverse, star)
    forms = witness["fluxes"]
    two_form_metric = algebra["exterior_square"](inverse)
    dual_forms = tuple(algebra["apply"](two_form_metric, form) for form in forms)
    norms = tuple(sum(map(mul, form, dual)) for form, dual in zip(forms, dual_forms))
    assert norms == (3, 15, 18)
    assert sum(map(mul, forms[0], dual_forms[1])) == 0
    assert algebra["determinant"](metric) == Fraction(1, 5)

    for form, norm in zip(forms, norms):
        skew = algebra["skew"](form)
        raised = algebra["multiply"](algebra["multiply"](inverse, skew), inverse)
        assert sum(sum(map(mul, row, dual)) for row, dual in zip(skew, raised)) == 2 * norm

    stresses = tuple(sum(algebra["stress"](metric, inverse, form), ()) for form in forms)
    assert any(stresses[0])
    assert stresses[1] == tuple(-5 * entry for entry in stresses[0])
    assert stresses[2] == tuple(-4 * entry for entry in stresses[0])
    return tuple(map(int, norms)), stresses, witness


def check_minimum_certificate(norms):
    first, second, third = norms
    assert (second - first, third - second) == (12, 3)
    harmonic = Fraction(second * third, second + third)
    chord_factor = first / harmonic
    slack = harmonic - first
    assert chord_factor == Fraction(11, 30)
    assert harmonic == Fraction(270, 33)
    assert slack == Fraction(57, 11) > 0

    # Coefficients in the basis |A|^2, |B|^2, 2 Re(conj(A) B).
    expected = (second - first, third - first, -first)
    squares = (second**2, third**2, -second * third)
    assert tuple(slack + Fraction(value, second + third) for value in squares) == expected
    assert (second - first) * (third - first) - first**2 == 171

    # At a zero-stress minimum the endpoint difference is
    # (a + b)^2 - 9(a - b)^2 = -4(2a - b)(a - 2b).
    assert (1 - 9, 2 + 18, 1 - 9) == tuple(-4 * term for term in (2, -5, 2))
    assert ((1 - 2) ** 2, (1 + 2) ** 2) == (1, 9)
    return harmonic, chord_factor, slack


def check_sixth_roots():
    # An exponent denotes omega^exponent, with omega a primitive sixth root.
    witness = (-2, 1, 1)
    assert sum(witness) % 6 == 0
    assert tuple(3 * exponent % 6 for exponent in witness) == (0, 3, 3)
    signs = (1, -1, -1)
    weights = tuple((1 + 2 * sign) ** 2 for sign in signs)
    assert weights == (9, 1, 1)

    root_types = []
    for left, right in combinations_with_replacement((1, 3, 5), 2):
        positive = (-left - right) % 6
        assert positive in (0, 2, 4)
        assert (positive + left + right) % 6 == 0
        assert (3 * positive % 6, 3 * left % 6, 3 * right % 6) == (0, 3, 3)
        root_types.append((positive, left, right))
    assert root_types == [(4, 1, 1), (2, 1, 3), (0, 1, 5),
                          (0, 3, 3), (4, 3, 5), (2, 5, 5)]
    return signs, weights, root_types


def main():
    if not __debug__:
        raise SystemExit("Run without -O so assertions are evaluated.")
    native = load_pinned(Path(__file__).with_name(NATIVE), NATIVE_HASH)
    algebra = load_pinned(native["SOURCE"], native["SOURCE_HASH"])
    norms, stresses, witness = check_flux(algebra, native)
    harmonic, chord_factor, slack = check_minimum_certificate(norms)
    signs, weights, root_types = check_sixth_roots()

    w1, w2, w3 = weights
    kinetic = ((w1 + w3, w3), (w3, w2 + w3))
    assert kinetic == ((10, 1), (1, 2))
    assert kinetic[0][0] == 5 * kinetic[1][1]
    kinetic_det = algebra["determinant"](kinetic)
    assert kinetic_det == 19
    assert all(sum(w * entry for w, entry in zip(weights, entries)) == 0
               for entries in zip(*stresses))

    # For delta h = hY, each Y_ij in tr(M [h,Y]) has this coefficient.
    stationarity = tuple(
        tuple((signs[i] - signs[j]) * norms[i] * int(i == j) for j in range(3))
        for i in range(3)
    )
    assert stationarity == ((0, 0, 0),) * 3

    minimum = sum(n * w for n, w in zip(norms, weights))
    assert minimum == 5 * sum(norms) + 4 * sum(n * sign for n, sign in zip(norms, signs))
    assert minimum == 60
    print(json.dumps({
        "fixed_source": BASE,
        "flux_norm_squared": norms,
        "physical_density_over_c_pi_squared": 4 * minimum,
        "inverse_volume_squared": 5,
        "line_indices": witness["line_indices"],
        "null_line_D_squared_lower_over_pi_squared":
            witness["null_line_D_squared_lower_over_pi_squared"],
        "witness_cubes": signs,
        "response_spectral_bounds": (min(weights), max(weights)),
        "kinetic_matrix": kinetic,
        "kinetic_determinant": int(kinetic_det),
        "weighted_stress_zero": True,
        "g_first_variation_zero": True,
        "chord_harmonic_threshold": str(harmonic),
        "chord_comparison_factor": str(chord_factor),
        "chord_square_slack": str(slack),
        "normalized_minimum": minimum,
        "minimizing_root_types_mod_6": root_types,
        "primitive_amplitudes_up_to_order": (1, 2),
    }, sort_keys=True))


if __name__ == "__main__":
    main()
