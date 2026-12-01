"""Exact arithmetic replay of the local flavor action on the native torus."""

import hashlib
import json
import runpy
from fractions import Fraction
from math import prod
from pathlib import Path


LAMBDA = Fraction(3362, 155)
PAIRS = ((0, 1, 2), (0, 2, 1), (1, 2, 0))
ORBIT_REPLAY = "ch39-native-three-flavor-flux-orbits-kinetic-gap.py"
ORBIT_HASH = "e715275c039fce5e409d29b1e8f8881e8e6370921cf1f2bd20a9d2ab47c6507f"


def harmonic(masses):
    return 1 / sum(1 / mass for mass in masses) if all(masses) else Fraction(0)


def weights(masses):
    h = harmonic(masses)
    return tuple(1 + LAMBDA * (h / mass)**2 for mass in masses)


def energy(masses):
    return sum(masses) + LAMBDA * harmonic(masses)


def second_variation(masses, first, second):
    h = harmonic(masses)
    linear = sum(w * d for w, d in zip(weights(masses), second))
    reciprocal_first = sum(d / m**2 for m, d in zip(masses, first))
    reciprocal_second = sum(d**2 / m**3 for m, d in zip(masses, first))
    return linear + 2 * LAMBDA * h**2 * (h * reciprocal_first**2 - reciprocal_second)


def native_witness():
    path = Path(__file__).with_name(ORBIT_REPLAY)
    if hashlib.sha256(path.read_bytes()).hexdigest() != ORBIT_HASH:
        raise ValueError(f"Use the pinned bytes of {ORBIT_REPLAY}.")
    orbit = runpy.run_path(str(path))
    algebra, coupled = orbit["load_certificates"]()
    metric, inverse, star = coupled["check_native_metric"](algebra)
    witness = coupled["check_counterexample"](algebra, metric, inverse, star)
    orbit["check_partitions"](algebra)
    orbit["check_kinetic_gap"](algebra)
    assert coupled["check_seven_weights"]()[0] == [4, 5]

    two_form_metric = algebra["exterior_square"](inverse)
    norms = tuple(
        Fraction(orbit["dot"](form, algebra["apply"](two_form_metric, form)))
        for form in witness["fluxes"]
    )
    assert norms == (3, 15, 18)
    assert harmonic(norms) == Fraction(90, 41)

    stress_coefficients = (1, -5, -4)
    h = harmonic(norms)
    slope = sum(s * (h / m)**2 for s, m in zip(stress_coefficients, norms))
    assert slope == Fraction(620, 1681) and Fraction(8) / slope == LAMBDA

    w1, w2, w3 = w = weights(norms)
    assert w == (Fraction(391, 31), Fraction(227, 155), Fraction(41, 31))
    assert sum(m * wi for m, wi in zip(norms, w)) == energy(norms) == Fraction(2592, 31)
    assert weights(tuple(Fraction(17, 7) * m for m in norms)) == w
    kinetic = ((w1 + w3, w3), (w3, w2 + w3))
    assert kinetic[0][0] == 5 * kinetic[1][1]
    assert algebra["determinant"](kinetic) == Fraction(5749, 155)

    short_forms = orbit["short_forms"](algebra, inverse, star)
    assert len(short_forms) == 20
    for short in short_forms:
        forms = orbit["signed_triplet"](short, algebra["apply"](star, short))
        stresses = tuple(sum(algebra["stress"](metric, inverse, f), ()) for f in forms)
        assert any(stresses[0])
        for components in zip(*stresses):
            assert sum(components) == -8 * components[0]
            assert sum(wi * value for wi, value in zip(w, components)) == 0
    return norms, w, kinetic, witness


def check_symbol(norms, w):
    # Normalize the short form to e^12, so the long form is sqrt(5)*e^34.
    normalized = tuple(m / 3 for m in norms)

    def diagonal_hessian(a, b, c, d):
        # Cartan entries of the variation are (a,b,-a-b)*e^12
        # plus (c,d,-c-d)*sqrt(5)*e^34.
        first = (2 * a, 10 * d, 2 * (a + b) + 10 * (c + d))
        second = (
            2 * (a**2 + 5 * c**2),
            2 * (b**2 + 5 * d**2),
            2 * ((a + b)**2 + 5 * (c + d)**2),
        )
        return second_variation(normalized, first, second)

    def block_entries(eval_hessian):
        a = eval_hessian(1, 0)
        c = eval_hessian(0, 1)
        b = (eval_hessian(1, 1) - a - c) / 2
        return a, b, c

    first_block = block_entries(lambda a, b: diagonal_hessian(a, b, 0, 0))
    second_block = block_entries(lambda c, d: diagonal_hessian(0, 0, c, d) / 5)
    assert first_block == (Fraction(8064, 1271), Fraction(5282, 1271), Fraction(33024, 6355))
    assert second_block == (Fraction(33024, 1271), Fraction(1442, 1271), Fraction(8064, 6355))
    determinants = tuple(a * c - b**2 for a, b, c in (first_block, second_block))
    assert determinants == (Fraction(75436, 4805), Fraction(152236, 4805))
    assert min(first_block[0], second_block[0], *determinants) > 0

    h = harmonic(norms)
    projected_norms = (norms[0], norms[1], max(norms[:2]))
    gaps = tuple(
        w[i] + w[j] - LAMBDA * h**2 * (norms[i] + norms[j])
        / (norms[i]**2 * norms[j]**2) * projected_norms[k]
        for i, j, k in PAIRS
    )
    assert gaps == (Fraction(22, 155), Fraction(82, 31), Fraction(82, 31))
    assert diagonal_hessian(-1, 0, 0, 1) == Fraction(-38592, 1271)

    # Background diag(1,1,-2)*e^12, transverse variation diag(1,-1,0)*e^12.
    bad_symbol = second_variation(tuple(map(Fraction, (1, 1, 4))), (2, -2, 0), (2, 2, 0))
    assert bad_symbol == Fraction(-198428, 4185)
    return determinants, gaps, bad_symbol


def check_vacuum_and_scale(norms):
    # A parallelogram in the space of trace-free Hermitian curvatures.
    first = tuple(map(Fraction, (1, 1, 0)))
    second = tuple(map(Fraction, (1, 0, 1)))
    both = tuple(a + b for a, b in zip(first, second))
    parallelogram_defect = 2 * (energy(both) - energy(first) - energy(second))
    assert parallelogram_defect == Fraction(4, 5) * LAMBDA

    e2_at_witness = sum(norms[i] * norms[j] for i, j, _ in PAIRS)
    assert e2_at_witness == 369 and prod(norms) == 810

    def smooth_h(masses):
        e2 = sum(masses[i] * masses[j] for i, j, _ in PAIRS)
        return prod(masses) / (e2 + e2_at_witness * (1 - e2 / e2_at_witness)**4)

    assert smooth_h(norms) == harmonic(norms)
    half_curvature = tuple(m / 4 for m in norms)
    assert 0 < smooth_h(half_curvature) < smooth_h(norms) / 4
    return parallelogram_defect, e2_at_witness, smooth_h(half_curvature)


def main():
    if not __debug__:
        raise SystemExit("Run without -O so assertions are evaluated.")
    norms, w, kinetic, witness = native_witness()
    determinants, gaps, bad_symbol = check_symbol(norms, w)
    parallelogram_defect, scale, half_curvature = check_vacuum_and_scale(norms)
    print(json.dumps({
        "lambda": str(LAMBDA),
        "M_eigenvalues_over_common_scale": tuple(map(str, norms)),
        "stress_weights": tuple(map(str, w)),
        "effective_cartan_matrix": [tuple(map(str, row)) for row in kinetic],
        "weighted_stress_residual": str(w[0] - 5 * w[1] - 4 * w[2]),
        "native_fluxes": witness["fluxes"],
        "native_line_indices": witness["line_indices"],
        "native_null_line_D_squared_lower_over_pi_squared":
            witness["null_line_D_squared_lower_over_pi_squared"],
        "diagonal_symbol_block_determinants": tuple(map(str, determinants)),
        "off_diagonal_symbol_gaps": tuple(map(str, gaps)),
        "negative_symbol_on_other_full_rank_background": str(bad_symbol),
        "vacuum_parallelogram_defect": str(parallelogram_defect),
        "regularization_e2_at_witness": str(scale),
        "regularized_h_at_half_curvature": str(half_curvature),
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
