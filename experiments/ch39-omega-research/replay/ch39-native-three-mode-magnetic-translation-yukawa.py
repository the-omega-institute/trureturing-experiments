"""复算 003 通量的磁平移、提升相位和三代汤川的有限代数。"""

import hashlib
import json
import runpy
from fractions import Fraction
from itertools import combinations, permutations, product
from math import gcd
from pathlib import Path


CLASSIFICATION = "230bdac434e472ee53883b3248662a42b920140e"
PLAQUETTE = "5ad68e0650db61d1ac07ffbf34e5c70f51bc92a1"
FLUX = "ch39-native-three-flavor-flux-orbits-kinetic-gap"
WILSON = "ch39-native-plaquette-finite-wilson-flavor-kinetic"
COUPLED = "ch39-native-five-link-coupled-seven-weight-obstruction.py"
METRIC = "ch39-three-family-cartan-native-metric-discriminant.py"
SOURCES = {
    f"{FLUX}.md": (CLASSIFICATION, "1d2b0f6714736cecfcf13d2033e0a7d112d16e0c95bdfe4b669190597c712302"),
    f"{FLUX}.py": (CLASSIFICATION, "e715275c039fce5e409d29b1e8f8881e8e6370921cf1f2bd20a9d2ab47c6507f"),
    COUPLED: (CLASSIFICATION, "3cad83c388278e34ae55e1587b33777dfa7cf6966f3e9b0579dbf19db0838a55"),
    METRIC: (CLASSIFICATION, "83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247"),
    f"{WILSON}.md": (PLAQUETTE, "4b36faf1819f3062e8b7aeafd340b926ab29ef10ebe75c08a9661181cc36de03"),
    f"{WILSON}.py": (PLAQUETTE, "3cc48a317e085117412dc2f7b4e14677fdc3d8c959f162a70048426c8d707131"),
}
E = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))
T0_NUM = (0, 0, 1, 1)
T1_NUM = (1, -1, 1, 0)
ORTHOGONAL_NUM = (-1, 1, 0, 1)
THIRD_GRID = tuple(product(range(3), repeat=4))


def load_public_inputs():
    for name, (commit, expected) in SOURCES.items():
        path = Path(__file__).with_name(name)
        actual = hashlib.sha256(path.read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"{name} differs from {commit}: SHA-256 {actual}")
    wilson = runpy.run_path(str(Path(__file__).with_name(f"{WILSON}.py")))
    flux = wilson["load_certificates"]()
    algebra, coupled = flux["load_certificates"]()
    return wilson, flux, algebra, coupled


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def contraction(matrix, vector):
    return tuple(dot(vector, column) for column in zip(*matrix))


def kernel_on_third_grid(matrices):
    return {n for n in THIRD_GRID
            if all(entry % 3 == 0 for matrix in matrices for entry in contraction(matrix, n))}


def span_generators(*generators):
    return {tuple(sum(coeff * entry for coeff, entry in zip(coeffs, column)) % 3
                  for column in zip(*generators))
            for coeffs in product(range(3), repeat=len(generators))}


def check_integer_witnesses(algebra, matrices):
    u, v, w = matrices
    first, second, third, fourth = E
    diff = (0, 0, 1, -1)
    triple_fourth = (0, 0, 0, 3)
    assert tuple(-x for x in u[1]) == first
    assert u[0] == second
    assert v[0] == diff
    assert tuple(a + b + c for a, b, c in zip(v[2], first, second)) == triple_fourth
    lattice_basis = (first, second, diff, triple_fourth)
    for row in u + v + w:
        coordinates = (row[0], row[1], row[2], Fraction(row[2] + row[3], 3))
        assert coordinates[3].denominator == 1
        assert contraction(lattice_basis, coordinates) == row
    determinant = algebra["determinant"]
    assert determinant(lattice_basis) == 3
    assert determinant(tuple(row[:3] for row in lattice_basis[:3])) == 1
    basis = algebra["transpose"]((first, second, T1_NUM, ORTHOGONAL_NUM))
    assert determinant(basis) == 1
    multiply = algebra["multiply"]
    assert multiply(multiply(algebra["transpose"](basis), w), basis) == (
        (0, -1, 0, 0), (1, 0, 0, 0), (0, 0, 0, -3), (0, 0, 3, 0))
    assert determinant(w) == 9
    assert kernel_on_third_grid(matrices) == span_generators(T0_NUM)
    assert kernel_on_third_grid((w,)) == span_generators(T0_NUM, T1_NUM)
    t0 = tuple(contraction(matrix, T0_NUM) for matrix in matrices)
    t1 = tuple(contraction(matrix, T1_NUM) for matrix in matrices)
    assert t0 == ((0, 0, 0, 0), (0, 0, -3, 3), (0, 0, 3, -3))
    assert t1 == ((1, 1, 0, 0), (-1, -1, 0, 3), (0, 0, 0, -3))
    assert Fraction(dot(t0[2], T1_NUM), 9) == Fraction(1, 3)
    adjoint_n = (-1, 1, 1, 0)
    adjoint_phases = tuple(contraction(matrix, adjoint_n) for matrix in matrices)
    assert adjoint_phases == ((-1, -1, 0, 0), (-1, -1, 0, 3), (2, 2, 0, -3))
    return {
        "common_snf": [1, 1, 1, 3], "third_line_snf": [1, 1, 3, 3],
        "t0_numerator_over_3": T0_NUM, "t1_numerator_over_3": T1_NUM,
        "common_lattice_basis": lattice_basis, "third_line_alternating_basis": basis,
        "t0_signed_contraction_numerators_over_3": t0,
        "t1_signed_contraction_numerators_over_3": t1,
        "adjoint_only_contraction_numerators_over_3": adjoint_phases,
    }


def check_orbit_and_faces(wilson, flux, algebra, cotangent, star, representative):
    candidates = flux["short_forms"](algebra, cotangent, star)
    labeled = set()
    for short in candidates:
        forms = flux["signed_triplet"](short, algebra["apply"](star, short))
        labeled.update(permutations(forms))
        matrices = tuple(map(algebra["skew"], forms))
        assert tuple(map(algebra["index"], forms)) == (0, 0, 3)
        assert algebra["determinant"](matrices[2]) == 9
        assert len(kernel_on_third_grid(matrices)) == 3
        assert len(kernel_on_third_grid((matrices[2],))) == 9
    assert (len(candidates), len(labeled)) == (20, 120)
    steps = wilson["STEPS"]
    faces = tuple(tuple(wilson["evaluate_face"](form, steps[i], steps[j])
                        for form in representative) for i, j in wilson["FACES"])
    assert faces == wilson["REPRESENTATIVE_EXPONENTS"]
    assert tuple(col.count(0) for col in zip(*faces)) == (7, 3, 0)
    assert gcd(wilson["L"], 3) == 1
    return {
        "unlabeled_flux_triples": len(candidates), "labeled_flux_triples": len(labeled),
        "signed_plaquette_exponents": faces, "native_lattice_side": wilson["L"],
        "native_lattice_common_translation_order": gcd(wilson["L"], 3),
    }


def check_lifts(flux, algebra, forms, matrices):
    pairs = algebra["PAIRS"]
    t0, t1 = (tuple(Fraction(x, 3) for x in n) for n in (T0_NUM, T1_NUM))
    phases = flux["PHASES"]
    assert tuple(map(sum, zip(*phases))) == (0,) * 4
    counts = {}
    for sign, spin in product((1, -1), flux["SPINS"]):
        tag = str(sign)
        counts[tag] = counts.get(tag, 0) + 1
        for form, phase, cycles in zip(forms, phases, flux["NULL_BASES"]):
            bare, holonomy, _ = algebra["null_cycle_phase"](form, phase, cycles[0])
            assert bare == 0
            assert (sign * holonomy + dot(spin, cycles[0])) % 1 in {
                Fraction(1, 4), Fraction(3, 4)}
        for form in forms:
            upper_t0 = sum(sign * z * t0[i] * t0[j] for z, (i, j) in zip(form, pairs))
            assert (3 * upper_t0) % 1 == 0
        upper_t1 = sum(sign * z * t1[i] * t1[j] for z, (i, j) in zip(forms[2], pairs))
        spin_t1 = dot(spin, T1_NUM)
        assert (-3 * upper_t1 + spin_t1) % 1 == (spin_t1 - Fraction(sign, 3)) % 1
        assert algebra["index"](tuple(sign * z for z in forms[2])) == 3
        commutator_turns = sign * dot(contraction(matrices[2], t0), t1) % 1
        assert commutator_turns == Fraction(sign, 3) % 1
        # 三个移位本征值各出现一次。迹在 1, ω 基中分别用整数系数表示。
        trace_basis = ((1, 0), (0, 1), (-1, -1))
        exponents = tuple((sign * j) % 3 for j in range(3))
        assert len(set(exponents)) == 3
        for power in (1, 2):
            assert tuple(map(sum, zip(*(trace_basis[(power * k) % 3] for k in exponents)))) == (0, 0)
    return {
        "spin_structures_per_representation_sign": counts,
        "normalized_eigencharacter_exponents": [0, 1, 2],
        "commutator_turns_by_sign": {"1": "1/3", "-1": "2/3"},
        "normalized_traces": [3, 0, 0],
        "fixed_flat_twists": [[str(entry) for entry in phase] for phase in phases],
    }


def check_yukawa(algebra):
    # 归一化左右提升后，检验任一净角色允许的三个矩阵元。
    for left_sign, right_sign, character in product((1, -1), (1, -1), range(3)):
        allowed = {(j, k) for j, k in product(range(3), repeat=2)
                   if (left_sign * j - right_sign * k) % 3 == character}
        assert {j for j, _ in allowed} == {0, 1, 2}
        assert {k for _, k in allowed} == {0, 1, 2}
        assert len(allowed) == 3
    # Y_u = diag(1,2,3), Y_d = 2I+iS，其中 S e_j=e_(j+1)。
    shift = tuple(tuple(int(i == (j + 1) % 3) for j in range(3)) for i in range(3))
    assert {(i - j) % 3 for i, j in product(range(3), repeat=2) if shift[i][j]} == {1}
    down_imaginary = tuple(tuple(2 * (shift[i][j] - shift[j][i]) for j in range(3))
                           for i in range(3))
    up_squared = (1, 4, 9)
    commutator_imaginary = tuple(
        tuple((up_squared[i] - up_squared[j]) * down_imaginary[i][j] for j in range(3))
        for i in range(3))
    multiply = algebra["multiply"]
    cube = multiply(multiply(commutator_imaginary, commutator_imaginary), commutator_imaginary)
    trace_cubed = -sum(cube[i][i] for i in range(3))
    assert trace_cubed == 5760
    # det(xI-iA) = x^3 + x sum_(i<j) A_ij A_ji for a real skew 3×3 matrix A.
    linear = sum(down_imaginary[i][j] * down_imaginary[j][i]
                 for i, j in combinations(range(3), 2))
    assert linear == -12
    return {
        "invariant_example_distinct_singular_values": [1, 2, 3],
        "two_higgs_up_squared": up_squared,
        "two_higgs_down_squared": ["5-2*sqrt(3)", "5", "5+2*sqrt(3)"],
        "two_higgs_commutator_cube_trace_imaginary_part": trace_cubed,
    }


def main():
    if not __debug__:
        raise SystemExit("Run without -O so assertions are evaluated.")
    wilson, flux, algebra, coupled = load_public_inputs()
    _, cotangent, star = coupled["check_native_metric"](algebra)
    star = tuple(tuple(map(int, row)) for row in star)
    short = flux["SHORT"]
    forms = flux["signed_triplet"](short, algebra["apply"](star, short))
    assert forms == ((1, 0, 0, 0, 0, 0), (0, 1, -1, 1, -1, 3), (-1, -1, 1, -1, 1, -3))
    matrices = tuple(map(algebra["skew"], forms))
    print(json.dumps({
        "sources": {name: {"commit": commit, "sha256": digest}
                    for name, (commit, digest) in SOURCES.items()},
        "signed_fluxes": forms,
        "integer_witnesses": check_integer_witnesses(algebra, matrices),
        "orbit_and_faces": check_orbit_and_faces(wilson, flux, algebra, cotangent, star, forms),
        "lifts": check_lifts(flux, algebra, forms, matrices),
        "yukawa": check_yukawa(algebra),
    }, sort_keys=True))


if __name__ == "__main__":
    main()
