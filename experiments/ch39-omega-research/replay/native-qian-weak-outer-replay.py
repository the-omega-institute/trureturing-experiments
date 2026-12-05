"""Classify the limiting kernels when both initial segments are short."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

from sympy import Matrix, eye, simplify, symbols, zeros


SOURCE = run_path(str(Path(__file__).with_name("native-qian-composite-outer-replay.py")))
ROTATIONS, G = SOURCE["ROTATIONS"], SOURCE["G"]
I = eye(3)
VARIABLES = symbols("e_x e_y e_z m_x m_y m_z")
E, M = Matrix(VARIABLES[:3]), Matrix(VARIABLES[3:])


def check_quadratic(first, last, vertex, strong, native, comparison, seed):
    weak_sum = native + M
    comparison_join = comparison.dot(G * strong)
    clock = strong.dot(weak_sum - comparison)
    area = (weak_sum + comparison).cross(strong)
    right_middle = M.dot(G * strong)
    right_native = native.dot(G * M)
    equations = Matrix([E.dot(vertex), right_middle, comparison_join, clock, *area, right_native])
    substitution = dict(zip(VARIABLES, seed))
    assert equations.subs(substitution).applyfunc(simplify) == zeros(len(equations), 1)
    jacobian = equations.jacobian(VARIABLES).subs(substitution).applyfunc(simplify)
    perturbation = (last - I) * (first * E + M)
    source = Matrix([0, M.dot(G * perturbation), comparison.dot(G * (perturbation + 2 * weak_sum)),
                     2 * (perturbation.dot(weak_sum) + weak_sum.dot(weak_sum)), 0, 0, 0, 0])
    source = source.subs(substitution).applyfunc(simplify)
    assert jacobian.rank() == 5
    assert jacobian.row_join(source).rank() == 6


def check():
    ranks = Counter()
    limits = Counter()
    quadratic_excluded = 0
    for h, k in product(range(1, len(ROTATIONS)), repeat=2):
        first, last = ROTATIONS[h], ROTATIONS[k]
        vertex, = (first - I).nullspace()
        strong = last * vertex - vertex
        if strong.is_zero_matrix:
            continue
        weak_native = (first - I) * E
        longitudinal = weak_native.dot(G * strong)
        strong_squared = simplify(strong.dot(G * strong))
        longitudinal_vector = strong * (longitudinal / strong_squared)
        for j, stabilizer in enumerate(ROTATIONS):
            if stabilizer * vertex != vertex:
                continue
            slots = {"long native first": last * ((first - stabilizer) * E + M)}
            if j:
                slots["short native last"] = last * (I - stabilizer.T) * (first * E + M)
            for slot, weak_comparison in slots.items():
                area_rows = weak_comparison + weak_native + M - longitudinal_vector
                clock_row = strong.dot(2 * (weak_native + M) - longitudinal_vector)
                rows = Matrix([E.dot(vertex), M.dot(G * strong), clock_row, *area_rows])
                matrix = rows.jacobian(VARIABLES).applyfunc(simplify)
                kernel = matrix.nullspace()
                size = len(kernel)
                ranks[slot, size] += 1
                if not kernel:
                    continue

                native_only = matrix.col_join(Matrix.hstack(zeros(3), I)).nullspace()
                middle_only = matrix.col_join(Matrix.hstack(I, zeros(3))).nullspace()
                if native_only:
                    assert len(native_only) == 1
                    seed = dict(zip(VARIABLES, native_only[0]))
                    assert simplify(longitudinal.subs(seed)) == 0
                    assert first**3 == I and last**2 == I
                    assert (last + I) * weak_native.subs(seed) == zeros(3, 1)
                    assert j == (0 if slot == "long native first" else h)
                    limits[slot, "native dominates"] += 1
                if middle_only:
                    assert len(middle_only) == 1
                    assert first**3 == I and last**2 == I
                    assert (last + I) * Matrix(middle_only[0][3:]) == zeros(3, 1)
                    assert slot == "long native first"
                    limits[slot, "middle dominates"] += 1

                for seed in native_only + middle_only:
                    check_quadratic(first, last, vertex, strong, weak_native, weak_comparison, seed)
                    quadratic_excluded += 1

                if size == 1 and not native_only and not middle_only:
                    seed = dict(zip(VARIABLES, kernel[0]))
                    perpendicularity = simplify(weak_native.dot(G * M).subs(seed))
                    length = simplify((longitudinal**2 - strong_squared * M.dot(G * M)).subs(seed))
                    assert perpendicularity != 0 or length != 0
                    limits[slot, "mixed line excluded"] += 1
                if size > 1:
                    assert size == 2 and native_only and middle_only
                    native_seed = dict(zip(VARIABLES, native_only[0]))
                    native_vector = weak_native.subs(native_seed)
                    middle_vector = Matrix(middle_only[0][3:])
                    assert simplify(native_vector.dot(G * middle_vector)) != 0
                    limits[slot, "mixed plane excluded"] += 1

    assert ranks == {("long native first", 0): 126, ("long native first", 1): 126,
                     ("long native first", 2): 24, ("short native last", 0): 126,
                     ("short native last", 1): 48}
    assert limits == {("long native first", "native dominates"): 24,
                      ("long native first", "middle dominates"): 72,
                      ("short native last", "native dominates"): 24,
                      ("long native first", "mixed line excluded"): 78,
                      ("long native first", "mixed plane excluded"): 24,
                      ("short native last", "mixed line excluded"): 24}
    for (slot, condition), count in sorted(limits.items()):
        print(f"{slot}, {condition}: {count}")
    assert quadratic_excluded == 120
    print(f"Inconsistent next-order systems: {quadratic_excluded} (axis signs identified)")


if __name__ == "__main__":
    check()
