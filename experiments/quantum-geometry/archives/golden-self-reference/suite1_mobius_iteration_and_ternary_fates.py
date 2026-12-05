"""Exact Fibonacci/Möbius identities and the full ternary matrix census."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt

from flint import arb
from sympy import QQ, sqrt, symbols
from sympy.polys.fields import field

from arb_common import as_arb, fibs, run_suite


def mul(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h)


def scalar(matrix):
    a, b, c, d = matrix
    return a == d and b == c == 0


def elliptic_order(matrix):
    power = matrix
    for k in range(1, 5):
        if scalar(power):
            return k
        power = mul(power, matrix)
    raise AssertionError(matrix)


def classify(matrix):
    a, b, c, d = matrix
    det = a * d - b * c
    triple = (c, d - a, -b)
    delta = (d - a)**2 + 4 * b * c
    assert delta == (a + d)**2 - 4 * det
    if triple == (0, 0, 0):
        fate = "empty"
    elif triple[:2] == (0, 0):
        fate = "dead"
    elif delta < 0:
        fate = "elliptic"
    elif isqrt(delta)**2 == delta:
        fate = "collapse"
    else:
        fate = "live"
    order = elliptic_order(matrix) if fate == "elliptic" else None
    if order is not None:
        assert det > 0 and order in (2, 3, 4)
    return fate, delta, abs(det), order


def census():
    rows = []
    matrices = Counter()
    classes = Counter()
    fates = Counter()
    nondegenerate_fates = Counter()
    elliptic = []
    live = []
    projective_sizes = Counter()
    for matrix in product((-1, 0, 1), repeat=4):
        a, b, c, d = matrix
        det = a * d - b * c
        key = classify(matrix)
        fate, delta, abs_det, order = key
        first_nonzero = next((value for value in matrix if value), 0)
        representative = tuple(first_nonzero * value for value in matrix)
        assert classify(representative) == key
        projective_sizes[representative] += 1
        fates[fate] += 1
        matrices[key] += 1
        assert (abs_det == 1 and fate == "live") == (delta == 5)
        record = {
            "matrix": matrix,
            "representative": representative if first_nonzero else None,
            "determinant": det,
            "fixed_coefficients": (c, d - a, -b),
            "delta": delta,
            "fate": fate,
            "elliptic_projective_order": order,
        }
        rows.append(record)
        if det:
            nondegenerate_fates[fate] += 1
        if first_nonzero == 1:
            classes[key] += 1
            if fate == "elliptic":
                elliptic.append(record)
            if fate == "live":
                live.append(record)
    assert len(rows) == 81 and sum(nondegenerate_fates.values()) == 48
    assert projective_sizes[(0, 0, 0, 0)] == 1
    assert len(projective_sizes) == 41 and sorted(projective_sizes.values()) == [1] + [2] * 40
    assert sum(count for key, count in classes.items() if key[2]) == 24
    assert {key[1] for key in matrices if key[0] == "live"} == {5, 8}
    return {
        "all_matrices": rows,
        "breakdown": [
            {"fate": fate, "delta": delta, "abs_det": abs_det,
             "elliptic_projective_order": order, "matrices": count,
             "nonzero_sign_classes": classes[(fate, delta, abs_det, order)],
             "nondegenerate_projective_classes": classes[(fate, delta, abs_det, order)] if abs_det else 0}
            for (fate, delta, abs_det, order), count in sorted(matrices.items())
        ],
        "fates": dict(fates),
        "nondegenerate_fates": dict(nondegenerate_fates),
        "elliptic_projective_maps": elliptic,
        "live_projective_maps": live,
        "counts": {"matrices": 81, "nonzero_sign_classes": 40, "nondegenerate_matrices": 48,
                   "nondegenerate_projective_classes": 24, "singular_matrices": 33,
                   "singular_nonzero_sign_classes": 16},
    }


def evaluate():
    fib = fibs(22)
    matrix = (1, 1, 1, 0)
    power = (1, 0, 0, 1)
    powers = {}
    for n in range(1, 21):
        power = mul(power, matrix)
        assert power == (fib[n + 1], fib[n], fib[n], fib[n - 1])
        assert fib[n + 1] * fib[n - 1] - fib[n]**2 == (-1)**n
        powers[str(n)] = power
    for m in range(16):
        for n in range(m + 1):
            assert fib[m] * fib[n + 1] - fib[m + 1] * fib[n] == (-1)**n * fib[m - n]

    algebraic = QQ.algebraic_field((1 + sqrt(5)) / 2)
    phi = algebraic.unit
    one = algebraic.one
    rational_functions, x = field(symbols("x"), algebraic)
    phi_symbolic = rational_functions.ground_new(phi)
    assert phi**2 == phi + 1
    assert not ((1 + 1 / x - phi_symbolic) / (x - phi_symbolic) + 1 / (phi_symbolic * x))
    assert not ((1 + 1 / (1 + 1 / x) - phi_symbolic) / (x - phi_symbolic) -
        1 / (phi_symbolic**2 * (x + 1))
    )
    symbolic_iterate = x
    symbolic_inverse_iterate = 1 / x
    for n in range(1, 15):
        symbolic_iterate = 1 + 1 / symbolic_iterate
        symbolic_inverse_iterate = 1 / (1 + symbolic_inverse_iterate)
        denominator = fib[n] * x + fib[n - 1]
        assert not (symbolic_iterate - (fib[n + 1] * x + fib[n]) / denominator)
        assert not (symbolic_iterate - phi_symbolic -
            (-1)**n * (x - phi_symbolic) / (phi_symbolic**n * denominator)
        )
        assert not (symbolic_inverse_iterate - 1 / phi_symbolic - (1 + 1 / symbolic_iterate - phi_symbolic))

    seeds = [Fraction(1), Fraction(1, 2), Fraction(3), Fraction(5, 2), Fraction(7, 4)]
    iterates = {}
    for seed in seeds:
        xs = [seed]
        ys = [1 / seed]
        for _ in range(16):
            xs.append(1 + 1 / xs[-1])
            ys.append(1 / (1 + ys[-1]))
        exact_x = [algebraic.convert(QQ(value.numerator, value.denominator)) for value in xs]
        exact_y = [algebraic.convert(QQ(value.numerator, value.denominator)) for value in ys]
        for n in range(1, 15):
            xn = exact_x[n]
            error = xn - phi
            denominator = fib[n] * exact_x[0] + fib[n - 1]
            assert error == (-1)**n * (exact_x[0] - phi) / (phi**n * denominator)
            assert (exact_x[n + 1] - phi) / error == -one / (phi * xn)
            assert (exact_x[n + 2] - phi) / error == one / (phi**2 * (xn + 1))
            assert exact_y[n] - one / phi == exact_x[n + 1] - phi
            assert exact_y[n] - one / phi != -(exact_x[n + 1] - phi)
        iterates[str(seed)] = {"x": list(map(str, xs)), "y": list(map(str, ys))}
    for n, value in enumerate(iterates["1"]["x"]):
        assert Fraction(value) == Fraction(fib[n + 2], fib[n + 1])

    phi_ball = (1 + arb(5).sqrt()) / 2
    balls = {"phi": phi_ball, "phi^-1": 1 / phi_ball, "phi^-2": phi_ball**-2,
             "1/(2*phi^2)": 1 / (2 * phi_ball**2), "2/(5*phi^2)": 2 / (5 * phi_ball**2)}
    for n in range(1, 15):
        balls[f"error[{n:02}]"] = abs(as_arb(Fraction(fib[n + 2], fib[n + 1])) - phi_ball)
        balls[f"step_ratio[{n:02}]"] = arb(fib[n + 1]) / (phi_ball * fib[n + 2])
    return {
        "matrix_powers": powers,
        "cassini_indices": [1, 20],
        "docagne_pairs_checked": 136,
        "symbolic_indices": [1, 14],
        "shifted_duality_sign": 1,
        "requested_negative_sign_counterexample": {"seed": "1", "n": 1, "y_n": "1/2", "x_next": "3/2"},
        "highlighted_indices": [1, 2, 3, 4, 5, 10, 12],
        "seed_iterates": iterates,
        "ternary": census(),
    }, balls


if __name__ == "__main__":
    run_suite("suite1", evaluate)
