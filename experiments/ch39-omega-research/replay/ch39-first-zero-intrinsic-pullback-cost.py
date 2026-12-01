#!/usr/bin/env python3
"""Replay the first-zero pullback comparison in two rational residual bands."""

from dataclasses import dataclass
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import floor, gcd, isqrt
from pathlib import Path
from runpy import run_path

from flint import ctx, fmpq_mat


HERE = Path(__file__).resolve().parent
ARITHMETIC = "ch39-first-zero-native-minimum-winding.py"
SOURCE_HASHES = {
    ARITHMETIC: "0600fab1d5c9a963bf352127b3a42d58dd555f44adab99e8d90eebadc2129087",
    "ch39-first-zero-traceless-flat-completion.md":
        "69c66f58977e32d7cdc712e69a2845e4c184653935613eb9d1d5fd84d0b4c302",
    "ch39-first-zero-winding-holdout-score.py":
        "409d8a607ecdddb1030d5b3874b404fe82d61d3b96230fd58e5e32e999bb22a7",
}
INNER = F("3.33173e-13"), F("7.48944e-13")
OUTER = F("2.49648e-13"), F("7.48945e-13")
SUP_WINNER = 905759, -726773, 74906
HS_WINNER = 698486, 963390, 1661362


@dataclass(frozen=True)
class Row:
    triple: tuple[int, int, int]
    residual: tuple[F, F]
    quadratic: int
    winding: int
    word_content: int
    triple_content: int
    matrix_content: int


def quadratic(a, b):
    return 4*a*a - 2*a*b + 4*b*b


def hs_squared(matrix, gram):
    product = gram.inv() * matrix.transpose() * gram * matrix
    return sum(F(str(product[i, i])) for i in range(4))


def inspect_row(triple, residual):
    a, b, k = triple
    q = quadratic(a, b)
    winding = max(abs(a), abs(b))
    gram = fmpq_mat([[5*int(i == j) - 1 for j in range(4)] for i in range(4)]) / 5
    first, second = (a+3, a-3), (b-3, b+3)
    pullback = fmpq_mat([[0]*4, [0]*4, [0, 0, *first], [0, 0, *second]])
    extension = fmpq_mat([[0]*4, [0]*4, [-a, -a, *first], [-b, -b, *second]])
    assert hs_squared(pullback, gram) == 36 + F(6*q, 5)
    assert hs_squared(extension, gram) == 36 + F(4*q, 5)
    assert max(map(abs, (*first, *second))) == winding + 3

    # Change coordinates by an integral shear that is not a G-isometry.
    basis = fmpq_mat([[1, 1, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
    new_gram = basis.transpose() * gram * basis
    new_pullback = basis.inv() * pullback * basis
    assert new_gram != gram
    assert hs_squared(new_pullback, new_gram) == hs_squared(pullback, gram)
    return Row(triple, residual, q, winding, gcd(a, b), gcd(a, b, k),
               gcd(*first, *second))


def linear_bounds(coefficients, intervals):
    terms = [sorted((coefficient*lo, coefficient*hi))
             for coefficient, (lo, hi) in zip(coefficients, intervals)]
    return tuple(map(sum, zip(*terms)))


def centered(interval):
    lo, hi = interval
    integer = floor(lo + F(1, 2))
    assert -F(1, 2) < lo - integer <= hi - integer < F(1, 2)
    return lo - integer, hi - integer


def min_abs(interval):
    lo, hi = interval
    return F(0) if lo <= 0 <= hi else min(abs(lo), abs(hi))


def check_near_band_gaps(dyadics):
    """Check the rational zero-plane gap bounds used in the native routing."""
    fields = ((1, 1), (-4, -1), (2, -1), (-3, 1), (6, -1))  # (6Y, flavor sign)
    gap, cap = F(3, 100), OUTER[1]
    for charge, sign in fields:
        first = centered(linear_bounds((sign+charge, -charge), dyadics))
        second = centered(linear_bounds((-charge, sign+charge), dyadics))
        assert min_abs(first)**2 + min_abs(second)**2 > gap
        coefficient = 3*sign + charge
        if coefficient:
            distance = min_abs(centered(linear_bounds((coefficient, -coefficient), dyadics)))
            assert distance > cap and 2*(distance-cap)**2 > gap

    x = centered(dyadics[0])
    y = centered(tuple(bound + F(1, 2) for bound in dyadics[1]))
    diagonal = linear_bounds((1, -F(1, 2)), (x, y))
    assert 2*min_abs(diagonal)**2 + min_abs(y)**2/6 > gap
    assert F(1, 32) > gap  # G_v >= I/8, noncentral long-line momenta.
    assert (1-cap)**2 > gap and F(10, 3)*cap**2 < gap  # Added L ground branch.
    print("native zero-plane non-light charged squared masses >", gap)


def in_band(residual, band):
    lo, hi = residual
    lower, upper = band
    if upper < lo or hi < lower:
        return False
    assert lower <= lo <= hi <= upper, (residual, band)
    return True


def check_minima(rows, band):
    feasible = [row for row in rows if in_band(row.residual, band)]
    for name, subset, hs, sup in (
        ("all", feasible, HS_WINNER, SUP_WINNER),
        ("primitive word", [r for r in feasible if r.word_content == 1], SUP_WINNER, SUP_WINNER),
        ("nonprimitive word", [r for r in feasible if r.word_content > 1], HS_WINNER, HS_WINNER),
        ("primitive triple", [r for r in feasible if r.triple_content == 1], SUP_WINNER, SUP_WINNER),
        ("nonprimitive triple", [r for r in feasible if r.triple_content > 1], HS_WINNER, HS_WINNER),
        ("primitive matrix", [r for r in feasible if r.matrix_content == 1], HS_WINNER, HS_WINNER),
        ("nonprimitive matrix", [r for r in feasible if r.matrix_content > 1], SUP_WINNER, SUP_WINNER),
    ):
        best_q = min(row.quadratic for row in subset)
        best_w = min(row.winding for row in subset)
        assert tuple(r.triple for r in subset if r.quadratic == best_q) == (hs,)
        assert tuple(r.triple for r in subset if r.winding == best_w) == (sup,)
        assert best_q <= quadratic(*SUP_WINNER[:2]) and best_w <= max(map(abs, HS_WINNER[:2]))
        print(f"{name}: HS^2={36 + F(6*best_q, 5)} at {hs}; w={best_w} at {sup}")


def enumerate_metric_box(winding, limit, dyadics, arithmetic):
    scale = arithmetic["S"]
    denominator = arithmetic["Q"]
    rounded = []
    for lo, hi in dyadics:
        nearest = round(denominator * lo)
        assert nearest == round(denominator * hi)
        rounded.append(nearest)
    x, y = rounded
    lattice = fmpq_mat([[scale, 0, x], [0, scale, y], [0, 0, -denominator]])
    reduction = fmpq_mat(arithmetic["REDUCTION"])
    assert reduction.det() == 1
    inverse = (reduction * lattice).inv()
    box = scale * winding, scale * winding, denominator * limit + winding
    bounds = [floor(sum(box[i] * abs(F(str(inverse[i, j]))) for i in range(3))) for j in range(3)]
    assert bounds == [3, 1, 1]
    candidates = []
    for coefficients in product(*(range(-cap, cap + 1) for cap in bounds)):
        a, b, k = (sum(c * row[j] for c, row in zip(coefficients, arithmetic["REDUCTION"]))
                   for j in range(3))
        if (a, b) > (0, 0) and max(abs(a), abs(b)) <= winding and abs(a*x+b*y-k*denominator) <= box[2]:
            candidates.append((a, b, k))
    return tuple(sorted(candidates, key=lambda row: max(abs(row[0]), abs(row[1]))))


def main():
    ctx.prec, ctx.threads = 256, 1
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    arithmetic = run_path(str(HERE / ARITHMETIC))
    assert (INNER, OUTER) == (arithmetic["BOTH_INNER"], arithmetic["OUTER"])
    _, dyadics = arithmetic["first_zero_phases"]()
    check_near_band_gaps(dyadics)

    # Q >= 15/4 times each squared coordinate, by completing the square.
    bound = isqrt(4*quadratic(*SUP_WINNER[:2]) // 15)
    assert bound == 1337754 and max(map(abs, HS_WINNER[:2])) <= bound
    triples = enumerate_metric_box(bound, OUTER[1], dyadics, arithmetic)
    assert triples == (
        (349243, 481695, 830681), SUP_WINNER, HS_WINNER, (556516, -1208468, -755775),
        (1255002, -245078, 905587), (1287098, 973363, 2217549),
    )
    rows = []
    for triple in triples:
        row = inspect_row(triple, arithmetic["residual"](triple, dyadics))
        # Report enclosing integer ticks with denominator 10^26.
        lo, hi = (endpoint * 10**26 for endpoint in row.residual)
        ticks = floor(lo), -floor(-hi)
        print(row.triple, "residual ticks", ticks, "Q", row.quadratic, "w", row.winding,
              "contents", (row.word_content, row.triple_content, row.matrix_content))
        rows.append(row)
    for name, band in (("inner", INNER), ("outer", OUTER)):
        print(name, "band")
        check_minima(rows, band)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without optimization to enable all certificate checks.")
    main()
