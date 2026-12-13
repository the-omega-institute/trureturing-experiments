"""Exact two-wing compatibility and common-herald replay for Book #8453."""

import json
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product


@dataclass(frozen=True, eq=False)
class Quadratic:
    """An exact real number a + b sqrt(2)."""

    a: F = F(0)
    b: F = F(0)

    @staticmethod
    def lift(value):
        return value if isinstance(value, Quadratic) else Quadratic(F(value))

    def __eq__(self, other):
        other = self.lift(other)
        return self.a == other.a and self.b == other.b

    def __add__(self, other):
        other = self.lift(other)
        return Quadratic(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return Quadratic(-self.a, -self.b)

    def __sub__(self, other):
        return self + -self.lift(other)

    def __rsub__(self, other):
        return self.lift(other) + -self

    def __mul__(self, other):
        other = self.lift(other)
        return Quadratic(
            self.a * other.a + 2 * self.b * other.b,
            self.a * other.b + self.b * other.a,
        )

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.lift(other)
        norm = other.a**2 - 2 * other.b**2
        return self * Quadratic(other.a / norm, -other.b / norm)

    def nonnegative(self):
        if self.a >= 0 and self.b >= 0:
            return True
        if self.a < 0 and self.b <= 0:
            return False
        if self.a >= 0:
            return self.a**2 >= 2 * self.b**2
        return 2 * self.b**2 >= self.a**2

    def __str__(self):
        if not self.b:
            return str(self.a)
        if not self.a:
            return f"{self.b}*sqrt(2)"
        separator = "+" if self.b > 0 else "-"
        return f"{self.a}{separator}{abs(self.b)}*sqrt(2)"


def matrix(rows):
    return tuple(tuple(row) for row in rows)


def identity(size):
    return matrix([int(i == j) for j in range(size)] for i in range(size))


def transpose(a):
    return matrix(zip(*a))


def matmul(a, b):
    return matrix([sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a)


def scale(scalar, a):
    return matrix([scalar * entry for entry in row] for row in a)


def matsum(*terms):
    return matrix([sum(entries) for entries in zip(*rows)] for rows in zip(*terms))


def tensor(a, b):
    return matrix([x * y for x in row_a for y in row_b] for row_a in a for row_b in b)


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def expectation(effect, state):
    return sum(x * y for row, col in zip(effect, transpose(state)) for x, y in zip(row, col))


I2, I4 = identity(2), identity(4)
Z = ((1, 0), (0, -1))
X = ((0, 1), (1, 0))
LEFT = (scale(-1, Z), X)
RIGHT = (Z, scale(-1, X))
AXES, SIGNS = (0, 1), (-1, 1)
CONTEXTS = tuple(product(AXES, repeat=2))
SIGN_PAIRS = tuple(product(SIGNS, repeat=2))
SQRT2 = Quadratic(b=F(1))
Q = (2 + SQRT2) / 4
CEILING = (3 + 2 * SQRT2) / 8


def quaternion_operator(unit, right=False):
    # Entries encode signed basis indices 1,i,j,k using 1-based indices.
    table = ((1, 2, 3, 4), (2, -1, 4, -3), (3, -4, -1, 2), (4, 3, -2, -1))
    products = [table[col][unit] if right else table[unit][col] for col in range(4)]
    return matrix([int(value == row) - int(value == -row) for value in products]
                  for row in range(1, 5))


def check_coordinates():
    # sqrt(2) times Appendix J.5.12's M, followed by diag(1,-i) on the left.
    real = ((0, 0, 1, 0), (1, 0, 0, 0), (0, 0, 0, -1), (0, -1, 0, 0))
    imag = ((0, 1, 0, 0), (0, 0, 0, -1), (1, 0, 0, 0), (0, 0, -1, 0))
    rt, it = transpose(real), transpose(imag)
    assert matsum(matmul(rt, real), matmul(it, imag)) == scale(2, I4)
    assert matmul(rt, imag) == matmul(it, real)
    lk, lj = quaternion_operator(3), quaternion_operator(2)
    rk, ri = quaternion_operator(3, right=True), quaternion_operator(1, right=True)
    left = (scale(-1, lk), lj)
    right = (scale(-1, rk), ri)
    spinors = (*[tensor(a, I2) for a in LEFT], *[tensor(I2, b) for b in RIGHT])
    for signed_mult, spinor in zip((*left, *right), spinors):
        # The quaternion axis is i times signed_mult. Intertwine real and imaginary parts.
        assert transpose(signed_mult) == scale(-1, signed_mult)
        assert matmul(spinor, real) == scale(-1, matmul(imag, signed_mult))
        assert matmul(spinor, imag) == matmul(real, signed_mult)
    # Translate #3751's right-first parity list to (left, right) here.
    parities = (scale(-1, matmul(lk, rk)), matmul(lk, ri),
                matmul(lj, rk), scale(-1, matmul(lj, ri)))
    for i, j in CONTEXTS:
        parity = parities[2 * i + j]
        assert parity == scale(-1, matmul(left[i], right[j]))
        assert parity == scale(-1, matmul(right[j], left[i]))
        assert parity == transpose(parity) and trace(parity) == 0
        spinor_product = tensor(LEFT[i], RIGHT[j])
        assert matmul(spinor_product, real) == matmul(real, parity)
        assert matmul(spinor_product, imag) == matmul(imag, parity)


def local_projectors(axes):
    for a in axes:
        assert a == transpose(a) and trace(a) == 0 and matmul(a, a) == I2
    assert matsum(matmul(*axes), matmul(*reversed(axes))) == scale(0, I2)
    return {(i, s): scale(F(1, 2), matsum(I2, scale(s, axes[i])))
            for i, s in product(AXES, SIGNS)}


def midpoints(axes):
    return {u: matsum(*[scale(u[i], axes[i]) for i in AXES]) for u in SIGN_PAIRS}


def spectral_projectors(operator):
    normalized = scale(SQRT2 / 2, operator)
    assert operator == transpose(operator)
    assert matmul(operator, operator) == scale(2, I2)
    result = [scale(F(1, 2), matsum(I2, scale(s, normalized))) for s in (1, -1)]
    assert matsum(*result) == I2 and matmul(*result) == scale(0, I2)
    for p in result:
        assert p == transpose(p) and matmul(p, p) == p and trace(p) == 1
    return result


def readout_projectors():
    # Matrices are represented by their diagonal entries in the register sign basis.
    left = {(i, s): tuple(int(u[i] == s) for u in SIGN_PAIRS)
            for i, s in product(AXES, SIGNS)}
    right = {(j, t): tuple(int(v[j] == t) for v in SIGN_PAIRS)
             for j, t in product(AXES, SIGNS)}
    assignments = tuple(product(SIGN_PAIRS, repeat=2))
    for i, j in CONTEXTS:
        for n, (u, v) in enumerate(assignments):
            # Product of regional projectors and marginal of the global basis parent.
            for s, t in SIGN_PAIRS:
                regional_product = left[i, s][n // 4] * right[j, t][n % 4]
                parent_marginal = int((u[i], v[j]) == (s, t))
                assert regional_product == parent_marginal
            assert sum(left[i, s][n // 4] for s in SIGNS) == 1
            assert sum(right[j, t][n % 4] for t in SIGNS) == 1
    return assignments


def score_operators(left, right, left_sums, right_sums, assignments):
    spectra_left = {u: spectral_projectors(left_sums[u]) for u in SIGN_PAIRS}
    spectra_right = {v: spectral_projectors(right_sums[v]) for v in SIGN_PAIRS}
    top = {}
    witnesses = {}
    for u, v in assignments:
        d_left = scale(F(1, 2), matsum(*[left[i, u[i]] for i in AXES]))
        d_right = scale(F(1, 2), matsum(*[right[j, v[j]] for j in AXES]))
        w = tensor(d_left, d_right)
        projectors = [tensor(l, r) for l, r in product(spectra_left[u], spectra_right[v])]
        eigenvalues = (CEILING, F(1, 8), F(1, 8), (1 - Q) * (1 - Q))
        assert matsum(*projectors) == I4
        for k, (p, eigenvalue) in enumerate(zip(projectors, eigenvalues)):
            assert p == transpose(p) and trace(p) == 1
            assert matmul(w, p) == scale(eigenvalue, p)
            assert (CEILING - eigenvalue).nonnegative()
            assert (CEILING == eigenvalue) == (k == 0)
            for n, other in enumerate(projectors):
                assert matmul(p, other) == (p if n == k else scale(0, I4))
        top[u, v] = projectors[0]
        witnesses[u, v] = w
    return witnesses, top


def instrument(c, left_sums, right_sums, assignments, top):
    wing_effects = []
    for sums in (left_sums, right_sums):
        effects = {u: scale(F(1, 4), matsum(I2, scale(c, s))) for u, s in sums.items()}
        assert matsum(*effects.values()) == I2
        for u, e in effects.items():
            high, low = spectral_projectors(sums[u])
            upper, lower = (1 + c * SQRT2) / 4, (1 - c * SQRT2) / 4
            assert upper.nonnegative() and lower.nonnegative()
            assert e == matsum(scale(upper, high), scale(lower, low))
        wing_effects.append(effects)

    left, right = wing_effects
    accepted = {}
    rejected = []
    for u, v in assignments:
        weight = F(2 + u[0] * v[0], 4)
        raw_effect = tensor(left[u], right[v])
        accepted[u, v] = scale(weight, raw_effect)
        rejected.append(scale(1 - weight, raw_effect))
        if c == SQRT2 / 2:
            assert weight > 0
            assert accepted[u, v] == scale(weight / 4, top[u, v])
            assert trace(accepted[u, v]) == weight / 4
    h = matsum(*accepted.values())
    assert h == matsum(scale(F(1, 2), I4), scale(c * c / 4, tensor(LEFT[0], RIGHT[0])))
    assert matsum(h, *rejected) == I4
    return accepted, h


def operator_score(accepted, h, witnesses, yield_sum, win_sum):
    assert matsum(*accepted.values()) == h
    herald_trace = trace(h)
    assert herald_trace != 0 and Quadratic.lift(herald_trace).nonnegative()
    operator_wins = sum(expectation(effect, witnesses[uv])
                        for uv, effect in accepted.items())
    assert yield_sum == 4 * herald_trace and win_sum == 4 * operator_wins
    score = Quadratic.lift(win_sum) / yield_sum
    assert score == Quadratic.lift(operator_wins) / herald_trace
    assert (CEILING - score).nonnegative()
    return score


def scan(c, probes, accepted, h, witnesses):
    q_c = (1 + c) / 2
    denominator = numerator = mean_conditional = 0
    total_joint_mass = 0
    table = {}
    categories = {}
    for (i, j, s, t), probe in probes.items():
        weights = {uv: expectation(g, probe) for uv, g in accepted.items()}
        assert all(w.nonnegative() for w in weights.values())
        # A separate Born-rule calculation using only signed scalar biases.
        for (u, v), w in weights.items():
            expected = F(2 + u[0] * v[0], 4) * (1 + c * s * u[i]) * (1 + c * t * v[j]) / 16
            assert w == expected
        p = sum(weights.values())
        assert p == expectation(h, probe) and p != 0 and p.nonnegative()
        assert (1 - p).nonnegative()
        zz = (i, j) == (0, 0)
        assert p == F(1, 2) + (c * c * s * t / 4 if zz else 0)
        context_rows = {}
        for x, y in CONTEXTS:
            pair = {ab: sum(w for (u, v), w in weights.items() if (u[x], v[y]) == ab)
                    for ab in SIGN_PAIRS}
            assert sum(pair.values()) == p
            conditional_law = {ab: weight / p for ab, weight in pair.items()}
            assert sum(conditional_law.values()) == 1
            # Uniform settings drawn after the map, including for every rejected trial.
            prior = F(1, 16)
            joint_masses = [prior * value / 4 for value in (*pair.values(), 1 - p)]
            assert sum(joint_masses) == prior / 4
            total_joint_mass += sum(joint_masses)
            context_rows[label(x, y)] = {sign_label(*ab): str(value) for ab, value in pair.items()}
            if (x, y) == (i, j):
                win = pair[s, t]
                win_formula = q_c * q_c * (F(2 + s * t, 4) if zz else F(1, 2))
                assert win == win_formula
                conditional = conditional_law[s, t]
                row_kind = f"ZZ:{'same' if s == t else 'opposite'}" if zz else "ZX/XZ/XX"
                summary = {"yield": str(p), "accepted_win": str(win), "conditional_win": str(conditional)}
                assert categories.setdefault(row_kind, summary) == summary
                numerator += win
                mean_conditional += conditional / 16
        denominator += p
        table[label(i, j) + sign_label(s, t)] = {
            "failure": str(1 - p), "accepted_outcomes_by_terminal_context": context_rows,
        }
    assert total_joint_mass == 1
    assert denominator == 8
    score = operator_score(accepted, h, witnesses, denominator, numerator)
    assert score == q_c * q_c and score != mean_conditional
    # XX++ has fair accepted Z signs on each wing and accepted correlation 1/2.
    state = probes[1, 1, 1, 1]
    weights = {(u, v): expectation(g, state) for (u, v), g in accepted.items()}
    mass = sum(weights.values())
    assert sum(w * u[0] for (u, v), w in weights.items()) == 0
    assert sum(w * v[0] for (u, v), w in weights.items()) == 0
    assert sum(w * u[0] * v[0] for (u, v), w in weights.items()) == mass / 2
    # Quaternion conjugation flips both prepared signs. A real effect would
    # have the same expectation on this pair of conjugate probes.
    effect = accepted[(1, 1), (1, 1)]
    assert expectation(effect, probes[0, 0, 1, 1]) != expectation(effect, probes[0, 0, -1, -1])
    return {
        "matched_yield_sum": str(denominator), "matched_win_sum": str(numerator),
        "pooled_matched_win": str(score),
        "operator_score": str(score),
        "mean_cell_conditional_win": str(mean_conditional),
        "overall_matched_accepted_probability": str(denominator / 64),
        "xx_plus_plus_accepted_register_z_correlation": "1/2",
        "matched_cells_grouped": categories,
        "table_given_preparation_and_terminal_context": table,
    }


def sharpness_controls(probes, witnesses, top):
    # Register effects for the scalar attainer, the rank-one sharp herald,
    # and a singular herald with zero-yield cells, respectively.
    plus = (1, 1)
    controls = (
        ("scalar_herald", {uv: scale(F(1, 8), p) for uv, p in top.items()},
         scale(F(1, 2), I4), CEILING, 16, 1),
        ("rank_one_sharp_herald", {(plus, plus): top[plus, plus]},
         top[plus, plus], CEILING, 16, 3),
        ("zero_yield_cells", {(plus, plus): probes[0, 0, 1, 1]},
         probes[0, 0, 1, 1], F(9, 16), 9, 3),
    )
    result = {}
    for name, accepted, h, expected, expected_positive, expected_distinct in controls:
        yields, wins = [], []
        for (i, j, s, t), probe in probes.items():
            p = Quadratic.lift(expectation(h, probe))
            win = sum(expectation(effect, probe) for (u, v), effect in accepted.items()
                      if (u[i], v[j]) == (s, t))
            assert p.nonnegative() and (1 - p).nonnegative()
            assert Quadratic.lift(win).nonnegative() and (p - win).nonnegative()
            if p == 0:
                assert win == 0
            elif name == "scalar_herald":
                assert Quadratic.lift(win) / p == CEILING
            yields.append(p)
            wins.append(win)
        score = operator_score(accepted, h, witnesses, sum(yields), sum(wins))
        positive_yields = [p for p in yields if p != 0]
        distinct = sorted({str(p) for p in positive_yields})
        assert score == expected and len(positive_yields) == expected_positive
        assert len(distinct) == expected_distinct
        result[name] = {
            "pooled_matched_win": str(score),
            "positive_yield_cells": len(positive_yields),
            "distinct_positive_yields": distinct,
        }
    return result


def label(left_axis, right_axis):
    return "ZX"[left_axis] + "ZX"[right_axis]


def sign_label(left_sign, right_sign):
    return "".join("+" if s == 1 else "-" for s in (left_sign, right_sign))


def main():
    check_coordinates()
    assignments = readout_projectors()
    left, right = local_projectors(LEFT), local_projectors(RIGHT)
    probes = {(i, j, s, t): tensor(left[i, s], right[j, t])
              for (i, j), (s, t) in product(CONTEXTS, SIGN_PAIRS)}
    for i, j in CONTEXTS:
        assert matsum(*[probes[i, j, s, t] for s, t in SIGN_PAIRS]) == I4
    assert matsum(*probes.values()) == scale(4, I4)
    for (i, j, s, t), probe in probes.items():
        assert probe == transpose(probe) and matmul(probe, probe) == probe and trace(probe) == 1
        ideal = [expectation(probes[i, j, a, b], probe) for a, b in SIGN_PAIRS]
        assert ideal == [int((a, b) == (s, t)) for a, b in SIGN_PAIRS]
        # #3751 symmetrized effects on this same basis of probes.
        symmetrized = [expectation(scale(F(1, 2), matsum(probes[i, j, a, b],
                                                       probes[i, j, -a, -b])), probe)
                       for a, b in SIGN_PAIRS]
        assert sum(abs(a - b) for a, b in zip(ideal, symmetrized)) / 2 == F(1, 2)

    left_sums, right_sums = midpoints(LEFT), midpoints(RIGHT)
    witnesses, top = score_operators(left, right, left_sums, right_sums, assignments)
    result = {
        "order": "left wing then right wing",
        "checks_per_parameter": {
            "preparations": len(probes), "terminal_contexts_per_preparation": len(CONTEXTS),
            "register_assignments": len(assignments), "accepted_outcome_probabilities": 256,
            "failure_probabilities_given_preparation_and_context": 64,
        },
        "signed_axis_intertwinings": 4,
        "quaternion_product_parities": 4,
        "witness_assignments": len(top),
        "ceiling": str(CEILING), "miss_floor": str(1 - CEILING),
        "real_symmetrized_matched_tv": "1/2",
        "controls": sharpness_controls(probes, witnesses, top),
    }
    for name, c, expected in (
        ("rational_c_2_over_3", Quadratic(F(2, 3)), F(25, 36)),
        ("sharp_c_sqrt2_over_2", SQRT2 / 2, CEILING),
    ):
        accepted, h = instrument(c, left_sums, right_sums, assignments, top)
        result[name] = scan(c, probes, accepted, h, witnesses)
        assert result[name]["pooled_matched_win"] == str(expected)
    assert (CEILING - F(25, 36)).nonnegative() and CEILING != F(25, 36)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
