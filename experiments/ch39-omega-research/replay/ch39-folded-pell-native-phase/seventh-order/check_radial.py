"""Exact suffix expansion by homogeneous block squaring and rational series."""

from fractions import Fraction as Q
from itertools import product
import json


ORDER = 9


class Series:
    def __init__(self, *coefficients):
        self.coeff = tuple(map(Q, coefficients)) + (Q(0),) * (ORDER - len(coefficients))

    def __add__(self, other):
        other = other if isinstance(other, Series) else Series(other)
        return Series(*(left + right for left, right in zip(self.coeff, other.coeff)))

    __radd__ = __add__

    def __neg__(self):
        return Series(*(-value for value in self.coeff))

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if not isinstance(other, Series):
            return Series(*(value * other for value in self.coeff))
        return Series(*(sum(self.coeff[j] * other.coeff[k - j] for j in range(k + 1))
                        for k in range(ORDER)))

    __rmul__ = __mul__

    def __truediv__(self, other):
        quotient = []
        for k, value in enumerate(self.coeff):
            known = sum(other.coeff[j] * quotient[k - j] for j in range(1, k + 1))
            quotient.append((value - known) / other.coeff[0])
        return Series(*quotient)

    def sqrt_unit(self):
        assert self.coeff[0] == 1
        root = [Q(1)]
        for k in range(1, ORDER):
            known = sum(root[j] * root[k - j] for j in range(1, k))
            root.append((self.coeff[k] - known) / 2)
        return Series(*root)


eta = Series(0, 1)
c = 1 - eta
half_eta = Q(1, 2) * eta
a = 1 - half_eta


def final_state(word, inlet):
    # A rational parametrization of U**2 + V**2 = 2, with U,V=sqrt(2)*u,v.
    square = inlet * inlet
    p, q, t = Series(1), Series(0), Series(0)
    u = (1 - 2 * inlet - square) / (1 + square)
    v = (1 + 2 * inlet - square) / (1 + square)
    for row in word:
        if row == 2:
            v, t = c * v, c * t
        else:
            kick = (1 - 2 * row) * half_eta
            transfer = half_eta * (p + q)
            p, q = c * p + transfer, c * q + transfer
            u, v, t = c * u, a * v + kick * t, a * t + kick * v
        plus_trace = Q(1, 2) * p * p + Q(1, 4) * (u * u + v * v)
        minus_trace = Q(1, 2) * q * q + Q(1, 4) * t * t
        p, q, u, v, t = plus_trace, minus_trace, p * u, p * v, q * t
    # Homogeneity cancels all intermediate trace divisions at final normalization.
    return p + q, u, v


def losses(word, phase):
    # exp(phase*eta**3) through degree eight.
    target_ratio = Series(1, 0, 0, phase, 0, 0, phase**2 / 2)
    inlet = Series(0)
    for degree in range(1, ORDER):
        _, u, v = final_state(word, inlet)
        residual = v - target_ratio * u
        assert not any(residual.coeff[:degree])
        # At eta=0 the pure state is fixed, and d(V-U)/d(inlet)=4 at zero.
        correction = -residual.coeff[degree] / 4
        inlet += Series(*(0,) * degree, correction)
    trace, u, v = final_state(word, inlet)
    assert not any((v - target_ratio * u).coeff)
    radius = (Q(1, 2) * (u * u + v * v)).sqrt_unit() / trace
    radial = 1 - radius
    loss = 1 - (Q(1, 2) * (u + v)) / trace
    angular = loss - radial
    assert angular.coeff == Series(0, 0, 0, 0, 0, 0, phase**2 / 8, 0,
                                   -Q(7, 256) * phase**2).coeff
    return radial.coeff


def exact_table(words):
    table = {}
    p5 = (Q(0), Q(0), Q(7, 32), Q(19, 64), Q(621, 2048), Q(2269, 8192))
    for word in words:
        minus, aligned, plus = (losses(word, Q(phase)) for phase in (-1, 0, 1))
        slope = tuple((right - left) / 2 for left, right in zip(minus, plus))
        quadratic = tuple((right + left) / 2 - mid
                          for left, mid, right in zip(minus, aligned, plus))
        assert aligned[:6] == p5
        assert slope[:7] == (Q(0),) * 6 + (Q(-3, 64),)
        assert not any(quadratic[:8])
        z_min = Q(3, 16)
        key = "".join(map(str, word))
        table[key] = {
            "radial_at_z_zero": {str(i): str(aligned[i]) for i in range(2, 8)},
            "radial_z_slope": {str(i): str(slope[i]) for i in (6, 7)},
            "sextic_loss_at_z_min": str(aligned[6] + slope[6] * z_min + z_min**2 / 8),
            "seventh_loss_at_z_min": str(aligned[7] + slope[7] * z_min),
        }
    return table


def main():
    # An analytic expansion in eta and y becomes degree <= 2 in z through
    # degree eight after y=z*eta**3. The three exact evaluations recover it.
    five = [(f, g, j, 2, 1 - j) for f, g, j in product(range(3), range(2), range(2))]
    five_table = exact_table(five)
    min_six = min(Q(case["sextic_loss_at_z_min"]) for case in five_table.values())
    assert min_six == Q(15985, 65536)
    best_five = [key for key, case in five_table.items()
                 if Q(case["sextic_loss_at_z_min"]) == min_six]
    assert best_five == ["00120", "01021", "10120", "11021"]
    positive_gap = min(Q(case["sextic_loss_at_z_min"]) - min_six
                       for key, case in five_table.items() if key not in best_five)
    assert positive_gap == Q(48, 65536)

    six = [(h, *map(int, key)) for h, key in product(range(3), best_five)]
    six_table = exact_table(six)
    for key, case in six_table.items():
        expected = Q(8507 + 64 * (key[1] != key[3]) + 6 * (key[0] == "2"), 32768)
        assert Q(case["radial_at_z_zero"]["7"]) == expected
        assert Q(case["radial_z_slope"]["7"]) == Q(-15, 256)
        assert Q(case["sextic_loss_at_z_min"]) == min_six
    min_seven = min(Q(case["seventh_loss_at_z_min"]) for case in six_table.values())
    assert min_seven == Q(8147, 32768)
    print(json.dumps({
        "series_modulus": "eta^9",
        "exact_z_evaluations": [-1, 0, 1],
        "angular_multiplier_on_z_squared": {"6": "1/8", "7": "0", "8": "-7/256"},
        "five_row_reference_cases": five_table,
        "five_row_sextic_minimizers": best_five,
        "least_positive_sextic_gap": str(positive_gap),
        "six_row_reference_cases": six_table,
        "sextic_minimum": str(min_six),
        "seventh_minimum": str(min_seven),
    }, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
