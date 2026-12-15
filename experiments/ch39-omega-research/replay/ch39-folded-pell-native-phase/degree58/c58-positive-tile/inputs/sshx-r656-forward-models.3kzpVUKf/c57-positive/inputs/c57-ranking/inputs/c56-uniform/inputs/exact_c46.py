"""Independent dyadic computation of the critical Pell loss in the U=1 chart."""
from collections import Counter
from fractions import Fraction
from math import gcd
import json
from pathlib import Path


class Series:
    def __init__(self, coefficients, shift=0):
        divisor = gcd(1 << shift, *coefficients)
        self.coefficients = tuple(c // divisor for c in coefficients)
        self.shift = shift - (divisor.bit_length() - 1)

    @classmethod
    def constant(cls, value, size):
        value = Fraction(value)
        shift = value.denominator.bit_length() - 1
        assert value.denominator == 1 << shift
        return cls((value.numerator,) + (0,) * (size - 1), shift)

    def values(self):
        return tuple(Fraction(c, 1 << self.shift) for c in self.coefficients)

    def resize(self, size):
        return Series(self.coefficients[:size] + (0,) * max(0, size - len(self.coefficients)),
                      self.shift)

    def __add__(self, other):
        shift = max(self.shift, other.shift)
        left, right = shift - self.shift, shift - other.shift
        return Series(tuple((x << left) + (y << right)
                            for x, y in zip(self.coefficients, other.coefficients, strict=True)), shift)

    def scale(self, numerator, shift=0):
        return Series(tuple(numerator * x for x in self.coefficients), self.shift + shift)

    def __sub__(self, other):
        return self + other.scale(-1)

    def __mul__(self, other):
        size = len(self.coefficients)
        assert size == len(other.coefficients)
        result = [0] * size
        for i, x in enumerate(self.coefficients):
            if x:
                for j in range(size - i):
                    result[i + j] += x * other.coefficients[j]
        return Series(result, self.shift + other.shift)

    def reciprocal(self):
        size = len(self.coefficients)
        base = self.coefficients[0]
        assert base != 0 and abs(base) & (abs(base) - 1) == 0
        inverse = Series.constant(Fraction(1 << self.shift, base), 1)
        while len(inverse.coefficients) < size:
            precision = min(size, 2 * len(inverse.coefficients))
            inverse = inverse.resize(precision)
            inverse = inverse * (Series.constant(2, precision) - self.resize(precision) * inverse)
        return inverse

    def __truediv__(self, other):
        return self * other.reciprocal()

    def sqrt_unit(self):
        size = len(self.coefficients)
        assert self.coefficients[0] == 1 << self.shift
        root = Series.constant(1, 1)
        while len(root.coefficients) < size:
            precision = min(size, 2 * len(root.coefficients))
            root = root.resize(precision)
            root = (root + self.resize(precision) / root).scale(1, 1)
        return root

    def log_unit(self):
        size = len(self.coefficients)
        assert self.coefficients[0] == 1 << self.shift
        derivative = Series(tuple(i * c for i, c in enumerate(self.coefficients) if i)
                            + (0,), self.shift)
        slope = (derivative / self).values()
        return (Fraction(0),) + tuple(slope[i - 1] / i for i in range(1, size))


class Jet:
    """Value, first inlet derivative and second inlet derivative."""
    def __init__(self, value, slope, curvature):
        self.value, self.slope, self.curvature = value, slope, curvature

    def __add__(self, other):
        return Jet(self.value + other.value, self.slope + other.slope,
                   self.curvature + other.curvature)

    def __sub__(self, other):
        return self + other.scale(-1)

    def scale(self, numerator, shift=0):
        return Jet(self.value.scale(numerator, shift), self.slope.scale(numerator, shift),
                   self.curvature.scale(numerator, shift))

    def __mul__(self, other):
        return Jet(self.value * other.value,
                   self.slope * other.value + self.value * other.slope,
                   self.curvature * other.value + (self.slope * other.slope).scale(2)
                   + self.value * other.curvature)

    def __truediv__(self, other):
        inverse = other.value.reciprocal()
        value = self.value * inverse
        slope = (self.slope - value * other.slope) * inverse
        curvature = (self.curvature - value * other.curvature
                     - (slope * other.slope).scale(2)) * inverse
        return Jet(value, slope, curvature)

    def sqrt_unit(self):
        value = self.value.sqrt_unit()
        inverse = value.reciprocal().scale(1, 1)
        slope = self.slope * inverse
        return Jet(value, slope, (self.curvature - (slope * slope).scale(2)) * inverse)


def propagate(rows, inlet):
    """Store half-block traces and scaled axes, with U set to one after every square."""
    size = len((inlet.value if isinstance(inlet, Jet) else inlet).coefficients)
    zero, one = (Series.constant(k, size) for k in (0, 1))
    eta = Series((0, 1) + (0,) * (size - 2)) if size > 1 else zero
    if isinstance(inlet, Jet):
        zero, one, eta = (Jet(value, zero, zero) for value in (zero, one, eta))
    v = inlet
    p, q, t = ((one + v * v).scale(1, 1)).sqrt_unit(), zero, zero
    for label in rows:
        u = one
        if label == "2":
            v, t = v - eta * v, t - eta * t
        else:
            sign = 1 if label == "0" else -1
            diagonal_exchange = (eta * (p - q)).scale(1, 1)
            axis_exchange = (eta * (v - t.scale(sign))).scale(1, 1)
            p, q = p - diagonal_exchange, q + diagonal_exchange
            u, v, t = one - eta, v - axis_exchange, t + axis_exchange.scale(sign)
        scale = (p * u).scale(2)
        p, q, v, t = ((p * p + (u * u + v * v).scale(1, 1)) / scale,
                      (q * q + (t * t).scale(1, 1)) / scale,
                      v / u, (q * t).scale(2) / scale)
    return v, one - (one + v).scale(1, 1) / (p + q)


def evaluate_jet(rows, inlet):
    size = len(inlet.coefficients)
    return propagate(rows, Jet(inlet, Series.constant(1, size), Series.constant(0, size)))


def stationary(rows, size):
    inlet = Series.constant(1, 1)
    while len(inlet.coefficients) < size:
        inlet = inlet.resize(min(size, 2 * len(inlet.coefficients)))
        _, loss = evaluate_jet(rows, inlet)
        assert loss.curvature.values()[0] == Fraction(1, 4)
        inlet -= loss.slope / loss.curvature
    terminal, loss = evaluate_jet(rows, inlet)
    assert not any(loss.slope.coefficients)
    return inlet, terminal.value.log_unit()


def match_y(rows, phase, size):
    """Use exp(Y) in the V/U ratio, then invert the inlet map by Newton."""
    target = [Fraction(1)]
    for k in range(1, size):
        target.append(sum(i * phase[i] * target[k - i] for i in range(1, k + 1)) / k)
    shift = max(c.denominator.bit_length() - 1 for c in target)
    assert all(c.denominator & (c.denominator - 1) == 0 for c in target)
    ratio = Series(tuple(c.numerator * ((1 << shift) // c.denominator) for c in target), shift)
    inlet = Series.constant(1, 1)
    while len(inlet.coefficients) < size:
        precision = min(size, 2 * len(inlet.coefficients))
        inlet = inlet.resize(precision)
        end, _ = evaluate_jet(rows, inlet)
        assert end.slope.values()[0] == 1
        inlet += (ratio.resize(precision) - end.value) / end.slope
    end, loss = evaluate_jet(rows, inlet)
    assert end.value.values() == tuple(target)
    slope = loss.slope * end.value / end.slope
    return inlet, slope.values()


def best_reference(depth, final="1"):
    last = "0" if final == "1" else "1"
    run = ''.join(last if (depth - 3 - i) % 2 == 0 else final
                  for i in range(depth - 2))
    return run + "2" + final


def switch_first(rows):
    return ("1" if rows[0] == "0" else "0") + rows[1:]


def main():
    strict = best_reference(45)
    inlet, phase = stationary(strict, 24)
    _, loss = propagate(strict, inlet.resize(48))
    loss = loss.values()
    assert phase[:3] == (0, 0, 0)
    assert loss[46] == Fraction(2101516589299802178061715872788115186952440102000861, 2**133)
    assert propagate(best_reference(45, "0"), inlet.resize(48))[1].values() == loss

    parents = set()
    for final in "01":
        parent = best_reference(44, final)
        parents.update((parent, switch_first(parent)))
    class_gaps = Counter()
    parent_min = loss[46] - Fraction(1, 2**92)
    parent_values = {}
    branches = {}
    for parent in sorted(parents):
        for rows in (parent, *("012"[i] + parent for i in range(3))):
            branch_inlet, branch_phase = stationary(rows, 24)
            assert branch_phase == phase
            values = propagate(rows, branch_inlet.resize(48))[1].values()
            assert values[:46] == loss[:46]
            branches[rows] = values[46:]
            if rows == parent:
                expected = Fraction(4194301, 2**88) if rows[0] == rows[1] else 0
                assert values[46] == parent_min + expected
                parent_values[rows] = values[46]
            else:
                assert values[46] - parent_values[parent] == Fraction(1, 2**(90 if rows[0] == "2" else 92))
                class_gaps[values[46] - loss[46]] += 1
                if values[46] == loss[46]:
                    assert values[47] - loss[47] == (Fraction(5242877, 2**90) if rows[0] == rows[1] else 0)
    assert sorted(class_gaps.items()) == [
        (0, 4), (Fraction(3, 2**92), 2), (Fraction(4194301, 2**88), 4),
        (Fraction(67108819, 2**92), 2),
    ]

    phase_controls = {}
    for name, degree_23 in (("Y22", 0), ("Y23", phase[23]),
                            ("Y23-eta^23", phase[23] - 1), ("Y23+eta^23", phase[23] + 1)):
        target = phase[:23] + (degree_23,)
        matched, slope = match_y(strict, target, 24)
        assert not any(slope[:23])
        matched_loss = propagate(strict, matched.resize(47))[1].values()
        assert matched_loss[:46] == loss[:46]
        assert matched_loss[46] - loss[46] == 2 * slope[23] ** 2
        phase_controls[name] = {"slope_degree_23": slope[23], "loss_increase_degree_46": matched_loss[46] - loss[46]}
    assert phase_controls["Y22"]["slope_degree_23"] == Fraction(-80894782628113563790339, 2**65)
    assert phase_controls["Y23-eta^23"]["loss_increase_degree_46"] == Fraction(1, 8)
    assert phase_controls["Y23+eta^23"]["loss_increase_degree_46"] == Fraction(1, 8)

    bases = {}
    for r, candidates in ((2, ["01", "11", "21"]), (3, ["021", "121", "221"]),
                          (4, ["0021", "1021", "2021", "0121", "1121", "2121"])):
        polys = {}
        for rows in candidates:
            a, _ = stationary(rows, (r + 1) // 2 + 1)
            polys[rows] = propagate(rows, a.resize(r + 2))[1].values()
        minimum = min(polys.values())
        assert all(p[:-1] == minimum[:-1] for p in polys.values())
        bases[r] = {rows: p[-1] - minimum[-1] for rows, p in polys.items()}
    assert list(bases[4].values()) == list(map(Fraction, ("0", "0", "3/1024", "3/128", "3/128", "27/1024")))

    archive = json.loads(Path("inputs/r642-c46/coefficients.json").read_text())
    assert loss[:47] == tuple(map(Fraction, archive["P46_low_to_high"]))
    assert phase == tuple(map(Fraction, archive["phase"]["Y23_low_to_high"]))
    for group in archive["degree46_classes"]:
        assert set(group["endings"]) == {rows for rows, coeffs in branches.items()
                                         if len(rows) == 45 and coeffs[0] == Fraction(group["coefficient"])}
    print(json.dumps({
        "P46": loss[:47], "strict_degree_47": loss[47], "Y23": phase,
        "base_gaps": bases, "centered_alternating_parent_C46": parent_min,
        "phase_controls": phase_controls, "branches_degree_46_and_47": branches,
        "class_gaps": [(str(gap), count) for gap, count in sorted(class_gaps.items())],
    }, default=str, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
