"""Replay the smallest local anomaly cancellation for the clock-38 flavor twist."""

from collections import Counter
from dataclasses import dataclass
from itertools import combinations


@dataclass(frozen=True)
class Field:
    name: str
    color: int  # 1, 3, -3 encode the singlet, fundamental, antifundamental.
    weak: int
    q: int
    x_charge: int

    @property
    def dimension(self):
        return abs(self.color) * self.weak


ORIGINAL = (
    Field("Q", 3, 2, 1, 1),
    Field("L", 1, 2, -3, 1),
    Field("u^c", -3, 1, -4, -1),
    Field("d^c", -3, 1, 2, -1),
    Field("e^c", 1, 1, 6, -1),
)
SPECTATORS = (
    Field("D+", 1, 2, 3, -1),
    Field("D-", 1, 2, -3, -3),
    Field("S+", 1, 1, 6, 3),
    Field("S-", 1, 1, -6, 1),
    Field("S0", 1, 1, 0, 3),
)


def check_representations():
    color_triality = {1: 0, 3: 1, -3: -1}
    for field in ORIGINAL + SPECTATORS:
        weak_center = field.weak - 1
        assert (field.q + 2 * color_triality[field.color] + 3 * weak_center) % 6 == 0

    assert all(field.color == 1 and field.weak in (1, 2) for field in SPECTATORS)
    charged = Counter((field.weak, field.q) for field in SPECTATORS if field.q)
    assert all(charged[weak, -q] == count for (weak, q), count in charged.items())
    added_dimension = sum(field.dimension for field in SPECTATORS)
    total_dimension = sum(field.dimension for field in ORIGINAL) + added_dimension
    assert (added_dimension, total_dimension) == (7, 22)
    print(f"Quotient representations and conjugate pairing: dimension {added_dimension} added, {total_dimension} total")


def local_anomalies(fields):
    coefficients = Counter()
    for field in fields:
        q, x = field.q, field.x_charge
        dimension = field.dimension
        # Both fundamental quadratic indices are normalized to 1.
        color_quadratic = field.weak if abs(field.color) == 3 else 0
        color_cubic = {1: 0, 3: 1, -3: -1}[field.color] * field.weak
        weak_quadratic = abs(field.color) if field.weak == 2 else 0
        coefficients.update({
            "q^3": dimension * q**3,
            "q^2 X": dimension * q**2 * x,
            "q X^2": dimension * q * x**2,
            "X^3": dimension * x**3,
            "grav q": dimension * q,
            "grav X": dimension * x,
            "SU(3)^3": color_cubic,
            "SU(3)^2 q": color_quadratic * q,
            "SU(3)^2 X": color_quadratic * x,
            "SU(2)^2 q": weak_quadratic * q,
            "SU(2)^2 X": weak_quadratic * x,
        })
    return dict(coefficients)


def check_anomalies():
    original = local_anomalies(ORIGINAL)
    added = local_anomalies(SPECTATORS)
    total = local_anomalies(ORIGINAL + SPECTATORS)
    assert {name: value for name, value in original.items() if value} == {
        "q^2 X": -72, "X^3": 1, "grav X": 1, "SU(2)^2 X": 4,
    }
    assert all(value == 0 for value in total.values())
    for name, value in total.items():
        print(f"{name:10s} original={original[name]:3d} added={added[name]:3d} total={value}")

    doublets = tuple(
        sum(abs(field.color) for field in block if field.weak == 2)
        for block in (ORIGINAL, SPECTATORS)
    )
    assert doublets == (4, 2) and sum(doublets) % 2 == 0
    print(f"Witten SU(2) doublet count: {doublets[0]} + {doublets[1]} = {sum(doublets)} (even)")
    return original


def check_lower_bound(original):
    # Dimension <= 6 permits only one doublet pair. The q^2 X residual
    # then requires a charged singlet pair, using all six dimensions.
    doublet_sum = -original["SU(2)^2 X"]
    singlet_sum = -original["grav X"] - 2 * doublet_sum
    needed_q2x = -original["q^2 X"]
    assert (doublet_sum, singlet_sum, needed_q2x) == (-4, 7, 72)

    # q = 3m for the doublets (m odd), q = 6n for the charged singlets.
    modulus = 16
    assert doublet_sum % 2 == 0 and needed_q2x % 36 == 0
    doublet_coefficient = doublet_sum // 2
    target = needed_q2x // 36
    inverse = pow(singlet_sum, -1, modulus)
    required_squares = {
        ((target - doublet_coefficient * m**2) * inverse) % modulus
        for m in range(1, modulus, 2)
    }
    all_squares = {n**2 % modulus for n in range(modulus)}
    assert required_squares == {12} and all_squares == {0, 1, 4, 9}
    assert required_squares.isdisjoint(all_squares)
    print("Dimension <= 6 would require -2 m^2 + 7 n^2 = 2")
    print(f"Required n^2 mod 16: {sorted(required_squares)}; squares mod 16: {sorted(all_squares)}")


def add(*classes):
    return tuple(map(sum, zip(*classes)))


def scale(coefficient, cls):
    return tuple(coefficient * component for component in cls)


def intersection(left, right):
    """Evaluate a cup product in the ordered hyperbolic basis p1, q1, p2, q2."""
    p1, q1, p2, q2 = left
    r1, s1, r2, s2 = right
    return p1 * s1 + q1 * r1 + p2 * s2 + q2 * r2


def second_chern(roots):
    return sum(intersection(left, right) for left, right in combinations(roots, 2))


def check_indices():
    zero = (0, 0, 0, 0)
    x = (1, -6, 0, 0)
    z = (0, 1, 1, 7)
    # Roots realizing the same Chern numbers on T^4. This evaluates the
    # Chern characters independently of the original five-index formulas.
    v1 = (0, -5, 0, 0)
    w1 = (0, 2, 0, 0)
    color = (v1, scale(-1, add(x, v1)), zero)
    weak = (w1, add(x, scale(-1, w1)))
    witness = (
        intersection(x, x) // 2, intersection(z, z) // 2, intersection(x, z),
        second_chern(color), second_chern(weak),
    )
    assert witness == (-6, 7, 1, 5, 2)
    assert add(*color) == scale(-1, x) and add(*weak) == x
    print(f"Chern numbers (a,t,h,b,c) = {witness}")

    roots = (
        tuple(add(v, w) for v in color for w in weak),
        tuple(scale(-1, w) for w in weak),
        tuple(add(v, u) for v, u in combinations(color, 2)),
        tuple(scale(-1, v) for v in color),
        (x,),
        weak,
        tuple(scale(-1, w) for w in weak),
        (x,),
        (scale(-1, x),),
        (zero,),
    )
    fields = ORIGINAL + SPECTATORS
    indices = []
    for field, row in zip(fields, roots):
        assert len(row) == field.dimension
        assert scale(6, add(*row)) == scale(field.dimension * field.q, x)
        twisted = [add(root, scale(field.x_charge, z)) for root in row]
        square = sum(intersection(root, root) for root in twisted)
        assert square % 2 == 0
        indices.append(square // 2)

    assert tuple(indices) == (9, 5, 6, 9, 0, 5, 121, 60, 0, 63)
    print(f"Clock 38 original indices: {tuple(indices[:len(ORIGINAL)])}")
    print(f"Clock 38 added indices:    {tuple(indices[len(ORIGINAL):])}")
    for charge, expected in (("q", (-12, 12)), ("x_charge", (-1, 1))):
        contributions = [getattr(field, charge) * index for field, index in zip(fields, indices)]
        original = sum(contributions[:len(ORIGINAL)])
        added = sum(contributions[len(ORIGINAL):])
        assert (original, added) == expected and original + added == 0
        print(f"{charge} weighted indices: original={original}, added={added}, total={original + added}")


if __name__ == "__main__":
    check_representations()
    check_lower_bound(check_anomalies())
    check_indices()
