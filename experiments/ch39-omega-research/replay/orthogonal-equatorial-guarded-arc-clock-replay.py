"""Certify arclength intervals and the exact maximum-five cost dual."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

from mpmath import iv


model = run_path(str(Path(__file__).with_name(
    "orthogonal-shortest-guarded-tangent-preparation-replay.py"
)))
advance = model["advance"]
moments = model["four_moments"]
rotation = model["rotation"]
initial_vertex = model["initial_vertex"]
initial_rotor = model["initial_rotor"]
dot = model["dot"]


def edge_type(before, after):
    begin, end = before[1], after[1]
    assert begin or end
    if not begin or not end:
        return 0
    if begin == end:
        return 1
    return 2


def count_word(word):
    vertex, rotor = initial_vertex, initial_rotor
    counts = [0, 0, 0]
    for letter in word:
        following, rotor = advance(vertex, rotor, letter)
        assert abs(following[1]) != 2
        counts[edge_type(vertex, following)] += 1
        vertex = following
    assert vertex == initial_vertex
    return moments(rotation(rotor)), tuple(counts)


def returned_cost_types():
    frontier = {(initial_vertex, initial_rotor, (0, 0, 0))}
    returned = {(moments(rotation(initial_rotor)), (0, 0, 0))}
    for _ in range(5):
        following = set()
        for vertex, rotor, counts in frontier:
            for letter in range(8):
                next_vertex, next_rotor = advance(vertex, rotor, letter)
                if abs(next_vertex[1]) == 2:
                    continue
                kind = edge_type(vertex, next_vertex)
                next_counts = tuple(count + int(i == kind) for i, count in enumerate(counts))
                following.add((next_vertex, next_rotor, next_counts))
                if next_vertex == initial_vertex:
                    returned.add((moments(rotation(next_rotor)), next_counts))
        frontier = following
    return returned


iv.dps = 25
arc_angle = iv.pi / 3


def arclength(first, last):
    count = 16384
    delta = arc_angle / count
    amplitude = (last - first * iv.cos(arc_angle)) / iv.sin(arc_angle)
    result = iv.mpf(0)
    for i in range(count):
        parameter = delta * iv.mpf([i, i + 1])
        sine, cosine = iv.sin(parameter), iv.cos(parameter)
        height = first*cosine + amplitude*sine
        derivative = -first*sine + amplitude*cosine
        scale = 1 - 1 / iv.sqrt(2*(1-height**2))
        meridional_squared = derivative**2 / (1-height**2)
        result += iv.sqrt((scale**2 + (1-scale**2)*meridional_squared)/2)
    return delta * result


A = arclength(iv.mpf(0), iv.mpf(1)/2)
B = arclength(iv.mpf(1)/2, iv.mpf(1)/2)
C = arc_angle / iv.sqrt(2)
intervals = (
    (F("0.4037100"), F("0.4037276")),
    (F("0.1760859"), F("0.1761196")),
    (F("0.7404804"), F("0.7404806")),
)
for estimate, (low, high) in zip((A, B, C), intervals):
    assert iv.mpf(low.numerator)/low.denominator < estimate
    assert estimate < iv.mpf(high.numerator)/high.denominator

menu = (
    ((), F(43, 364)),
    ((0, 0, 1, 3, 3), F(1, 14)),
    ((0, 0, 2, 6, 6), F(1, 7)),
    ((0, 0, 3, 2, 6), F(81, 364)),
    ((0, 0, 3, 7, 3), F(81, 182)),
)
assert all(weight > 0 for _, weight in menu)
assert sum(weight for _, weight in menu) == 1
support = {count_word(word): weight for word, weight in menu}
assert not any(
    sum(weight*value for weight, value in zip(support.values(), column))
    for column in zip(*(coefficients for coefficients, _ in support))
)

dual = (
    (F(282, 91), F(451, 364), F(1, 14)),
    (F(2055, 364), -F(40531, 9100), -F(601, 1400)),
    (F(2055, 364), -F(33069, 9100), -F(1749, 1400)),
    (-F(873, 182), F(3063, 1820), F(159, 140)),
    (-F(873, 91), F(4701, 910), F(33, 70)),
)
cost_types = returned_cost_types()
assert len(cost_types) == 34
assert set(support) <= cost_types
positive_slacks = []
for coefficients, counts in cost_types:
    predicted = tuple(dot((1, *coefficients), column) for column in zip(*dual))
    difference = tuple(count - value for count, value in zip(counts, predicted))
    if (coefficients, counts) in support:
        assert not any(difference)
    else:
        lower = sum(value*(lo if value >= 0 else hi)
                    for value, (lo, hi) in zip(difference, intervals))
        assert lower > F(1, 200)
        positive_slacks.append(lower)

assert C + B > 2*A
worst = 4*A + 3*B + C
assert worst < iv.mpf("2.884")
mean = (iv.mpf(464)/91)*A + (iv.mpf(815)/364)*B + C/14
print("PASS: all 34 regular graph cost types, with the equatorial arclength dual.")
print("Auxiliary worst-case arclength enclosure", worst)
print("Auxiliary minimum mean arclength enclosure", mean)
