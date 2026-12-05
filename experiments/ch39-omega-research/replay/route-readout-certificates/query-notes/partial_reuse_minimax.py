"""Exact thresholds for reuse of the hidden ray in a two-return minimax test."""
from fractions import Fraction


def mean_change(correlation):
    return (1705 - 1819 * correlation) / 300000000


def redrawn_agreement(correlation):
    m = mean_change(correlation)
    return -m + 2 * m**2


def shared_agreement(correlation):
    return (-492295796373 + 363792263614 * correlation + 6503951 * correlation**2) / 60000000000000000


def agreement(correlation, reuse):
    return (1 - reuse) * redrawn_agreement(correlation) + reuse * shared_agreement(correlation)


def changes(correlation, reuse):
    g = agreement(correlation, reuse)
    m = mean_change(correlation)
    return -g / 2 - m, -g / 2 + m


left, right = Fraction(-1), Fraction(1)
root = Fraction(1705, 1819)
distance = mean_change(left) - mean_change(right)
weight = -mean_change(right) / distance


def chord(reuse):
    return weight * agreement(left, reuse) + (1 - weight) * agreement(right, reuse)


u0 = chord(0) / (chord(0) - chord(1))
_, b0 = changes(right, 0)
_, b1 = changes(right, 1)
u1 = b0 / (b0 - b1)

assert mean_change(root) == 0
assert weight == Fraction(57, 1819)
assert chord(0) == Fraction(16739, 1875000000000000)
assert chord(1) == -Fraction(22934034454479, 9095000000000000000)
assert u0 == Fraction(243585928, 68802346949365)
assert u1 == Fraction(2850000722, 6304043589)
assert 0 < u0 < u1 < 1
assert shared_agreement(root) < 0
assert changes(right, u1)[1] == 0 and b0 < 0 < b1
assert chord(u0) == 0
assert agreement(right, 1) / -2 == Fraction(5354042867, 5000000000000000)

# Each expression in these sign tests is affine in the known reuse probability.
for u in [0, 1]:
    a_left, b_left = changes(left, u)
    a_right, b_right = changes(right, u)
    assert a_right > 0 and b_left > 0
    assert 0 < agreement(right, u) - agreement(left, u) < 2 * distance

# Check primal and dual equalities at both boundaries and one interior reuse probability.
for u in [u0, (u0 + u1) / 2, u1]:
    a_left, b_left = changes(left, u)
    a_right, b_right = changes(right, u)
    probability = (a_right - a_left) / (b_left - b_right)
    left_weight = -b_right / (b_left - b_right)
    gain = -distance * chord(u) / (2 * (b_left - b_right))
    assert 0 < probability < 1 and 0 <= left_weight <= 1
    assert (a_left + probability * b_left) / 2 == gain == (a_right + probability * b_right) / 2
    assert left_weight * b_left + (1 - left_weight) * b_right == 0
    assert left_weight * a_left + (1 - left_weight) * a_right == 2 * gain
    if u == u1:
        assert gain == -agreement(right, u) / 2

print("Positive worst-case gain starts above", u0)
print("The agreement rule is minimax from", u1)
