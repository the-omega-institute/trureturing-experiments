"""Integer replay of the intermediate-pulse test for addresses 14, 65, 910."""
from collections import Counter
from fractions import Fraction
from itertools import product


def multiply(p, q):
    w, x, y, z = p
    a, b, c, d = q
    return (w*a-x*b-y*c-z*d, w*b+x*a+y*d-z*c,
            w*c-x*d+y*a+z*b, w*d+x*c-y*b+z*a)


def conjugate(q):
    w, x, y, z = q
    return (w, -x, -y, -z)


def commutator(gate, first):
    return multiply(multiply(conjugate(gate), conjugate(first)), multiply(gate, first))


def bilateral(left, q, right):
    return multiply(multiply(left, q), conjugate(right))


units = [tuple(int(i == j) for i in range(4)) for j in range(4)]
alphabet = [(1, *signs) for signs in product((-1, 1), repeat=3)]
u, v, w = (1, 1, -1, -1), (1, -1, -1, 1), (1, 1, -1, 1)
assert multiply(v, u) == tuple(2*z for z in w)
axes = []
for gate in alphabet:
    values = commutator(gate, u)
    assert sum(t != 0 for t in values) == 1
    assert sum(t*t for t in values) == 16**2
    axes.append(tuple(t//16 for t in values))
axis_counts = Counter(next(i for i, x in enumerate(axis) if x) for axis in axes)
assert axis_counts == {0: 2, 1: 2, 2: 2, 3: 2}
pair_counts = Counter()
scalar_count = 0
trace_zero = 0
coordinate_perfect = 0
for left, right in product(axes, repeat=2):
    i = next(k for k, x in enumerate(left) if x)
    j = next(k for k, x in enumerate(right) if x)
    pair_counts[i, j] += 1
    diagonal = [bilateral(left, e, right)[k] for k,e in enumerate(units)]
    scalar_count += (i, j) == (0, 0)
    trace_zero += sum(diagonal) == 0
    coordinate_perfect += diagonal[0] == 0
assert len(pair_counts) == 16 and set(pair_counts.values()) == {4}
assert (scalar_count, trace_zero, coordinate_perfect) == (4, 60, 48)
# A single rational probe uniformly controls the overlap of the sixty pulses.
probe = (0, 1, 1, 1)
overlaps = []
for left, right in product(axes, repeat=2):
    if left[0] and right[0]:
        continue
    image = bilateral(left, probe, right)
    overlaps.append(Fraction(abs(sum(x*y for x,y in zip(probe,image))), 3))
assert max(overlaps) == Fraction(2, 3)
print("Relative operators occur four times for each of the sixteen axis pairs.")
print("Identity channels, Bell-perfect pulses, coordinate-perfect pulses:",
      scalar_count, trace_zero, coordinate_perfect)
print("Absolute overlaps on the rational (0,1,1,1) probe:", sorted(Counter(overlaps).items()))
