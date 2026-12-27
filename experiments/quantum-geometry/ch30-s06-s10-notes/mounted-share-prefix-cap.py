"""Replay for mounted-share-prefix-cap.md (Section 30.6.3 of the book, the single off-axis share).

The two waist pointers j and (32039 j - 6840 k)/181^2 are mounted by free proper signed coordinate
permutations and by conjugation with s + w, s in {1, 13}, w in {-2, 2}^3 (squared norms 13 and 181).
Only the share (n.x)^2/19 with n = (3, 1, -3) is reported.  The program checks that -19 is a
nonsquare modulo 13 and 181, explores all mounting words whose prefixes keep the joint least
denominator at most 181^2 * 13^2 with at most one squared-norm-181 call per route (a shortest-path
search on the peak denominator), finds the first common share, replays the two witness words and
computes the least gap between the two routes' shares and the sharp raw-intensity error.

Standard library only.  Run from the repository root:
    python3 experiments/quantum-geometry/ch30-s06-s10-notes/mounted-share-prefix-cap.py
"""
import sys as _sys

_SEEN = {}
_FAILED = []


def expect(condition, label):
    """Count one check.  Print a line the first time a label is met; record failures."""
    good = bool(condition)
    first = label not in _SEEN
    _SEEN[label] = _SEEN.get(label, 0) + 1
    if not good:
        _FAILED.append(label)
        print("FAIL " + label)
    elif first:
        print("ok   " + label)
    return good


def finish():
    total = sum(_SEEN.values())
    print("checks by label: %d labels, %d evaluations" % (len(_SEEN), total))
    if _FAILED:
        print("FAIL %d of %d checks" % (len(_FAILED), total))
        _sys.exit(1)
    print("PASS %d checks" % total)


from fractions import Fraction as F
from heapq import heappop, heappush
from itertools import product
from math import gcd

p = 181
cap = p*p*13*13
n = (3, 1, -3)

def dot(a, b):
    return sum(x*y for x, y in zip(a, b))

def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2],
            a[0]*b[1]-a[1]*b[0])

def reduce_pair(a, b, d):
    g = gcd(d, *a, *b)
    return tuple(x//g for x in a), tuple(x//g for x in b), d//g

def paid(gate, pair):
    s, w = gate
    a, b, d = pair
    h = s*s + dot(w, w)
    def numerator(x):
        c = cross(w, x)
        cc = cross(w, c)
        return tuple(h*u+2*s*v+2*z for u, v, z in zip(x, c, cc))
    return reduce_pair(numerator(a), numerator(b), h*d)

def free(pair, axis):
    a, b, d = pair
    def turn(x):
        u, v, w = x
        return (u, -w, v) if axis == 0 else (-v, u, w)
    return turn(a), turn(b), d

def valuation(d, q):
    count = 0
    while d % q == 0:
        d //= q
        count += 1
    return count

def share(x, d):
    return F(dot(n, x)**2, 19*d*d)

root = ((0, p*p, 0), (0, p*p-2*19**2, -2*180*19), p*p)
expect(all(dot(x, x) == root[2]**2 for x in root[:2]), 'all(dot(x, x) == root[2]**2 for x in root[:2])')
for q in (13, p):
    expect(pow((-19) % q, (q-1)//2, q) == q-1, 'pow((-19) % q, (q-1)//2, q) == q-1')
    expect(all((a*a+9*(c-a)**2+c*c) % q != 0
               for a, c in product(range(q), repeat=2) if a or c), 'all((a*a+9*(c-a)**2+c*c) % q != 0 for a, c in product(range(q), repeat=2) if a or c)')
print("unmounted", *(str(share(x, root[2])) for x in root[:2]))

letters = [(s, w, int(s == 13))
           for s in (1, 13) for w in product((-2, 2), repeat=3)]
def neighbors(pair, used):
    for axis in (0, 2):
        yield free(pair, axis), used
    for s, w, fee in letters:
        if used + fee <= 1:
            yield paid((s, w), pair), used + fee

best = {(root, 0): root[2]}
heap = [(root[2], root, 0)]
while heap:
    cost, pair, used = heappop(heap)
    if cost != best[pair, used]:
        continue
    for nxt, count in neighbors(pair, used):
        peak = max(cost, nxt[2])
        if peak <= cap and peak < best.get((nxt, count), cap+1):
            best[nxt, count] = peak
            heappush(heap, (peak, nxt, count))

scores = [[{}, {}], [{}, {}]]
for (pair, used), cost in best.items():
    a, b, d = pair
    for route, x in enumerate((a, b)):
        primitive_d = d//gcd(d, *x)
        score = share(x, d)
        for q in (13, p):
            expect(valuation(score.denominator, q) == 2*valuation(primitive_d, q), 'valuation(score.denominator, q) == 2*valuation(primitive_d, q)')
        table = scores[route][used]
        table[score] = min(cost, table.get(score, cap+1))

for cutoff in (cap-1, cap):
    counts = tuple(sum(k == calls and cost <= cutoff
                       for (_, k), cost in best.items()) for calls in (0, 1))
    sizes = tuple(tuple(sum(c <= cutoff for c in t.values()) for t in row)
                  for row in scores)
    print("cap", cutoff, "states", counts, "shares", sizes)

shared = scores[0][1].keys() & scores[1][1].keys()
expect(shared, 'shared')
first = min(max(scores[0][1][q], scores[1][1][q]) for q in shared)
expect(first == cap and len(shared) == 1, 'first == cap and len(shared) == 1')
print("first collision", first, "unique share", next(iter(shared)))

start = [(1, (-2, -2, -2)), (1, (-2, 2, 2)), (13, (-2, 2, -2))]
last = [(1, (2, 2, 2))]
words = [start + last + last, start + [(1, (-2, 2, 2))] + last]
vectors = []
for route, word in enumerate(words):
    pair = root
    prefixes = [pair[2]]
    for g in word:
        pair = paid(g, pair)
        prefixes.append(pair[2])
    x = pair[route]
    if route == 0:
        x = (-x[2], -x[1], -x[0])
    d = pair[2]
    vectors.append(tuple(F(z, d) for z in x))
    expect(share(x, d) in shared and max(prefixes) == cap, 'share(x, d) in shared and max(prefixes) == cap')
    print("witness", route+1, x, d, "prefixes", prefixes)
expect(abs(dot(*vectors)) < 1, 'abs(dot(*vectors)) < 1')

gaps = []
for left_count, right_count in ((0, 0), (0, 1), (1, 0)):
    left = sorted(scores[0][left_count])
    right = sorted(scores[1][right_count])
    i = j = 0
    nearest = None
    while i < len(left) and j < len(right):
        x, y = left[i], right[j]
        row = (abs(x-y), x, y)
        nearest = row if nearest is None else min(nearest, row)
        if x < y:
            i += 1
        else:
            j += 1
    expect(nearest[0] > 0, 'nearest[0] > 0')
    gaps.append(nearest[0])
    print("gap", left_count, right_count, *(str(x) for x in nearest))
expect(min(gaps) == F(828512, 3004490703331), 'min(gaps) == F(828512, 3004490703331)')
print("raw intensity radius", min(gaps)/4)

# Values printed in the book.
expect(cap == 5536609, 'prefix cap 181^2 * 13^2 = 5,536,609')
expect(next(iter(shared)) == F(207018083463129, 507758928862939), 'unique common share 207018083463129/507758928862939')
ends = []
for route, word in enumerate(words):
    pair = root
    for g in word:
        pair = paid(g, pair)
    x = pair[route]
    if route == 0:
        x = (-x[2], -x[1], -x[0])
    ends.append((x, pair[2]))
expect([e[1] for e in ends] == [5169541, 5169541], 'both witness pointers have denominator 5169541')
expect([e[0] for e in ends] == [(4095228, 3136011, 344524), (-12516, 3749643, -3558676)], 'witness numerators as printed')
expect(any(cross(ends[0][0], ends[1][0])), 'the two witness pointers span different lines')
expect(min(gaps) / 4 == F(207128, 3004490703331), 'raw error threshold eta < 207128/3004490703331')

def hamilton(a, b):
    s, x, y, z = a
    t, u, v, w = b
    return (s*t-x*u-y*v-z*w, s*u+x*t+y*w-z*v, s*v-x*w+y*t+z*u, s*w+x*v-y*u+z*t)

for s, w, _ in letters:
    q = (s, *w)
    qbar = (s, -w[0], -w[1], -w[2])
    h = s*s + dot(w, w)
    for v in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (2, -5, 3)):
        image = paid((s, w), (v, v, 1))
        expect(tuple(h*z for z in image[0]) == tuple(image[2]*z for z in hamilton(hamilton(q, (0, *v)), qbar)[1:]), 'paid() is the Hamilton conjugation x -> q x conj(q)/N(q)')
for axis in (0, 2):
    q = (1, 1, 0, 0) if axis == 0 else (1, 0, 0, 1)
    qbar = (q[0], -q[1], -q[2], -q[3])
    v = (2, -5, 3)
    image = free((v, v, 1), axis)[0]
    expect(tuple(2*z for z in image) == hamilton(hamilton(q, (0, *v)), qbar)[1:], 'free() is the quarter turn about i or k')

finish()
