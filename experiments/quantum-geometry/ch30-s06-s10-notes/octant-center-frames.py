"""Replay for octant-center-frames.md (Section 30.10 of the book, rerooted frames of the octant address).

  Part 1  two-frame addresses: prefix-preserving partial bijections between the 64-letter octant
          alphabet and the Chair44 residues, equivariant under the three-axis rotation; sizes 61, 3901,
          3721 and 4081, with the numbers of fixed two-frame words on both sides.
  Part 2  the all-center address 333 from the three basis rays: frames 1 to 25, squared norms
          N_k = (64^k + 2)/3, inner products N_k - 1, determinant 8^k, reduced denominators N_k^2, and
          the odd-prime escape for sample prime lists.
  Part 3  adjacent frames: 4 < 64^k D_k < 6 and the least precision b = 6k - 1 for k = 1..100.
  Part 4  common integer scale: D_H = lcm(N_1..N_H)^2 equals the cyclotomic product for H = 1..100.

Standard library only.  Run from the repository root:
    python3 experiments/quantum-geometry/ch30-s06-s10-notes/octant-center-frames.py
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


from itertools import product

alphabet = list(product(range(4), repeat=3))

def octant(letter):
    return tuple((v + 1) % 3 if v < 3 else 3 for v in letter)

def chair(letter):
    x, y, z = letter
    return z, x, y

def orbits(action):
    fixed = []
    triples = []
    for letter in alphabet:
        second = action(letter)
        third = action(second)
        if letter == second:
            fixed.append(letter)
        elif letter == min(letter, second, third):
            triples.append((letter, second, third))
    return fixed, triples

xf, xt = orbits(octant)
yf, yt = orbits(chair)

def rotated(word, action):
    return tuple(map(action, word))

def matched(depth):
    if depth == 0:
        return {(): ()}
    result = {(xf[0],) + x: (yf[0],) + y for x, y in matched(depth-1).items()}
    for left, right in zip(xt, yt):
        for suffix in product(alphabet, repeat=depth-1):
            x = y = suffix
            for a, b in zip(left, right):
                result[(a,) + x] = (b,) + y
                x, y = rotated(x, octant), rotated(y, chair)
    return result

def verify(mapping, parent, rotations):
    expect(len(mapping) == len(set(mapping.values())), 'len(mapping) == len(set(mapping.values()))')
    for a, b in mapping.items():
        expect(parent[a[:-1]] == b[:-1], 'parent[a[:-1]] == b[:-1]')
        for indices in rotations:
            x = tuple(octant(v) if j in indices else v for j, v in enumerate(a))
            y = tuple(chair(v) if j in indices else v for j, v in enumerate(b))
            expect(mapping[x] == y, 'mapping[x] == y')

first = matched(1)
second = matched(2)
independent = {a + b: x + y for a, x in first.items() for b, y in first.items()}
verify(first, {(): ()}, [(0,)])
verify(second, first, [(0, 1)])
verify(independent, first, [(0,), (1,)])
words = list(product(alphabet, repeat=2))
left_fixed = sum(rotated(w, octant) == w for w in words)
right_fixed = sum(rotated(w, chair) == w for w in words)
flat = min(left_fixed, right_fixed) + min(len(words)-left_fixed, len(words)-right_fixed)
expect((len(first), len(second), len(independent), flat) == (61, 3901, 3721, 4081), '(len(first), len(second), len(independent), flat) == (61, 3901, 3721, 4081)')
print("single", len(first), "shared frame", len(second), "independent frames", len(independent), "leaves only", flat)


# ----------------------------------------------------------------
from fractions import Fraction
from math import gcd, isqrt

def dot(a, b):
    return sum(x*y for x, y in zip(a, b))

cols = [(1,0,0), (0,1,0), (0,0,1)]
for k in range(1, 26):
    for _ in range(3):
        cols = [tuple(x+y for x,y in zip(a,b)) for a,b in zip(cols,cols[1:]+cols[:1])]
    a, b, c = cols
    determinant = (a[0]*(b[1]*c[2]-b[2]*c[1])
                   -a[1]*(b[0]*c[2]-b[2]*c[0])
                   +a[2]*(b[0]*c[1]-b[1]*c[0]))
    expect(abs(determinant) == 8**k, 'abs(determinant) == 8**k')
    n = (64**k+2)//3
    for i in range(3):
        expect(dot(cols[i], cols[i]) == n, 'dot(cols[i], cols[i]) == n')
        expect(dot(cols[i], cols[(i+1)%3]) == n-1, 'dot(cols[i], cols[(i+1)%3]) == n-1')
    expect(n % 4 == 2 and Fraction((n-1)**2,n*n).denominator == n*n, 'n % 4 == 2 and Fraction((n-1)**2,n*n).denominator == n*n')
    if k <= 2:
        print(k, n, Fraction((n-1)**2,n*n))
expect(all(683 % p for p in range(2, isqrt(683)+1)), 'all(683 % p for p in range(2, isqrt(683)+1))')
for p in (1,3,5,11,3*5*11):
    expect(gcd(64,3*p) == 1, 'gcd(64,3*p) == 1')
    k = 1
    while pow(64,k,3*p) != 1:
        k += 1
    expect(((64**k+2)//3-1) % p == 0, '((64**k+2)//3-1) % p == 0')


# ----------------------------------------------------------------
from fractions import Fraction as F
for k in range(1,101):
    t=64**k
    gap=F(64*t-1,64*t+2)**2-F(t-1,t+2)**2
    expect(4<t*gap<6, '4<t*gap<6')
    expect(F(2,2**(6*k-1))<gap<F(2,2**(6*k-2)), 'F(2,2**(6*k-1))<gap<F(2,2**(6*k-2))')
    if k<=3: print(k,6*k-1)


# ----------------------------------------------------------------
from functools import cache
from math import lcm

@cache
def phi_plus(s):
    expect(s > 0 and s % 2, 's > 0 and s % 2')
    value = 2**s + 1
    for e in range(1, s):
        if s%e == 0:
            value, remainder = divmod(value, phi_plus(e))
            expect(remainder == 0, 'remainder == 0')
    return value

common = 1
seen = set()
for H in range(1, 101):
    q = 6*H-1
    common = lcm(common, (64**H+2)//3)
    seen.update(s for s in range(1,q+1) if q%s == 0)
    allowed = {s for s in range(1,q+1)
               if s%6 == 5 or (s%6 == 1 and 5*s <= q)}
    expect(seen == allowed, 'seen == allowed')
    product = 2
    for s in seen-{1}:
        product *= phi_plus(s)
    expect(product == common, 'product == common')
    if H in (1,2,10,50,100):
        print(H, len(seen), (common**2).bit_length())

# Values printed in the book.
expect((left_fixed, right_fixed) == (1, 16), 'two frames, shared rotation, endpoint only: 1 and 16 fixed words')
N = [(64**k+2)//3 for k in range(1, 3)]
expect(N == [22, 1366] and 1366 == 2*683, 'N_1 = 22 and N_2 = 1366 = 2 * 683')
running, bits = 1, {}
for H in range(1, 101):
    running = lcm(running, (64**H+2)//3)
    bits[H] = (running**2).bit_length()
expect((bits[10], bits[100]) == (604, 57337), 'binary lengths of D_10 and D_100 are 604 and 57337')
from math import pi, log
expect(abs(log(running**2, 2) - 1404*100**2/(25*pi**2)) < 100*log(200), 'at H = 100 the quadratic term 1404 H^2/(25 pi^2) is within H log(2H)')

finish()
