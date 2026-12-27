"""Replay for zero-address-clock-readouts.md (Section 30.6.3 of the book).

Six prime clocks read the zeros number 270 to 649 of the Riemann zeta function.  The program

  1. certifies the 2280 cosine signs with 176-bit ball arithmetic and forms the 64 address counts,
  2. checks the stored linear-programming certificates for the largest counts that the two empty
     addresses can carry under four gate readouts (zero-address-certificates.json),
  3. checks that two mountings of opposite parity recover every count for the signed spinor readout,
  4. classifies all address pairs for a coaxial input and derives the chord lengths and noise radii,
  5. checks the two-probe Hopf experiment and its count of 107 jointly blind neighbouring pairs,
  6. checks the torus formula for the limiting fraction of jointly blind pairs on 343 rational shifts.

Needs python-flint 0.9.0.  Run from the repository root:
    python3 experiments/quantum-geometry/ch30-s06-s10-notes/zero-address-clock-readouts.py
"""
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import log, prod
from pathlib import Path

from flint import acb, arb, ctx

CHECKS = 0
FAILURES = 0


def check(label, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


WORDS = range(64)
PRIMES = (2, 3, 5, 7, 11, 13)
ENDPOINTS = ((745, 144, 0, 0), (756, 65, 0, 0))
MODES = ("spinor", "projective", "Hopf-i", "Hopf-mixed")


def multiply(a, b):
    s, x, y, z = a
    t, u, v, w = b
    return (s*t-x*u-y*v-z*w, s*u+x*t+y*w-z*v, s*v-x*w+y*t+z*u, s*w+x*v-y*u+z*t)


def conjugate(a):
    return a[0], -a[1], -a[2], -a[3]


def gate(word, q):
    """Bit j = 1 means a minus sign; bits 0-2 give L, bits 3-5 give R; output L q conj(R)."""
    signs = [1-2*((word >> j) & 1) for j in range(6)]
    return multiply(multiply((1, *signs[:3]), q), conjugate((1, *signs[3:])))


def partition(endpoint, mode):
    cells = defaultdict(list)
    for word in WORDS:
        spin = gate(word, endpoint)
        if mode == "spinor":
            key = spin
        elif mode == "projective":
            key = min(spin, tuple(-v for v in spin))
        else:
            pole = (0, 1, 0, 0) if mode == "Hopf-i" else (0, 1, 2, 4)
            key = multiply(multiply(spin, pole), conjugate(spin))
        cells[key].append(word)
    return list(cells.values())


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


# ---------------------------------------------------------------- 1. zero addresses
ctx.prec = 176
LOGS = [arb(p).log() for p in PRIMES]
ORDINATES = [z.imag for z in acb.zeta_zeros(270, 380)]
RAW = []
for g in ORDINATES:
    cosines = [(g*ell).cos() for ell in LOGS]
    assert all(x > 0 or x < 0 for x in cosines), "undecided cosine sign"
    RAW.append(sum(int(x < 0) << j for j, x in enumerate(cosines)))
COUNTS = [RAW.count(w) for w in WORDS]
check("380 zeros, 2280 cosine signs decided", (len(RAW), 6*len(RAW)), (380, 2280))
check("empty addresses are exactly 0 and 1", [w for w in WORDS if COUNTS[w] == 0], [0, 1])

# ---------------------------------------------------------------- 2. LP certificates
data = json.loads((Path(__file__).with_name("zero-address-certificates.json")).read_text())
check("stored counts equal the recomputed counts", data["counts"], COUNTS)
expected_max = {"spinor": (0, 0, 0), "projective": (4, 7, 11), "Hopf-i": (12, 22, 34), "Hopf-mixed": (4, 7, 11)}
found = defaultdict(list)
for cert in data["certificates"]:
    endpoint = ENDPOINTS[cert["endpoint"]]
    cells = partition(endpoint, cert["mode"])
    table = cert["table"]
    dual = {int(m): F(v) for m, v in cert["dual"].items()}
    weights = [int(w in cert["target"]) for w in WORDS]
    ok = all(isinstance(t, int) and t >= 0 for t in table)
    # The table reproduces every histogram under every shift.
    ok &= all(sum(table[w ^ v] for w in cell) == sum(COUNTS[w ^ v] for w in cell)
              for v in WORDS for cell in cells)
    # The dual uses only visible Walsh rows, i.e. masks seen by some cell.
    character = {m: [(-1)**((m & w).bit_count()) for w in WORDS] for m in WORDS}
    visible = {m for m in WORDS if any(sum(character[m][w] for w in cell) for cell in cells)}
    ok &= set(dual) <= visible
    # Dual feasibility: sum_m y_m chi_m(w) >= weight(w) for every address w.
    ok &= all(sum(y*character[m][w] for m, y in dual.items()) >= weights[w] for w in WORDS)
    bound = sum(y*dot(character[m], COUNTS) for m, y in dual.items())
    ok &= bound == dot(table, weights) == cert["maximum"]
    check("certificate %s %s target %s: maximum %d" % (endpoint[:2], cert["mode"], cert["target"], cert["maximum"]),
          ok, True)
    found[cert["endpoint"], cert["mode"]].append(cert["maximum"])
for e, mode in product(range(2), MODES):
    check("maxima for endpoint %d, %s" % (e, mode), tuple(found[e, mode]), expected_max[mode])


# ---------------------------------------------------------------- 3. two mountings
def parity(w):
    return (w & 9).bit_count() % 2


for q in ENDPOINTS:
    cells = partition(q, "spinor")
    label = {w: n for n, cell in enumerate(cells) for w in cell}
    check("%s: 32 single and 16 double outputs" % (q[:2],),
          sorted(Counter(map(len, cells)).items()), [(1, 32), (2, 16)])
    check("%s: address w is alone exactly when h(w)=1" % (q[:2],),
          all((len(cells[label[w]]) == 1) == (parity(w) == 1) for w in WORDS), True)
    check("%s: partners differ by 27, 29, 43 or 45" % (q[:2],),
          {c[0] ^ c[1] for c in cells if len(c) == 2}, {27, 29, 43, 45})
    good = sum(all(any(len(cells[label[w ^ v]]) == 1 for v in (a, b)) for w in WORDS)
               for a, b in combinations(WORDS, 2))
    check("%s: pairs of offsets that isolate every address" % (q[:2],), good, 1024)
    check("%s: these are the pairs with h(a) != h(b)" % (q[:2],),
          all(all(any(len(cells[label[w ^ v]]) == 1 for v in (a, b)) for w in WORDS) == (parity(a) != parity(b))
              for a, b in combinations(WORDS, 2)), True)

# ---------------------------------------------------------------- 4. coaxial chords
A = [gate(w, (1, 0, 0, 0)) for w in WORDS]
B = [gate(w, (0, 1, 0, 0)) for w in WORDS]
special, shapes = Counter(), Counter()
for x, y in combinations(WORDS, 2):
    a = [u-v for u, v in zip(A[x], A[y])]
    b = [u-v for u, v in zip(B[x], B[y])]
    if not any(b):
        special["infinite" if any(a) else "always"] += 1
    else:
        roots = {-F(i, j) for i, j in zip(a, b) if j}
        if len(roots) == 1:
            value = roots.pop()
            if all(i+value*j == 0 for i, j in zip(a, b)):
                special[str(value)] += 1
    shapes[dot(a, a), 2*dot(a, b), dot(b, b)] += 1
check("coincidences: 16 always, else only at slopes 0, 1, -1, infinity",
      dict(special), {"always": 16, "infinite": 72, "-1": 72, "0": 72, "1": 72})
del shapes[0, 0, 0]
check("24 nonzero squared-chord forms", len(shapes), 24)


def nonnegative(a, b, c):
    """a + b x + c x^2 >= 0 on [0, 1]."""
    if min(a, a+b+c) < 0:
        return False
    if c > 0 and 0 < -b < 2*c:
        return 4*a*c >= b*b
    return True


# With x = tan(theta), 16(1+x^2) |chord|^2 = a + b x + c x^2.  The two lower envelopes are
# 32 x^2 (chord sqrt2 sin theta) and 16 (1-x)^2 (chord cos theta - sin theta).
check("every form dominates 32x^2 or 16(1-x)^2 on [0,1]",
      all(nonnegative(a, b, c-32) or nonnegative(a-16, b+32, c-16) for a, b, c in shapes), True)
check("each envelope form is attained by 40 pairs", (shapes[0, 0, 32], shapes[16, -32, 16]), (40, 40))
for (a, b), radius in (((745, 144), "0.134192"), ((756, 65), "0.060573")):
    d2 = min(F(aa*a*a+ab*a*b+bb*b*b, 16*(a*a+b*b)) for aa, ab, bb in shapes)
    check("(%d,%d): squared minimum chord 2 sin^2(theta)" % (a, b), d2, F(2*b*b, a*a+b*b))
    check("(%d,%d): noise radius d/2" % (a, b), "%.6f" % ((float(d2)**0.5)/2), radius)
# sqrt2 sin(theta) = cos(theta) - sin(theta) exactly at tan(theta) = sqrt2 - 1, i.e. theta = pi/8.
check("envelopes cross at tan(theta)^2 + 2 tan(theta) - 1 = 0", (2**0.5-1)**2+2*(2**0.5-1)-1 < 1e-15, True)

# ---------------------------------------------------------------- 5. two Hopf probes
I_, J_ = (0, 1, 0, 0), (0, 0, 1, 0)


def observation(w, endpoint, pole):
    a, b, *_ = endpoint
    q = gate(w, (a, 0, 0, b))      # common rotation axis moved to k
    return multiply(multiply(q, pole), conjugate(q))


blind_i = {}
ok = True
for w in WORDS:
    blind = [observation(w, ENDPOINTS[0], p) == observation(w, ENDPOINTS[1], p) for p in (I_, J_)]
    ok &= sum(blind) == 1
    ok &= blind[0] == ((w >> 3).bit_count() % 2 == 0)
    blind_i[w] = blind[0]
check("each address: exactly one probe is blind, the i probe at even right parity", ok, True)
# The chord between the two route outputs for a perpendicular probe: 2 sin|theta1-theta2| = 38/181.
check("relative spin: (756+65i)(745-144i) = 3181(180-19i)",
      (756*745+65*144, 65*745-756*144), (3181*180, -3181*19))
chords = set()
for w in WORDS:
    for p in (I_, J_):
        u, v = observation(w, ENDPOINTS[0], p), observation(w, ENDPOINTS[1], p)
        if u != v:
            chords.add(F(sum((x-y)**2 for x, y in zip(u, v)), (16*575761)**2))
check("every distinguishing probe sees squared chord (38/181)^2", chords, {F(38, 181)**2})
bits = [blind_i[w] for w in RAW]
check("i blind 191 times, j blind 189 times", (sum(bits), len(bits)-sum(bits)), (191, 189))
both = [t for t in range(379) if bits[t] and not bits[t+1]]
check("neighbouring pairs, i then j, both blind", len(both), 107)
check("first such pair: zeros 272, 273 at addresses 29, 17", (both[0]+270, RAW[both[0]], RAW[both[0]+1]), (272, 29, 17))
B_bit = [sum(int((g*arb(p).log()).cos() < 0) for p in (7, 11, 13)) % 2 for g in ORDINATES]
check("i probe blind exactly when B_j = 0", all(bits[t] == (B_bit[t] == 0) for t in range(380)), True)


# ---------------------------------------------------------------- 6. torus formula
def sign(t):
    return 1 if F(1, 4) <= t % 1 < F(3, 4) else 0


def states(a):
    cuts = sorted({F(0), F(1), F(1, 4), F(3, 4), (F(1, 4)-a) % 1, (F(3, 4)-a) % 1})
    return [(r-l, sign((l+r)/2), sign((l+r)/2+a)) for l, r in zip(cuts, cuts[1:])]


def distance(t):
    return min(t % 1, (-t) % 1)


shifts = [F(0), F(1, 11), F(1, 4), F(3, 7), F(1, 2), F(3, 4), F(8, 9)]
ok = True
for triple in product(shifts, repeat=3):
    exact = sum(prod(c[0] for c in sample) for sample in product(*(states(a) for a in triple))
                if sum(c[1] for c in sample) % 2 == 0 and sum(c[2] for c in sample) % 2 == 1)
    ok &= exact == (1-prod(1-4*distance(s) for s in triple))/4
check("torus formula on 343 rational shift triples", ok, True)
lam = 1/(4*log(7))
value = (1-prod(1-4*distance(lam*log(p)) for p in (7, 11, 13)))/4
check("lambda = 1/(4 log 7) gives 1/4", abs(value-0.25) < 1e-12, True)

print("FAIL %d of %d checks" % (FAILURES, CHECKS) if FAILURES else "PASS %d checks" % CHECKS)
sys.exit(1 if FAILURES else 0)
