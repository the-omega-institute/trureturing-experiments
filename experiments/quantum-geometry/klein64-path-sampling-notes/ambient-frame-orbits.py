"""Finite replay for ambient-frame-orbits.md.

H is the group of the 24 unit Hurwitz quaternions.  T(a, b) is q -> a q b^-1 and C is conjugation.
G consists of all T(a, b) and T(a, b) C.  K is the group of all orthogonal maps that preserve H.
A gate pair is (A, B) with A = T(a, b) C, B = T(u, v) and A B A^-1 = B^-1, exactly or up to sign.

Quaternions are stored as doubled integer coordinates, maps as permutations of H.  Standard library only.

Run:
    python3 experiments/quantum-geometry/klein64-path-sampling-notes/ambient-frame-orbits.py
"""

import sys
from collections import Counter
from itertools import permutations, product


CHECKS = 0


def check(label, condition):
    """Count one check, print it and stop with a non-zero exit status if it fails."""
    global CHECKS
    CHECKS += 1
    if not condition:
        print("FAIL " + label)
        sys.exit(1)
    print("ok   " + label)


def times(p, q):
    a, b, c, d = p
    w, x, y, z = q
    out = (a * w - b * x - c * y - d * z, a * x + b * w + c * z - d * y,
           a * y - b * z + c * w + d * x, a * z + b * y - c * x + d * w)
    return tuple(v // 2 for v in out)


UNITS = ([tuple(2 * s * (i == j) for j in range(4)) for i in range(4) for s in (1, -1)]
         + list(product((1, -1), repeat=4)))
AT = {q: i for i, q in enumerate(UNITS)}
N = range(24)
MUL = [[AT[times(p, q)] for q in UNITS] for p in UNITS]
CONJ = tuple(AT[(q[0], -q[1], -q[2], -q[3])] for q in UNITS)
NEG = tuple(AT[tuple(-v for v in q)] for q in UNITS)
ONE = AT[(2, 0, 0, 0)]
check("H has 24 elements and is closed under multiplication", len(AT) == 24 and all(MUL[i][CONJ[i]] == ONE for i in N))


def gate(a, b):
    return tuple(MUL[MUL[a][q]][CONJ[b]] for q in N)


def after(f, g):
    """The map q -> f(g(q))."""
    return tuple(f[x] for x in g)


def inverse(f):
    out = [0] * 24
    for i, x in enumerate(f):
        out[x] = i
    return tuple(out)


GATES = {gate(a, b) for a in N for b in N}
THROATS = {after(g, CONJ) for g in GATES}
G = GATES | THROATS
check("there are 288 gates and |G| = 576", len(GATES) == 288 and len(THROATS) == 288 and len(G) == 576)

# Every orthogonal map preserving H is a left multiplication after a map that fixes 1.
STABILISER = set()
for perm in permutations(range(1, 4)):
    for signs in product((1, -1), repeat=3):
        STABILISER.add(tuple(AT[(q[0],) + tuple(s * q[p] for s, p in zip(signs, perm))] for q in UNITS))
LEFT = [tuple(MUL[a][q] for q in N) for a in N]
K = {after(l, s) for l in LEFT for s in STABILISER}


def dot(i, j):
    return sum(x * y for x, y in zip(UNITS[i], UNITS[j]))


check("48 signed permutations fix 1, and |K| = 24 * 48 = 1152", len(STABILISER) == 48 and len(K) == 1152)
check("every element of K preserves inner products", all(dot(g[i], g[j]) == dot(i, j) for g in K for i in N for j in N))
# An orthogonal map preserving H and fixing 1 is determined by the images of i, j, k.
axes = [AT[q] for q in ((0, 2, 0, 0), (0, 0, 2, 0), (0, 0, 0, 2))]
triples = [t for t in permutations([i for i in N if dot(i, ONE) == 0], 3)
           if all(dot(x, y) == 0 for x, y in ((t[0], t[1]), (t[0], t[2]), (t[1], t[2])))]
check("the 48 orthogonal triples of vertices perpendicular to 1 are all reached",
      len(triples) == 48 and {tuple(s[x] for x in axes) for s in STABILISER} == set(triples))

# The character det(g) sgn(pi(g)), where pi permutes the three cosets of Q8.
Q8 = frozenset(i for i in N if any(abs(v) == 2 for v in UNITS[i]))
COSETS = sorted({frozenset(MUL[h][q] for q in Q8) for h in N}, key=sorted)


def determinant(g):
    M = [UNITS[g[AT[tuple(2 * (i == j) for j in range(4))]]] for i in range(4)]
    total = 0
    for p in permutations(range(4)):
        sign = (-1) ** sum(p[i] > p[j] for i in range(4) for j in range(i + 1, 4))
        term = sign
        for i in range(4):
            term *= M[i][p[i]]
        total += term
    return total // 16


def coset_sign(g):
    p = [COSETS.index(frozenset(g[x] for x in c)) for c in COSETS]
    return (-1) ** sum(p[i] > p[j] for i in range(3) for j in range(i + 1, 3))


check("Q8 has 3 cosets", len(Q8) == 8 and len(COSETS) == 3)
check("G is the kernel of det(g) sgn(pi(g)) on K, and the kernel has 576 elements",
      {g for g in K if determinant(g) * coset_sign(g) == 1} == G)
SWAP = tuple(AT[(q[0], q[2], q[1], q[3])] for q in UNITS)
check("R(w,x,y,z) = (w,y,x,z) has order 2, lies in K outside G, and K = G u GR",
      after(SWAP, SWAP) == tuple(N) and SWAP not in G and K == G | {after(g, SWAP) for g in G})
check("K normalises G", all(after(after(k, g), inverse(k)) in G for k in (SWAP, LEFT[-1], CONJ) for g in G))


def reflection(n):
    out = []
    for q in N:
        t = dot(q, n)                             # four times the inner product
        out.append(tuple(4 * x - 2 * t * y for x, y in zip(UNITS[q], UNITS[n])))
    return tuple(AT[tuple(v // 4 for v in w)] if all(v % 4 == 0 for v in w) and tuple(v // 4 for v in w) in AT else -1
                 for w in out)


mirrors = {reflection(n) for n in N}
minus_one = tuple(NEG)
in_G = [g for g in G if determinant(g) == -1 and after(g, g) == tuple(N)
        and sum(UNITS[g[AT[tuple(2 * (i == j) for j in range(4))]]][i] for i in range(4)) == 4]
check("the hyperplane reflections in G are the 12 with normals in H", len(mirrors) == 12 and set(in_G) == mirrors)

# Gate pairs --------------------------------------------------------------------------


def orbits(items, generators, act):
    left, out = set(items), []
    while left:
        start = left.pop()
        orbit, queue = {start}, [start]
        while queue:
            item = queue.pop()
            for g in generators:
                image = act(g, item)
                if image not in orbit:
                    orbit.add(image)
                    queue.append(image)
        left -= orbit
        out.append(orbit)
    return out


def conjugate(g, pair):
    k, back = g
    return tuple(after(after(k, x), back) for x in pair)


def line(f):
    return min(f, after(minus_one, f))


def projective(pair):
    return tuple(line(x) for x in pair)


signed = {(A, B) for A in THROATS for B in GATES if after(A, B) == after(inverse(B), A)}
upto = {projective((A, B)) for A in THROATS for B in GATES
        if line(after(A, B)) == line(after(inverse(B), A))}
check("2016 exact gate pairs and 576 pairs up to sign", len(signed) == 2016 and len(upto) == 576)
PLUS = [k for k in K if determinant(k) == 1]


def generate(target):
    """A small generating set of the group target."""
    chosen, group = [], {tuple(N)}
    for g in sorted(target):
        if g not in group:
            chosen.append(g)
            queue = list(group)
            group = set(group)
            while queue:
                x = queue.pop()
                for h in chosen:
                    y = after(h, x)
                    if y not in group:
                        group.add(y)
                        queue.append(y)
    assert group == set(target)
    return [(g, inverse(g)) for g in chosen]


for name, group, expect_signed, expect_projective, fibres in (
        ("orientation preserving", PLUS, 28, 9, {0: 1, 2: 2, 4: 6}),
        ("all", K, 24, 8, {0: 1, 2: 2, 4: 5})):
    gens = generate(group)
    small = orbits(signed, gens, conjugate)
    large = orbits(upto, gens, lambda g, p: projective(conjugate(g, p)))
    check("%s ambient frames (%d): %d signed and %d projective orbits"
          % (name, len(group), expect_signed, expect_projective),
          len(small) == expect_signed and len(large) == expect_projective)
    where = {p: i for i, orbit in enumerate(large) for p in orbit}
    lifts = Counter(where[projective(next(iter(orbit)))] for orbit in small)
    check("%s ambient frames: %s" % (name, ", ".join("%d classes with %d lifts" % (v, k) for k, v in fibres.items())),
          Counter(lifts[i] for i in range(len(large))) == fibres)

print("PASS %d checks" % CHECKS)
