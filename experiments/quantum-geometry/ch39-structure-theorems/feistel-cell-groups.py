"""Finite replay for feistel-cell-groups.md.

A state of the cell is (p, n) in F_2^m x F_2^m, coded as the integer p + 2^m n, so that bit k is
p_k and bit m + k is n_k (for m = 3 this is the book's h = p_3 + 8 n_3).  A gate word u is a
tuple of m digits in {0, 1, 2, 3}; the digits are read as F_4 = {0, 1, w, w^2} with 2 = w and
3 = w^2, so that digit addition is XOR.  Phi_u(p, n) = (n, p + F(n, u)) with
F(n, u)_k = f_{u_k}(n_{k+1}, n_{k+2}), f_0 = 0, f_1 = 1, f_2(a, b) = a, f_3(a, b) = 1 + ab.

Group orders are certified as follows.  A seeded randomised Schreier-Sims run returns a number
that is at most the order, because every stored element is a product of the generators.  An
explicit containment check of the generators gives an upper bound.  When both equal the stated
order, the order is proved.  Everything else is an exhaustive check on the stated range.

  Part 0  conventions, evenness, the book's 12-bit cell
  Part 1  Theorem A (a), (b): the affine group of the cell for m = 2, 3, 4
  Part 2  Theorem A: every wiring digraph on 2 and 3 axes
  Part 3  Theorem B: the alternating group for m = 2, 3, 4, and the identities used in its proof
  Part 4  Theorem C: the closed cell, exact order for m = 2 and the ingredients of the proof
  Part 5  Theorem D: <E_1, E_S> and its translated variant

Standard library only, no input, fixed random seeds.

Run:
    python3 experiments/quantum-geometry/ch39-structure-theorems/feistel-cell-groups.py
"""

import itertools
import math
import random
import sys
from functools import reduce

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


# ---------------------------------------------------------------------------
# Permutations: lists of images.  mul(a, b) is "a after b".
# ---------------------------------------------------------------------------

def mul(*fs):
    r = fs[-1]
    for f in reversed(fs[:-1]):
        r = [f[x] for x in r]
    return r


def inverse(a):
    r = [0] * len(a)
    for i, x in enumerate(a):
        r[x] = i
    return r


def parity(a):
    seen = [False] * len(a)
    par = 0
    for i in range(len(a)):
        if not seen[i]:
            j, length = i, 0
            while not seen[j]:
                seen[j] = True
                j = a[j]
                length += 1
            par ^= (length - 1) & 1
    return par


def cycle_lengths(a):
    seen = [False] * len(a)
    out = []
    for i in range(len(a)):
        if not seen[i]:
            j, length = i, 0
            while not seen[j]:
                seen[j] = True
                j = a[j]
                length += 1
            out.append(length)
    return sorted(out)


def orbit_sizes(gens, n):
    seen = [False] * n
    out = []
    for x in range(n):
        if not seen[x]:
            seen[x] = True
            stack, size = [x], 0
            while stack:
                y = stack.pop()
                size += 1
                for g in gens:
                    z = g[y]
                    if not seen[z]:
                        seen[z] = True
                        stack.append(z)
            out.append(size)
    return sorted(out)


def order_lower_bound(gens, target, seed=1, patience=200):
    """Seeded random Schreier-Sims; the returned number never exceeds the order of <gens>.

    An element stored at level k is a product of the generators and fixes the first k base
    points, so the product of the orbit lengths is at most the order.  The run stops as soon as
    this product reaches target, or when patience random elements in a row bring nothing new; then
    the product is most likely the order itself, and a wrong target makes the check fail quickly."""
    rng = random.Random(seed)
    n = len(gens[0])
    ident = list(range(n))
    pool = [list(g) for g in gens]
    while len(pool) < 10:
        pool.append(list(gens[rng.randrange(len(gens))]))
    acc = [ident]

    def rand():
        i, j = rng.sample(range(len(pool)), 2)
        g = pool[j] if rng.random() < 0.5 else inverse(pool[j])
        pool[i] = [g[x] for x in pool[i]] if rng.random() < 0.5 else [pool[i][x] for x in g]
        acc[0] = [pool[i][x] for x in acc[0]]
        return acc[0]

    for _ in range(50):
        rand()
    base, strong, trans, tinv = [], [], [], []

    def extend(k, s):
        t, ti, gl = trans[k], tinv[k], strong[k]
        queue = []
        for x, u in list(t.items()):
            y = s[x]
            if y not in t:
                v = [s[z] for z in u]
                t[y], ti[y] = v, inverse(v)
                queue.append(y)
        while queue:
            x = queue.pop()
            u = t[x]
            for g in gl:
                y = g[x]
                if y not in t:
                    v = [g[z] for z in u]
                    t[y], ti[y] = v, inverse(v)
                    queue.append(y)

    def bound():
        return reduce(lambda r, t: r * len(t), trans, 1)

    idle = 0
    while bound() < target and idle < patience:
        h = rand()
        lev = 0
        while lev < len(base):
            u = tinv[lev].get(h[base[lev]])
            if u is None:
                break
            h = [u[x] for x in h]
            lev += 1
        if h == ident:
            idle += 1
            continue
        idle = 0
        if lev == len(base):
            b = next(i for i in range(n) if h[i] != i)
            base.append(b)
            strong.append([])
            trans.append({b: ident})
            tinv.append({b: ident})
        for k in range(lev + 1):
            strong[k].append(h)
            extend(k, h)
    return bound()


def closure(gens):
    start = tuple(range(len(gens[0])))
    seen = {start}
    stack = [start]
    while stack:
        a = stack.pop()
        for g in gens:
            b = tuple(g[x] for x in a)
            if b not in seen:
                seen.add(b)
                stack.append(b)
    return seen


def gl_order(n, q=2):
    r = 1
    for i in range(n):
        r *= q ** n - q ** i
    return r


def is_affine(g, nbits):
    """Return (True, images of the unit vectors under the linear part) or (False, None)."""
    g0 = g[0]
    lin = [g[1 << i] ^ g0 for i in range(nbits)]
    for x in range(1 << nbits):
        y = g0
        for i in range(nbits):
            if x >> i & 1:
                y ^= lin[i]
        if y != g[x]:
            return False, None
    return True, lin


# ---------------------------------------------------------------------------
# The cell.
# ---------------------------------------------------------------------------

MUL4 = [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]]
INV4 = [0, 1, 3, 2]
ROT = [1, 3, 2, 0]                      # R(x) = w x + 1: 0 -> 1 -> 3 -> 0, 2 fixed


def fdig(d, a, b):
    return (0, 1, a, 1 ^ (a & b))[d]


def F(m, n, u):
    r = 0
    for k in range(m):
        r |= fdig(u[k], n >> ((k + 1) % m) & 1, n >> ((k + 2) % m) & 1) << k
    return r


def words(m, digits):
    return list(itertools.product(digits, repeat=m))


def single_digit_words(m, digits):
    out = [(0,) * m]
    for k in range(m):
        for d in digits:
            if d:
                out.append(tuple(d if i == k else 0 for i in range(m)))
    return out


PHI = {}


def phi(m, u):
    if (m, u) not in PHI:
        M = 1 << m
        out = [0] * (M * M)
        for n in range(M):
            f = F(m, n, u)
            for p in range(M):
                out[p + M * n] = n + M * (p ^ f)
        PHI[m, u] = out
    return PHI[m, u]


def uidx(u):
    return sum(d << (2 * k) for k, d in enumerate(u))


def udig(i, m):
    return tuple(i >> (2 * k) & 3 for k in range(m))


def vmul(lam, u):
    return tuple(MUL4[lam][a] for a in u)


def vadd(u, v):
    return tuple(a ^ b for a, b in zip(u, v))


# ===========================================================================
print("--- Part 0. conventions, evenness, the book's cell")

check("R(x) = w x + 1 on F_4 is the digit map 0 -> 1 -> 3 -> 0, 2 -> 2",
      [MUL4[2][x] ^ 1 for x in range(4)], ROT)
check("digit addition is XOR and 1 + w = w^2: MUL4 is the multiplication of F_4 = F_2[w]/(w^2+w+1)",
      all(MUL4[a][b ^ c] == MUL4[a][b] ^ MUL4[a][c] for a in range(4) for b in range(4) for c in range(4))
      and MUL4[2][2] == 2 ^ 1 and all(MUL4[a][INV4[a]] == 1 for a in (1, 2, 3)), True)
for m in (1, 2, 3, 4):
    gens = [phi(m, u) for u in words(m, range(4))]
    if m == 1:
        check("m = 1: two of the four Phi_u are odd permutations", sum(parity(g) for g in gens), 2)
    else:
        check("m = %d: all %d maps Phi_u are even permutations of the %d states" % (m, len(gens), 4 ** m),
              sum(parity(g) for g in gens), 0)

# The book's cell (section 38.53) for m = 3: h = p + 8 n + 64 u with u = sum 4^k u_k.
S3 = [((n >> 1) | ((n & 1) << 2)) for n in range(8)]          # (S n)_k = n_{k+1}
T = [0] * 64
for p in range(8):
    for n in range(8):
        T[p + 8 * n] = n + 8 * (p ^ S3[n])
check("m = 3: F(n, (2,2,2)) = S n, so Phi_(2,2,2) is the map T(p, n) = (n, p + S n) of (39.20.2)",
      phi(3, (2, 2, 2)), T)
orbit, x = [], 0 + 8 * 1
for _ in range(16):
    orbit.append((x & 7, x >> 3))
    x = T[x]
check("m = 3: the orbit of (p, n) = (0, 1) under T is the 15-step list printed in (39.20.2)", orbit,
      [(0, 1), (1, 4), (4, 3), (3, 1), (1, 7), (7, 6), (6, 4), (4, 4), (4, 6), (6, 7), (7, 1), (1, 3),
       (3, 4), (4, 1), (1, 0), (0, 1)])
check("m = 3: cycle lengths of T on the 64 states: one 1, one 3, three 5, three 15", cycle_lengths(T),
      [1, 3, 5, 5, 5, 15, 15, 15])
r42 = [uidx(tuple(ROT[d] for d in udig(u, 3))) for u in range(64)]
check("m = 3: R_42 of (38.53.3) fixes only 42 and has order 3",
      ([u for u in range(64) if r42[u] == u], mul(r42, r42, r42) == list(range(64))), ([42], True))
E1 = [0] * 64
for p in range(8):
    for n in range(8):
        E1[p + 8 * n] = n + 8 * (p ^ n)
tau = [x ^ (7 << 3) for x in range(64)]                     # n -> n + (1, 1, 1)
E1t = mul(tau, E1, tau)
ident6 = [sum(((u >> (2 * k) & 1) << k) | ((u >> (2 * k + 1) & 1) << (3 + k)) for k in range(3)) for u in range(64)]
check("m = 3: reading the digit u_k as p_k + 2 n_k turns R_42 into tau E_1 tau^-1, (p, n) -> (n + 1, p + n)",
      all(ident6[r42[u]] == E1t[ident6[u]] for u in range(64)), True)

# ===========================================================================
print("--- Part 1. Theorem A (a), (b): A_m = <Phi_u : u in {0,1,2}^m>")

for m in (2, 3, 4):
    nb = 2 * m
    allw = [phi(m, u) for u in words(m, (0, 1, 2))]
    aff = [is_affine(g, nb) for g in allw]
    check("m = %d: all %d generators of A_m are affine" % (m, len(allw)), all(a for a, _ in aff), True)
    if m % 2:
        target = 2 ** nb * gl_order(nb)
        name = "|AGL_%d(2)|" % nb
    else:
        V1 = [k for k in range(0, m, 2)] + [m + k for k in range(1, m, 2)]     # p_even, n_odd
        V2 = [k for k in range(1, m, 2)] + [m + k for k in range(0, m, 2)]     # p_odd, n_even
        m1, m2 = sum(1 << i for i in V1), sum(1 << i for i in V2)
        ok = True
        for _, lin in aff:
            i1, i2 = [lin[i] for i in V1], [lin[i] for i in V2]
            keep = all(x & ~m1 == 0 for x in i1) and all(x & ~m2 == 0 for x in i2)
            swap = all(x & ~m2 == 0 for x in i1) and all(x & ~m1 == 0 for x in i2)
            ok = ok and (keep or swap)
        check("m = %d: the linear parts preserve or swap <p_even, n_odd> and <p_odd, n_even>" % m, ok, True)
        target = 2 * (2 ** m * gl_order(m)) ** 2
        name = "2 (2^%d |GL_%d(2)|)^2" % (m, m)
    sub = [phi(m, u) for u in single_digit_words(m, (1, 2))]
    check("m = %d: |A_m| = %s = %d, already for the %d words with at most one nonzero digit" % (m, name, target, len(sub)),
          order_lower_bound(sub, target, seed=m), target)
check("|A_2| = 1152", 2 * (4 * gl_order(2)) ** 2, 1152)

# ===========================================================================
print("--- Part 2. Theorem A: wiring digraphs on 2 and 3 axes, loops allowed")


def reach(adj, s):
    seen, stack = {s}, [s]
    while stack:
        x = stack.pop()
        for y in adj[x]:
            if y not in seen:
                seen.add(y)
                stack.append(y)
    return seen


def period(m, arcs):
    adj = {i: [j for (k, j) in arcs if k == i] for i in range(m)}
    lev, queue = {0: 0}, [0]
    while queue:
        x = queue.pop(0)
        for y in adj[x]:
            if y not in lev:
                lev[y] = lev[x] + 1
                queue.append(y)
    g = 0
    for (k, j) in arcs:
        g = math.gcd(g, lev[k] + 1 - lev[j])
    return g


def digraph_words(m, arcs):
    """all words: axis k chooses F_k in {0, 1, n_j : (k, j) in arcs}"""
    M = 1 << m
    choices = [[("0",), ("1",)] + [("n", j) for (kk, j) in arcs if kk == k] for k in range(m)]
    gens = []
    for word in itertools.product(*choices):
        out = [0] * (M * M)
        for n in range(M):
            f = 0
            for k, c in enumerate(word):
                if c[0] == "1" or (c[0] == "n" and n >> c[1] & 1):
                    f |= 1 << k
            for p in range(M):
                out[p + M * n] = n + M * (p ^ f)
        gens.append(out)
    return gens


counts = {}
ok_comb = ok_order = ok_proper = True
for m in (2, 3):
    nb = 2 * m
    allarcs = [(k, j) for k in range(m) for j in range(m)]
    for mask in range(1 << len(allarcs)):
        arcs = [a for i, a in enumerate(allarcs) if mask >> i & 1]
        # coordinate digraph: p_j -> n_k and n_j -> p_k for every arc (k, j); bit i is p_i, bit m+i is n_i
        cadj = {v: [] for v in range(nb)}
        for k, j in arcs:
            cadj[j].append(m + k)
            cadj[m + j].append(k)
        R = {v: reach(cadj, v) for v in range(nb)}
        comps = {frozenset(w for w in range(nb) if v in R[w] and w in R[v]) for v in range(nb)}
        dadj = {i: [j for (k, j) in arcs if k == i] for i in range(m)}
        strong = all(len(reach(dadj, i)) == m for i in range(m))
        per = period(m, arcs) if strong else None
        ok_comb &= (len(comps) == 1) == (strong and per % 2 == 1)
        if strong and per % 2 == 0:
            ok_comb &= len(comps) == 2
        gens = digraph_words(m, arcs)
        lins = [is_affine(g, nb) for g in gens]
        ok_order &= all(a for a, _ in lins)
        if len(comps) == 1:
            t = 2 ** nb * gl_order(nb)
            ok_order &= order_lower_bound(gens, t, seed=mask) == t
            key = "AGL"
        elif strong:
            W1, W2 = sorted(comps, key=min)
            m1, m2 = sum(1 << i for i in W1), sum(1 << i for i in W2)
            for _, lin in lins:
                i1, i2 = [lin[i] for i in W1], [lin[i] for i in W2]
                keep = all(x & ~m1 == 0 for x in i1) and all(x & ~m2 == 0 for x in i2)
                swap = all(x & ~m2 == 0 for x in i1) and all(x & ~m1 == 0 for x in i2)
                ok_order &= keep or swap
            t = 2 * (2 ** m * gl_order(m)) ** 2
            ok_order &= order_lower_bound(gens, t, seed=mask) == t
            key = "wreath"
        else:
            # the linear parts permute the coordinate subspaces V_Z, Z successor-closed of a fixed size
            v0 = next(v for v in range(nb) if len(R[v]) < nb)
            size = len(R[v0])
            closed = [frozenset(Z) for Z in itertools.combinations(range(nb), size)
                      if all(b in Z for a in Z for b in cadj[a])]
            closedset = set(closed)
            ok_proper &= 0 < size < nb and frozenset(R[v0]) in closedset
            for _, lin in lins:
                for Z in closed:
                    span = 0
                    for i in Z:
                        span |= lin[i]
                    Zp = frozenset(i for i in range(nb) if span >> i & 1)
                    ok_proper &= len(Zp) == size and Zp in closedset
            key = "proper"
        counts[m, key] = counts.get((m, key), 0) + 1
check("Lemma 6, m = 2, 3: the coordinate digraph is strongly connected iff D is strongly connected of odd period, "
      "and has two components for even period (all 16 + 512 digraphs)", ok_comb, True)
check("Theorem A, m = 2, 3: exact orders |AGL_2m(2)| and 2 (2^m |GL_m(2)|)^2 in the predicted cases", ok_order, True)
check("Theorem A, m = 2, 3: in the other cases the linear parts permute the coordinate subspaces V_Z, Z successor-closed",
      ok_proper, True)
check("Theorem A: numbers of digraphs per case (m, case)", sorted(counts.items()),
      [((2, "AGL"), 3), ((2, "proper"), 12), ((2, "wreath"), 1),
       ((3, "AGL"), 141), ((3, "proper"), 368), ((3, "wreath"), 3)])

# ===========================================================================
print("--- Part 3. Theorem B: G_m = <Phi_u : u in {0,1,2,3}^m> = Alt(4^m)")

for m in (2, 3, 4):
    sub = [phi(m, u) for u in single_digit_words(m, (1, 2))] + [phi(m, (3,) + (0,) * (m - 1))]
    target = math.factorial(4 ** m) // 2
    check("m = %d: the %d words with one digit 1 or 2 or none, and the single word (3, 0, ..., 0), generate a group "
          "of order (4^m)!/2" % (m, len(sub) - 1), order_lower_bound(sub, target, seed=10 + m) == target, True)


def _shear_n(m, G):
    """(p, n) -> (p, n + G[p])"""
    M = 1 << m
    out = [0] * (M * M)
    for p in range(M):
        for n in range(M):
            out[p + M * n] = p + M * (n ^ G[p])
    return out


for m in (2, 3, 4):
    M = 1 << m
    sigma = phi(m, (0,) * m)
    ok = True
    for k in range(m):
        ek = tuple(1 if i == k else 0 for i in range(m))
        tvec = [x ^ (1 << (m + k)) for x in range(M * M)]          # translation by (0, e_k)
        toff = mul(tvec, phi(m, vmul(3, ek)), sigma)
        want = _shear_n(m, [(p >> ((k + 1) % m) & 1) * (p >> ((k + 2) % m) & 1) << k for p in range(M)])
        ok &= toff == want
        tp = [x ^ (1 << ((k + 1) % m)) for x in range(M * M)]      # translation by (e_{k+1}, 0)
        trans = mul(toff, tp, toff, tp)
        ok &= trans == _shear_n(m, [(p >> ((k + 2) % m) & 1) << k for p in range(M)])
    check("m = %d: tau_(0,e_k) Phi_(3 e_k) sigma is the Toffoli gate Tof: n_k += p_(k+1) p_(k+2), and Tof tau Tof tau "
          "with tau = translation by (e_(k+1), 0) is the transvection n_k += p_(k+2)" % m, ok, True)


def gate(nb, target, controls):
    out = list(range(1 << nb))
    for x in range(1 << nb):
        if all(x >> c & 1 for c in controls):
            out[x] = x ^ (1 << target)
    return out


ok = True
for nb in range(5, 8):
    for (a, b, c, d, e) in itertools.permutations(range(nb), 5):
        A, B = gate(nb, c, (a, b)), gate(nb, d, (c, e))
        ok &= mul(A, B, A, B) == gate(nb, d, (a, b, e))
check("Lemma 4 on 5, 6, 7 bits: [x_c += x_a x_b][x_d += x_c x_e][x_c += x_a x_b][x_d += x_c x_e] = [x_d += x_a x_b x_e]",
      ok, True)
ok = True
for nb in range(4, 9):
    C = list(range(nb - 2))
    t, f = nb - 1, nb - 2
    g = gate(nb, t, C)
    moved = [x for x in range(1 << nb) if g[x] != x]
    ok &= len(moved) == 4 and all(g[g[x]] == x for x in moved)
    y = gate(nb, C[0], (f, t))
    h = mul(g, y, g, inverse(y))
    mv = [x for x in range(1 << nb) if h[x] != x]
    ok &= len(mv) == 3 and all(h[h[h[x]]] == x for x in mv)
check("Theorem B, Step 4, on 4 to 8 bits: N-2 controls give a double transposition g, and g y g y^-1 is a 3-cycle", ok, True)

# ===========================================================================
print("--- Part 4. Theorem C: the closed cell")


def closed_gen(m, E, D):
    NF, U = 4 ** m, 4 ** m
    out = [0] * (NF * U)
    for ui in range(U):
        u = udig(ui, m)
        v = uidx(tuple(ROT[a ^ d] for a, d in zip(u, D)))
        f = phi(m, u)
        for y in range(NF):
            out[ui * NF + y] = v * NF + (f[y] ^ (E << m))
    return out


def in_wreath(g, m):
    """fibres are blocks, the block map is v -> w^j v + z, every fibre map is even"""
    NF = U = 4 ** m
    blocks = []
    for ui in range(U):
        img = {g[ui * NF + y] // NF for y in range(NF)}
        if len(img) != 1:
            return False
        blocks.append(img.pop())
        if parity([g[ui * NF + y] % NF for y in range(NF)]):
            return False
    z = udig(blocks[0], m)
    for j in (1, 2, 3):
        if all(blocks[ui] == uidx(vadd(vmul(j, udig(ui, m)), z)) for ui in range(U)):
            return True
    return False


for m in (2, 3):
    U = 4 ** m
    gens = [tuple(uidx(tuple(ROT[a ^ d] for a, d in zip(udig(i, m), D))) for i in range(U)) for D in words(m, range(4))]
    check("m = %d: the block maps u -> R(u + D) generate F_4^m : C_3, of order 3 * 4^m = %d" % (m, 3 * U),
          len(closure(gens)), 3 * U)

m = 2
NF = U = 16
gensE = [closed_gen(m, E, D) for E in range(4) for D in words(m, range(4))]
check("m = 2: all 64 maps Phi_(E,D) lie in Alt(16) wr (F_4^2 : C_3)", all(in_wreath(g, m) for g in gensE), True)
Phi0 = closed_gen(m, 0, (0, 0))
tz = {}
for z in words(m, range(4)):
    tz[z] = mul(closed_gen(m, 0, vmul(3, z)), inverse(Phi0))
small = [Phi0] + [tz[z] for z in ((1, 0), (2, 0), (0, 1), (0, 2))]
target = (math.factorial(16) // 2) ** 16 * 48
check("m = 2: Phi_(0,0) and four fibre translations t_z already generate a group of order (16!/2)^16 * 48",
      order_lower_bound(small, target, seed=7) == target, True)

for m in (2, 3):
    NF = U = 4 ** m
    Phi0 = closed_gen(m, 0, (0,) * m)
    Phi0i = inverse(Phi0)
    tz = {z: mul(closed_gen(m, 0, vmul(3, z)), Phi0i) for z in words(m, range(4))}
    check("m = %d: t_z = Phi_(0, w^2 z) Phi_(0,0)^-1 is the pure fibre translation (y, v) -> (y, v + z)" % m,
          all(tz[z] == [uidx(vadd(udig(i // NF, m), z)) * NF + i % NF for i in range(U * NF)] for z in tz), True)
    ok = True
    for u in words(m, range(4)):
        rho_u = tuple(ROT[a] for a in u)
        el = mul(tz[rho_u], Phi0, tz[u])
        ok &= el[:NF] == phi(m, u)
    check("m = %d: t_rho(u) Phi_(0,0) t_u maps the fibre 0 to itself with fibre map Phi_u, for every u" % m, ok, True)

    one = (1,) * m

    def Nel(w, z):
        return mul(tz[z], tz[vmul(2, w)], Phi0, tz[w], Phi0i, tz[z])

    def Pel(w, z):
        return mul(tz[z], tz[vmul(3, w)], Phi0i, tz[w], Phi0, tz[z])

    def nu(Gfun):
        M = 1 << m
        out = [0] * NF
        for p in range(M):
            G = Gfun(p)
            for n in range(M):
                out[p + M * n] = p + M * (n ^ G)
        return out

    def muf(Hfun):
        M = 1 << m
        out = [0] * NF
        for n in range(M):
            H = Hfun(n)
            for p in range(M):
                out[p + M * n] = (p ^ H) + M * n
        return out

    def Delta(w, u, x):
        return F(m, x, u) ^ F(m, x, vadd(u, w))

    samples = words(m, range(4)) if m == 2 else [(1, 0, 0), (2, 3, 1), (3, 3, 0), (1, 1, 1)]
    zs = words(m, range(4)) if m == 2 else [(0, 0, 0), (2, 1, 3)]
    okN = okP = True
    for w in samples:
        for z in zs:
            Ne, Pe = Nel(w, z), Pel(w, z)
            s = vmul(3, vadd(z, one))
            for xi in range(U):
                x = udig(xi, m)
                blk = slice(xi * NF, (xi + 1) * NF)
                uN = vadd(vmul(3, x), s)
                okN &= Ne[blk] == [xi * NF + v for v in nu(lambda p: Delta(w, uN, p))]
                uP = vadd(x, z)
                okP &= Pe[blk] == [xi * NF + v for v in muf(lambda n: Delta(vmul(3, w), uP, n))]
    rng_label = "all w, z" if m == 2 else "4 w and 2 z"
    check("m = %d (%s): N_(w,z) acts on the fibre x as n += Delta_w(w^2 x + s), s = w^2 (z + 1)" % (m, rng_label),
          okN, True)
    check("m = %d (%s): P_(w,z) acts on the fibre x as p += Delta_(w^2 w)(x + z)" % (m, rng_label), okP, True)

    # separation 7.5 with actual group words
    bad = 0
    for wi in range(1, U):
        w = udig(wi, m)
        k = min(i for i in range(m) if w[i])
        scale = 0
        if m == 3:
            lam = w[k]
            scale = {1: 0, 2: 1, 3: 2}[lam]
            wp = vmul(INV4[lam], w)
            j = (k + 1) % m
            c = 1
        else:
            wp = w
            j = (k + 2) % m
            c = next(x for x in (1, 2, 3) if x != MUL4[3][w[k]])
        A = Nel(tuple(c if i == k else 0 for i in range(m)), one)          # s = 0
        cp = wp[j] if wp[j] else 1
        sp = tuple((1 if cp == 3 else 0) if i == j else 0 for i in range(m))
        C = Pel(tuple(MUL4[2][cp] if i == j else 0 for i in range(m)), sp)
        b = mul(A, C, A, C)
        for _ in range(scale):
            b = mul(tz[one], Phi0, b, Phi0i, tz[one])
        in_B = all(b[i] // NF == i // NF for i in range(U * NF))
        triv0 = all(b[i] == i for i in range(NF))
        trivw = all(b[wi * NF + i] == wi * NF + i for i in range(NF))
        bad += not (in_B and triv0 != trivw)
    check("m = %d: for each of the %d vectors w the commutator of 7.5, built from group words, lies in the kernel "
          "and is trivial on exactly one of the fibres 0 and w" % (m, U - 1), bad, 0)


def shear_pair_n(m, k, pair):
    M = 1 << m
    d, e = pair
    G = [(fdig(d, p >> ((k + 1) % m) & 1, p >> ((k + 2) % m) & 1) ^ fdig(e, p >> ((k + 1) % m) & 1, p >> ((k + 2) % m) & 1)) << k
         for p in range(M)]
    return _shear_n(m, G)


def shear_pair_p(m, j, pair):
    M = 1 << m
    d, e = pair
    out = [0] * (M * M)
    for n in range(M):
        a, b = n >> ((j + 1) % m) & 1, n >> ((j + 2) % m) & 1
        H = (fdig(d, a, b) ^ fdig(e, a, b)) << j
        for p in range(M):
            out[p + M * n] = (p ^ H) + M * n
    return out


for m in range(2, 7):
    bad = tested = 0
    ident = list(range(4 ** m))
    for wi in range(1, 4 ** m):
        w = list(udig(wi, m))
        k = min(i for i in range(m) if w[i])
        if m == 3 and w[k] != 1:
            continue                    # m = 3: w = w_k w' with w'_k = 1; scaling by w handles w_k = w, w^2
        tested += 1
        if m == 3:
            c, j = 1, (k + 1) % m
        else:
            c, j = next(x for x in (1, 2, 3) if x != MUL4[3][w[k]]), (k + 2) % m
        cp = w[j] if w[j] else 1
        sp = 1 if cp == 3 else 0
        A0, Aw = shear_pair_n(m, k, (0, c)), shear_pair_n(m, k, (MUL4[3][w[k]], MUL4[3][w[k]] ^ c))
        C0, Cw = shear_pair_p(m, j, (sp, sp ^ cp)), shear_pair_p(m, j, (w[j] ^ sp, w[j] ^ sp ^ cp))
        r0 = mul(A0, C0, A0, C0) == ident
        rw = mul(Aw, Cw, Aw, Cw) == ident
        bad += r0 == rw
    check("m = %d: the fibre maps of 7.5 give a commutator trivial on exactly one of the fibres 0, w, for all %d %s"
          % (m, tested, "vectors w with first nonzero digit 1" if m == 3 else "vectors w != 0"), bad, 0)

# ===========================================================================
print("--- Part 5. Theorem D: <E_1, E_S> and the translated variant")

ES = phi(3, (2, 2, 2))
G1 = closure([E1, ES])
G2 = closure([E1t, ES])
check("m = 3: |<E_1, E_S>| = 180 = |GL_2(4)|", len(G1), 180)
check("m = 3: orbits of <E_1, E_S> on the 64 states", orbit_sizes([E1, ES], 64), [1, 3, 15, 45])
check("m = 3: |<tau E_1 tau^-1, E_S>| = 720 = |A_4 x A_5|", len(G2), 720)
check("m = 3: orbits of the translated group", orbit_sizes([E1t, ES], 64), [4, 60])
cyc_by_orbit = []
seen = set()
for x in range(64):
    if x not in seen:
        orb = {x}
        stack = [x]
        while stack:
            y = stack.pop()
            for g in (E1, ES):
                if g[y] not in orb:
                    orb.add(g[y])
                    stack.append(g[y])
        seen |= orb
        lens = set()
        for y in orb:
            c, z = 1, ES[y]
            while z != y:
                z, c = ES[z], c + 1
            lens.add(c)
        cyc_by_orbit.append((len(orb), sorted(lens)))
check("m = 3: each orbit of <E_1, E_S> is a union of T-cycles of one length (size, lengths)", sorted(cyc_by_orbit),
      [(1, [1]), (3, [3]), (15, [5]), (45, [15])])


def derived_and_centre(group, a, b):
    """G' is the normal closure of [a, b] when G = <a, b>; the centre is the set commuting with a and b"""
    c = mul(a, b, inverse(a), inverse(b))
    conj = {tuple(mul(list(g), c, inverse(list(g)))) for g in group}
    return len(closure([list(x) for x in conj])), sum(1 for g in group if mul(list(g), a) == mul(a, list(g))
                                                      and mul(list(g), b) == mul(b, list(g)))


check("m = 3: <E_1, E_S> has commutator subgroup of order 60 and centre of order 3, as C_3 x SL_2(4)",
      derived_and_centre(G1, E1, ES), (60, 3))
check("m = 3: the translated group has commutator subgroup of order 240 and trivial centre, as A_4 x A_5",
      derived_and_centre(G2, E1t, ES), (240, 1))


def ring_tables(m):
    """R_0 = F_2[S]/(S^m - 1) acting on F_2^m; element = m-bit integer = polynomial in x = S^-1"""
    size = 1 << m
    rot = lambda b, i: ((b << i) | (b >> (m - i))) & (size - 1) if i else b
    mt = [[0] * size for _ in range(size)]
    for a in range(size):
        for b in range(size):
            r = 0
            for i in range(m):
                if a >> i & 1:
                    r ^= rot(b, i)
            mt[a][b] = r
    return mt


def matrix_group_order(m, translated):
    mt = ring_tables(m)
    Sel = 1 << (m - 1)                  # S = x^-1 = x^(m-1)
    ones = (1 << m) - 1

    def act(X, Y):
        a, b, c, d, e, f = X
        A, B, C, D, E, Fv = Y
        return (mt[a][A] ^ mt[b][C], mt[a][B] ^ mt[b][D], mt[c][A] ^ mt[d][C], mt[c][B] ^ mt[d][D],
                mt[a][E] ^ mt[b][Fv] ^ e, mt[c][E] ^ mt[d][Fv] ^ f)
    e1 = (0, 1, 1, 1, ones if translated else 0, 0)      # (p, n) -> (n + [1], p + n)
    es = (0, 1, 1, Sel, 0, 0)                             # (p, n) -> (n, p + S n)
    start = (1, 0, 0, 1, 0, 0)
    seen, stack = {start}, [start]
    while stack:
        X = stack.pop()
        for g in (e1, es):
            Y = act(g, X)
            if Y not in seen:
                seen.add(Y)
                stack.append(Y)
    return len(seen)


def state_perms(m, translated):
    M = 1 << m
    Sv = [((n >> 1) | ((n & 1) << (m - 1))) for n in range(M)]
    e1 = [0] * (M * M)
    es = [0] * (M * M)
    for p in range(M):
        for n in range(M):
            e1[p + M * n] = (n ^ ((M - 1) if translated else 0)) + M * (p ^ n)
            es[p + M * n] = n + M * (p ^ Sv[n])
    return [e1, es]


def sl2(q):
    return q * (q * q - 1)


check("m = 3: |<E_1, E_S>| = 3 |SL_2(4)| computed as matrices over F_2[S]/(S^3 - 1)", matrix_group_order(3, False), 3 * sl2(4))
check("m = 5: |<E_1, E_S>| = 3 |SL_2(16)| = 12240", matrix_group_order(5, False), 3 * sl2(16))
check("m = 5: translated variant: order 12 |SL_2(16)| = 48960", matrix_group_order(5, True), 12 * sl2(16))
check("m = 5: orbits of <E_1, E_S> on 1024 states", orbit_sizes(state_perms(5, False), 1024), [1, 3, 255, 765])
check("m = 5: orbits of the translated group", orbit_sizes(state_perms(5, True), 1024), [4, 1020])
check("m = 7: |<E_1, E_S>| = 3 |SL_2(8)|^2 = 762048 (two cubic factors)", matrix_group_order(7, False), 3 * sl2(8) ** 2)
check("m = 7: orbits of <E_1, E_S> on 16384 states", orbit_sizes(state_perms(7, False), 1 << 14),
      [1, 3, 63, 63, 189, 189, 3969, 11907])
check("m = 7: orbits of the translated group", orbit_sizes(state_perms(7, True), 1 << 14), [4, 252, 252, 15876])


# --- finite fields and the component model -------------------------------------------------

def pmod(a, f):
    df = f.bit_length() - 1
    while a and a.bit_length() - 1 >= df:
        a ^= f << (a.bit_length() - 1 - df)
    return a


def pmulmod(a, b, f):
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a >> (f.bit_length() - 1) & 1:
            a ^= f
    return pmod(r, f)


def pdiv(a, f):
    q, df = 0, f.bit_length() - 1
    while a and a.bit_length() - 1 >= df:
        sh = a.bit_length() - 1 - df
        q ^= 1 << sh
        a ^= f << sh
    return q


def factor_f2(a):
    """irreducible factors of a polynomial over F_2 (bit masks, with multiplicity), by trial division
    in order of degree; a factor of degree d is tried only while deg a >= 2d, and what remains is irreducible"""
    out, d = [], 1
    while a.bit_length() - 1 >= 2 * d:
        for f in range(1 << d, 1 << (d + 1)):
            while a.bit_length() - 1 >= d and pmod(a, f) == 0:
                out.append(f)
                a = pdiv(a, f)
        d += 1
    if a.bit_length() > 1:
        out.append(a)
    return sorted(out)


INVTAB = {}


def p1_perm(mat, f):
    """action of a 2x2 matrix over K = F_2[x]/(f) on P^1(K) = K u {inf}: the line through (z, 1) has
    index z, the line through (1, 0) has index q"""
    q = 1 << (f.bit_length() - 1)
    a, b, c, d = mat
    if f not in INVTAB:
        inv = [0] * q
        for z in range(1, q):
            if not inv[z]:
                y = next(y for y in range(1, q) if pmulmod(z, y, f) == 1)
                inv[z], inv[y] = y, z
        INVTAB[f] = inv
    inv = INVTAB[f]
    out = []
    for z in range(q + 1):
        if z == q:
            num, den = a, c
        else:
            num, den = pmulmod(a, z, f) ^ b, pmulmod(c, z, f) ^ d
        out.append(q if den == 0 else pmulmod(num, inv[den], f))
    return out


def component_gens(m, translated):
    phi_m = (1 << m) | 1                # x^m + 1
    quo, r = 0, phi_m
    while r.bit_length() - 1 >= 1:      # divide by x + 1
        sh = r.bit_length() - 2
        quo ^= 1 << sh
        r ^= 0b11 << sh
    facs = factor_f2(quo)
    # F_2^2 component: E_1 and E_S act as M = [[0,1],[1,1]]; the translation adds (1, 0) to (p, n)
    Mmap = [((v >> 1) | (((v & 1) ^ (v >> 1)) << 1)) for v in range(4)]      # v = p + 2n -> (n, p + n)
    e1_small = [x ^ (1 if translated else 0) for x in Mmap]
    gens = [list(e1_small), list(Mmap)]
    offset = 4
    for f in facs:
        q = 1 << (f.bit_length() - 1)
        s = pmod(1 << (m - 1), f)                                   # image of S = x^(m-1)
        pe1 = p1_perm((0, 1, 1, 1), f)
        pes = p1_perm((0, 1, 1, s), f)
        gens[0] += [offset + y for y in pe1]
        gens[1] += [offset + y for y in pes]
        offset += q + 1
    return gens, facs


expected_degrees = {3: [2], 5: [4], 7: [3, 3], 9: [2, 6], 15: [2, 4, 4, 4], 17: [8, 8], 21: [2, 3, 3, 6, 6]}
for m in (3, 5, 7, 9, 15, 17, 21):
    for translated in (False, True):
        gens, facs = component_gens(m, translated)
        degs = sorted(f.bit_length() - 1 for f in facs)
        prod = 1
        for dgr in degs:
            prod *= sl2(1 << dgr)
        target = (12 if translated else 3) * prod
        if not translated:
            check("m = %d: degrees of the irreducible factors of (x^m - 1)/(x - 1)" % m, degs, expected_degrees[m])
        check("m = %d, %s: order on F_2^2 and the projective lines P^1(K_f) equals %d * prod |SL_2(K_f)|"
              % (m, "translated" if translated else "untranslated", 12 if translated else 3),
              order_lower_bound(gens, target, seed=m) == target, True)

# --- Lemma 7 -------------------------------------------------------------------------------------
IRRED = {2: 0b111, 3: 0b1011, 4: 0b10011, 5: 0b100101, 6: 0b1000011, 7: 0b10000011, 8: 0b100011011}
for d in range(2, 9):
    f = IRRED[d]
    check("F_2[x]/(%s) is a field: the polynomial has no factor of degree <= %d" % (bin(f), d // 2),
          factor_f2(f), [f])
    q = 1 << d
    gens_s = []
    for s in range(2, q):
        y, e = pmulmod(s, s, f), 1
        while y != s:
            y, e = pmulmod(y, y, f), e + 1
        if e == d:
            gens_s.append(s)
    chosen = gens_s if d <= 7 else gens_s[::8]
    ok = all(order_lower_bound([p1_perm((0, 1, 1, 1), f), p1_perm((0, 1, 1, s), f)], sl2(q), seed=s) == sl2(q)
             for s in chosen)
    check("Lemma 7, K = F_%d: <E_1, E_s> = SL_2(K) for %s %d elements s with F_2(s) = K"
          % (q, "all" if d <= 7 else "every eighth of the", len(gens_s)), ok, True)

print("%d checks, %d failures" % (CHECKS, FAILURES))
sys.exit(1 if FAILURES else 0)
