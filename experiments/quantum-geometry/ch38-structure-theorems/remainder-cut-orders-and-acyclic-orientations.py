"""Finite replay for remainder-cut-orders-and-acyclic-orientations.md.

A cut along a subspace W_i replaces a vector by its component orthogonal to W_i: Q_i = I - P_i.
For an order s of n cuts, E_s = Q_s(n) ... Q_s(1), the cut s(1) being made first.  G is the graph
in which i and j are joined if W_i and W_j are not orthogonal, and o(s) directs every edge from
the earlier to the later cut.  The program recomputes the finite cases of the note.

  Part A  the numbers of section 38.22 of the book and its three directions
  Part B  acyclic orientations, the chromatic polynomial at -1, labelled acyclic digraphs
  Part C  independent lines: every labelled graph with at most 5 vertices, every order
  Part D  independent lines and planes as matrices on the whole space, at most 4 vertices
  Part E  relaxed cuts I - c_i P_i, reflections, and symmetric forms that are not positive
  Part F  sampled configurations of lines and planes, dependent ones included
  Part G  dependent lines in the plane
  Part H  words with repeated cuts (an open question, finite evidence only)

Every comparison is exact: integers and fractions, no floating point.  Scaled maps are used for
speed.  Each order uses every cut once, so all n! products carry the same positive factor and
equality of scaled products is equality of operators.  "Sampled" marks inputs from a fixed
generator, so every run is the same.  Standard library only, no input.

Run:
    python3 experiments/quantum-geometry/ch38-structure-theorems/remainder-cut-orders-and-acyclic-orientations.py
"""

import sys
from fractions import Fraction as Fr
from itertools import combinations, permutations, product
from math import factorial, gcd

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


class Generator:
    """64-bit linear congruential generator, so that samples do not depend on the Python version."""

    def __init__(self, seed):
        self.state = seed

    def below(self, n):
        self.state = (self.state * 6364136223846793005 + 1442695040888963407) % 2 ** 64
        return (self.state >> 33) % n

    def between(self, lo, hi):
        return lo + self.below(hi - lo + 1)

    def choice(self, items):
        return items[self.below(len(items))]


# ---------------------------------------------------------------------------
# Graphs and orientations
# ---------------------------------------------------------------------------

def graphs(n):
    """All labelled graphs on 0..n-1, as tuples of edges (u, v) with u < v."""
    pairs = list(combinations(range(n), 2))
    for mask in range(1 << len(pairs)):
        yield tuple(p for t, p in enumerate(pairs) if mask >> t & 1)


def positions(order):
    pos = [0] * len(order)
    for k, v in enumerate(order):
        pos[v] = k
    return pos


def orientation(order, edges):
    """For each edge (u, v) with u < v: True if u is cut before v."""
    pos = positions(order)
    return tuple(pos[u] < pos[v] for u, v in edges)


def arcs_of(edges, bits):
    return [(u, v) if b else (v, u) for (u, v), b in zip(edges, bits)]


def acyclic(n, arcs):
    left = set(range(n))
    while left:
        sources = left - {v for u, v in arcs if u in left}
        if not sources:
            return False
        left -= sources
    return True


def acyclic_orientations(n, edges):
    return [bits for bits in product((False, True), repeat=len(edges)) if acyclic(n, arcs_of(edges, bits))]


def chromatic_at_minus_one(n, edges):
    """Whitney's expansion chi_G(k) = sum over edge sets F of (-1)^|F| k^(components of F), at k = -1."""
    total = 0
    for bits in product((0, 1), repeat=len(edges)):
        parent = list(range(n))
        comps = n
        for (u, v), b in zip(edges, bits):
            if b:
                while parent[u] != u:
                    u = parent[u]
                while parent[v] != v:
                    v = parent[v]
                if u != v:
                    parent[u] = v
                    comps -= 1
        total += (-1) ** (sum(bits) + comps)
    return total


def linear_extensions(n, arcs):
    """Number of orders of 0..n-1 in which every arc points forward, by dynamic programming."""
    before = [0] * n
    for u, v in arcs:
        before[v] |= 1 << u
    ways = [0] * (1 << n)
    ways[0] = 1
    for done in range(1 << n):
        if ways[done]:
            for v in range(n):
                if not done >> v & 1 and before[v] & ~done == 0:
                    ways[done | 1 << v] += ways[done]
    return ways[-1]


def neighbour_exchanges(n):
    """All orders of 0..n-1 by index, as triples (index, index after an exchange of neighbours, the pair exchanged)."""
    orders = list(permutations(range(n)))
    index = {s: t for t, s in enumerate(orders)}
    return [(t, index[s[:k] + (s[k + 1], s[k]) + s[k + 2:]], (s[k], s[k + 1]))
            for t, s in enumerate(orders) for k in range(n - 1) if s[k] < s[k + 1]]


def exchange_classes(n, edges, exchanges):
    """Number of classes of orders connected by exchanges of neighbours that are not joined."""
    parent = list(range(factorial(n)))
    classes = len(parent)
    for t, u, pair in exchanges:
        if pair not in edges:
            while parent[t] != t:
                t = parent[t]
            while parent[u] != u:
                u = parent[u]
            if t != u:
                parent[t] = u
                classes -= 1
    return classes


# ---------------------------------------------------------------------------
# Exact matrices (lists or tuples of rows)
# ---------------------------------------------------------------------------

def mmul(a, b):
    cols = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) for col in cols] for row in a]


def transpose(a):
    return [list(r) for r in zip(*a)]


def identity(m):
    return [[int(i == j) for j in range(m)] for i in range(m)]


def msub(a, b):
    return [[x - y for x, y in zip(r, s)] for r, s in zip(a, b)]


def key(a):
    return tuple(tuple(r) for r in a)


def inverse(a):
    n = len(a)
    m = [[Fr(x) for x in row] + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(a)]
    for c in range(n):
        p = next(r for r in range(c, n) if m[r][c] != 0)
        m[c], m[p] = m[p], m[c]
        pivot = m[c][c]
        m[c] = [x / pivot for x in m[c]]
        for r in range(n):
            if r != c and m[r][c] != 0:
                f = m[r][c]
                m[r] = [x - f * y for x, y in zip(m[r], m[c])]
    return [row[n:] for row in m]


def rank(a):
    m = [[Fr(x) for x in row] for row in a]
    rk = 0
    for c in range(len(m[0])):
        p = next((r for r in range(rk, len(m)) if m[r][c] != 0), None)
        if p is None:
            continue
        m[rk], m[p] = m[p], m[rk]
        for r in range(rk + 1, len(m)):
            if m[r][c] != 0:
                f = m[r][c] / m[rk][c]
                m[r] = [x - f * y for x, y in zip(m[r], m[rk])]
        rk += 1
        if rk == len(m):
            break
    return rk


def dot(p, q):
    return sum(x * y for x, y in zip(p, q))


# ---------------------------------------------------------------------------
# Lines in the coordinates of their own basis
# ---------------------------------------------------------------------------
# For a basis d_1..d_n and a symmetric form with matrix g, the map x -> x - c_i <x,d_i>/<d_i,d_i> d_i
# changes only coordinate i.  On the span of independent d_i the map E_s is faithfully described by
# its n x n matrix in this basis; on the orthogonal complement of the span it is the identity.

def all_products(g, c):
    """Yield (order, scaled matrix of E_s) for all orders; the scale is product of q_i g_ii, c_i = p_i/q_i."""
    n = len(g)

    def extend(order, rest, m):
        if not rest:
            yield order, m
            return
        for i in rest:
            gi, p, q = g[i], c[i].numerator, c[i].denominator
            f = q * gi[i]
            new = [[f * x for x in row] for row in m]
            for j in range(n):
                if gi[j]:
                    w = p * gi[j]
                    new[i] = [x - w * y for x, y in zip(new[i], m[j])]
            yield from extend(order + (i,), rest - {i}, new)

    yield from extend((), frozenset(range(n)), identity(n))


def product_scale(g, c):
    n = 1
    for i in range(len(g)):
        n *= c[i].denominator * g[i][i]
    return n


def gauss_seidel_holds(g, c, scale, order, m):
    """M_s (I - E_s) = g, where M_s has diagonal g_kk / c_k and entry g_kj if j is cut before k."""
    n = len(g)
    pos = positions(order)
    for k in range(n):
        p, q = c[k].numerator, c[k].denominator
        for l in range(n):
            total = q * g[k][k] * ((scale if k == l else 0) - m[k][l])
            for j in range(n):
                if g[k][j] and pos[j] < pos[k]:
                    total += p * g[k][j] * ((scale if j == l else 0) - m[j][l])
            if total != p * scale * g[k][l]:
                return False
    return True


def study(n, edges, g, c, tally, projections):
    """All n! products over one graph; adds to the counters in tally the orders and graphs that conform."""
    scale = product_scale(g, c)
    op_of, ori_of, size = {}, {}, {}
    no_edge = not edges
    for order, m in all_products(g, c):
        ori = orientation(order, edges)
        k = key(m)
        op_of.setdefault(ori, set()).add(k)
        ori_of.setdefault(k, set()).add(ori)
        size[ori] = size.get(ori, 0) + 1
        tally["orders"] += 1
        tally["identity"] += gauss_seidel_holds(g, c, scale, order, m)
        gm = mmul(g, m)
        symmetric = all(gm[i][j] == gm[j][i] for i in range(n) for j in range(i))
        tally["self-adjoint iff no edge"] += symmetric == no_edge
        killed = {i for i in range(n) if not any(m[r][i] for r in range(n))}
        missed = {i for i in range(n) if not any(gm[i])}
        if projections:
            arcs = arcs_of(edges, ori)
            tally["sources"] += killed == set(range(n)) - {v for u, v in arcs}
            tally["sinks"] += missed == set(range(n)) - {u for u, v in arcs}
            zero = not any(any(row) for row in m)
            idempotent = all(dot(m[i], col) == scale * m[i][j]
                             for j, col in enumerate(zip(*m)) for i in range(n))
            tally["one pass"] += zero == no_edge and idempotent == no_edge
        else:
            tally["kills no line"] += not killed and not missed
    tally["graphs"] += 1
    tally["same orientation, same operator"] += all(len(v) == 1 for v in op_of.values())
    tally["same operator, same orientation"] += all(len(v) == 1 for v in ori_of.values())
    tally["operators"] += len(ori_of)
    return len(ori_of), size


def new_tally():
    return {name: 0 for name in (
        "orders", "graphs", "identity", "self-adjoint iff no edge", "sources", "sinks", "one pass", "kills no line",
        "same orientation, same operator", "same operator, same orientation", "operators")}


def standard_gram(n, edges):
    """Gram matrix of d_i = e_i + sum of f_e over the edges e at i (Theorem 2(d))."""
    g = [[0] * n for _ in range(n)]
    for i in range(n):
        g[i][i] = 1
    for u, v in edges:
        g[u][u] += 1
        g[v][v] += 1
        g[u][v] = g[v][u] = 1
    return g


def sampled_gram(gen, n, edges):
    """Strictly diagonally dominant, hence positive definite, with nonzero entries exactly on the edges."""
    g = [[0] * n for _ in range(n)]
    for u, v in edges:
        g[u][v] = g[v][u] = gen.choice((-3, -2, -1, 1, 2, 3))
    for i in range(n):
        g[i][i] = sum(abs(x) for x in g[i]) + gen.between(1, 4)
    return g


# ---------------------------------------------------------------------------
# Subspaces of Q^m, given by bases (lists of vectors)
# ---------------------------------------------------------------------------

def scaled_remainder_map(basis):
    """(N, N(I - P)) with integer entries for the projection P onto the span of 1 or 2 integer vectors."""
    m = len(basis[0])
    if len(basis) == 1:
        d = basis[0]
        big = dot(d, d)
        return big, [[big * int(i == j) - d[i] * d[j] for j in range(m)] for i in range(m)]
    a, b = basis
    aa, ab, bb = dot(a, a), dot(a, b), dot(b, b)
    big = aa * bb - ab * ab
    return big, [[big * int(i == j) - (bb * a[i] * a[j] - ab * (a[i] * b[j] + b[i] * a[j]) + aa * b[i] * b[j])
                  for j in range(m)] for i in range(m)]


def ambient_products(bases):
    """(scale, {order: scaled matrix of E_s on the whole space})."""
    maps = [scaled_remainder_map(b) for b in bases]
    scale = 1
    for big, _ in maps:
        scale *= big
    out = {}

    def extend(order, rest, m):
        if not rest:
            out[order] = m
            return
        for i in rest:
            extend(order + (i,), rest - {i}, mmul(maps[i][1], m))

    extend((), frozenset(range(len(bases))), identity(len(bases[0][0])))
    return scale, out


def gram_data(bases):
    vectors = [v for b in bases for v in b]
    owner = [i for i, b in enumerate(bases) for _ in b]
    return vectors, owner, [[dot(p, q) for q in vectors] for p in vectors]


def lower_part(a, owner, order):
    pos = positions(order)
    return [[a[k][j] if pos[owner[j]] <= pos[owner[k]] else 0 for j in range(len(a))] for k in range(len(a))]


def span_projection(vectors):
    """Orthogonal projection onto the span of integer vectors, as a matrix of fractions."""
    basis = []
    for v in vectors:
        if rank(basis + [v]) > len(basis):
            basis.append(v)
    middle = inverse([[dot(p, q) for q in basis] for p in basis])
    return mmul(mmul(transpose(basis), middle), basis)


def nonorthogonality_graph(bases):
    return tuple((i, j) for i, j in combinations(range(len(bases)), 2)
                 if any(dot(p, q) for p in bases[i] for q in bases[j]))


# ---------------------------------------------------------------------------
# Parts
# ---------------------------------------------------------------------------

DX, DY, DD = (1, 0, 0), (0, 1, 0), (1, 1, 0)


def cut(d, v):
    f = Fr(dot(v, d), dot(d, d))
    return tuple(x - f * y for x, y in zip(v, d))


def part_a():
    v = (2, 2, 3)
    check("(A) book, x then diagonal: (2,2,3) -> (0,2,3) -> (-1,1,3)", (cut(DX, v), cut(DD, cut(DX, v))), ((0, 2, 3), (-1, 1, 3)))
    check("(A) book, diagonal then x: (2,2,3) -> (0,0,3) -> (0,0,3)", (cut(DD, v), cut(DX, cut(DD, v))), ((0, 0, 3), (0, 0, 3)))
    check("(A) book, orthogonal cuts x and y: (0,0,3) in both orders", (cut(DY, cut(DX, v)), cut(DX, cut(DY, v))), ((0, 0, 3),) * 2)
    scale, ops = ambient_products([[DX], [DD]])
    pz = [[0, 0, 0], [0, 0, 0], [0, 0, 1]]
    real = {s: [[Fr(x, scale) for x in row] for row in m] for s, m in ops.items()}
    half = Fr(1, 2)
    check("(A) x then diagonal is (a,b,c) -> (-b/2, b/2, c)", real[(0, 1)], [[0, -half, 0], [0, half, 0], [0, 0, 1]])
    check("(A) diagonal then x is (a,b,c) -> (0, (b-a)/2, c)", real[(1, 0)], [[0, 0, 0], [-half, half, 0], [0, 0, 1]])
    check("(A) neither order of the pair (x, diagonal) is the projection onto the z-axis", [m == pz for m in real.values()], [False, False])
    scale, ops = ambient_products([[DX], [DY], [DD]])
    real = {s: key([[Fr(x, scale) for x in row] for row in m]) for s, m in ops.items()}
    check("(A) x, y, diagonal: dependent, path x - diagonal - y with 4 acyclic orientations, 3 operators",
          (rank([DX, DY, DD]), nonorthogonality_graph([[DX], [DY], [DD]]), len(acyclic_orientations(3, ((0, 2), (1, 2)))), len(set(real.values()))),
          (2, ((0, 2), (1, 2)), 4, 3))
    check("(A) the projection onto the z-axis is reached by the 4 orders with the diagonal first or last",
          sorted(s for s, m in real.items() if m == key(pz)), sorted(s for s in real if s[1] != 2))
    check("(A) x, diagonal, y is (a,b,c) -> (-b/2, 0, c) and y, diagonal, x is (a,b,c) -> (0, -a/2, c)",
          (real[(0, 2, 1)], real[(1, 2, 0)]), (key([[0, -half, 0], [0, 0, 0], [0, 0, 1]]), key([[0, 0, 0], [-half, 0, 0], [0, 0, 1]])))


def part_b():
    counts, stanley, extensions, connected, total = [], 0, 0, 0, 0
    for n in range(1, 6):
        digraphs = 0
        exchanges = neighbour_exchanges(n)
        for edges in graphs(n):
            orientations = acyclic_orientations(n, edges)
            digraphs += len(orientations)
            total += 1
            stanley += len(orientations) == (-1) ** n * chromatic_at_minus_one(n, edges)
            extensions += sum(linear_extensions(n, arcs_of(edges, b)) for b in orientations) == factorial(n)
            connected += exchange_classes(n, edges, exchanges) == len(orientations)
        counts.append(digraphs)
    check("(B) a(G) = (-1)^n chi_G(-1) for all labelled graphs with 1 to 5 vertices", (stanley, total), (1099, 1099))
    check("(B) summed over all graphs a(G) gives the labelled acyclic digraphs 1, 3, 25, 543, 29281", counts, [1, 3, 25, 543, 29281])
    check("(B) the linear extensions of the acyclic orientations of G add up to n!, and exchanges of unjoined neighbours connect those of one orientation",
          (extensions, connected, total), (1099, 1099, 1099))


def part_c(gen):
    ones = [Fr(1)] * 6
    good = 0
    for n in range(1, 6):
        for edges in graphs(n):
            vectors = [[int(i == j) for j in range(n)] + [int(i in e) for e in edges] for i in range(n)]
            good += (gram_data([[d] for d in vectors])[2] == standard_gram(n, edges) and rank(vectors) == n
                     and nonorthogonality_graph([[d] for d in vectors]) == edges)
    check("(C) Theorem 2(d), d_i = e_i + sum f_e: independent with the prescribed graph, all graphs with n <= 5", good, 1099)
    for name, gram in (("d_i = e_i + sum f_e", standard_gram), ("sampled Gram matrices", lambda n, e: sampled_gram(gen, n, e))):
        tally = new_tally()
        fibres = 0
        for n in range(1, 6):
            for edges in graphs(n):
                _, size = study(n, edges, gram(n, edges), ones, tally, True)
                fibres += all(size[o] == linear_extensions(n, arcs_of(edges, o)) for o in size)
        head = "(C) all graphs with n <= 5, %s: " % name
        check(head + "1099 graphs, 124469 orders", (tally["graphs"], tally["orders"]), (1099, 124469))
        check(head + "Theorem 1, E_s = I - V M_s^-1 V^T for every order", tally["identity"], 124469)
        check(head + "Theorem 1, equal orientations give equal operators", tally["same orientation, same operator"], 1099)
        check(head + "Theorem 2(b), equal operators have equal orientations", tally["same operator, same orientation"], 1099)
        check(head + "Theorem 2(c), 1 + 3 + 25 + 543 + 29281 operators in total", tally["operators"], 29853)
        check(head + "Theorem 2(c), each operator comes from the linear extensions of one partial order", fibres, 1099)
        check(head + "Theorem 2(e), E_s kills d_i iff i is a source", tally["sources"], 124469)
        check(head + "Theorem 2(e), the range is orthogonal to d_i iff i is a sink", tally["sinks"], 124469)
        check(head + "Theorem 3, E_s = P_F iff idempotent iff no edge", tally["one pass"], 124469)
        check(head + "Theorem 3, E_s self-adjoint iff no edge", tally["self-adjoint iff no edge"], 124469)
    tally = new_tally()
    good = 0
    pairs = list(combinations(range(6), 2))
    for _ in range(8):
        edges = tuple(p for p in pairs if gen.below(2))
        count, _ = study(6, edges, sampled_gram(gen, 6, edges), ones, tally, True)
        good += count == len(acyclic_orientations(6, edges)) if len(edges) <= 9 else count == chromatic_at_minus_one(6, edges)
    check("(C) 8 sampled graphs with n = 6, 5760 orders: identity, sources, sinks, one-pass and self-adjointness statements",
          [tally[x] for x in ("identity", "sources", "sinks", "one pass", "self-adjoint iff no edge")], [5760] * 5)
    check("(C) the same 8 graphs: operators and orientations correspond, a(G) operators",
          (tally["same orientation, same operator"], tally["same operator, same orientation"], good), (8, 8, 8))


def subspace_realisation(n, edges, dims):
    """Independent subspaces with the given graph.  b_i, b'_i carry private coordinates; the edge (u, v)
    adds one coordinate shared by b_u and b'_v.  A plane is spanned by b_i and b_i + b'_i, a line by b_i + 2 b'_i.
    For two planes the block of the Gram matrix has rank 1, so it is neither zero nor invertible."""
    m = 2 * n + len(edges)
    out = []
    for i in range(n):
        b, c = [0] * m, [0] * m
        b[2 * i] = c[2 * i + 1] = 1
        for t, (u, v) in enumerate(edges):
            if i == u:
                b[2 * n + t] = 1
            if i == v:
                c[2 * n + t] = 1
        if dims[i] == 2:
            out.append([tuple(b), tuple(x + y for x, y in zip(b, c))])
        else:
            out.append([tuple(x + 2 * y for x, y in zip(b, c))])
    return out


def part_d():
    for name, dims in (("lines", (1, 1, 1, 1)), ("planes", (2, 2, 2, 2)), ("planes and lines alternating", (2, 1, 2, 1))):
        orders = graphs_seen = realised = identity_ok = recovered = classes = source_ok = sink_ok = pass_ok = 0
        for n in range(1, 5):
            for edges in graphs(n):
                bases = subspace_realisation(n, edges, dims)
                vectors, owner, a = gram_data(bases)
                size = len(vectors[0])
                graphs_seen += 1
                realised += nonorthogonality_graph(bases) == edges and rank(vectors) == len(vectors)
                scale, ops = ambient_products(bases)
                inv_a = inverse(a)
                vt = transpose(vectors)
                pf = msub(identity(size), mmul(mmul(vt, inv_a), vectors))
                seen = {}
                for order, m in ops.items():
                    orders += 1
                    e = [[Fr(x, scale) for x in row] for row in m]
                    low = lower_part(a, owner, order)
                    inv_low = inverse(low)
                    identity_ok += e == msub(identity(size), mmul(mmul(vt, inv_low), vectors))
                    if n < 4:
                        inner = mmul(mmul(vectors, msub(identity(size), e)), vt)
                        recovered += mmul(mmul(inv_a, inner), inv_a) == inv_low
                    ori = orientation(order, edges)
                    seen.setdefault(key(m), set()).add(ori)
                    arcs = arcs_of(edges, ori)
                    killed = {i for i, b in enumerate(bases) if not any(any(dot(row, v) for row in m) for v in b)}
                    missed = {i for i, b in enumerate(bases) if not any(any(dot(v, col) for col in zip(*m)) for v in b)}
                    source_ok += killed == set(range(n)) - {v for u, v in arcs}
                    sink_ok += missed == set(range(n)) - {u for u, v in arcs}
                    pass_ok += (e == pf) == (not edges)
                classes += all(len(v) == 1 for v in seen.values()) and len(seen) == len(acyclic_orientations(n, edges))
        head = "(D) independent %s, all 75 graphs with n <= 4: " % name
        check(head + "independent, with the prescribed graph", (graphs_seen, realised), (75, 75))
        check(head + "E_s = I - V M_s^-1 V^T on the whole space, 1589 orders", (orders, identity_ok), (1589, 1589))
        check(head + "M_s recovered from E_s, 53 orders with n <= 3", recovered, 53)
        check(head + "exactly a(G) operators, one per orientation", classes, 75)
        check(head + "sources and sinks read off the operator", (source_ok, sink_ok), (1589, 1589))
        check(head + "E_s = P_F iff no edge", pass_ok, 1589)


def part_e(gen):
    pool = [Fr(2), Fr(1, 2), Fr(-1), Fr(3), Fr(2, 3), Fr(-5, 7), Fr(5, 4)]
    for name, chooser in (("factors c_i sampled from 2, 1/2, -1, 3, 2/3, -5/7, 5/4", lambda n: [gen.choice(pool) for _ in range(n)]),
                          ("reflections, all c_i = 2", lambda n: [Fr(2)] * n)):
        tally = new_tally()
        for n in range(1, 5):
            for edges in graphs(n):
                study(n, edges, sampled_gram(gen, n, edges), chooser(n), tally, False)
        head = "(E) relaxed cuts, all graphs with n <= 4, %s: " % name
        check(head + "identity with diagonal blocks 1/c_i", (tally["graphs"], tally["orders"], tally["identity"]), (75, 1589, 1589))
        check(head + "one operator per acyclic orientation",
              (tally["same orientation, same operator"], tally["same operator, same orientation"], tally["operators"]), (75, 75, 572))
        check(head + "self-adjoint iff no edge", tally["self-adjoint iff no edge"], 1589)
        check(head + "no product kills a line or has range orthogonal to a line", tally["kills no line"], 1589)
    single = [[Fr(x, product_scale([[3]], [Fr(2)])) for x in row] for _, m in all_products([[3]], [Fr(2)]) for row in m]
    check("(E) one reflection: the only vertex is a source, but I - 2P is -1 on the line", single, [[-1]])

    tally = new_tally()
    indefinite = 0
    for n in range(1, 5):
        for edges in graphs(n):
            while True:
                g = [[0] * n for _ in range(n)]
                for i in range(n):
                    g[i][i] = gen.choice((-2, -1, 1, 2, 3))
                for u, v in edges:
                    g[u][v] = g[v][u] = gen.choice((-3, -2, -1, 1, 2, 3))
                if rank(g) == n:
                    break
            indefinite += any(g[i][i] < 0 for i in range(n)) and any(g[i][i] > 0 for i in range(n))
            study(n, edges, g, [Fr(2)] * n, tally, False)
    check("(E) reflections for sampled nondegenerate symmetric forms, all graphs with n <= 4: one operator per orientation",
          (tally["identity"], tally["same orientation, same operator"], tally["same operator, same orientation"], tally["operators"]),
          (1589, 75, 75, 572))
    check("(E) at least half of these forms take both signs on the basis", indefinite * 2 >= 75, True)
    degenerate = [[1, 1, 1]] * 3
    check("(E) degenerate form with all products 1 on a basis of 3 vectors: 3 operators instead of 6, for reflections and for cuts",
          [len({key(m) for _, m in all_products(degenerate, [Fr(c)] * 3)}) for c in (2, 1)], [3, 3])


def study_configuration(bases):
    """All statements that hold for every configuration, dependent or not."""
    n = len(bases)
    vectors, owner, a = gram_data(bases)
    size = len(vectors[0])
    edges = nonorthogonality_graph(bases)
    scale, ops = ambient_products(bases)
    vt = transpose(vectors)
    pf = msub(identity(size), span_projection(vectors))
    by_ori, by_op, by_gram = {}, {}, {}
    good = {"identity": 0, "sources and sinks": 0, "idempotent iff P_F": 0}
    reach = set()
    for order, m in ops.items():
        e = [[Fr(x, scale) for x in row] for row in m]
        inv_low = inverse(lower_part(a, owner, order))
        good["identity"] += e == msub(identity(size), mmul(mmul(vt, inv_low), vectors))
        ori = orientation(order, edges)
        by_ori.setdefault(ori, set()).add(key(m))
        by_op.setdefault(key(m), set()).add(order)
        by_gram.setdefault(key(mmul(mmul(a, inv_low), a)), set()).add(order)
        arcs = arcs_of(edges, ori)
        killed = all(not any(dot(row, v) for row in m) for i in range(n) if all(w != i for _, w in arcs) for v in bases[i])
        missed = all(not any(dot(v, col) for col in zip(*m)) for i in range(n) if all(u != i for u, _ in arcs) for v in bases[i])
        good["sources and sinks"] += killed and missed
        idempotent = mmul(m, m) == [[scale * x for x in row] for row in m]
        good["idempotent iff P_F"] += idempotent == (e == pf)
        if e == pf:
            reach.add(order)
    return {
        "orders": len(ops), "good": good, "edges": edges, "operators": len(by_op), "reach": reach,
        "independent": rank(vectors) == len(vectors), "rank": rank(vectors), "ops": ops,
        "orientation decides": all(len(v) == 1 for v in by_ori.values()),
        "gram criterion": sorted(map(sorted, by_op.values())) == sorted(map(sorted, by_gram.values())),
        "bound": len(acyclic_orientations(n, edges)),
    }


def part_f(gen):
    totals = {"orders": 0, "identity": 0, "sources and sinks": 0, "idempotent iff P_F": 0}
    configurations = dependent = fewer = decides = criterion = bounded = attained = independent = 0
    for t in range(300):
        planes = t % 3 == 2
        n = gen.choice((2, 3, 3) if planes else (3, 3, 4))
        size = gen.choice((3, 4) if planes else (2, 3, 3))
        bases = []
        while len(bases) < n:
            basis = [tuple(gen.between(-1, 1) for _ in range(size)) for _ in range(gen.choice((1, 2)) if planes else 1)]
            if rank(basis) == len(basis):
                bases.append(basis)
        r = study_configuration(bases)
        configurations += 1
        totals["orders"] += r["orders"]
        for name, value in r["good"].items():
            totals[name] += value
        decides += r["orientation decides"]
        criterion += r["gram criterion"]
        bounded += r["operators"] <= r["bound"]
        if r["independent"]:
            independent += 1
            attained += r["operators"] == r["bound"]
        else:
            dependent += 1
            fewer += r["operators"] < r["bound"]
    head = "(F) 300 sampled configurations: "
    check(head + "Theorem 1, the identity for every order", totals["identity"], totals["orders"])
    check(head + "Theorem 1, equal orientations give equal operators, at most a(G) of them", (decides, bounded), (300, 300))
    check(head + "Theorem 1, sources are killed and the range is orthogonal to sinks", totals["sources and sinks"], totals["orders"])
    check(head + "Theorem 3, idempotent iff equal to P_F", totals["idempotent iff P_F"], totals["orders"])
    check(head + "Theorem 4, the Gram criterion gives the same partition of the orders", criterion, 300)
    check(head + "107 are independent and give a(G) operators", (independent, attained), (107, 107))
    check(head + "more than half are dependent, and more than a third give fewer than a(G) operators", (dependent > 150, fewer > 100), (True, True))


def turn(d):
    return (-d[1], d[0])


def planar_kappa(vectors, order):
    """(numerator, denominator) with E_s = (numerator/denominator) (J d_last)(J d_first)^T, not reduced."""
    num, den = 1, dot(vectors[order[0]], vectors[order[0]]) * dot(vectors[order[-1]], vectors[order[-1]])
    for k in range(len(order) - 1):
        num *= dot(vectors[order[k + 1]], vectors[order[k]])
    for k in range(1, len(order) - 1):
        den *= dot(vectors[order[k]], vectors[order[k]])
    return num, den


def hamiltonian(vectors):
    n = len(vectors)
    return [s for s in permutations(range(n)) if all(dot(vectors[s[k]], vectors[s[k + 1]]) for k in range(n - 1))]


def planar_count(vectors):
    return len({key(m) for m in ambient_products([[v] for v in vectors])[1].values()})


def part_g(gen):
    formula = orders = reach = configurations = counted = flat = with_drop = 0
    for t in range(200):
        n = gen.choice((2, 3, 3, 4, 4))
        parallel_allowed = t % 4 == 3
        vectors = []
        while len(vectors) < n:
            v = (gen.between(-3, 3), gen.between(-3, 3))
            if v != (0, 0) and (parallel_allowed or all(v[0] * w[1] != v[1] * w[0] for w in vectors)):
                vectors.append(v)
        if rank(vectors) < 2:
            continue
        configurations += 1
        scale, ops = ambient_products([[v] for v in vectors])
        ham = set(hamiltonian(vectors))
        for order, m in ops.items():
            num, den = planar_kappa(vectors, order)
            last, first = turn(vectors[order[-1]]), turn(vectors[order[0]])
            orders += 1
            formula += m == [[Fr(scale * num, den) * p * q for q in first] for p in last]
            reach += (not any(map(any, m))) == (order not in ham)
        if not parallel_allowed:
            flat += 1
            with_drop += len(ham) < factorial(n)
            counted += len({key(m) for m in ops.values()}) == len(ham) + (len(ham) < factorial(n))
    check("(G) Theorem 5(a), closed formula for E_s in the plane, %d sampled configurations" % configurations, formula, orders)
    check("(G) Theorem 5(b), E_s = P_F iff two consecutive cuts are orthogonal, same configurations", reach, orders)
    check("(G) Theorem 5(c), h + [h < n!] operators for the %d configurations without parallel lines (n <= 4)" % flat, counted, flat)
    check("(G) both cases h = n! and h < n! occur in the sample", (0 < with_drop < flat), True)
    k3 = [(1, 0), (1, 1), (1, 2)]
    check("(G) (1,0), (1,1), (1,2): complete graph, rank 2, 6 operators", (len(hamiltonian(k3)), planar_count(k3)), (6, 6))
    par = [(1, 0), (2, 0), (1, 1)]
    check("(G) (1,0), (2,0), (1,1): complete graph, rank 2, 3 operators", (len(hamiltonian(par)), planar_count(par)), (6, 3))
    first = [(3, -2), (3, -1), (5, -4), (3, -4), (1, -1)]
    second = [(0, 1), (1, -4), (1, 1), (1, -2), (4, -1)]
    values = [abs(dot(p, q)) for p, q in combinations(first, 2)]
    check("(G) first quintuple: |inner products| 11, 23, 17, 5, 19, 13, 4, 31, 9, 7", values, [11, 23, 17, 5, 19, 13, 4, 31, 9, 7])
    check("(G) first quintuple: these ten numbers are pairwise coprime", all(gcd(p, q) == 1 for p, q in combinations(values, 2)), True)
    check("(G) both quintuples: complete graph and no two parallel",
          [all(dot(p, q) for p, q in combinations(f, 2)) and all(p[0] * q[1] != p[1] * q[0] for p, q in combinations(f, 2)) for f in (first, second)],
          [True, True])
    check("(G) first quintuple: 120 operators", planar_count(first), 120)
    check("(G) second quintuple: orders 12345 and 13425 have numerator -72 and the same denominator",
          (planar_kappa(second, (0, 1, 2, 3, 4)), planar_kappa(second, (0, 2, 3, 1, 4))[0]),
          ((-72, planar_kappa(second, (0, 2, 3, 1, 4))[1]), -72))
    ops = ambient_products([[v] for v in second])[1]
    check("(G) second quintuple: these two orders give one operator", ops[(0, 1, 2, 3, 4)] == ops[(0, 2, 3, 1, 4)], True)
    check("(G) second quintuple: 112 operators", planar_count(second), 112)
    r = study_configuration([[(1, 0)], [(1, 1)], [(1, 0)]])
    m = r["ops"][(0, 1, 2)]
    check("(G) Q_1 Q_2 Q_1 for d_1 = d_3 = (1,0), d_2 = (1,1): self-adjoint, not idempotent, edges present",
          (m == transpose(m), (0, 1, 2) in r["reach"], len(r["edges"])), (True, False, 3))


def part_h():
    """Words of length <= 7 over three independent cuts against words modulo ii = i and ij = ji for orthogonal pairs."""
    for name, g in (("generic complete graph", [[7, 2, -3], [2, 9, 4], [-3, 4, 11]]),
                    ("equal angles of 60 degrees", [[2, 1, 1], [1, 2, 1], [1, 1, 2]]),
                    ("path 1 - 2 - 3", [[7, 2, 0], [2, 9, 4], [0, 4, 11]])):
        commuting = {(i, j) for i in range(3) for j in range(3) if i != j and g[i][j] == 0}

        def append(word, letter):
            """Normal form of word + letter: drop the letter if it can move back to an equal one, else insert it sorted."""
            k = len(word)
            spot = k
            while k > 0:
                if word[k - 1] == letter:
                    return word
                if (word[k - 1], letter) not in commuting:
                    break
                k -= 1
                if word[k] > letter:
                    spot = k
            return word[:spot] + (letter,) + word[spot:]

        by_word = {(): identity(3)}
        layer = {(): identity(3)}
        consistent = True
        for _ in range(7):
            following = {}
            for word, m in layer.items():
                for i in range(3):
                    new = [list(map(Fr, row)) for row in m]
                    new[i] = [m[i][l] - Fr(sum(g[i][j] * m[j][l] for j in range(3))) / g[i][i] for l in range(3)]
                    w = append(word, i)
                    if w in by_word:
                        consistent = consistent and key(by_word[w]) == key(new)
                    else:
                        by_word[w] = new
                        following[w] = new
            layer = following
        del by_word[()]
        got = (consistent, len(by_word), len({key(m) for m in by_word.values()}))
        expected = 139 if commuting else 381
        check("(H) words of length 1 to 7, %s: %d classes, all with different operators" % (name, expected), got, (True, expected, expected))


def main():
    gen = Generator(20261224)
    part_a()
    part_b()
    part_c(gen)
    part_d()
    part_e(gen)
    part_f(gen)
    part_g(gen)
    part_h()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
