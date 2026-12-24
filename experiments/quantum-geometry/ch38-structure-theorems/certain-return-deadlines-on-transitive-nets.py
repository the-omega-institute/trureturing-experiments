#!/usr/bin/env python3
"""Finite checks for the note certain-return-deadlines-on-transitive-nets.md.

A net is a real symmetric matrix K indexed by N nodes.  A signal starts at one
node x, evolves by U = exp(-i tau K), and after every tick a detector asks
whether it is at x.  s_n is the probability that all of the first n answers are
"no".  The signal has a finite deadline if s_n = 0 for some n.  Each line names
the statement of the note it tests:

  Thm 1         deadline <=> equal weights on all m-th roots of one number
  Thm 2         all resolving tau with a deadline, for one node of any net
  Thm 3         the mean return time counts the phases
  Thm 4         the deadlines of a net with equivalent nodes, at every tau > 0
  Thm 5         weights on a basis of F_2^r: the 2-adic law
  Thm 6         the doubling clock
  Prop 7        what goes wrong without each hypothesis
  Prop 8        the net of 13 jewels
  Lemma 13      subset sums that represent every residue modulo 2^r once

Arithmetic is exact unless a line says "floating point".  An exact phase is a
root of unity z^e with z = exp(-2 pi i/M), and a number of Q(z) is a list of M
rational coefficients.  It is zero exactly when the cyclotomic polynomial
divides it.  The protocol is run from its definition: apply U, delete the
component along the start, test whether anything is left.

"Every tau" means the following.  If the signal has a deadline d, then all
differences of occupied eigenvalues are multiples of 2 pi/(d tau) (Thm 1), and
d is at most the number of eigenvalues.  For integer eigenvalues whose
differences have greatest common divisor g this leaves only the values
tau = 2 pi a/(d g).  They are all tested.

Standard library only, no input files, no random numbers.  Exit status 1 if any
check fails.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt, lcm, pi, sqrt
import cmath
import sys

CHECKS = FAILS = 0
PART = ""


def check(claim, got, expected=True):
    global CHECKS, FAILS
    CHECKS += 1
    claim = f"{PART}: {claim}"
    if got == expected:
        print(f"ok   {claim}")
    else:
        FAILS += 1
        print(f"FAIL {claim}: got {got}, expected {expected}")
    sys.stdout.flush()


# ------------------------------------------------ exact numbers in Q(zeta_M)

@lru_cache(maxsize=None)
def cyclotomic(m):
    """Coefficients of the m-th cyclotomic polynomial, constant term first."""
    p = [-1] + [0] * (m - 1) + [1]
    for d in range(1, m):
        if m % d == 0:
            q = cyclotomic(d)
            out = [0] * (len(p) - len(q) + 1)
            for i in range(len(out) - 1, -1, -1):
                c = out[i] = p[i + len(q) - 1]
                if c:
                    for j, b in enumerate(q):
                        p[i + j] -= c * b
            p = out
    return tuple(p)


def is_zero(a):
    """Is sum a[i] zeta^i = 0, where zeta is a primitive len(a)-th root of 1?"""
    if not any(a):
        return True
    m = len(a)
    phi = cyclotomic(m)
    deg = len(phi) - 1
    low = [(j, b) for j, b in enumerate(phi[:-1]) if b]
    a = list(a)
    for i in range(m - 1, deg - 1, -1):
        c = a[i]
        if c:
            for j, b in low:
                a[i - deg + j] -= c * b
    return not any(a[:deg])


def turn(a, e):
    """Multiply by zeta^e."""
    e %= len(a)
    return a[-e:] + a[:-e] if e else a


def times(a, b):
    m = len(a)
    out = [0] * m
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[(i + j) % m] += x * y
    return out


def equal(a, b):
    return is_zero([x - y for x, y in zip(a, b)])


# ------------------------------------------------ the protocol, exactly

def deadline_atoms(weights, exps, m):
    """First n with s_n = 0, or None.

    The start v is the sum of orthogonal eigenvectors v_j of U with positive
    integer squared lengths proportional to weights[j] and eigenvalues
    zeta_m^exps[j].  The state is sum c_j v_j, up to a common factor.  By Lemma 10
    only the ticks up to the dimension of the cyclic space need to be tested.
    """
    total = sum(weights)
    one = [1] + [0] * (m - 1)
    c = [one] * len(weights)
    for n in range(1, len(weights) + 1):
        c = [turn(x, e) for x, e in zip(c, exps)]
        a = [sum(col) for col in zip(*([w * t for t in x] for w, x in zip(weights, c)))]
        c = [[total * t - y for t, y in zip(x, a)] for x in c]
        if all(is_zero(x) for x in c):
            return n
        k = gcd(*(t for x in c for t in x))
        if k > 1:
            c = [[t // k for t in x] for x in c]
    return None


def criterion(weights, exps, m):
    """Thm 1: the deadline predicted from the weights and phases, or None."""
    cls = {}
    for w, e in zip(weights, exps):
        cls[e % m] = cls.get(e % m, 0) + w
    d = len(cls)
    if len(set(cls.values())) > 1 or len({d * e % m for e in cls}) > 1:
        return None
    return d


def projections(K, eigs):
    """Eigenprojections of a rational symmetric K whose spectrum is eigs.

    Lagrange interpolation.  Returns None unless K P = lambda P for all of them,
    the P add up to the identity and none is zero.
    """
    n = len(K)
    out = []
    for lam in eigs:
        P = [[F(int(i == j)) for j in range(n)] for i in range(n)]
        for mu in eigs:
            if mu != lam:
                P = [[(sum(r[k] * K[k][j] for k in range(n) if r[k]) - mu * r[j]) / F(lam - mu)
                      for j in range(n)] for r in P]
        out.append(P)
    for lam, P in zip(eigs, out):
        if not any(map(any, P)):
            return None
        if any(sum(K[i][k] * P[k][j] for k in range(n) if K[i][k]) != lam * P[i][j]
               for i in range(n) for j in range(n)):
            return None
    if any(sum(P[i][j] for P in out) != int(i == j) for i in range(n) for j in range(n)):
        return None
    return out


def deadline_nodes(K, eigs, tau_over_2pi, x, ticks=None):
    """The protocol in the coordinates of the nodes.  Spectrum rational."""
    Ps = projections(K, eigs)
    if Ps is None:
        return "wrong spectrum"
    n = len(K)
    ph = [F(l) * tau_over_2pi for l in eigs]
    m = lcm(*(p.denominator for p in ph))
    exps = [int(p * m) for p in ph]
    q = lcm(*(e.denominator for P in Ps for r in P for e in r))
    Ps = [[[int(e * q) for e in r] for r in P] for P in Ps]
    w = [[int(i == x)] + [0] * (m - 1) for i in range(n)]
    for tick in range(1, (ticks or n) + 1):
        new = [[0] * m for _ in range(n)]
        for P, e in zip(Ps, exps):
            for i, row in enumerate(P):
                acc = [0] * m
                for p, col in zip(row, w):
                    if p:
                        acc = [s + p * t for s, t in zip(acc, col)]
                new[i] = [s + t for s, t in zip(new[i], turn(acc, e))]
        new[x] = [0] * m
        w = new
        if all(is_zero(c) for c in w):
            return tick
        k = gcd(*(t for c in w for t in c))
        if k > 1:
            w = [[t // k for t in c] for c in w]
    return None


# ------------------------------------------------ every tau, integer spectra

@lru_cache(maxsize=None)
def scan(spec):
    """spec: tuple of (integer, multiplicity), smallest integer 0, gcd 1.

    Returns {(a, d): deadline} for all reduced fractions a/d in [0,1) with d at
    most the number of eigenvalues, where tau = 2 pi (a/d)/g, together with the
    truth of "simulation = Thm 1" for all of them.
    """
    out, agree = {}, True
    ks, ms = zip(*spec)
    for d in range(1, len(ks) + 1):
        for a in range(d):
            if gcd(a, d) == 1:
                exps = [a * k % d for k in ks]
                got = deadline_atoms(ms, exps, d)
                agree &= got == criterion(ms, exps, d)
                if got is not None:
                    out[a, d] = got
    return out, agree


def reduced(values):
    """Integer spectrum with multiplicities -> (normal form for scan, g)."""
    lo = min(values)
    g = gcd(*(v - lo for v in values)) or 1
    cnt = {}
    for v in values:
        cnt[(v - lo) // g] = cnt.get((v - lo) // g, 0) + 1
    return tuple(sorted(cnt.items())), g


def ladder(values):
    """Condition (ii) of Theorem 4: distinct, and complete modulo N after division by g."""
    spec, _ = reduced(values)
    n = len(values)
    return len(spec) == n and sorted(k % n for k, _ in spec) == list(range(n))


def resolving(spec, a, d):
    return len({a * k % d for k, _ in spec}) == len(spec)


def walsh(w):
    w = list(w)
    h = 1
    while h < len(w):
        for i in range(0, len(w), 2 * h):
            for j in range(i, i + h):
                w[j], w[j + h] = w[j] + w[j + h], w[j] - w[j + h]
        h *= 2
    return w


def net(w):
    """K(x, y) = w(x + y) on F_2^r, nodes written as integers."""
    return [[w[x ^ y] for y in range(len(w))] for x in range(len(w))]


def span(vectors):
    s = {0}
    for v in vectors:
        s |= {x ^ v for x in s}
    return s


def cube(weights):
    w = [0] * 2 ** len(weights)
    for i, a in enumerate(weights):
        w[1 << i] = a
    return w


def v2(a):
    a = abs(a)
    return (a & -a).bit_length() - 1


def circulant(w):
    n = len(w)
    return [[w[(y - x) % n] for y in range(n)] for x in range(n)]


# ------------------------------------------------ floating point

def protocol_float(U, x, ticks):
    """[s_0, ..., s_ticks] for a unitary matrix U and the start delta_x."""
    n = len(U)
    w = [complex(i == x) for i in range(n)]
    s = [1.0]
    for _ in range(ticks):
        w = [sum(a * b for a, b in zip(row, w)) for row in U]
        w[x] = 0j
        s.append(sum(abs(z) ** 2 for z in w))
    return s


def expi(K, tau):
    """exp(-i tau K) by scaling, Taylor series and squaring."""
    n = len(K)
    size = max(sum(abs(tau * v) for v in r) for r in K)
    j = max(0, int(size).bit_length() + 1)
    B = [[-1j * tau * v / 2 ** j for v in r] for r in K]

    def mul(P, Q):
        cols = list(zip(*Q))
        return [[sum(map(lambda s, t: s * t, r, c)) for c in cols] for r in P]

    E = [[complex(i == k) for k in range(n)] for i in range(n)]
    T = E
    for k in range(1, 18):
        T = [[v / k for v in r] for r in mul(T, B)]
        E = [[a + b for a, b in zip(r, t)] for r, t in zip(E, T)]
    for _ in range(j):
        E = mul(E, E)
    return E


# ================================================================ Theorem 1
PART = "Thm 1"


def compositions(total, parts):
    for cut in combinations(range(1, total), parts - 1):
        cut = (0,) + cut + (total,)
        yield [b - a for a, b in zip(cut, cut[1:])]


for m, total, top in ((4, 8, 4), (5, 10, 5), (6, 6, 6), (8, 8, 8), (9, 9, 4), (12, 12, 3)):
    cases = bad = closing = 0
    for size in range(1, top + 1):
        for rest in combinations(range(1, m), size - 1):
            for ws in compositions(total, size):
                exps = (0,) + rest
                got = deadline_atoms(ws, exps, m)
                cases += 1
                bad += got != criterion(ws, exps, m)
                closing += got is not None
    check(f"up to {top} phases among the {m}-th roots of 1 with weights in (1/{total})Z: "
          f"in all {cases} cases the protocol closes exactly when the criterion holds "
          f"({closing} close)", bad, 0)
check("38.6, angle eps = pi a/q with q <= 24 and weights 1/2, 1/2: no deadline for 0 < eps < pi/2",
      {deadline_atoms((1, 1), (a, -a % (2 * q)), 2 * q) for q in range(1, 25)
       for a in range(1, q) if 2 * a < q}, {None})
check("38.6, angle eps = pi/2: certain return at tick 2", deadline_atoms((1, 1), (1, 3), 4), 2)
half = [[F(1, 2)] * 2] * 2
check("K = ((1/2,1/2),(1/2,1/2)): spectrum 0, 1 is a ladder, tau = 2 pi/3 is resolving, no deadline",
      (ladder([0, 1]), deadline_nodes(half, [0, 1], F(1, 3), 0)), (True, None))
check("the same K at tau = pi: certain return at tick 2", deadline_nodes(half, [0, 1], F(1, 2), 0), 2)

# ================================================================ Theorem 2
PART = "Thm 2"
for m, top in ((2, 12), (3, 12), (4, 12), (5, 10), (6, 9)):
    cases = good = bad = 0
    for rest in combinations(range(1, top + 1), m - 1):
        if gcd(*rest) != 1:
            continue
        ks = (0,) + rest
        spec = tuple((k, 1) for k in ks)
        found, agree = scan(spec)
        comp = len({k % m for k in ks}) == m
        cases += 1
        good += comp
        got = {f: d for f, d in found.items() if resolving(spec, *f)}
        bad += not (agree and got == ({(a, m): m for a in range(m) if gcd(a, m) == 1} if comp else {}))
    check(f"{m} equal weights, spectra of {m} integers from 0..{top} with least element 0 and gcd 1: the "
          f"resolving tau with a deadline are 2 pi p/({m} beta*) with gcd(p,{m}) = 1 if the spectrum is "
          f"complete modulo {m} ({good} of {cases} spectra), and there are none otherwise", bad, 0)

# ================================================================ Theorem 3
PART = "Thm 3"
petersen_nodes = list(combinations(range(5), 2))
petersen = [[int(not set(a) & set(b)) for b in petersen_nodes] for a in petersen_nodes]
MEAN = [("cube, weights 1,1,1", net(cube((1, 1, 1))), [3, 1, -1, -3]),
        ("cube, weights 1,1,2", net(cube((1, 1, 2))), [4, 2, 0, -2, -4]),
        ("Z/6, weights 1/3 at distance 1 and 5/6 at distance 3",
         circulant([0, F(1, 3), 0, F(5, 6), 0, F(1, 3)]), [F(3, 2), F(1, 2), F(-1, 2), F(-3, 2)]),
        ("Petersen graph", petersen, [3, 1, -2]),
        ("square, weights 1,3", net(cube((1, 3))), [4, 2, -2, -4])]


def mean_return(K, eigs, tau, x):
    Ps = projections(K, eigs)
    n = len(K)
    U = [[sum(cmath.exp(-1j * tau * float(l)) * float(P[i][j]) for l, P in zip(eigs, Ps))
          for j in range(n)] for i in range(n)]
    w = [complex(i == x) for i in range(n)]
    total, s = 0.0, 1.0
    for _ in range(20000):
        total += s
        w = [sum(a * b for a, b in zip(row, w)) for row in U]
        w[x] = 0j
        s = sum(abs(z) ** 2 for z in w)
        if s < 1e-14:
            break
    return round(total, 6)


for name, K, eigs in MEAN:
    Ps = projections(K, eigs)
    n = len(K)
    check(f"{name}: the weight of each eigenvalue is multiplicity/N at every node",
          all(P[x][x] == F(sum(P[y][y] for y in range(n)), n) for P in Ps for x in range(n)))
    check(f"{name}: mean return time {len(eigs)} = number of eigenvalues at tau = 0.7 and 1.1 "
          "(floating point, 6 decimals)", [mean_return(K, eigs, t, 0) for t in (0.7, 1.1)],
          [float(len(eigs))] * 2)
check("cube, weights 1,1,1, tau = pi/2 and pi/3: mean return times 2 and 3, the numbers of "
      "different phases (floating point)",
      [mean_return(MEAN[0][1], MEAN[0][2], t, 0) for t in (pi / 2, pi / 3)], [2.0, 3.0])

# ================================================================ Theorem 4
PART = "Thm 4"


def cayley_values(orders, n_exp, classes, weights):
    """Twice the eigenvalues of the Cayley net on a product of cyclic groups."""
    cos2 = {2: [2, -2], 3: [2, -1, -1], 4: [2, 0, -2, 0], 6: [2, 1, -1, -2, -1, 1]}[n_exp]
    vals = []
    for chi in product(*map(range, orders)):
        s = 0
        for cl, w in zip(classes, weights):
            if w:
                for g in cl:
                    s += w * cos2[sum(a * b * (n_exp // o) for a, b, o in zip(chi, g, orders)) % n_exp]
        vals.append(s)
    return vals


def generated(orders, gens):
    seen, todo = {tuple(0 for _ in orders)}, [tuple(0 for _ in orders)]
    while todo:
        x = todo.pop()
        for g in gens:
            y = tuple((a + b) % o for a, b, o in zip(x, g, orders))
            if y not in seen:
                seen.add(y)
                todo.append(y)
    return len(seen)


def judge(vals, tally):
    """Theorem 4 for one net and every tau."""
    n = len(vals)
    spec, _ = reduced(vals)
    found, agree = scan(spec)
    lad = ladder(vals)
    full = {f for f, d in found.items() if d == n}
    tally["nets"] += 1
    tally["ladders"] += lad
    tally["closings"] += len(found)
    ok = (agree and all(n % d == 0 for d in found.values())
          and all((d == n) == resolving(spec, *f) for f, d in found.items())
          and full == ({(a, n) for a in range(1, n, 2)} if lad else set()))
    tally["bad"] += not ok


GROUPS = [("Z/2", (2,), 2, 6), ("(Z/2)^2", (2, 2), 2, 6), ("(Z/2)^3", (2, 2, 2), 2, None),
          ("Z/3", (3,), 3, 6), ("Z/4", (4,), 4, 6), ("Z/6", (6,), 6, 6),
          ("Z/2 x Z/4", (2, 4), 4, 3), ("(Z/3)^2", (3, 3), 3, 3), ("Z/2 x Z/6", (2, 6), 6, 2)]
for name, orders, n_exp, top in GROUPS:
    els = [g for g in product(*map(range, orders)) if any(g)]
    classes = sorted({tuple(sorted({g, tuple(-a % o for a, o in zip(g, orders))})) for g in els})
    values = (0, 1, 2, 4) if top is None else range(top + 1)
    tally = dict(nets=0, ladders=0, closings=0, bad=0)
    for ws in product(values, repeat=len(classes)):
        gens = [g for cl, w in zip(classes, ws) if w for g in cl]
        if generated(orders, gens) < len(els) + 1:
            continue
        judge(cayley_values(orders, n_exp, classes, ws), tally)
    text = "0,1,2,4" if top is None else f"0..{top}"
    check(f"{name}, all {tally['nets']} connected nets with weights {text}, every tau: each deadline "
          "divides N, it is N exactly at resolving tau, and these tau are 2 pi p/(N beta*) with p odd "
          "if (ii) holds and none otherwise", tally["bad"], 0)
    # On (Z/2)^2 the differences to the top eigenvalue are twice the sums of two weights.
    sums = [(a + b, a + c, b + c) for a, b, c in product(range(7), repeat=3) if (a > 0) + (b > 0) + (c > 0) > 1]
    pairs = sum(sorted(v // gcd(*t) % 4 for v in t) == [1, 2, 3] for t in sums)
    want = {"Z/2": 6, "(Z/2)^2": pairs, "(Z/2)^3": 672}.get(name, 0)
    check(f"{name}: {want} of these nets satisfy (ii)", tally["ladders"], want)
tally = dict(nets=0, ladders=0, closings=0, bad=0)
judge([3] + [1] * 5 + [-2] * 4, tally)
check("Petersen graph, every tau: the only deadline is tick 1 at the full revival tau = 2 pi k",
      (tally["bad"], scan(reduced([3] + [1] * 5 + [-2] * 4)[0])[0]), (0, {(0, 1): 1}))
same, cases = True, 0
for name, K, eigs in MEAN:
    n = len(K)
    unit = lcm(*(F(l).denominator for l in eigs))
    vals = [int(l * unit) for l in eigs]
    g = gcd(*(v - vals[0] for v in vals))
    mult = [int(sum(P[x][x] for x in range(n))) for P in projections(K, eigs)]
    for d in range(1, len(eigs) + 1):
        for a in range(1, d + 1):
            if gcd(a, d) == 1:
                cases += 1
                same &= (deadline_nodes(K, eigs, F(a * unit, d * g), n - 1, len(eigs))
                         == deadline_atoms(mult, [a * (v - vals[0]) // g for v in vals], d))
check(f"the protocol run on the nodes and run on the eigenspaces with weights multiplicity/N agree "
      f"({cases} pairs of a net and a tau)", same)


def closes_exactly(w, ticks):
    """Protocol on F_2^r at tau = 2 pi/(N beta*): exact node amplitudes.

    Returns (all return amplitudes before the last tick are 0, the state at the
    last tick is a phase times the start).
    """
    n = len(w)
    vals = walsh(w)
    g = gcd(*(v - vals[0] for v in vals))
    exps = [(v - vals[0]) // g % n for v in vals]
    state = [[int(x == 0)] + [0] * (n - 1) for x in range(n)]
    before = True
    for tick in range(1, ticks + 1):
        cols = [walsh(c) for c in zip(*state)]
        modes = [turn(list(row), e) for row, e in zip(zip(*cols), exps)]
        back = [walsh(c) for c in zip(*modes)]
        state = [list(row) for row in zip(*back)]
        state = [[t // n for t in row] for row in state] if tick > 1 else state
        if tick < ticks:
            before &= is_zero(state[0])
    after = all(is_zero(row) for row in state[1:])
    unit = any(equal(state[0], turn([n] + [0] * (n - 1), e)) for e in range(n))
    return before, after and unit


def automorphisms(K):
    """Number of permutations preserving K, by backtracking."""
    n = len(K)
    count = 0
    stack = [()]
    while stack:
        im = stack.pop()
        i = len(im)
        if i == n:
            count += 1
            continue
        for y in range(n):
            if y not in im and K[y][y] == K[i][i] and all(K[y][im[j]] == K[i][j] for j in range(i)):
                stack.append(im + (y,))
    return count


ladders = []
connected = basis = 0
for ws in product((0, 1, 2, 4), repeat=7):
    supp = [t for t in range(1, 8) if ws[t - 1]]
    if len(span(supp)) == 8:
        connected += 1
        if ladder(walsh((0,) + ws)):
            ladders.append((0,) + ws)
            basis += len(supp) == 3
check("(Z/2)^3 with weights 0,1,2,4: of 15984 connected nets 672 satisfy (ii), 168 of them with "
      "weights on a basis and 504 not", (connected, len(ladders), basis, len(ladders) - basis),
      (15984, 672, 168, 504))
check("in all 672 the return amplitude is 0 at ticks 1..7 and the state at tick 8 is a phase times "
      "the start", {closes_exactly(w, 8) for w in ladders}, {(True, True)})
check("all 672 have exactly 8 automorphisms, the translations",
      {automorphisms(net(w)) for w in ladders}, {8})

# ================================================================ Lemma 13
PART = "Lemma 13"


def complete(a):
    sums = [0]
    for x in a:
        sums += [s + x for s in sums]
    n = len(sums)
    return len({s % n for s in sums}) == n


for r, pool, text in ((1, range(1, 65), "1..64"), (2, range(1, 65), "1..64"), (3, range(1, 41), "1..40"),
                      (4, range(1, 25), "1..24"), (5, range(1, 18), "1..17"),
                      (6, (1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48), "{1,2,3,4,6,8,12,16,24,32,48}")):
    cases = good = bad = 0
    for a in combinations_with_replacement(pool, r):
        c = complete(a)
        cases += 1
        good += c
        bad += c != (sorted(map(v2, a)) == list(range(r)))
    check(f"r = {r}, all {cases} multisets from {text}: the subset sums are complete modulo {2 ** r} "
          f"exactly when the valuations are 0..{r - 1} ({good} cases)", bad, 0)
signed = [x for x in range(-20, 21) if x]
cases = bad = 0
for r in (1, 2, 3):
    for a in combinations_with_replacement(signed, r):
        cases += 1
        bad += complete(a) != (sorted(map(v2, a)) == list(range(r)))
check(f"r <= 3, all {cases} multisets of nonzero integers from -20..20", bad, 0)

# ================================================================ Theorem 5
PART = "Thm 5"


def law(ws):
    vals = sorted(map(v2, ws))
    return vals == list(range(vals[0], vals[0] + len(ws)))


for r, pool in ((1, range(1, 9)), (2, range(1, 9)), (3, range(1, 9)), (4, range(1, 9)),
                (2, [x for x in range(-6, 7) if x]), (3, [x for x in range(-6, 7) if x])):
    n = 2 ** r
    cases = good = bad = 0
    for ws in combinations_with_replacement(pool, r):
        vals = walsh(cube(ws))
        spec, _ = reduced(vals)
        lad = ladder(vals)
        cases += 1
        good += lad
        ks, ms = zip(*spec)
        got = deadline_atoms(ms, [k % n for k in ks], n) if len(ks) == n else None
        bad += not (lad == law(ws) == (got == n))
    check(f"r = {r}, all {cases} multisets of weights from {min(pool)}..{max(pool)} on a basis: (ii), "
          f"the 2-adic law and an exact deadline {n} at tau = 2 pi/({n} beta*) agree ({good} nets)", bad, 0)

for ws, closes in (((1, 2), True), ((1, 3), False), ((1, 4), False)):
    vals = walsh(cube(ws))
    spec, g = reduced(vals)
    found, _ = scan(spec)
    check(f"square with weights {ws[0]},{ws[1]}: 4 different eigenvalues, and a deadline at a resolving "
          f"tau {'exists' if closes else 'does not exist'}",
          (len(set(vals)), any(resolving(spec, *f) for f in found)), (4, closes))

# ================================================================ Theorem 6
PART = "Thm 6"


def doubling_clock(r):
    """Exact states of the net with weights 1,2,..,2^(r-1) at tau = pi/N, times N."""
    n = 2 ** r
    m = 2 * n                                    # zeta = exp(-i pi/N)
    vals = walsh(cube([2 ** i for i in range(r)]))
    state = [[n * int(x == 0)] + [0] * (m - 1) for x in range(n)]
    yield 0, state
    for k in range(1, n + 1):
        cols = [walsh(c) for c in zip(*state)]
        modes = [turn(list(row), v) for row, v in zip(zip(*cols), vals)]
        back = [walsh(c) for c in zip(*modes)]
        state = [[t // n for t in row] for row in zip(*back)]
        yield k, state


def product_state(r, k):
    """N times the tensor product of cos(t)|0> - i sin(t)|1>, t = pi 2^(i-1) k/N."""
    m = 2 ** (r + 1)
    out = [[1] + [0] * (m - 1)]
    for i in range(r):
        a = 2 ** i * k                           # exp(-i t) = zeta^a
        plus = [[s + t for s, t in zip(turn(c, a), turn(c, -a))] for c in out]
        minus = [[s - t for s, t in zip(turn(c, a), turn(c, -a))] for c in out]
        out = plus + minus
    return out


for r in range(1, 7):
    n = 2 ** r
    formula = zeros = True
    last = None
    for k, state in doubling_clock(r):
        formula &= all(equal(x, y) for x, y in zip(state, product_state(r, k)))
        if 0 < k < n:
            zeros &= is_zero(state[0])
        last = state
    end = is_zero([last[0][0] + n] + last[0][1:]) and all(is_zero(x) for x in last[1:])
    check(f"N = {n}, tau = pi/{n}: the product formula holds at ticks 0..{n}, the return amplitude is 0 "
          f"at ticks 1..{n - 1}, and the state at tick {n} is minus the start", (formula, zeros, end),
          (True, True, True))
states = [s for k, s in doubling_clock(3) if k < 8]
gram = all(equal([sum(c) for c in zip(*(times([a[-i] for i in range(16)], b) for a, b in zip(s, t)))],
                 [64 * (i == j)] + [0] * 15)
           for i, s in enumerate(states) for j, t in enumerate(states))
check("N = 8: the 8 states are orthonormal (full Gram matrix)", gram)
half_state = [s for k, s in doubling_clock(6) if k == 32][0]
check("N = 64: at tick 32 the signal sits at the neighbour across the bond of weight 1",
      [x for x in range(64) if not is_zero(half_state[x])], [1])

# ================================================================ Proposition 7
PART = "Prop 7"
c111 = net(cube((1, 1, 1)))
check("cube with equal weights, tau = pi/2: tick 2, tau is not resolving, 4 eigenvalues",
      (deadline_nodes(c111, [3, 1, -1, -3], F(1, 4), 0),
       len({F(l, 4) % 1 for l in (3, 1, -1, -3)})), (2, 2))
z6 = circulant([0, F(1, 3), 0, F(5, 6), 0, F(1, 3)])
eig6 = [F(3, 2), F(1, 2), F(-1, 2), F(-3, 2)]
check("Z/6 with weights 1/3 and 5/6, tau = 2 pi/3: tick 3, tau is not resolving, 4 eigenvalues",
      (deadline_nodes(z6, eig6, F(1, 3), 0), len({l / 3 % 1 for l in eig6})), (3, 3))
two_edges = [[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]]
check("not connected: two separate edges, tau = pi/2 resolving, tick 2 while N = 4",
      deadline_nodes(two_edges, [1, -1], F(1, 4), 0), 2)
signed6 = circulant([0, 1, 0, -2, 0, 1])
check("negative weight: Z/6 with weights 1 and -2, tau = 2 pi/9 resolving, tick 3 while N = 6",
      (deadline_nodes(signed6, [3, 0, -3], F(1, 9), 0), len({F(l, 9) % 1 for l in (3, 0, -3)})), (3, 3))
# path a - b - c: sqrt2 = z + z^-1 with z = exp(-i pi/4); at tau = pi/(2 sqrt2) the phases are -i, 1, i
root2 = [0, 1, 0, 0, 0, 0, 0, 1]
check("sqrt2 as a sum of two 8th roots of 1", equal(times(root2, root2), [2] + [0] * 7))


def path_deadline(p, x):
    """The protocol on the path at tau = p pi/(2 sqrt2), numbers times 4 in Q(zeta_8)."""
    # 4 P_{+-sqrt2} = (1, +-sqrt2, 1; +-sqrt2, 2, +-sqrt2; 1, +-sqrt2, 1), 4 P_0 = (2,0,-2; 0,0,0; -2,0,2)
    def scaled(k):
        return [k] + [0] * 7
    out = None
    U = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            even = (i + j) % 2 == 0
            up = scaled(2 if i == j == 1 else 1) if even else root2
            dn = up if even else [-t for t in root2]
            zero = scaled((2 if i == j else -2) if even and i != 1 else 0)
            U[i][j] = [a + b + c for a, b, c in zip(turn(up, 2 * p), turn(dn, -2 * p), zero)]
    w = [scaled(int(i == x)) for i in range(3)]
    for tick in range(1, 4):
        w = [[sum(c) for c in zip(*(times(U[i][j], w[j]) for j in range(3)))] for i in range(3)]
        w[x] = [0] * 8
        if all(is_zero(c) for c in w):
            out = tick
            break
    return out


check("nodes not equivalent: middle of the path a-b-c, tau = p pi/(2 sqrt2): tick 2 for odd p, tick 1 "
      "for even p", [path_deadline(p, 1) for p in range(1, 9)], [2, 1] * 4)
check("end of the path a-b-c, weights 1/4, 1/2, 1/4: no deadline for odd p, where tau is resolving; tick 2 "
      "for p = 2, 6 and tick 1 for p = 4, 8", [path_deadline(p, 0) for p in range(1, 9)], [None, 2, None, 1] * 2)
w124 = (0, 1, 2, 4)
check("weights 1,2,4 on 01,10,11: spectrum 7,1,-3,-5, tick 4 at tau = pi/4, no basis support",
      (sorted(walsh(w124), reverse=True), deadline_nodes(net(w124), [7, 1, -3, -5], F(1, 8), 0)),
      ([7, 1, -3, -5], 4))

# ================================================================ Proposition 8
PART = "Prop 8"
ico = [[0] * 12 for _ in range(12)]
edges = [(0, i) for i in range(1, 6)] + [(11, i) for i in range(6, 11)]
edges += [(i, i % 5 + 1) for i in range(1, 6)] + [(5 + i, 5 + i % 5 + 1) for i in range(1, 6)]
edges += [(i, 5 + i) for i in range(1, 6)] + [(i, 5 + i % 5 + 1) for i in range(1, 6)]
for a, b in edges:
    ico[a][b] = ico[b][a] = 1


def matmul(P, Q):
    cols = list(zip(*Q))
    return [[sum(a * b for a, b in zip(r, c) if a and b) for c in cols] for r in P]


def shifted(P, k):
    return [[v - k * (i == j) for j, v in enumerate(r)] for i, r in enumerate(P)]


def zero_matrix(P):
    return not any(map(any, P))


A2 = matmul(ico, ico)
far = [[int(i != j and not ico[i][j] and not A2[i][j]) for j in range(12)] for i in range(12)]
A_far = matmul(ico, far)
check("icosahedron: 30 edges, degree 5, one opposite vertex each, and A^2 = 5 + 2A + 2AJ, where J exchanges "
      "opposite vertices",
      (len(edges), {sum(r) for r in ico}, {sum(r) for r in far},
       all(A2[i][j] == 5 * (i == j) + 2 * ico[i][j] + 2 * A_far[i][j] for i in range(12) for j in range(12))),
      (30, {5}, {1}, True))
check("icosahedron: (A-5)(A+1)(A^2-5) = 0",
      zero_matrix(matmul(matmul(shifted(ico, 5), shifted(ico, -1)), shifted(A2, 5))))


def carries(K, y):
    """Is there an automorphism that sends node 0 to y?"""
    n = len(K)
    stack = [(y,)]
    while stack:
        im = stack.pop()
        i = len(im)
        if i == n:
            return True
        stack += [im + (z,) for z in range(n)
                  if z not in im and all(K[z][im[j]] == K[i][j] for j in range(i))]
    return False


check("icosahedron: every vertex is the image of vertex 0 under an automorphism",
      all(carries(ico, y) for y in range(12)))


def r5_mul(a, b):
    """Product in Q(sqrt5), pairs (u, v) = u + v sqrt5."""
    return (a[0] * b[0] + 5 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def r5_pow(a, n):
    out = (F(1), F(0))
    for _ in range(n):
        out = r5_mul(out, a)
    return out


power, traces = shifted([[0] * 12 for _ in range(12)], -1), []
moments_ok = True
for n in range(4):
    want = (F(5) ** n + 5 * F(-1) ** n) / 12
    r = r5_pow((F(0), F(1)), n)
    s = r5_pow((F(0), F(-1)), n)
    want = (want + F(3, 12) * (r[0] + s[0]), F(3, 12) * (r[1] + s[1]))
    moments_ok &= all((F(power[x][x]), F(0)) == want for x in range(12))
    power = matmul(power, ico)
check("icosahedron: at every vertex the weights of 5, sqrt5, -1, -sqrt5 are 1/12, 1/4, 5/12, 1/4", moments_ok)

BONDS = [F(1, 100), F(3, 10), F(1, 2), F(1), F(5, 4), F(2), F(15, 2), F(100)]
LAZY = [F(1, 1000), F(1, 4), F(1, 2), F(1)]


def model(kind, c, eps):
    """(matrix similar to K by a diagonal matrix, p(0), kappa, 12 b^2, gamma)."""
    base = [[F(v) for v in r] + [c] for r in ico] + [[c] * 12 + [F(0)]]
    if kind == "walk":
        base = [[v / sum(r) for v in r] for r in base]
        kappa, b2 = eps / (5 + c), eps ** 2 * c / (12 * (5 + c))
    else:
        kappa, b2 = eps, (eps * c) ** 2
    K = [[eps * v + (1 - eps) * (i == j) for j, v in enumerate(r)] for i, r in enumerate(base)]
    return K, 1 - eps, kappa, 12 * b2, 1 - eps


for kind in ("walk", "adjacency"):
    annih = weights = numbers = True
    for c in BONDS:
        for eps in LAZY:
            K, p0, kap, B, gam = model(kind, c, eps)
            p5, pm1 = p0 + 5 * kap, p0 - kap
            tr, det = p5 + gam, p5 * gam - B
            X = shifted(K, p0)
            Y = shifted(matmul(X, X), 5 * kap ** 2)
            K2 = matmul(K, K)
            Z = [[K2[i][j] - tr * K[i][j] + det * (i == j) for j in range(13)] for i in range(13)]
            annih &= zero_matrix(matmul(matmul(shifted(K, pm1), Y), Z))
            Pn = shifted([[F(0)] * 13 for _ in range(13)], -1)
            Mn = [[F(1), F(0)], [F(0), F(1)]]
            for n in range(5):
                r, s = r5_pow((p0, kap), n), r5_pow((p0, -kap), n)
                outer = (F(1, 4) * (r[0] + s[0]) + F(5, 12) * pm1 ** n + Mn[0][0] / 12,
                         F(1, 4) * (r[1] + s[1]))
                weights &= all((Pn[x][x], F(0)) == outer for x in range(12)) and Pn[12][12] == Mn[1][1]
                Pn = matmul(Pn, K)
                Mn = matmul(Mn, [[p5, B], [F(1), gam]])
            gap2 = (p5 - gam) ** 2 + 4 * B
            want = (eps * (5 + 2 * c) / (5 + c)) ** 2 if kind == "walk" else eps ** 2 * (25 + 48 * c ** 2)
            numbers &= gap2 == want and p5 + gam - 2 * pm1 == 7 * kap and p5 - gam == 5 * kap
    head = f"{kind} model, {len(BONDS)} bond weights c and {len(LAZY)} values of eps"
    check(f"{head}: (K-p(-1))(K-p(sqrt5))(K-p(-sqrt5))(K-l+)(K-l-) = 0", annih)
    check(f"{head}: the first five moments at every node are those of the atoms in the note", weights)
    check(f"{head}: gap formula, p(5)+gamma-2p(-1) = 7 kappa, p(5)-gamma = 5 kappa", numbers)

# Atoms of an outer jewel: weight = u + v t with t = cos^2(phi) in (0,1).
ATOMS = {"E(sqrt5)": (F(1, 4), F(0)), "E(-1)": (F(5, 12), F(0)), "E(-sqrt5)": (F(1, 4), F(0)),
         "f+": (F(0), F(1, 12)), "f-": (F(1, 12), F(-1, 12))}


def partitions(items):
    if not items:
        yield []
        return
    for rest in partitions(items[1:]):
        yield [[items[0]]] + rest
        for i in range(len(rest)):
            yield rest[:i] + [[items[0]] + rest[i]] + rest[i + 1:]


possible, count = [], 0
for part in partitions(list(ATOMS)):
    count += 1
    target = F(1, len(part))
    ts, alive = None, True                       # ts = None: every t in (0,1) still allowed
    for block in part:
        u = sum(ATOMS[a][0] for a in block) - target
        v = sum(ATOMS[a][1] for a in block)
        if v == 0:
            alive &= u == 0
        else:
            t = -u / v
            alive &= 0 < t < 1 and (ts is None or ts == t)
            ts = t
    if alive:
        possible.append((sorted(sorted(b) for b in part), ts))
check("outer jewel: of the 52 ways to group the five atoms only two give classes of equal weight, for "
      "any 0 < cos^2(phi) < 1: all together, or {E(-1),f+,f-} and {E(sqrt5),E(-sqrt5)}",
      (count, sorted(possible, key=str)),
      (52, sorted([([sorted(ATOMS)], None), ([["E(-1)", "f+", "f-"], ["E(-sqrt5)", "E(sqrt5)"]], None)],
                  key=str)))
check("49 k^2 = 20 l^2 has no solution with 1 <= k, l <= 10000 (sqrt5 is irrational)",
      [k for k in range(1, 10001) if 49 * k * k % 20 == 0 and isqrt(49 * k * k // 20) ** 2 * 20 == 49 * k * k], [])

bad = 0
for c in BONDS:
    big = 5 + c, c                               # proportional to the weights of the centre at l-, l+
    q = lcm(big[0].denominator, big[1].denominator)
    found, agree = scan(((0, int(big[0] * q)), (1, int(big[1] * q))))
    bad += not (agree and found == {(0, 1): 1})
check("walk model, centre, every tau: weights (5+c)/(5+2c) and c/(5+2c), the only deadline is tick 1 at "
      "tau (l+ - l-) in 2 pi Z", bad, 0)
check("walk model: 1 and 1 - eps - eps c/(5+c) are the eigenvalues of the 2 x 2 block, and the centre has "
      "weight c/(5+2c) at the first",
      all((lambda p5, B, gam, lo: (1 - p5) * (1 - gam) == B and (lo - p5) * (lo - gam) == B
           and (1 - p5) / (1 - lo) == c / (5 + 2 * c))(1 - e + 5 * e / (5 + c), e ** 2 * c / (5 + c), 1 - e,
                                                      1 - e - e * c / (5 + c)) for c in BONDS for e in LAZY))
check("adjacency model, c = 5/4, eps = 1: block eigenvalues 15/2 and -5/2, centre weights 1/4 and 3/4, "
      "every tau: the only deadline is tick 1",
      (all((l - 5) * l == 12 * F(5, 4) ** 2 for l in (F(15, 2), F(-5, 2))), (F(15, 2) - 5) / 10,
       scan(((0, 3), (1, 1)))), (True, F(1, 4), ({(0, 1): 1}, True)))

quad = [[F(v, 4) for v in r] + [F(1)] for r in A2] + [[F(1)] * 12 + [F(9, 4)]]
eigs = [F(5, 4), F(1, 4), F(33, 4)]
check("K = ((A^2/4, 1), (1, 9/4)), tau = pi: an outer jewel has deadline 2 and the centre 1",
      (deadline_nodes(quad, eigs, F(1, 2), 0, 4), deadline_nodes(quad, eigs, F(1, 2), 12, 4)), (2, 1))

loop5 = [[float(v) for v in r] + [1.0] for r in ico] + [[1.0] * 12 + [5.0]]
s = protocol_float(expi(loop5, pi / (4 * sqrt(3))), 12, 2)
check("adjacency model, c = 1, with an extra self-weight 5 at the centre, tau = pi/(4 sqrt3): the centre "
      "has survival 1 at tick 1 and 0 at tick 2 (floating point, 1e-9)",
      (abs(s[1] - 1) < 1e-9, abs(s[2]) < 1e-9), (True, True))

least, unit, centre = 1.0, 0.0, 0.0
runs = 0
for kind in ("walk", "adjacency"):
    for c in (0.3, 1.0, sqrt(5), 2.0, 7.5):
        for eps in (0.25, 1.0):
            kap = eps / (5 + c) if kind == "walk" else eps
            deg = [5 + c] * 12 + [12 * c]
            raw = [[float(v) for v in r] + [c] for r in ico] + [[c] * 12 + [0.0]]
            K = [[eps * v / (sqrt(deg[i] * deg[j]) if kind == "walk" else 1) + (1 - eps) * (i == j)
                  for j, v in enumerate(r)] for i, r in enumerate(raw)]
            gap = eps * (5 + 2 * c) / (5 + c) if kind == "walk" else eps * sqrt(25 + 48 * c * c)
            for tau in (2 * pi / gap, 0.7, 1.9, pi / (sqrt(5) * kap), 2 * pi / (7 * kap)):
                U = expi(K, tau)
                least = min(least, min(protocol_float(U, 0, 5)))
                runs += 1
                unit = max(unit, max(abs(sum(abs(z) ** 2 for z in r) - 1) for r in U))
                if tau == 2 * pi / gap:
                    centre = max(centre, protocol_float(U, 12, 1)[1])
check(f"both models, {runs} runs with c in 0.3, 1, sqrt5, 2, 7.5, eps in 1/4, 1 and five tau each: the "
      "survival of an outer jewel stays above 1e-6 through tick 5 (floating point)",
      (runs, unit < 1e-9, least > 1e-6), (100, True, True))
check("in the same runs with tau = 2 pi/(l+ - l-) the centre has survival 0 at tick 1 (floating point, 1e-9)",
      centre < 1e-9)

print(f"{CHECKS} checks, {FAILS} failures")
sys.exit(1 if FAILS else 0)
