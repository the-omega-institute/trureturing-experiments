"""Ten conserved local rows improve the bare cross kinetic energy on the four-dimensional Regge lattice."""

from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from pathlib import Path
from runpy import run_path

import sympy as sp
from flint import fmpq, fmpq_mat

if not __debug__:
    raise RuntimeError(
        "Run the certificate without Python optimization so every exact check is active."
    )

ORIGIN = (0, 0, 0, 0)
V = [tuple(int(i == j) for i in range(4)) for j in range(4)] + [(-1,) * 4]


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def neg(a):
    return tuple(-x for x in a)


def canonical(e, shift):
    if min(e) < 0:
        return neg(e), add(shift, e)
    return e, shift


def row(a, b):
    w = Counter()
    ab = add(a, b)
    for edge, p, q, sign in ((ab, a, b, 1), (a, ab, b, -1), (b, ab, a, -1)):
        for shift, cf in ((add(p, q), 1), (p, -1), (q, -1), (ORIGIN, 1)):
            w[canonical(edge, shift)] += sign * cf
    return {k: v for k, v in w.items() if v}


def transform(M, z):
    return tuple(sum(a * b for a, b in zip(r, z)) for r in M)


def steps(z):
    return sum(z), z[0] + z[1] - z[2] - z[3]


def verify_symmetries_and_symbol():
    # Full displacement identity in each direction, before restriction.
    rows = [row(a, b) for a, b in combinations(V, 2)]
    for w in rows:
        div = Counter()
        for (e, p), c in w.items():
            for i, h in enumerate(e):
                div[add(p, e), i] += c * h
                div[p, i] -= c * h
        assert not any(div.values())

    # All 240 lattice isometries carry each row to one of these rows up to a common translation.
    def canon(weights):
        shift = neg(min(p for _, p in weights))
        return frozenset(
            (edge, add(base, shift), weight) for (edge, base), weight in weights.items()
        )

    templates = {canon(w) for w in rows}
    for pi in permutations(V):
        for sign in (-1, 1):
            M = tuple(tuple(sign * pi[j][i] for j in range(4)) for i in range(4))
            for w in rows:
                image = {
                    canonical(transform(M, e), transform(M, p)): c
                    for (e, p), c in w.items()
                }
                assert canon(image) in templates
    # On the double-odd sector four rows survive, and the squared norm of the cross polarization is 4.
    X, Y = sp.symbols("X Y", nonzero=True)
    amplitudes = []
    eps = {5: 1, 9: -1, 6: -1, 10: 1}
    for w in rows:
        A = 0
        for (e, p), c in w.items():
            n, m = steps(p)
            A += eps.get(sum(h << i for i, h in enumerate(e)), 0) * c * X**n * Y**m
        amplitudes.append(sp.expand(A))
    assert sum(amp != 0 for amp in amplitudes) == 4
    correction = (
        sum(a * a.subs({X: 1 / X, Y: 1 / Y}, simultaneous=True) for a in amplitudes)
        / 40
    )
    T, S = X + 1 / X, Y + 1 / Y
    assert sp.cancel(correction - (T - S) ** 2 / 10) == 0
    assert (
        sp.cancel(
            (12 - 2 * T * T - T * S) / 20 + correction - ((6 + S * S) / 10 - S * T / 4)
        )
        == 0
    )
    print(
        "10 rows, all four Ward identities, 240 signed simplex permutations, projected symbol verified"
    )
    return rows


def box_check(rows):
    mod = run_path(
        str(Path(__file__).with_name("ch39-regge-vector-sector-reflection.py"))
    )
    box = mod["Box"](8, 4)
    L = fmpq_mat(len(rows) * len(box.sites), box.D)
    for i, (n, m) in enumerate(box.sites):
        for j, w in enumerate(rows):
            for (e, p), c in w.items():
                dn, dm = steps(p)
                site, sg = box.red(n + dn, m + dm)
                mask = sum(h << l for l, h in enumerate(e))
                L[i * len(rows) + j, box.idx[site, mask]] += sg * c
    assert L * box.G == fmpq_mat(L.nrows(), box.G.ncols())
    box.Q -= (L.transpose() * L) / 10
    assert box.Q * box.G == fmpq_mat(box.D, box.G.ncols())
    sectors = {ch: mod["Sector"](box, ch) for ch in product((-1, 1), repeat=2)}
    sector_inertias = {ch: mod["inertia"](sector.K) for ch, sector in sectors.items()}
    assert sector_inertias == {
        (-1, -1): (16, 0, 0),
        (-1, 1): (32, 0, 16),
        (1, -1): (32, 0, 16),
        (1, 1): (94, 2, 32),
    }
    print("Sector inertias:", sector_inertias)
    A, B = sectors[1, -1], sectors[-1, 1]
    LA = mod["raw"](
        box, [((0, 0), 4, 1), ((1, -1), 7, 1), ((2, 0), 5, -1), ((0, 0), 5, -1)]
    )
    LB = mod["raw"](
        box, [((0, 0), 1, 1), ((1, 1), 13, 1), ((2, 0), 5, -1), ((0, 0), 5, -1)]
    )
    for pi in ((2, 3, 0, 1), (3, 2, 1, 0)):
        P = box.theta(pi, ORIGIN)
        assert P.transpose() * box.Q * P == box.Q
        R = B.cov(P.transpose() * A.half(0, 4), B.half(0, 4))
        r = B.cov(P.transpose() * LA, LB)[0, 0]
        assert R.rank() == 8
        assert A.cov(LA, LA)[0, 0] == fmpq(17675947, 12574016)
        assert -2 * abs(r) == fmpq(-18669775, 36150296)
        print(
            pi,
            "off-diagonal rank",
            R.rank(),
            "witness",
            -2 * abs(r),
            "variance A",
            A.cov(LA, LA)[0, 0],
        )


# Intrinsic angle derivatives on the six-triangle sheets.
def sq(a):
    return sp.Integer(sum(t * t for t in a)) - sp.Rational(sum(a) ** 2, 5)


def verify_intrinsic_row(a, b):
    ab = add(a, b)
    ring = (a, ab, b, neg(a), neg(ab), neg(b))
    measured = Counter()
    for p, q in zip(ring, ring[1:] + ring[:1]):
        r = add(q, neg(p))
        A, B, C = sq(p), sq(q), sq(r)
        area = sp.sqrt(4 * A * B - (A + B - C) ** 2) / 4
        assert area == sp.sqrt(15) / 10
        # Coefficients of minus the change of the angle in units 1/(4*area).
        # cos(angle)=(A+B-C)/(2 sqrt(A B)).
        for e, base, weight in (
            (r, p, -1),
            (p, ORIGIN, (A - B + C) / (2 * A)),
            (q, ORIGIN, (B - A + C) / (2 * B)),
        ):
            measured[canonical(e, add(ab, base))] += weight
    assert dict(measured) == row(a, b)
    return len(measured)


# Four-dimensional dihedral angles at each incident hinge.
def reference():
    edges = list(combinations(range(5), 2))
    coords = sp.Matrix(4, 4, lambda i, j: int(int(j) <= int(i)))
    g = sp.eye(4) - sp.ones(4) / 5
    inv = (coords * g * coords.T).inv()
    grad = (-sp.ones(1, 4)).col_join(sp.eye(4))
    normals = grad * inv * grad.T
    assert list(normals.diagonal()) == [2] * 5
    coeff = {}
    for i, j in edges:

        def dl(a, b, edge=(i, j)):
            return int(tuple(sorted((int(a), int(b)))) == edge)

        dgram = sp.Matrix(
            4,
            4,
            lambda a, b: sp.Rational(dl(0, a + 1) + dl(0, b + 1) - dl(a + 1, b + 1), 2),
        )
        dn = -grad * inv * dgram * inv * grad.T
        for k, l in edges:
            ct = -normals[k, l] / 2
            assert ct in (0, sp.Rational(1, 2))
            dc = -dn[k, l] / 2 - ct * (dn[k, k] + dn[l, l]) / 4
            if dc:
                coeff[k, l, i, j] = fmpq(int(dc.p), int(dc.q))
    return coeff


def star():
    hinges = defaultdict(Counter)
    counts = Counter()
    edge_variables = set()
    coeff = reference()
    for pi in permutations(V[:4]):
        chain = [ORIGIN]
        for v in pi:
            chain.append(add(chain[-1], v))
        for idx, center in enumerate(chain):
            p = [add(v, neg(center)) for v in chain]
            for i, j in combinations(range(5), 2):
                edge_variables.add(canonical(add(p[j], neg(p[i])), p[i]))
            for k, l in combinations([n for n in range(5) if n != idx], 2):
                h = tuple(sorted(p[m] for m in range(5) if m not in (idx, k, l)))
                counts[h] += 1
                for i, j in combinations(range(5), 2):
                    c = coeff.get((k, l, i, j))
                    if c:
                        hinges[h][canonical(add(p[j], neg(p[i])), p[i])] += c
    assert (
        len(edge_variables) == 180
        and len(hinges) == 150
        and set(counts.values()) == {4, 6}
    )
    return hinges, counts, sorted(edge_variables)


def sheet(a, b):
    ab = add(a, b)
    return {(e, add(p, neg(ab))): c for (e, p), c in row(a, b).items()}


def verify_hinge_rows():
    hinges, counts, edges = star()
    for a, b in combinations(V, 2):
        target = sheet(a, b)
        weights = {}
        for h in hinges:
            determinant = int(sp.Matrix((a, b, *h)).det())
            if determinant:
                assert abs(determinant) == 1
                weights[h] = fmpq(1, 6) if counts[h] == 4 else fmpq(2, 9)
        assert Counter(counts[h] for h in weights) == {4: 36, 6: 18}
        for e in edges:
            assert sum(w * hinges[h][e] for h, w in weights.items()) == target.get(e, 0)
    print(
        "120 incident simplices, 150 hinges and 180 edge variables: all 1800 ambient-versus-sheet derivative coefficients agree."
    )
    print(
        "Each measured sectional row sums actual angle deficits with coefficients 1/6 on 36 four-valent hinges and sqrt(3)/9 on 18 six-valent hinges."
    )


if __name__ == "__main__":
    rows = verify_symmetries_and_symbol()
    for a, b in combinations(V, 2):
        assert verify_intrinsic_row(a, b) == 12
    verify_hinge_rows()
    box_check(rows)
