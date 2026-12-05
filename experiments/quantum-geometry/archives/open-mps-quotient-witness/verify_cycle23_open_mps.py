"""Exact open-boundary MPS checks, followed by two independent Arb passes."""

from itertools import product
from functools import reduce

import flint
from flint import arb, ctx, fmpq
import mpmath
import sympy as s

I = s.I
M = s.Matrix
N = 5
CORE = (M([[1, 2], [3, 4]]), M([[5, 6], [7, 8]]))
CLUSTER = (M([[1, 1], [0, 0]]), M([[0, 0], [1, -1]]))
DIAGONAL = (s.eye(2), s.diag(1, 2))
GHZ = (s.diag(1, 0), s.diag(0, 1))
LEFT, RIGHT = M([[1, 0]]), M([1, 2])
ONES = M([[1, 1]])


def words(n):
    return list(product(range(2), repeat=n))


def word_matrix(core, word):
    return reduce(lambda a, b: a * core[b], word, s.eye(2))


def state(core, left, right, n=N):
    return {w: s.expand((left * word_matrix(core, w) * right)[0]) for w in words(n)}


def columns(psi, p, k, q):
    return M([[psi[a + u + b] for a in words(p) for b in words(q)]
              for u in words(k)])


def raw(psi, p, k, q):
    c = columns(psi, p, k, q)
    return (c * c.H).applyfunc(s.expand)


def flatten(x):
    return x.reshape(4, 1)


def spanning(core):
    return M.hstack(*(flatten(core[i] * core[j]) for i, j in words(2)))


def transfer(core, x):
    return sum((a * x * a.H for a in core), s.zeros(2)).applyfunc(s.expand)


def superoperator(core):
    return M.hstack(*(flatten(transfer(core, s.eye(4)[:, j].reshape(2, 2)))
                      for j in range(4)))


def grams(core, rho, count):
    out = [rho]
    for _ in range(count):
        out.append(transfer(core, out[-1]))
    return out


def chart(t):
    # The three rows and four columns are the first three rows of kernelMatrix.
    a, b, c, d, e, f, g, h = t
    rows = M([[a, b, -a, -e], [c, d, -b, -f], [e, f, -c, -g]])
    minor = rows[:, :3]
    delta = s.expand(minor.det(method="bird"))
    left_num = [s.expand(M.hstack(minor[:, :2], -rows[:, 3]).det(method="bird")), delta]
    slices = [M([[a, b], [e, f]]), M([[c, d], [g, h]])]
    basis_num = M(2, 2, lambda j, k: sum(left_num[i] * t[4*i + 2*j + k] for i in range(2)))
    numerators = [z * basis_num.adjugate() for z in slices]
    factors = (delta, basis_num.det(method="bird"),
               (numerators[0] + numerators[1]).det(method="bird"),
               a*f - b*e, a*d - b*c)
    return tuple(map(s.expand, factors)), basis_num, numerators, left_num


def reconstructed(factors, numerators, left_num):
    delta, det_basis = factors[:2]
    assert delta and det_basis
    return (tuple(z.applyfunc(lambda v: s.cancel(v * delta / det_basis)) for z in numerators),
            M([[s.cancel(v / delta) for v in left_num]]))


def boundary_gram(core, left, q, m):
    contraction = M(2, 8, lambda k, w: left[w // 4] * left[(w // 2) % 2] if w % 2 == k else 0)
    tail = contraction * q * contraction.H
    return (superoperator(core).inv() ** m * flatten(tail)).reshape(2, 2)


def invariants(core):
    a, b = core
    return a.trace(), a.det(), b.trace(), b.det(), (a*b).trace()


def chart_core(z):
    c, a, b, d, e = z
    return (M([[a, b], [1-c*a, -c*b]]), M([[d, e], [-c*d, 1-c*e]]))


def direction_columns(core, left, right, da, dl, dr):
    out = {}
    for w in words(N):
        val = (dl * word_matrix(core, w) * right + left * word_matrix(core, w) * dr)[0]
        for j, bit in enumerate(w):
            val += (left * word_matrix(core, w[:j]) * da[bit] *
                    word_matrix(core, w[j+1:]) * right)[0]
        out[w] = val
    return columns(out, 0, 3, 2)


def real_entries(h):
    return [s.re(h[i, j]) for i in range(8) for j in range(i, 8)] + [
        s.im(h[i, j]) for i in range(8) for j in range(i+1, 8)]


def verify_jacobians(z, sigma, eta, expected):
    # The polynomial density in upstream x equals sigma times the density
    # with right boundary (1, eta). Use first-order dual numbers for the core.
    core = chart_core(z)
    left, right = M([[z[0], 1]]), M([1, eta])
    c = columns(state(core, left, right), 0, 3, 2)
    assert sigma * c*c.H == expected
    epsilon = s.Symbol("epsilon", real=True)
    cols = []
    for j in range(13):
        perturbed = list(z)
        if j < 10:
            perturbed[j % 5] += epsilon * (1 if j < 5 else I)
        da = [a.diff(epsilon).subs(epsilon, 0) for a in chart_core(perturbed)]
        dl = M([[s.diff(perturbed[0], epsilon), 0]])
        dr = M([0, int(j == 11) + I*int(j == 12)])
        dc = direction_columns(core, left, right, da, dl, dr)
        cols.append(M(real_entries(sigma*(dc*c.H+c*dc.H) + int(j == 10)*c*c.H)))
    jac = M.hstack(*cols)
    rows = jac.T.rref()[1]
    minor = jac[list(rows), :].det()
    assert len(rows) == 13 and minor != 0
    print("Quotient-to-prefix Jacobian rank, row indices, minor:", len(rows), rows, minor)

    c_raw = columns(state(CORE, LEFT, RIGHT), 0, 3, 2)
    raw_cols = []
    for j in range(24):
        direction = [s.S.Zero]*12
        direction[j % 12] = I if j >= 12 else s.S.One
        da = [M(2, 2, direction[:4]), M(2, 2, direction[4:8])]
        dc = direction_columns(CORE, LEFT, RIGHT, da, M([direction[8:10]]), M(direction[10:12]))
        raw_cols.append(M(real_entries(dc*c_raw.H + c_raw*dc.H)))
    raw_jac = M.hstack(*raw_cols)
    pivots = raw_jac.rref()[1]
    assert len(pivots) == 13
    print("Raw-parameter-to-prefix Jacobian rank and pivot columns:", len(pivots), pivots)


def check_schmidt(psi, core, left, right):
    left_grams = grams(tuple(a.H for a in core), left.H*left, 5)
    right_grams = grams(core, right*right.H, 5)
    out = []
    for k in range(1, 5):
        product_gram = left_grams[k] * right_grams[N-k]
        trace, determinant = product_gram.trace(), product_gram.det()
        c = columns(psi, 0, k, N-k)
        assert c.rank() == 2
        assert trace == (c*c.H).trace()
        assert 2*determinant == trace**2 - ((c*c.H)**2).trace()
        assert determinant > 0
        out.append((trace, determinant))
    return out


def check_collision():
    # The second state conjugates every entry, including the boundaries.
    core = (M([[-2-2*I, -1], [1+I, I]]), M([[0, 1-2*I], [0, 1-2*I]]))
    left, right = M([[I, 1]]), M([1, -1])
    psi = state(core, left, right)
    phi = state(tuple(a.conjugate() for a in core), left.conjugate(), right.conjugate())
    assert phi == {w: v.conjugate() for w, v in psi.items()}
    q2, q3 = raw(psi, 0, 2, 3), raw(psi, 0, 3, 2)
    assert q2 == raw(phi, 0, 2, 3)
    assert q3[0, 1] == -4000 + 7000*I and raw(phi, 0, 3, 2)[0, 1] == -4000 - 7000*I
    for matrix in (q3, q3.conjugate()):
        factors, _, nums, left_num = chart(matrix[:, 0])
        assert all(factors)
        canonical, _ = reconstructed(factors, nums, left_num)
        assert s.expand(superoperator(canonical).det(method="bird")) != 0
    p = spanning(core).det(method="bird").expand()
    d = superoperator(core).det(method="bird").expand()
    assert p == -560+1920*I and d == 1000
    print("Gaussian integer collision (spanning det, transfer det):", p, d)
    print("Gaussian integer shared two-site prefix:", q2.tolist())
    print("Gaussian integer distinguishing three-site entries:", q3[0, 1], q3[0, 1].conjugate())


def exact():
    assert 24 - 11 == 13
    assert [4*2**k - 4 for k in range(1, 5)] == [4, 12, 28, 60]
    assert 12 < 13 <= 28
    for name, core, ranks in zip(("TT", "TF", "FT", "FF"),
                                (CORE, CLUSTER, DIAGONAL, GHZ),
                                ((4, 4), (4, 2), (2, 4), (2, 2))):
        p, e = spanning(core), superoperator(core)
        dual = superoperator(tuple(a.H for a in core))
        assert (p.rank(), e.rank()) == ranks and dual == e.H
        print(name, "spanning (rank, det), transfer (rank, det), dual det, charpoly:",
              (p.rank(), p.det()), (e.rank(), e.det()), dual.det(), e.charpoly().as_expr())
    assert sorted(superoperator(CLUSTER).eigenvals().items()) == [(0, 3), (2, 1)]
    assert superoperator(DIAGONAL).eigenvals() == {2: 1, 3: 2, 5: 1}
    assert superoperator(GHZ).eigenvals() == {0: 2, 1: 2}

    psi = state(CORE, LEFT, RIGHT)
    pref, interior = raw(psi, 0, 3, 2), raw(psi, 1, 3, 1)
    print("TT amplitudes (lexicographic):", list(psi.values()))
    print("TT rawPrefix(3,2):", pref.tolist())
    print("TT rawInterior(1,3,1):", interior.tolist())
    assert raw(psi, 0, 2, 3).rank() == pref.rank() == 2
    assert interior.rank() == 4 and pref.trace() == interior.trace()
    t = pref[:, 0]  # fixedTensor: the probe is e_000.
    factors, basis_num, numerators, left_num = chart(t)
    assert all(factors)
    canonical, canonical_left = reconstructed(factors, numerators, left_num)
    u = M([[1, 2], [5, 6]])
    assert u.det() and canonical_left*u == 2*LEFT
    assert all(2*a*u == u*b for a, b in zip(canonical, CORE))
    assert invariants(tuple(2*a for a in canonical)) == invariants(CORE)
    assert superoperator(canonical).det() == superoperator(CORE).det() / 4**4
    h = boundary_gram(canonical, canonical_left, pref, 2)
    r = 2**4 * u * RIGHT
    assert h == r*r.H
    z = [canonical_left[0], *list(canonical[0][0, :]), *list(canonical[1][0, :])]
    sigma, eta = h[0, 0], h[1, 0]/h[0, 0]
    assert state(canonical, canonical_left, r) == psi
    print("TT t, minor, basisNum, all chart factors, chartPoly:",
          list(t), factors[0], basis_num.tolist(), factors, s.prod(factors))
    print("TT canonical, det transfer(canonical), and g:", canonical, superoperator(canonical).det(), u)
    print("TT trace/det tuple original, canonical:", invariants(CORE), invariants(canonical))
    print("TT quotient x:", [*(s.re(v) for v in z), *(s.im(v) for v in z), sigma, s.re(eta), s.im(eta)])
    verify_jacobians(z, sigma, eta, pref)
    for name, core, l, b in [("original", CORE, LEFT, RIGHT),
                              ("canonical", canonical, canonical_left, r)]:
        for side, seq in [("L", grams(tuple(a.H for a in core), l.H*l, 5)),
                          ("R", grams(core, b*b.H, 5))]:
            for k, gram in enumerate(seq[1:], 1):
                assert gram == gram.H and gram[0, 0] > 0 and gram.det() > 0
                print(name, side, k, "Gram, determinant:", gram.tolist(), gram.det())

    for core, b1, b2 in [(CLUSTER, M([1, 0]), M([0, 1])), (GHZ, M([1, 1]), M([1, -1]))]:
        first, second = state(core, ONES, b1), state(core, ONES, b2)
        assert sum(x.conjugate()*y for x, y in zip(first.values(), second.values())) == 0
        assert any(first.values()) and any(second.values())
        if core == CLUSTER:
            assert transfer(core, b1*b1.H) == transfer(core, b2*b2.H) == s.eye(2)
            assert all(raw(first, 0, k, 5-k) == raw(second, 0, k, 5-k) for k in range(1, 5))
            cluster_cuts = check_schmidt(first, core, ONES, b1)
            assert check_schmidt(second, core, ONES, b2) == cluster_cuts
            assert all(trace == 32 and determinant == 256 for trace, determinant in cluster_cuts)
            v = M(s.symbols("v:8"))
            assert chart(raw(first, 0, 3, 2)*v)[0][3] == 0
            print("Cluster all four proper prefixes collide, overlap zero; first slice determinant vanishes.")
        else:
            target = s.diag(1, 0, 0, 0, 0, 0, 0, 1)
            for split in [(0, 3, 2), (1, 3, 1)]:
                assert raw(first, *split) == raw(second, *split) == target
            print("GHZ prefix and interior target diagonal:", list(target.diagonal()), "overlap:", 0)
    diagonal_prefix = raw(state(DIAGONAL, ONES, ONES.T), 0, 3, 2)
    v = M(s.symbols("v:8"))
    assert chart(diagonal_prefix*v)[0][0] == s.prod(chart(diagonal_prefix*v)[0]) == 0
    print("Diagonal five-site symbolic minor and chart vanish for all probes.")
    check_collision()
    # This separate singular core tests the polynomial-only chart directly.
    singular = (M([[2, 2], [2, 4]]), M([[4, -1], [4, -2]]))
    first = state(singular, LEFT, M([1, 1]))
    second = state(singular, LEFT, M([1, -1]))
    q3 = raw(first, 0, 3, 2)
    assert raw(second, 0, 3, 2) == q3
    assert abs(sum(x.conjugate()*y for x, y in zip(first.values(), second.values()))) < q3.trace()
    factors, _, nums, left_num = chart(q3[:, 0])
    assert all(factors) and spanning(singular).det() == 20000
    assert superoperator(reconstructed(factors, nums, left_num)[0]).rank() == 2
    print("Singular polynomial-chart witness (chart factors):", factors)
    cuts = check_schmidt(psi, CORE, LEFT, RIGHT)
    for k, (trace, determinant) in enumerate(cuts, 1):
        assert trace**2 > 4*determinant
        print("TT cut", k, "norm squared, determinant and normalized discriminant:",
              trace, determinant, 1-4*determinant/trace**2)
    return cuts, cluster_cuts


def ball(x):
    r = s.Rational(x)
    return arb(fmpq(int(r.p), int(r.q)))


def enclosures(bits, cuts, cluster_cuts):
    ctx.prec = bits
    # Three disjoint sign-changing intervals account for all roots of the cubic.
    char = superoperator(CORE).charpoly()
    x = char.gen
    cubic, remainder = s.div(char.as_expr(), x + 4, x)
    assert remainder == 0
    coefficients = [int(c) for c in s.Poly(cubic, x).all_coeffs()]

    def sign_at(u):
        value = arb(0)
        for c in coefficients:
            value = value*u + c
        assert not value.contains(0)
        return 1 if value > 0 else -1

    roots = []
    for a, b in [(-3, -2), (0, 1), (200, 201)]:
        lo, hi = arb(a), arb(b)
        sign_lo = sign_at(lo)
        assert sign_lo != sign_at(hi)
        for _ in range(bits-32):
            mid = (lo+hi)/2
            assert mid.is_exact()
            if sign_at(mid) == sign_lo:
                lo = mid
            else:
                hi = mid
        assert sign_at(lo) == sign_lo and sign_at(hi) == -sign_lo
        roots.append(arb((hi+lo)/2, (hi-lo)/2))
    out = {"transfer eigenvalue -4": arb(-4)}
    out.update({f"transfer cubic root {j}": root for j, root in enumerate(roots, 1)})
    assert roots[-1] > max(abs(root) for root in roots[:-1]) and roots[-1] > 4
    out["transfer spectral radius"] = roots[-1]
    for name, spectrum in [("Cluster", [0, 0, 0, 2]), ("diagonal", [2, 3, 3, 5]),
                           ("GHZ", [0, 0, 1, 1])]:
        out.update({f"{name} transfer eigenvalue {j}": arb(v) for j, v in enumerate(spectrum, 1)})
    for name, data in [("TT", cuts), ("Cluster", cluster_cuts)]:
        for k, (trace, determinant) in enumerate(data, 1):
            d = ball(1 - 4*determinant / s.Integer(trace)**2)
            hi = (1 + d.sqrt()) / 2
            lo = (1 - d.sqrt()) / 2
            entropy = -hi*hi.log_base(2) - lo*lo.log_base(2) if name == "TT" else arb(1)
            assert lo > 0
            if name == "TT":
                assert hi > lo and entropy < 1
            else:
                assert hi == lo == ball(s.Rational(1, 2))
            for key, value in [("mu_high", hi), ("mu_low", lo), ("entropy bits", entropy)]:
                out[f"{name} cut {k} {key}"] = value
    # Explicit outward rounding gives independent passes comparable margins.
    margin = arb(0, arb(2)**(-bits+32))
    return {key: val if val.is_exact() else val + margin for key, val in out.items()}


def main():
    assert (flint.__version__, flint.__FLINT_VERSION__, s.__version__, mpmath.__version__) == (
        "0.9.0", "3.6.0", "1.14.0", "1.3.0")
    ctx.threads = 1
    print("python-flint 0.9.0, FLINT 3.6.0, threads 1, SymPy 1.14.0, mpmath 1.3.0")
    cuts, cluster_cuts = exact()
    low = enclosures(256, cuts, cluster_cuts)
    high = enclosures(320, cuts, cluster_cuts)
    points = nonpoints = 0
    for key, b256 in low.items():
        b320 = high[key]
        if b256.is_exact() or b320.is_exact():
            assert b256.is_exact() and b320.is_exact() and b256 == b320, key
            points += 1
        else:
            assert b256.contains_interior(b320), key
            nonpoints += 1
    for bits, data in [(256, low), (320, high)]:
        ctx.prec = bits
        for key, value in data.items():
            print(f"Arb {bits:3} {key}: {value}")
    print(f"Arb comparisons: {nonpoints} strict containments; {points} identical exact point pairs.")


if __name__ == "__main__":
    main()
