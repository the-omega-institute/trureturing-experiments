#!/usr/bin/env python3
"""Exact algebra, integer census, and rigorously nested FLINT-Arb enclosures."""

from fractions import Fraction
from itertools import product

import flint
import mpmath as mp
import sympy as sp
from flint import arb, acb, ctx

Q = sp.Rational
I = sp.I
eye = sp.eye
kron = sp.kronecker_product
pauli = (sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -I], [I, 0]]),
         sp.diag(1, -1))
bell_vectors = tuple(sp.Matrix(v) for v in
                     ([1, 0, 0, 1], [1, 0, 0, -1], [0, 1, 1, 0], [0, 1, -1, 0]))
bell_projectors = tuple(v * v.T / 2 for v in bell_vectors)
vertices = ((1, -1, 1), (-1, 1, 1), (1, 1, -1), (-1, -1, -1))
exact_values = set()


def register(value):
    if isinstance(value, (tuple, list, sp.MatrixBase)):
        for entry in value:
            register(entry)
    else:
        value = sp.sympify(value)
        assert value.is_number
        exact_values.update(map(sp.simplify, value.as_real_imag()))


def report(label, value):
    register(value)
    print(f"{label} = {value}")


def partial_transpose(rho):
    return sp.Matrix(4, 4, lambda r, c: rho[2 * (c // 2) + r % 2, 2 * (r // 2) + c % 2])


def spin_flip(rho):
    flip = kron(pauli[1], pauli[1])
    return (flip * rho.conjugate() * flip).applyfunc(sp.simplify)


def bell_geometry():
    t = sp.symbols("t1 t2 t3", real=True)
    rho = (eye(4) + sum((ti * kron(p, p) for ti, p in zip(t, pauli)), sp.zeros(4))) / 4
    eigenvalues = tuple((1 + sum(a * b for a, b in zip(v, t))) / 4 for v in vertices)
    for vector, eigenvalue in zip(bell_vectors, eigenvalues):
        assert (rho * vector - eigenvalue * vector).applyfunc(sp.simplify) == sp.zeros(4, 1)
    assert sum(eigenvalues) == 1
    assert sum((v * val for v, val in zip(map(sp.Matrix, vertices), eigenvalues)),
               sp.zeros(3, 1)).applyfunc(sp.expand) == sp.Matrix(t)
    reflected = rho.subs(t[1], -t[1])
    assert (partial_transpose(rho) - reflected).applyfunc(sp.simplify) == sp.zeros(4)
    assert spin_flip(rho) == rho.applyfunc(sp.simplify)
    reflected_normals = tuple((x, -y, z) for x, y, z in vertices)
    assert set(vertices + reflected_normals) == set(product((-1, 1), repeat=3))
    for t0 in vertices:
        assert sorted(val.subs(dict(zip(t, t0))) for val in eigenvalues) == [0, 0, 0, 1]
    reflected_values = {val.subs(t[1], -t[1]) for val in eigenvalues}
    assert reflected_values == {sp.expand(Q(1, 2) - val) for val in eigenvalues}

    def simplex_volume(points):
        origin, *other = map(sp.Matrix, points)
        return abs(sp.Matrix.hstack(*(v - origin for v in other)).det()) / 6

    tetrahedron = simplex_volume(vertices)
    e1, e2, e3 = eye(3).columnspace()
    origin = sp.zeros(3, 1)
    octahedron = sum(simplex_volume((origin, a * e1, b * e2, c * e3))
                     for a, b, c in product((-1, 1), repeat=3))
    corner_volumes = tuple(simplex_volume(
        [v] + [tuple(Q(a + b, 2) for a, b in zip(v, w)) for w in vertices if w != v])
        for v in vertices)
    assert (tetrahedron, octahedron, corner_volumes) == (Q(8, 3), Q(4, 3), (Q(1, 3),) * 4)
    assert sum(corner_volumes) + octahedron == tetrahedron
    report("tetrahedron, octahedron, four corners", (tetrahedron, octahedron, corner_volumes))

    # Choose (t1,t2,t3) = (x,-y,z) and order x >= y >= z.
    x, y, z = sp.symbols("x y z", nonnegative=True)
    faces = tuple(sp.expand(4 * val.subs(dict(zip(t, (x, -y, z))))) for val in eigenvalues)
    assert set(faces) == {1 + x + y + z, 1 - x - y + z, 1 + x - y - z, 1 - x + y - z}
    binding = 1 - x - y + z
    assert [sp.expand(face - binding) for face in faces if face != binding] == [
        2 * x + 2 * y, 2 * x - 2 * z, 2 * y - 2 * z
    ]
    assert sp.expand(y - (x + y - 1)) == 1 - x
    assert sp.simplify((1 / sp.sqrt(2))**2 + (1 / sp.sqrt(2))**2) == 1
    volume = sp.simplify(24 * sp.integrate(
        (1 - x) * (x - sp.sqrt(1 - x**2)), (x, 1 / sp.sqrt(2), 1)))
    assert volume == 4 + 4 * sp.sqrt(2) - 3 * sp.pi
    fractions = (octahedron / tetrahedron,
                 sp.expand((tetrahedron - octahedron - volume) / tetrahedron),
                 sp.expand(volume / tetrahedron))
    assert sp.simplify(sum(fractions)) == 1
    report("CHSH volume, one corner cap", (volume, volume / 4))
    report("volume fractions (separable, entangled CHSH-local, violating)", fractions)
    report("CHSH integration constants", (sp.sqrt(2), 1 / sp.sqrt(2), sp.pi, sp.pi / 4))

    mp.mp.dps = 115
    cutoff = 1 / mp.sqrt(2)
    # Integrate y last, so the lower x boundary switches at y = 1/sqrt(2).
    independent = 12 * (mp.quad(lambda y: (1 - mp.sqrt(1 - y*y))**2, [0, cutoff])
                        + mp.quad(lambda y: (1 - y)**2, [cutoff, 1]))
    assert abs(independent - mp.mpf(str(volume.evalf(115)))) < mp.mpf("1e-110")
    print(f"independent mpmath quadrature = {mp.nstr(independent, 108)}")
    return volume


def census(denominator):
    counts = [0, 0, 0]
    bounds = range(-denominator, denominator + 1)
    for k in product(bounds, repeat=3):
        if any(denominator + sum(a * b for a, b in zip(v, k)) < 0 for v in vertices):
            continue
        top_two = sum(sorted(t*t for t in k)[1:])
        if sum(map(abs, k)) <= denominator:
            assert top_two <= denominator**2
            counts[0] += 1
        elif top_two <= denominator**2:
            counts[1] += 1
        else:
            counts[2] += 1
    return (sum(counts), *counts)


def werner(p):
    return (1 - p) * eye(4) / 4 + p * bell_projectors[3]


def squared_norm(values):
    return sp.simplify(sum(v*v for v in values))


def spectrum(matrix):
    return tuple(sorted(matrix.eigenvals(multiple=True)))


def pauli_data(rho):
    r = [(rho * kron(p, eye(2))).trace().simplify() for p in pauli]
    s = [(rho * kron(eye(2), p)).trace().simplify() for p in pauli]
    correlation = sp.Matrix(3, 3, lambda i, j: (rho * kron(pauli[i], pauli[j])).trace().simplify())
    return r, s, correlation


def pure_state(a, b):
    column = sp.Matrix([a, 0, 0, b])
    return column * column.T / (a*a + b*b)


def pure_identities():
    a, b, c, d = sp.symbols("a b c d", complex=True)
    amplitude = sp.Matrix([[a, b], [c, d]])
    entries = sp.Matrix(list(amplitude))
    rho = entries * entries.H
    marginal_a = sp.Matrix(2, 2, lambda i, j: sum(rho[2*i+k, 2*j+k] for k in range(2)))
    marginal_b = sp.Matrix(2, 2, lambda i, j: sum(rho[2*k+i, 2*k+j] for k in range(2)))
    assert marginal_a == amplitude * amplitude.H
    assert marginal_b == amplitude.T * amplitude.conjugate()
    delta = amplitude.det() * amplitude.det().conjugate()
    norm2 = sp.expand(marginal_a.trace())
    assert sp.expand(marginal_b.trace() - norm2) == 0
    for marginal in (marginal_a, marginal_b):
        assert sp.expand(marginal.det() - delta) == 0
        bloch = [(marginal * p).trace() for p in pauli]
        assert sp.expand(sum(v*v for v in bloch) - norm2**2 + 4 * delta) == 0
    flip = kron(pauli[1], pauli[1])
    overlap = (entries.H * flip * entries.conjugate())[0]
    assert sp.expand(overlap * overlap.conjugate() - 4 * delta) == 0
    assert sp.expand((rho*rho).trace() - norm2**2) == 0
    pauli_basis = [kron(p, q) for p, q in product((eye(2), *pauli), repeat=2)]
    assert sp.Matrix(16, 16, lambda i, j: (pauli_basis[i] * pauli_basis[j]).trace()) == 4 * eye(16)
    r, s, corr = pauli_data(rho)
    assert sp.expand(sum(v*v for v in [*r, *s, *corr]) - 3 * norm2**2) == 0
    assert sp.expand(sum(v*v for v in corr) - norm2**2 - 8*delta) == 0
    u, v = sp.symbols("u v", real=True)
    t = sp.Symbol("t")
    schmidt = sp.Matrix([u, 0, 0, v])
    _, _, corr = pauli_data(schmidt * schmidt.T)
    assert corr == sp.diag(2*u*v, -2*u*v, u*u+v*v)
    assert sp.Poly((corr.T * corr).charpoly(t).as_expr() -
                   (t-(u*u+v*v)**2)*(t-4*u*u*v*v)**2, t).is_zero
    for axis in pauli:
        for other in pauli:
            assert (axis * other).trace() == 2 * int(axis == other)

    for a, b in ((1, 0), (2, 1), (3, 2), (4, 3), (1, 1)):
        register((a, b))
        den = a*a + b*b
        local, concurrence = Q(abs(a*a - b*b), den), Q(2*a*b, den)
        rho = pure_state(a, b)
        r, s, corr = pauli_data(rho)
        assert squared_norm(r) == squared_norm(s) == local**2
        assert local**2 + concurrence**2 == 1
        assert squared_norm(list(corr)) == 1 + 2*concurrence**2
        assert rho.trace() == (rho*rho).trace() == 1 and rho.det() == 0
        pt = (Q(a*a, den), Q(b*b, den), Q(a*b, den), -Q(a*b, den))
        assert spectrum(partial_transpose(rho)) == tuple(sorted(pt))
        report(f"pure ({a},{b}) (denominator, scaled density, local, C, ||T||², PT, Smax)",
               (den, den*rho, local, concurrence, 1+2*concurrence**2, pt,
                2*sp.sqrt(1+concurrence**2)))


def rank_witnesses():
    h = tuple(eye(2).columnspace())
    v = tuple(m.T for m in h)
    high = (eye(4)[:, :2], eye(4)[:, 2:])
    dep = (h[0], 2*h[0])
    cancel = (h[0], -2*h[0])
    complex_small = (eye(2), sp.diag(I, 0))
    complex_a = (eye(2), sp.diag(I, 2*I))
    complex_b = (sp.diag(1, 2), I * eye(2))
    cases = (
        ("H minimal", h, h, (1, 2, 1, 2, 1, 2, 2, 2, 2)),
        ("H higher", high, high, (2, 4, 2, 4, 4, 8, 8, 2, 2)),
        ("V minimal", v, v, (2, 1, 2, 1, 1, 2, 2, 2, 2)),
        ("H/V mismatch", h, v, (1, 2, 2, 1, 2, 1, 1, 2, 2)),
        ("one pair dependent", dep, h, (1, 1, 1, 2, 1, 1, 1, 1, 2)),
        ("two dependent pairs, nonzero sum", dep, cancel, (1, 1, 1, 1, 1, 1, 1, 1, 1)),
        ("dependent zero sum", (2*h[0], h[0]), (h[0], -2*h[0]),
         (1, 1, 1, 1, 0, 0, 0, 1, 1)),
        ("complex sparse", complex_small, complex_small, (2, 2, 2, 2, 3, 3, 4, 2, 2)),
        ("complex factor two", complex_a, complex_b, (2, 2, 2, 2, 2, 2, 4, 2, 2)),
    )
    for label, a, b, expected in cases:
        total = kron(a[0], b[0]) + kron(a[1], b[1])
        pt = kron(a[0].T, b[0]) + kron(a[1].T, b[1])
        adj = kron(a[0].H, b[0]) + kron(a[1].H, b[1])
        matrices = (sp.Matrix.vstack(*a), sp.Matrix.hstack(*a),
                    sp.Matrix.vstack(*b), sp.Matrix.hstack(*b), total, pt, adj,
                    sp.Matrix.hstack(*(sp.Matrix(list(m)) for m in a)),
                    sp.Matrix.hstack(*(sp.Matrix(list(m)) for m in b)))
        # DomainMatrix computes over QQ or QQ_I, and extension to C preserves all minors.
        ranks = tuple(sp.polys.matrices.DomainMatrix.from_Matrix(m).to_field().rank()
                      for m in matrices)
        assert ranks == expected, (label, ranks)
        va, ha, vb, hb, original, transposed, *_ = ranks
        rhs = (va == 2*ha and vb == 2*hb) or (ha == 2*va and hb == 2*vb)
        lhs = transposed == 2*original
        assert (lhs != rhs) == (label == "dependent zero sum")
        if label.startswith("complex"):
            report(f"{label} factors (A, B) and transformed matrices", (a, b, total, pt, adj))
        register((a, b, total, pt, adj))
        report(f"{label} (vA,hA,vB,hB,rank S,rank PT,rank adj,indep A,indep B)", ranks)

    for k in (3, 4):
        basis = eye(k).columnspace()
        total = sum((kron(e, e) for e in basis), sp.zeros(k*k, 1))
        pt = sum((kron(e.T, e) for e in basis), sp.zeros(k))
        assert pt == eye(k) and total.rank() == 1
        report(f"{k}-term vector (rank S, rank PT)", (total.rank(), pt.rank()))


def comparison_table():
    rows = [
        ("|00>", pure_state(1, 0), 0, (1, 1), 1),
        ("classical", sp.diag(Q(1, 2), 0, 0, Q(1, 2)), 0, (2, 2), 1),
        ("I4/4", eye(4)/4, 0, (4, 4), 0),
        ("Werner 1/3", werner(Q(1, 3)), 0, (4, 3), Q(2, 9)),
        ("Werner 1/2", werner(Q(1, 2)), Q(1, 4), (4, 4), Q(1, 2)),
        ("Werner 7/10", werner(Q(7, 10)), Q(11, 20), (4, 4), Q(49, 50)),
        ("pure (2,1)", pure_state(2, 1), Q(4, 5), (1, 4), Q(41, 25)),
        ("Phi+", bell_projectors[0], 1, (1, 4), 2),
    ]
    for label, rho, concurrence, ranks, m in rows:
        r, s, corr = pauli_data(rho)
        pt = partial_transpose(rho)
        eigen_pt = spectrum(pt)
        eigen_rho = spectrum(rho)
        assert min(eigen_rho) >= 0 and rho.trace() == 1
        assert (rho.rank(), pt.rank()) == ranks
        assert sum(spectrum(corr.T * corr)[-2:]) == m
        negative = -sum(e for e in eigen_pt if e < 0)
        assert 2 * negative == concurrence
        roots = sorted(sp.sqrt(v) for v in spectrum(rho * spin_flip(rho)))
        assert max(0, roots[-1] - sum(roots[:-1])) == concurrence
        register((rho, pt, eigen_rho, corr))
        report(f"{label} (||r||,||s||,purity,||T||²,C,N,PT spectrum,ranks,M,Smax)",
               (sp.sqrt(squared_norm(r)), sp.sqrt(squared_norm(s)), (rho*rho).trace(),
                squared_norm(list(corr)), concurrence, negative, eigen_pt, ranks, m, 2*sp.sqrt(m)))


def arb_eval(value):
    if value.is_Rational:
        return arb(int(value.p)) / int(value.q)
    if value == sp.pi:
        return arb.pi()
    if value.is_Add:
        return sum((arb_eval(entry) for entry in value.args), arb(0))
    if value.is_Mul:
        result = arb(1)
        for entry in value.args:
            result *= arb_eval(entry)
        return result
    base, exponent = value.as_base_exp()
    if exponent == Q(1, 2):
        return arb_eval(base).sqrt()
    raise ValueError(value)


def dyadic(value):
    mantissa, binary_exponent = value.man_exp()
    return Fraction(int(mantissa)) * Fraction(2)**int(binary_exponent)


def endpoints(ball):
    assert ball.is_finite()
    center, radius = dyadic(ball.mid()), dyadic(ball.rad())
    return center - radius, center + radius


def arb_quadrature():
    # y = sin(theta) on the curved part and a direct polynomial on the other part.
    curved = acb.integral(lambda t, _: (1-t.cos())**2*t.cos(), 0, arb.pi()/4)
    flat = acb.integral(lambda y, _: (1-y)**2, arb(2).sqrt()/2, 1)
    integral = 12*(curved + flat)
    assert integral.imag.contains(arb(0))
    return integral.real


def arb_certificates(volume):
    intervals = {}
    for bits in (256, 320):
        ctx.prec = bits
        intervals[bits] = {str(value): arb_eval(value) for value in sorted(exact_values, key=str)}
        intervals[bits]["independent Arb quadrature"] = arb_quadrature()
        assert intervals[bits][str(volume)].overlaps(intervals[bits]["independent Arb quadrature"])
    for label, low in intervals[256].items():
        high = intervals[320][label]
        left, right = endpoints(low)
        inner_left, inner_right = endpoints(high)
        assert left <= inner_left <= inner_right <= right, label
        if left < right:
            assert left < inner_left and inner_right < right, label
        print(f"Arb 256 {label}: {low.str(80)}")
        print(f"Arb 320 {label}: {high.str(100)}")
    print(f"Nested Arb pairs: {len(intervals[256])} (strict interior for non-point balls)")


def main():
    ctx.threads = 1
    assert (flint.__version__, flint.__FLINT_VERSION__, sp.__version__, mp.__version__) == (
        "0.9.0", "3.6.0", "1.14.0", "1.3.0")
    print("python-flint 0.9.0 / FLINT 3.6.0 / 1 thread / SymPy 1.14.0 / mpmath 1.3.0")
    assert (census(12), census(24)) == ((5225, 2625, 1900, 700), (39249, 19649, 15416, 4184))
    report("N=12 (total, separable, entangled CHSH-local, violating)", census(12))
    report("N=24 (total, separable, entangled CHSH-local, violating)", census(24))
    volume = bell_geometry()
    p = sp.symbols("p", real=True)
    assert spectrum(werner(Q(1, 3))) == (Q(1, 6), Q(1, 6), Q(1, 6), Q(1, 2))
    for matrix, eigenvalues in (
        (werner(p), (Q(1, 4) + 3*p/4, Q(1, 4) - p/4)),
        (partial_transpose(werner(p)), (Q(1, 4) - 3*p/4, Q(1, 4) + p/4)),
    ):
        polynomial = matrix.charpoly()
        x = polynomial.gen
        assert sp.expand(polynomial.as_expr() - (x-eigenvalues[0])*(x-eigenvalues[1])**3) == 0
    assert sp.solve_univariate_inequality(2*p*p > 1, p, relational=False).intersect(
        sp.Interval(-Q(1, 3), 1)) == sp.Interval.Lopen(1/sp.sqrt(2), 1)
    assert (werner(p) - ((1-p)*eye(4) - p*sum((kron(s, s) for s in pauli), sp.zeros(4))
                         + p*eye(4))/4).applyfunc(sp.simplify) == sp.zeros(4)
    report("Werner physical lower edge, separability threshold, CHSH threshold, upper edge",
           (-Q(1, 3), Q(1, 3), 1/sp.sqrt(2), 1))
    report("Werner PPT-to-CHSH gap width", 1/sp.sqrt(2)-Q(1, 3))
    assert 2*Q(7,10)**2 < 1 < 2*Q(5,7)**2
    for p in (Q(1, 3), Q(1, 2), Q(7, 10), Q(5, 7)):
        register(p)
        report(f"Werner {p} (M, Smax, PT spectrum)",
               (2*p*p, 2*sp.sqrt(2)*p, spectrum(partial_transpose(werner(p)))))
    pure_identities()
    rank_witnesses()
    comparison_table()
    arb_certificates(volume)


if __name__ == "__main__":
    main()
