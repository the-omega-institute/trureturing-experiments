from collections import deque
from itertools import product
from math import gcd

import sympy as sp
from flint import arb

from certification import Records, ball, conjugate, dot, hamilton

Q = sp.Rational
ONE = (1, 0, 0, 0)
GENS = [(1, *(s*int(i == j) for j in range(3))) for i in range(3) for s in (2,-2)]
LAMBDA = sp.Symbol("lambda")
X, Y, Z = COORDS = sp.symbols("X Y Z")


def adj_numerator(q):
    return tuple(hamilton(hamilton(q, e), conjugate(q))[i]
                 for i in range(1,4) for e in ((0,1,0,0),(0,0,1,0),(0,0,0,1)))


def reduced_words(records):
    rotations = []
    for i, g in enumerate(GENS):
        assert dot(g,g) == 5 and conjugate(g) == GENS[i ^ 1]
        assert hamilton(g, GENS[i ^ 1]) == (5,0,0,0)
        a = sp.Matrix(3,3,adj_numerator(g))/5
        assert a.T*a == sp.eye(3) and a.det() == 1
        assert sp.ilcm(*(v.q for v in a)) == 5
        rotations.append(a)
        records.exact(f"generator.{i}", (g, i ^ 1, a.tolist()))
    # In the split algebra mod 5, the six matrices give six distinct image lines.
    def split5(g):
        w,x,y,z = g
        return sp.Matrix([[w+2*x, y+2*z], [-y+2*z, w-2*x]]).applyfunc(lambda v: v % 5)
    matrices = list(map(split5, GENS))
    assert all(m != sp.zeros(2) and m.det() % 5 == 0 for m in matrices)
    for i,j in product(range(6), repeat=2):
        assert ((matrices[i]*matrices[j]).applyfunc(lambda v: v % 5) == sp.zeros(2)) == (j == i ^ 1)
    frontier = [(ONE, -1)]
    seen = set()
    expected = (1,6,30,150,750,3750)
    for length, count in enumerate(expected):
        largest = 0
        for q, _ in frontier:
            assert gcd(*q) == 1 and dot(q,q) == 5**length
            # The primitive common denominator and numerators are a canonical Ad key.
            entries = adj_numerator(q)
            divisor = gcd(5**length,*entries)
            key = (5**length//divisor, *(a//divisor for a in entries))
            assert key not in seen
            seen.add(key)
            largest = max(largest, *map(abs,q))
        assert len(frontier) == count and len(seen) == sum(expected[:length+1])
        records.exact(f"word_length.{length}", (count,len(seen),largest,largest.bit_length()))
        if length < 5:
            frontier = [(hamilton(q,g), i) for q, prev in frontier
                        for i,g in enumerate(GENS) if prev < 0 or i != prev ^ 1]
    records.interval("word.asymptotic_bits_per_gate", arb(5).log()/(2*arb(2).log()))
    return rotations


def character(degree, cos_half_squared):
    # U_{2l}(c) obeys an even-index recurrence with coefficient 4c²-2.
    if degree == 0:
        return sp.S.One
    prev, value = sp.S.One, 4*cos_half_squared-1
    for _ in range(1,degree):
        prev, value = value, (4*cos_half_squared-2)*value-prev
    return value


def monomials(n):
    return [X**i*Y**j*Z**(n-i-j) for i in range(n+1) for j in range(n-i+1)]


def coordinate_column(polynomial, basis):
    p = sp.Poly(polynomial, *COORDS, domain=sp.QQ)
    return sp.Matrix([p.coeff_monomial(m) for m in basis])


def root_balls(records, prefix, poly, bound_squared=None, squared_input=False):
    """Isolate every real root with exact intervals and confirm counts by Sturm."""
    intervals = poly.intervals(eps=Q(1,2**(records.bits-8)))
    assert len(intervals) == poly.degree()
    result = []
    for i, ((low, high), multiplicity) in enumerate(intervals):
        assert multiplicity == 1 and poly.count_roots(low,high) == 1
        enclosure = ball(low).union(ball(high))
        if bound_squared is not None:
            upper = high if squared_input else 9*max(low**2,high**2)
            test = enclosure if squared_input else 9*enclosure**2
            assert upper < bound_squared and test < bound_squared
        records.interval(f"{prefix}.root.{i}", enclosure)
        result.append(enclosure)
    return result


def harmonic_spectrum(records, rotations):
    for degree in range(1,7):
        basis = monomials(degree)
        laplacian = (sp.Matrix.hstack(*(coordinate_column(sum(m.diff(x,2) for x in COORDS),
                                                          monomials(degree-2)) for m in basis))
                     if degree > 1 else sp.zeros(0,len(basis)))
        kernel = sp.Matrix.hstack(*laplacian.nullspace())
        size = 2*degree+1
        assert kernel.shape == (len(basis),size)
        rows = list(kernel.T.rref()[1])
        coordinate_inverse = kernel[rows,:].inv()
        harmonic_basis = [sum(c*m for c,m in zip(vector,basis)) for vector in kernel.columnspace()]
        reps = []
        for r in rotations:
            substitute = dict(zip(COORDS,r.T*sp.Matrix(COORDS)))
            substituted = sp.Matrix.hstack(*(coordinate_column(p.xreplace(substitute),basis)
                                              for p in harmonic_basis))
            rep = coordinate_inverse*substituted[rows,:]
            assert kernel*rep == substituted and rep.trace() == character(degree,Q(1,5))
            reps.append(rep)
        operator = sum(reps,sp.zeros(size))/6
        assert (degree != 1 or operator == -sp.eye(3)/15)
        assert operator.trace() == character(degree,Q(1,5))
        expected_square_trace = sum(character(degree,Q(hamilton(g,h)[0]**2,25))
                                    for g,h in product(GENS,repeat=2))/36
        assert (operator**2).trace() == expected_square_trace
        prefix = f"harmonic.{degree}"
        polynomial = sp.Poly(operator.charpoly(LAMBDA).as_expr(), LAMBDA, domain=sp.QQ)
        _, factors = polynomial.factor_list()
        records.exact(f"{prefix}.charpoly", [(str(f.as_expr()),m) for f,m in factors])
        records.exact(f"{prefix}.trace_and_trace_of_square", (operator.trace(),expected_square_trace))
        root_balls(records,prefix,polynomial.sqf_part(),bound_squared=5)
        # Squaring the operator removes sign ambiguity in the exact maximum.
        squared = sp.Poly((operator**2).charpoly(LAMBDA).as_expr(), LAMBDA, domain=sp.QQ).sqf_part()
        max_squared = squared.real_roots()[-1]
        exact_max = sp.sqrt(max_squared)
        records.exact(f"{prefix}.max_abs", exact_max)
        # Re-isolate the largest squared eigenvalue before taking its positive square root.
        ((low,high),_) = squared.intervals(eps=Q(1,2**(records.bits-8)))[-1]
        maximum = ball(low).union(ball(high)).sqrt()
        assert 9*maximum**2 < 5
        records.interval(f"{prefix}.max_abs", maximum)


def finite_graph(records):
    q, p = 13, 5
    assert p == min(r for r in range(3, q) if r % 4 == 1 and sp.isprime(r))
    assert q == min(r for r in range(p+1,q+1) if r % 4 == 1 and sp.isprime(r))
    assert p*q % 4 == 1 and sp.legendre_symbol(p,q) == -1
    square_root_minus_one = 5
    assert square_root_minus_one**2 % q == q-1

    def canonical(entries):
        inv = pow(next(a for a in entries if a), -1, q)
        return tuple(a*inv % q for a in entries)

    def determinant(m):
        a,b,c,d = m
        return (a*d-b*c) % q

    def right_multiply(x,y):
        a,b,c,d = x
        e,f,g,h = y
        return canonical(tuple(a % q for a in (a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h)))

    generators = []
    for w,x,y,z in GENS:
        s = square_root_minus_one
        matrix = tuple(a % q for a in (w+s*x,y+s*z,-y+s*z,w-s*x))
        assert determinant(matrix) == p
        generators.append(canonical(matrix))

    squares = {a*a % q for a in range(1,q)}
    even, odd = [], []
    for pivot in range(4):
        for tail in product(range(q),repeat=3-pivot):
            m = (0,)*pivot + (1,) + tail
            det = determinant(m)
            if det:
                (even if det in squares else odd).append(m)
    vertices = even + odd
    n = len(even)
    assert n == len(odd) == 1092
    index = {m:i for i,m in enumerate(vertices)}
    neighbors = [[index[right_multiply(m,g)] for g in generators] for m in vertices]
    assert all(len(set(row)) == 6 for row in neighbors)
    assert all((i < n) != (j < n) and i in neighbors[j]
               for i,row in enumerate(neighbors) for j in row)
    identity = index[(1,0,0,1)]
    distances = {identity:0}
    parents = {identity:-1}
    queue = deque([identity])
    girth = len(vertices)+1
    while queue:
        u = queue.popleft()
        for v in neighbors[u]:
            if v not in distances:
                parents[v] = u
                distances[v] = distances[u]+1
                queue.append(v)
            elif v != parents[u] and u != parents[v]:
                girth = min(girth,distances[u]+distances[v]+1)
    assert len(distances) == len(vertices)
    records.exact("graph.parameters_vertices_degree_girth", (p,q,n,2*n,6,girth))
    records.exact("graph.generators", generators)

    # B rows index odd vertices, columns index even vertices. Apply C=B^t B sparsely.
    odd_rows = neighbors[n:]
    def apply_c(vector):
        image = [0]*n
        for row in odd_rows:
            total = sum(vector[i] for i in row)
            for i in row:
                image[i] += total
        return image

    assert apply_c([1]*n) == [36]*n
    vectors = [[int(i == identity) for i in range(n)]]
    moments = [1]
    for k in range(1,n+1):
        image = apply_c(vectors[-1])
        moment = image[identity]
        moments.append(moment)
        # The Gram matrix of previous columns gives an exact candidate relation.
        gram = sp.Matrix(k,k,lambda i,j: dot(vectors[i],vectors[j]))
        rhs = sp.Matrix([dot(v,image) for v in vectors])
        coefficients = list(gram.inv()*rhs)
        residual = [a-dot(coefficients,vs) for a,vs in zip(image,zip(*vectors))]
        if not any(residual):
            break
        vectors.append(image)
    else:
        raise AssertionError("Missing Krylov relation")
    poly = sp.Poly(LAMBDA**k - sum(c*LAMBDA**i for i,c in enumerate(coefficients)),LAMBDA)
    assert poly.domain.is_ZZ and poly.gcd(poly.diff()).degree() == 0
    assert poly.eval(36) == 0
    nontrivial = poly.exquo(sp.Poly(LAMBDA-36,LAMBDA))
    # Left PSL translations commute with C and send this column to every even vertex.
    # Exact cancellation on this column therefore proves poly(C)=0 on the whole space.
    roots = root_balls(records,"graph.nontrivial_squared",nontrivial,20,squared_input=True)
    assert all(r >= 0 for r in roots[1:]) and nontrivial.real_roots()[0] >= 0
    max_squared = nontrivial.real_roots()[-1]
    sigma2 = roots[-1].sqrt()
    assert sigma2 < 2*arb(5).sqrt()
    # Exact tightness follows from the independence of the earlier Krylov columns.
    records.exact("graph.BtB_minimal_polynomial", sp.factor(poly.as_expr()))
    records.exact("graph.krylov_degree_and_moments", (k,moments))
    records.exact("graph.sigma2_exact", sp.sqrt(max_squared))
    records.exact("graph.shift_for_positive_definite_M", "17/1092")
    records.interval("graph.sigma2", sigma2)
    records.interval("graph.ramanujan_bound", 2*arb(5).sqrt())
    assert max_squared < 19 and roots[-1] < 19
    records.exact("graph.shifted_M_smallest_eigenvalue", 1)
    records.interval("graph.smallest_eigenvalue_shifted_M", (20-roots[-1]).min(arb(1)))


if __name__ == "__main__":
    records = Records("suite2")
    harmonic_spectrum(records,reduced_words(records))
    finite_graph(records)
    records.write()
