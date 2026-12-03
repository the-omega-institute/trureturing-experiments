"""Independent exact replay of the flat four-dimensional Regge star and TT residues."""

from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, permutations
import json

from flint import acb, arb, ctx
import sympy as sp
from sympy.polys.matrices import DomainMatrix


R = sp.Rational
ORIGIN = (0, 0, 0, 0)
AXIS = (1, 0, 0, 0)
G = sp.eye(4) - sp.ones(4)/5
GINV = sp.eye(4) + sp.ones(4)
EDGES = tuple(combinations(range(5), 2))
EDGE_INDEX = {edge: index for index, edge in enumerate(EDGES)}
BARYCENTRIC = (-sp.ones(1, 4)).col_join(sp.eye(4))
PAIRS = tuple(combinations_with_replacement(range(4), 2))
STEPS = [sp.Matrix([(mask >> j) & 1 for j in range(4)]) for mask in range(1, 16)]


def chains():
    return [tuple(tuple(int(j in order[:k]) for j in range(4)) for k in range(5))
            for order in permutations(range(4))]


def gram(q):
    def length(i, j):
        return q[EDGE_INDEX[tuple(sorted((i, j)))]] if i != j else 0

    return sp.Matrix(4, 4, lambda i, j: (length(0, i+1) + length(0, j+1)
                                         - length(i+1, j+1))/2)


def simplex_data():
    points = list(map(sp.Matrix, chains()[0]))
    q = [((points[j]-points[i]).T*G*(points[j]-points[i]))[0] for i, j in EDGES]
    inverse = gram(q).inv()
    frame = BARYCENTRIC*inverse
    normal = frame*BARYCENTRIC.T
    edge_grams = [gram(column) for column in sp.eye(10).columnspace()]
    normal_edges = [-frame*derivative*frame.T for derivative in edge_grams]


    paths = {}
    for center in range(5):
        for axis in range(4):
            tangent = sp.Matrix([2*(int(b == center)-int(a == center))
                                 * (points[b]-points[a]).dot(G[:, axis]) for a, b in EDGES])
            tangent_gram = gram(tangent)
            normal_t = -frame*tangent_gram*frame.T
            normal_mixed = [frame*(d*inverse*tangent_gram+tangent_gram*inverse*d)*frame.T
                            for d in edge_grams]
            paths[center, axis] = tangent, normal_t, normal_mixed

    hinges = []
    hessian = sp.zeros(10)
    for i, j in EDGES:
        face = tuple(k for k in range(5) if k not in (i, j))
        sides = [EDGE_INDEX[edge] for edge in combinations(face, 2)]
        lengths = [q[edge] for edge in sides]
        area2 = (sum(lengths)**2-2*sum(x*x for x in lengths))/16
        area2_edge = sp.zeros(10, 1)
        for edge in sides:
            area2_edge[edge] = (sum(lengths)-2*q[edge])/8
        product = normal[i,i]*normal[j,j]
        c = -normal[i,j]
        assert product == 4
        denominator2 = product-c*c

        # Angle deficit derivative = (c_e - c*(product_e/product)/2)/sqrt(denominator2).
        def product_d(derivative):
            return derivative[i,i]*normal[j,j] + normal[i,i]*derivative[j,j]

        numerator_edges = sp.Matrix([-dn[i,j]-c*product_d(dn)/(2*product)
                                     for dn in normal_edges])
        gradient = sp.sqrt(area2/(5*denominator2))*numerator_edges
        hessian += area2_edge*gradient.T/(2*area2)

        # A global axis is read in each simplex's ordered coordinate frame.
        mixed_gradients = {}
        for path, (tangent, normal_t, normal_mixed) in paths.items():
            product_t, c_t = product_d(normal_t), -normal_t[i,j]
            denominator2_t = product_t - 2*c*c_t
            logarithmic_rate = (area2_edge.dot(tangent)/area2
                                - denominator2_t/denominator2)/2
            mixed = []
            for normal_e, normal_et in zip(normal_edges, normal_mixed, strict=True):
                product_e = product_d(normal_e)
                product_et = (product_d(normal_et) + normal_t[i,i]*normal_e[j,j]
                              + normal_e[i,i]*normal_t[j,j])
                mixed.append(-normal_et[i,j] - (c_t*product_e + c*product_et)/(2*product)
                             + c*product_e*product_t/(2*product**2))
            mixed_gradients[path] = (gradient*logarithmic_rate
                                     + sp.sqrt(area2/(5*denominator2))*sp.Matrix(mixed))
        hinges.append((face, c/2, gradient, mixed_gradients))
    assert hessian == hessian.T
    return hessian, hinges


def star_check(local, hinges):
    star = [tuple(tuple(a-b for a, b in zip(vertex, chain[center], strict=True))
                  for vertex in chain)
            for chain in chains() for center in range(5)]
    assert len(set(star)) == 120
    neighbors = sorted({vertex for simplex in star for vertex in simplex} - {ORIGIN})
    indices = {vertex: index for index, vertex in enumerate(neighbors)}
    d = -2*sp.Matrix(neighbors)*G
    hessian = sp.zeros(30)
    weighted_gradient = sp.zeros(30, 1)
    weighted_mixed = sp.zeros(30, 1)
    incidence = defaultdict(list)

    for simplex in star:
        center = simplex.index(ORIGIN)
        axis = next(k for k in range(4) if simplex[k+1][0] != simplex[k][0])
        free = [(edge, indices[simplex[i if j == center else j]])
                for edge, (i, j) in enumerate(EDGES) if center in (i, j)]
        for e, a in free:
            for f, b in free:
                hessian[a,b] += local[e,f]
        for face, cosine, gradient, mixed in hinges:
            vertices = tuple(simplex[k] for k in face)
            if center in face:
                incidence[vertices].append(cosine)
            weight = 1 + R(sum(v[0] for v in vertices), 6)
            for e, a in free:
                weighted_gradient[a] += weight*gradient[e]
                weighted_mixed[a] += weight*mixed[center, axis][e]

    assert len(neighbors) == 30
    assert Counter(map(tuple, incidence.values())) == {(0,)*4: 90, (R(1, 2),)*6: 60}
    assert hessian == hessian.T and hessian*d == sp.zeros(30, 4)
    assert all(value.is_Rational for value in hessian)
    rank = DomainMatrix.from_Matrix(hessian).rank()
    assert d.rank() == 4 and rank == 26
    assert weighted_gradient == sp.zeros(30, 1)
    assert weighted_mixed[indices[AXIS]] == -R(1, 5)
    assert d[:, 0].dot(weighted_mixed) == 0
    return {"simplices": len(star), "free_squared_edges": len(neighbors),
            "interior_hinges": len(incidence), "hessian_rank": rank,
            "displacement_rank": d.rank(), "weighted_gradient_zero": weighted_gradient.is_zero_matrix,
            "weighted_mixed_probe_over_sqrt5": str(weighted_mixed[indices[AXIS]])}


def midpoint_symbol(local):
    terms = defaultdict(lambda: sp.S.Zero)
    for chain in chains():
        masks = [sum(bit << i for i, bit in enumerate(vertex)) for vertex in chain]
        for (e, f), value in local.todok().items():
            a, b = EDGES[e]
            c, d = EDGES[f]
            offset = tuple(chain[c][j]+chain[d][j]-chain[a][j]-chain[b][j] for j in range(4))
            terms[masks[b]-masks[a]-1, masks[d]-masks[c]-1, offset] -= value
    terms = {key: value for key, value in terms.items() if value}
    assert all(terms[i,j,tuple(-x for x in offset)] == value
               for (i, j, offset), value in terms.items())
    ward = defaultdict(lambda: sp.S.Zero)
    for (i, j, offset), value in terms.items():
        for sign in (-1, 1):
            exponent = tuple(x+sign*s for x, s in zip(offset, STEPS[j], strict=True))
            for axis, step in enumerate(STEPS[j]):
                ward[i,axis,exponent] += sign*value*step
    assert not any(ward.values())
    return terms


def continuum_check(terms):
    basis = []
    for i, j in PAIRS:
        matrix = sp.zeros(4)
        matrix[i,j] = matrix[j,i] = 1
        basis.append(matrix)
    modes = sp.Matrix([[step.dot(h*step) for h in basis] for step in STEPS])
    zeroth = sp.zeros(15)
    for (i, j, _), value in terms.items():
        zeroth[i,j] += value
    assert zeroth == zeroth.T and modes.rank() == 10 and zeroth.rank() == 5
    assert zeroth*modes == sp.zeros(15, 10)
    traces = sp.Matrix([(GINV*h).trace() for h in basis])
    pairing = sp.Matrix([[(GINV*h*GINV*v).trace() for v in basis] for h in basis])
    trace_reversal = pairing-traces*traces.T/2
    assert trace_reversal*pairing.inv()*trace_reversal == pairing

    for a, b in PAIRS:
        k = sp.Matrix([int(j in (a, b)) for j in range(4)])
        raised = GINV*k
        k2 = k.dot(raised)
        quadratic = sp.zeros(15)
        for (i, j, offset), value in terms.items():
            quadratic[i,j] -= value*k.dot(offset)**2/8
        gauge = sp.Matrix.hstack(*(h*raised-k*trace/2 for h, trace in zip(basis, traces)))
        fixed = 20*modes.T*quadratic*modes + 2*gauge.T*GINV*gauge
        assert fixed == k2*trace_reversal

    eta = sp.diag(-1, 1, 1, 1)
    t, x, y, z = (sp.eye(4)[:, i] for i in range(4))
    null = t+z
    plus = (x*x.T-y*y.T)/sp.sqrt(2)
    cross = (x*y.T+y*x.T)/sp.sqrt(2)
    probes = (plus, plus+null*null.T, plus+null*x.T+x*null.T, cross)

    def numerator(left, right):
        return (eta*left*eta*right).trace() - (eta*left).trace()*(eta*right).trace()/2

    assert all(stress*eta*null == sp.zeros(4, 1) for stress in probes)
    residues = sp.Matrix([[20*numerator(a,b) for b in probes] for a in probes])
    assert residues == sp.Matrix([[20,20,20,0], [20,20,20,0],
                                  [20,20,20,0], [0,0,0,20]])
    density = 20*numerator(t*t.T, t*t.T)
    assert density == 10
    return {"symbol_terms": len(terms), "zero_momentum_gapped_rank": zeroth.rank(),
            "static_density": int(density), "TT_plus": int(residues[0,0]),
            "TT_cross": int(residues[3,3]), "TT_cross_pairing": int(residues[0,3]),
            "null_probe_matrix": [list(map(int, row)) for row in residues[1:,1:].tolist()],
            "null_probe_matrix_rank": residues.rank()}


def cross_check(terms):
    time, space = sp.symbols("a b", nonzero=True)
    time_cosine = time**2+time**-2
    space_cosine = space**2+space**-2
    symbol_on_cross = sp.zeros(15, 1)
    cross = sp.zeros(15, 1)
    for mask, sign in ((5,1), (6,-1), (9,-1), (10,1)):
        cross[mask-1] = R(sign, 2)
    for (i, j, offset), value in terms.items():
        angle_time = sum(offset)
        angle_space = sum(offset[:2])-sum(offset[2:])
        symbol_on_cross[i] += value*cross[j]*time**angle_time*space**angle_space
    kinetic = (12-2*time_cosine**2-time_cosine*space_cosine)/20
    assert (symbol_on_cross-kinetic*cross).applyfunc(sp.expand) == sp.zeros(15,1)
    s2 = sp.symbols("s2")
    root_gap = sp.sqrt((2-s2)**2+96)/2
    residue = sp.series(100*(1-s2/30)/root_gap, s2, 0, 2).removeO()
    assert residue == 20-4*s2/15
    return {"cross_finite_pole_limit": int(residue.subs(s2,0)),
            "cross_finite_residue_q_squared_coefficient": str(residue.coeff(s2)/4)}


def ordinate_check():
    # From de55a968.../certificate.json, the factor valid for heights >= 14.
    factor_ticks = (1893474107205243, 1893476726018194)
    height_ticks = (248660714380081, 248660714380082)

    def enclosed(value, lower, upper):
        assert arb(lower) < value < arb(upper)
        return [lower, upper]

    with ctx.workprec(160):
        a, b = (arb(tick)/2**44 for tick in height_ticks)
        zero = acb.zeta_zero(1)
        assert zero.real == arb(1)/2 and a < zero.imag < b
        assert arb(13).zeta_nzeros() == 0 and arb(15).zeta_nzeros() == 1
        gamma = a.union(b)
        low, high = (arb(tick)/10**23 for tick in factor_ticks)
        stiffness = low.union(high)*(gamma**2+arb(1823)/60)
        x, y = (gamma-1024)/128, (gamma+1024)/128
        window = (x.sin()/x)**4+(y.sin()/y)**4
        return_weight = (145+17*(gamma*arb(19).log()).cos())/162
        return {"ordinal": 1, "height_ticks_2^-44": height_ticks,
                "source_bare_factor_ticks_1e-23": factor_ticks,
                "bare_stiffness": enclosed(stiffness, "4.3582e-6", "4.3584e-6"),
                "W": enclosed(window, "0.00045977", "0.00045979"),
                "W_P19": enclosed(window*return_weight, "0.00037716", "0.00037718"),
                "common_TT_residue": enclosed(20/stiffness, "4588950", "4588980")}


def main():
    if not __debug__:
        raise RuntimeError("Run without Python's -O flag to enable the certificate checks.")
    local, hinges = simplex_data()
    terms = midpoint_symbol(local)
    print(json.dumps({"star": star_check(local, hinges),
                      "continuum_before_bare_stiffness": continuum_check(terms),
                      "cross_branch_before_bare_stiffness": cross_check(terms),
                      "first_actual_zero": ordinate_check()}, indent=2))


if __name__ == "__main__":
    main()
