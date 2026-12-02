"""注册弧体的原律记忆、受限 spin-1 场与原 C19/B2 算子三角证书。

Copyright 2026 The Omega Institute. Apache-2.0 (repository LICENSE).
Source definitions and proof scope: ch39-active-native-matter.md.
Python 3.12 + python-flint 0.9.0; no trajectories, children or dense A^2.
The only generated file is the adjacent compact JSON result.
"""
import ast
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from io import StringIO
from itertools import combinations, permutations, product
import json
from math import lcm, prod
from pathlib import Path
import platform
import resource
from runpy import run_path
import sys
from time import perf_counter

import flint
from flint import acb, acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
EPSILON = F(1, 540)  # Committed from the full 135-edge bound before evaluation.
PRIMES = (2, 3, 5, 7, 11, 13)
ONE = (F(1), F(0), F(0), F(0))


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def inv(q):
    return (q[0], *(-x for x in q[1:]))


def neg(q):
    return tuple(-x for x in q)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def ball(q):
    q = F(q)
    return arb(q.numerator)/q.denominator


def close(x):
    assert abs(x) < arb("1e-40"), str(x)


def canonical(h):
    return h if next(x for x in h if x) > 0 else neg(h)


def amplitude_pair(h):
    # a(h) = real + i*imag_coefficient/sqrt(3), exact rational coefficients.
    t = sum(h[1:])
    return (h[0]**2-t*t/3, 2*h[0]*t)


def amplitude(h):
    a, b = amplitude_pair(h)
    return acb(ball(a), ball(b)/arb(3).sqrt())


def leakage(h):
    a, b = amplitude_pair(h)
    return 1-a*a-b*b/3


def fundamental(q):
    a, b, c, d = [ball(x) for x in q]
    return acb_mat([[acb(a, b), acb(c, d)],
                    [acb(-c, d), acb(a, -b)]])


def sym2(U):
    a, b, c, d = U[0, 0], U[0, 1], U[1, 0], U[1, 1]
    s = arb(2).sqrt()
    return acb_mat([[a*a, s*a*b, b*b], [s*a*c, a*d+b*c, s*b*d],
                    [c*c, s*c*d, d*d]])


def adj(U):
    return U.conjugate().transpose()


def native_tables():
    letters = [tuple(F(x, 2) for x in (1, *s)) for s in product((-1, 1), repeat=3)]
    H = sorted({tuple(F(sign*(i == j)) for j in range(4))
                for i in range(4) for sign in (-1, 1)} |
               {tuple(F(s, 2) for s in signs) for signs in product((-1, 1), repeat=4)})
    assert len(H) == 24 and all(mul(x, y) in H for x, y in product(H, repeat=2))
    gates = {}
    for L, R in product(letters, repeat=2):
        label = prod(p for p, x in zip(PRIMES, L[1:]+R[1:]) if x > 0)
        gates[label] = (L, R)
    gates = dict(sorted(gates.items()))
    inverse = {a: next(b for b, (l, r) in gates.items() if (l, r) == (inv(L), inv(R)))
               for a, (L, R) in gates.items()}
    assert len(gates) == 64 and all(inverse[inverse[a]] == a for a in gates)

    def act(a, q):
        L, R = gates[a]
        return mul(mul(L, q), inv(R))

    seed = tuple(F(x, 3) for x in (1, 0, 2, 2))
    Q8 = {h for h in H if all(x.denominator == 1 for x in h)}
    t = tuple(F(1, 2) for _ in range(4))
    cosets = [{mul(g, h) for h in Q8} for g in (ONE, t, mul(t, t))]
    classes = {}
    for L, R in product(H, repeat=2):
        q = mul(mul(L, seed), inv(R))
        cl = next(i for i, c in enumerate(cosets) if L in c)
        assert q not in classes or classes[q] == cl
        classes[q] = cl
    pell = sorted(classes)
    hurwitz = sorted({mul(mul(L, ONE), inv(R)) for L, R in product(H, repeat=2)})
    assert len(pell) == 288 and hurwitz == H
    selector = {}
    for perm in permutations(range(4)):
        if sum(perm[i] > perm[j] for i, j in combinations(range(4), 2)) % 2:
            continue
        for signs in product((-1, 1), repeat=4):
            if prod(signs) != 1:
                continue
            q = tuple(signs[i]*seed[perm[i]] for i in range(4))
            assert q not in selector
            selector[q] = signs[1:]
    assert len(selector) == 96 and set(selector) == {q for q in pell if all((3*x).denominator == 1 for x in q)}
    assert Counter(selector.values()) == Counter({s: 12 for s in product((-1, 1), repeat=3)})
    components, summary = [], []
    for name, states in (("pell", pell), ("hurwitz", hurwitz)):
        index = {q: i for i, q in enumerate(states)}
        rows, histogram = [], None
        integer_letters = {a for a in gates if all((x*3).denominator == 1 for x in act(a, seed))}
        assert len(integer_letters) == 32
        for q in states:
            row, hist, f_buckets = [], Counter(), Counter()
            for a in gates:
                y = act(a, q)
                assert y in index and act(inverse[a], y) == q and dot(y, y) == 1
                u = dot(q, y)
                assert u == dot(y, act(inverse[a], y))
                if 0 < u < 1:  # Signed acute guard: no absolute value.
                    row.append((a, index[y], u))
                    hist[u] += 1
                    if name == "pell":
                        f_buckets[u] += (2 if classes[y] == 0 else -1)
            assert hist and (histogram is None or hist == histogram)
            histogram = hist
            if name == "pell":
                f = 2 if classes[q] == 0 else -1
                assert all(2*f_buckets[u] == -n*f for u, n in hist.items())
            rows.append(row)
        if name == "hurwitz":
            assert histogram == {F(1, 2): 24}
        else:
            assert Counter(classes.values()) == {0: 96, 1: 96, 2: 96}
            assert sum(a in integer_letters for a, _, _ in rows[states.index(seed)]) == 22
        denominators = Counter(lcm(*(x.denominator for x in q)) for q in states)
        summary.append(dict(name=name, states=len(states), denominator_counts=dict(denominators),
                            legal_records=sum(map(len, rows)),
                            overlaps={str(k): v for k, v in sorted(histogram.items())},
                            table_sha256=sha256(repr((states, rows)).encode()).hexdigest()))
        components.append((states, rows))
    qstar = tuple(F(x, 5) for x in (3, 0, 4, 0))
    assert gates[4290] == (tuple(F(x, 2) for x in (1, 1, 1, 1)), tuple(F(x, 2) for x in (1, -1, 1, 1)))
    assert act(4290, qstar) == tuple(F(x, 10) for x in (7, -1, 7, 1))
    assert act(462, qstar) == tuple(F(x, 5) for x in (3, 4, 0, 0))
    assert dot(qstar, act(4290, qstar)) == F(49, 50)
    assert dot(qstar, act(462, qstar)) == F(9, 25)
    b, c = act(4290, ONE), act(inverse[4290], ONE)
    assert b == tuple(F(x, 2) for x in (1, 1, 1, -1))
    assert c == tuple(F(x, 2) for x in (1, -1, 1, -1))
    assert act(462, ONE) == act(inverse[462], ONE) == ONE
    assert leakage(b) == leakage(c) == F(8, 9)
    assert 2-2*amplitude_pair(b)[0] == F(5, 3)
    reps = sorted({canonical(h) for h in H})
    proposal = {}
    for a in gates:
        for h in H:
            assert act(a, neg(h)) == neg(act(a, h))
            assert amplitude_pair(neg(h)) == amplitude_pair(h)
        proposal[a] = [(reps.index(canonical(act(a, h))),
                        reps.index(canonical(act(inverse[a], h)))) for h in reps]
    assert len(reps) == 12
    return H, reps, gates, inverse, act, components, selector, summary, proposal, b, c


def source_case():
    shell = run_path(str(ROOT/"ch39-three-ray-chiral-boundary.py"))
    physical = run_path(str(ROOT/"ch39-first-three-mode-observables.py"))
    # Query only the original program's single-case function, never its scan/pool.
    with redirect_stdout(StringIO()):
        scale, strong, curvature = physical["observables"](8359)
    assert arb(".117") < strong < arb(".119")
    assert arb(".998") < curvature < arb("1.002")
    ctx.prec = 192
    height = acb.zeta_zero(8359).imag
    assert 8462 < height < 8463  # Source occurrence lies inside cutoff H=8463.
    geo = shell["geo"]
    offset = shell["soft"]["point"]["study"]["offset"]
    close(offset-ball(F(1823, 60)))
    delta = ball(F(23, 25))*arb(2)**-20/(height**2+offset)
    ph = geo["phases"](height)
    for d in (724, 804):
        close(ph[d]-acb(0, (geo["theta"](d)-geo["theta"](244))*height).exp())
    return shell, height, ph, delta, dict(zero_index=8359, cutoff_H=8463,
        preparation="positive occurrence inverse-square Gibbs audit on original fixed-9 three-window support, gamma<=H",
        height=height, offset=offset, delta=delta, clocks={str(d): ph[d] for d in ph},
        strong_coupling=strong, curvature_ratio=curvature, original_crossing_scale=scale,
        three_light_modes_all_five_charges=True)


def geometry_checks(shell):
    geo = shell["geo"]
    sites, edges = geo["sites"], geo["edges"]
    r, p = sites.index((13, 13, 23)), sites.index((17, 17, 17))
    assert len(sites) == 19 and len(edges) == 135
    assert sum(r in (i, j) for i, j, _, _ in edges) == 18
    eset = {frozenset((i, j)) for i, j, _, _ in edges}
    assert sum(all(frozenset(e) in eset for e in combinations(tri, 2))
               for tri in combinations(range(19), 3)) == 529
    softened = [(i, j) for i, j, _, _ in edges if p in (i, j)
                and (i in shell["soft"]["star"]["orbit"] or j in shell["soft"]["star"]["orbit"])]
    assert len(softened) == 3 and all(r not in e for e in softened)
    n = [(arb(0), *(arb(x)/arb(867).sqrt() for x in v)) for v in sites]

    def transport(i, j):
        raw = mul(n[i], n[j])
        den = (2*(1+dot(n[i], n[j]))).sqrt()
        return tuple((int(k == 0)-raw[k])/den for k in range(4))

    G = [transport(i, p) for i in range(19)]
    for i, j, d, z in edges:
        got = mul(mul(inv(G[i]), transport(i, j)), G[j])
        raw = geo["unit"](i, j)
        want = (raw.real, *(raw.imag*x for x in n[p][1:]))
        for x, y in zip(got, want):
            close(x-y)
        close(z-(-1 if d == 200 else 1)*raw)
    x, y = r, sites.index((13, 23, 13))
    assert geo["dot"](sites[x], sites[y]) == 767
    assert geo["det"](sites[p], sites[x], sites[y]) == -1700
    close(geo["unit"](x, y)-acb(99, arb(3).sqrt())/arb(9804).sqrt())
    return r, p, softened


def field_vectors(H):
    # Quaternion i is diag(i,-i); this fixed eigenvector has I=(i+j+k)/sqrt(3).
    u = ((1+1/arb(3).sqrt())/2).sqrt()
    v = acb_mat([[u], [acb(1, 1)*u/(arb(3).sqrt()+1)]])
    vplus = acb_mat([[v[0, 0]**2], [arb(2).sqrt()*v[0, 0]*v[1, 0]], [v[1, 0]**2]])
    close((adj(vplus)*vplus)[0, 0]-1)
    vectors = {h: sym2(fundamental(h))*vplus for h in H}
    for h in H:
        close((adj(vplus)*vectors[h])[0, 0]-amplitude(h))
        for k in range(3):
            close(vectors[h][k, 0]-vectors[neg(h)][k, 0])
    return vplus, vectors


def energy_case(shell, r, p, softened, ph, delta, H, reps, vectors, vplus):
    edges = shell["geo"]["edges"]
    L2 = acb_mat(19, 19)
    C, harmonics = acb(0), {d: acb(0) for d in (0, 724, 804)}
    rest, direct, incident = arb(0), {}, {}
    for i, j, d, z0 in edges:
        z = acb(1) if p in (i, j) else z0*ph.get(d, 1)
        weight = 1-delta if (i, j) in softened else arb(1)
        L2[i, i] += weight
        L2[j, j] += weight
        L2[i, j] = -weight*z**2
        L2[j, i] = -weight*z.conjugate()**2
        if r in (i, j):
            z_rj = z if i == r else z.conjugate()
            C += weight*z_rj**2
            # r is after the six outer sites: clock terms are exp(-2it),exp(-2is).
            base_rj = (acb(1) if p in (i, j) else z0) if i == r else (acb(1) if p in (i, j) else z0.conjugate())
            harmonics[d if d in (724, 804) else 0] += base_rj**2
        else:
            rest += weight*(2-2*(z**2).real)
    close(C-(18-sum(L2[r, j] for j in range(19))))
    for h in H:
        energy, er = arb(0), arb(0)
        for i, j, d, z0 in edges:
            z = acb(1) if p in (i, j) else z0*ph.get(d, 1)
            w = 1-delta if (i, j) in softened else arb(1)
            left, right = (vectors[h] if i == r else vplus), (vectors[h] if j == r else vplus)
            # In the pole eigenbasis rho2(iota_I(z)) has weights z^2,1,z^-2.
            # Act on the pinned endpoint instead when possible, using unitarity.
            if i == r:
                difference = left-right*(z**2)
            elif j == r:
                difference = left*(z.conjugate()**2)-right
            else:
                difference = left-right*(z**2)
            term = w*(adj(difference)*difference)[0, 0].real
            energy += term
            if r in (i, j):
                er += term
        row = 36-2*(amplitude(h).conjugate()*C).real
        close(er-row)
        close(energy-rest-row)
        assert -arb("1e-40") < row < 72+arb("1e-40")
        direct[h], incident[h] = energy, row
    for h in reps:
        close(incident[h]-incident[neg(h)])
    return [incident[h] for h in reps], direct, C, harmonics, rest, L2


def kernels(energies, reps, H, gates, inverse, act, proposal, epsilon):
    weights = [(-ball(epsilon)*e).exp() for e in energies]
    mass = [w/sum(weights) for w in weights]
    table, all_deltas, checks = {}, [], 0
    for a in gates:
        rows = []
        for i, (j, k) in enumerate(proposal[a]):
            row = {i: arb(0)}
            for target in (j, k):
                change = energies[target]-energies[i]
                alpha = arb(1).min((-ball(epsilon)*change).exp())
                row[target] = row.get(target, arb(0))+alpha/2
                row[i] += (1-alpha)/2
                all_deltas.append(change)
                checks += 1
            close(sum(row.values())-1)
            assert all(v > -arb("1e-40") for v in row.values())
            rows.append(row)
        table[a] = rows
    for a in gates:
        for i, row in enumerate(table[a]):
            for j, val in row.items():
                close(val-table[inverse[a]][i].get(j, arb(0)))
                close(mass[i]*val-mass[j]*table[a][j].get(i, arb(0)))
        # Independent signed 24-state proposal, pushforward to the 12 classes.
        for h in H:
            i = reps.index(canonical(h))
            row = {i: arb(0)}
            for aa in (a, inverse[a]):
                j = reps.index(canonical(act(aa, h)))
                alpha = arb(1).min((-ball(epsilon)*(energies[j]-energies[i])).exp())
                row[j] = row.get(j, arb(0))+alpha/2
                row[i] += (1-alpha)/2
            for j in row.keys() | table[a][i].keys():
                close(row.get(j, arb(0))-table[a][i].get(j, arb(0)))
    return table, mass, dict(proposal_branches=checks, matter_rows=len(gates)*len(reps),
        signed_control_rows=len(gates)*len(H), max_abs_delta=max(abs(d).upper() for d in all_deltas))


def sparse_checks(component, reps, table, mass, z, selector):
    states, rows = component
    n, nh = len(states), len(reps)
    # w(u)=1 is an explicitly labelled member of the source's arbitrary-positive-w
    # family. All arbitrary-w balance/projection statements use the paper proof.
    histogram = Counter(u for _, _, u in rows[0])
    weights = {u: (ball(u).log()*z).exp() for u in histogram}
    D = sum(histogram[u]*w for u, w in weights.items())
    K = {u: w/D for u, w in weights.items()}

    def apply(f):
        out = [arb(0) for _ in range(n*nh)]
        for qi, row in enumerate(rows):
            for a, qj, u in row:
                for hi, mr in enumerate(table[a]):
                    out[qi*nh+hi] += K[u]*sum(v*f[qj*nh+hj] for hj, v in mr.items())
        return out

    def inner(f, g):
        return sum(mass[i % nh]*a*b/n for i, (a, b) in enumerate(zip(f, g)))

    f = [ball(F((7*i+3) % 23-11, 11)) for i in range(n*nh)]
    Af = apply(f)
    AAf = apply(Af)
    norm = inner(Af, Af)
    close(inner(f, AAf)-norm)
    assert norm > 0
    qonly = [ball(F((q*5) % 17, 17)) for q in range(n) for _ in reps]
    Aq = apply(qonly)
    for qi, row in enumerate(rows):
        expected = sum(K[u]*qonly[qj*nh] for _, qj, u in row)
        for hi in range(nh):
            close(Aq[qi*nh+hi]-expected)
    sectors = list(product((-1, 1), repeat=3))

    def C(q, s):
        return F(selector[q] == s) if q in selector else F(1, 8)

    norms = [sum(mass[hi]*ball(C(q, s))*Af[qi*nh+hi]**2/n
                 for qi, q in enumerate(states) for hi in range(nh)) for s in sectors]
    close(sum(norms)-norm)
    assert all(x > 0 for x in norms)
    close(sum(ball(C(q, sectors[0]))/n for q in states)-ball(F(1, 8)))
    selected = [ball(C(q, sectors[0]))*Af[qi*nh+hi] for qi, q in enumerate(states) for hi in range(nh)]
    close(inner(f, apply(selected))-norms[0])
    phi = [ball(4*q[0]**2-1) for q in states]
    J = [ball(leakage(h)) for h in reps]
    a_X = sum(m*j for m, j in zip(mass, J))
    fixed_F = [p*j for p in phi for j in J]
    G = [p*(j-a_X) for p in phi for j in J]
    AF, AG = apply(fixed_F), apply(G)
    Pphi = [sum(K[u]*phi[j] for _, j, u in row) for row in rows]
    for qi in range(n):
        close(sum(mass[h]*AG[qi*nh+h] for h in range(nh)))
        for hi in range(nh):
            close(AF[qi*nh+hi]-a_X*Pphi[qi]-AG[qi*nh+hi])
    native_even = sum(x*x for x in Pphi)/n
    close(inner(AF, AF)-a_X*a_X*native_even-inner(AG, AG))
    return dict(joint_states=n*nh, normalizer=D, norm_Af_squared=norm,
                epoch_pairing=inner(f, AAf), sector_norms=norms,
                sparse_passes=4, native_projection_checked_rows=n*nh,
                memory_sparse_passes=2, fixed_F_even_pairing=inner(AF, AF),
                fixed_F_reducing_native=a_X*a_X*native_even,
                fixed_F_even_complement=inner(AG, AG))


def connected_parts(size, edges):
    """Sparse support certificate; addresses are retained by the calling sums."""
    adjacency = [set() for _ in range(size)]
    for i, j in edges:
        adjacency[i].add(j)
        adjacency[j].add(i)
    unseen, parts = set(range(size)), []
    while unseen:
        seed = min(unseen)
        unseen.remove(seed)
        part, pending = [], [seed]
        while pending:
            i = pending.pop()
            part.append(i)
            for j in adjacency[i] & unseen:
                unseen.remove(j)
                pending.append(j)
        parts.append(sorted(part))
    return parts


def memory_tables(H, reps, gates, inverse, act, components, proposal):
    # These 45 monomials certify the polynomial identities for arbitrary q,
    # not merely moments of the unit orbit H.
    monomials = 0
    for degree in (2, 4):
        for powers in product(range(degree+1), repeat=4):
            if sum(powers) != degree:
                continue
            observed = sum(prod(h[i]**powers[i] for i in range(4)) for h in H)
            nonzero = sorted(p for p in powers if p)
            expected = (6 if nonzero == [2] else 0) if degree == 2 else (
                3 if nonzero == [4] else 1 if nonzero == [2, 2] else 0)
            assert observed == expected, (powers, observed)
            monomials += 1
    assert monomials == 45
    basis = [tuple(F(i == j) for i in range(4)) for j in range(4)]
    for a in gates:
        for e in basis:
            assert act(a, act(a, act(a, e))) == e
            assert act(inverse[a], act(inverse[a], e)) == act(a, e)
        for hi, h in enumerate(reps):
            j, k = proposal[a][hi]
            assert proposal[a][j][1] == hi and proposal[a][k][0] == hi
            assert proposal[a][proposal[a][j][0]][0] == hi
            # Three native a steps with field branches a,a,a^-1 give (q,g_a h).
            assert proposal[a][proposal[a][j][0]][1] == j
        for states, rows in components:
            for qi, row in enumerate(rows):
                records = {aa: (qj, u) for aa, qj, u in row}
                if a in records:
                    qj, u = records[a]
                    qk, v = next((j, t) for aa, j, t in rows[qj] if aa == a)
                    ql, w = next((j, t) for aa, j, t in rows[qk] if aa == a)
                    assert ql == qi and u == v == w and records[inverse[a]] == (qk, u)

    states, rows = components[0]
    n, nh = len(states), len(reps)
    U, B = F(17, 18), F(8, 9)
    phi = [4*q[0]**2-1 for q in states]
    for qs, _ in components:
        values = [4*q[0]**2-1 for q in qs]
        assert sum(values) == 0 and sum(v*v for v in values) == len(qs)
    native_parts = connected_parts(n, ((i, j) for i, row in enumerate(rows)
                                      for _, j, u in row if u == U))
    assert len(native_parts) == 24 and all(len(c) == 12 for c in native_parts)
    assert len(connected_parts(n, ((i, j) for i, row in enumerate(rows)
                                  for _, j, u in row if u >= B))) == 1
    roots = sorted({tuple(F(s*(i == a)+t*(i == b)) for i in range(4))
                    for a, b in combinations(range(4), 2) for s, t in product((-1, 1), repeat=2)})
    labels, means, projection = [], [], [F(0)]*n
    for part in native_parts:
        root, = [r for r in roots if all(dot(r, states[i])*6 == 8 for i in part)]
        mean = sum(phi[i] for i in part)/len(part)
        labels.append(root)
        means.append(mean)
        for i in part:
            projection[i] = mean
        # Independent second-moment tensor description of each component.
        for a, b in product(range(4), repeat=2):
            assert sum(states[i][a]*states[i][b] for i in part)/12 == (
                F(a == b, 27)+F(23, 54)*root[a]*root[b])
    assert Counter(means) == {F(23, 27): 12, F(-23, 27): 12}
    assert sum(v*v for v in projection)/n == F(529, 729)

    def joint_edges(qrows, threshold):
        for qi, row in enumerate(qrows):
            for a, qj, u in row:
                if u >= threshold:
                    for hi, targets in enumerate(proposal[a]):
                        for hj in targets:
                            yield qi*nh+hi, qj*nh+hj

    joint_parts = connected_parts(n*nh, joint_edges(rows, U))
    assert len(joint_parts) == 48 and all(len(c) == 72 for c in joint_parts)
    assert len(connected_parts(n*nh, joint_edges(rows, B))) == 1
    hstates, hrows = components[1]
    assert len(connected_parts(len(hstates)*nh, joint_edges(hrows, F(1, 2)))) == 1
    joint_index = {i: k for k, part in enumerate(joint_parts) for i in part}
    certificates = []
    for part in joint_parts:
        qs, hs = sorted({i//nh for i in part}), sorted({i % nh for i in part})
        assert len(qs) == 12 and len(hs) == 6
        assert set(part) == {q*nh+h for q in qs for h in hs}
        ni = native_parts.index(qs)
        certificates.append(dict(root=labels[ni], field_indices=hs, native_mean=means[ni],
                                 states=len(part)))
    assert set(Counter(tuple(c['field_indices']) for c in certificates).values()) == {2}
    rejection_edges = 0
    for qi, row in enumerate(rows):
        for _, qj, u in row:
            if u == U:
                for hi in range(nh):
                    assert joint_index[qi*nh+hi] == joint_index[qj*nh+hi]
                    rejection_edges += 1

    def project(v):
        out = [F(0)]*n
        for part in native_parts:
            mean = sum(v[i] for i in part)/len(part)
            for i in part:
                out[i] = mean
        return out

    def band(v, u, normalized=False):
        out = [sum((v[j] for _, j, t in row if t == u), F(0)) for row in rows]
        return [v/4 for v in out] if normalized else out

    g = [a-b for a, b in zip(phi, projection)]
    pu_g = band(g, U, True)
    f = [a-b for a, b in zip(g, pu_g)]
    c = [x/4 for x in project(band(g, B))]
    assert sum(f) == 0 and project(f) == [0]*n
    assert sum(x*x for x in f)/n == F(13, 162)
    assert sum(x*x for x in c)/n == F(1, 36)
    assert c == [F(9, 46)*x for x in projection]
    index = {q: i for i, q in enumerate(states)}
    assert all(f[i] == f[index[neg(q)]] for i, q in enumerate(states))
    expected_f = {F(1, 2): 48, F(-1, 9): 72, F(-7, 18): 48,
                  F(1, 3): 24, F(-1, 18): 96}
    assert Counter(f) == expected_f
    boundary = project([sum(f[j] for _, j, _ in row)/40 for row in rows])
    assert sum(x*x for x in boundary)/n == F(1, 72900)
    # An exact sparse operator polynomial on every basis column certifies the
    # separated U spectrum without a matrix or an eigenvalue tolerance.
    for i in range(n):
        v = [F(j == i) for j in range(n)]
        for eigenvalue in (F(1), F(1, 2), F(0), F(-1, 2)):
            pv = band(v, U, True)
            v = [x-eigenvalue*y for x, y in zip(pv, v)]
        assert not any(v)

    # Exact triangle Metropolis quadratic-form identity at nontrivial probes;
    # the report proves it for all ordered positive masses and all real values.
    for x, y, z in ((F(1), F(1), F(1)), (F(1), F(2), F(5)), (F(2), F(3), F(3))):
        M = ((0, F(1, 2), F(1, 2)), (x/(2*y), (y-x)/(2*y), F(1, 2)),
             (x/(2*z), y/(2*z), 1-(x+y)/(2*z)))
        for v in ((F(1), F(-2), F(3)), (F(0), F(2), F(-1)), (F(1), F(1), F(1))):
            lhs = sum(m*v[i]*(sum(M[i][j]*v[j] for j in range(3))+v[i]/2)
                      for i, m in enumerate((x, y, z)))
            rhs = x*sum(v)**2/2+(y-x)*(v[1]**2+v[1]*v[2]+v[2]**2)+F(3, 2)*(z-y)*v[2]**2
            assert lhs == rhs >= 0
    return dict(moment_monomials=monomials, second_coordinate_sums=[6]*4,
        fourth_coordinate_sums=[3]*4, mixed_fourth_sum=1, mixed_fourth_mean=F(1, 24),
        moment2_polynomial="6*sum x_i^2", moment4_polynomial="3*(sum x_i^2)^2",
        order3_columns=256, two_inverse_columns=256, field_return_pairs=768,
        three_step_field_actions=768, legal_cycle_records=12096,
        native_U_components=24, native_U_component_size=12, U=U, B=B,
        native_projection_squared=F(529, 729), joint_U_components=48,
        joint_U_component_size=72, joint_B_connected_states=3456,
        hurwitz_half_threshold_connected_states=288, U_rejection_records_checked=rejection_edges,
        joint_components=certificates, sparse_U_polynomial_columns=n,
        metropolis_psd_probes=9,
        zero_projection=dict(definition="g=Phi-Pi_U Phi; f=(I-P_U)g; c=(1/4)Pi_U M_B g (M_B raw count)",
            mean=0, component_projection=0, variance=F(13, 162),
            f_value_counts=expected_f, coupling_value_counts=Counter(c), coupling_squared=F(1, 36),
            s0_projected_squared=F(1, 72900), delta="(16/17)^s",
            projector_derivative="E_s f=delta*c+o(delta)",
            conclusion="C_f(n)->0, C_f(n)^(1/n)->1; no quantitative power law")), joint_parts, phi


def memory_projection(parts, phi, reps, mass, epsilon):
    n, nh = len(phi), len(reps)
    J = [ball(leakage(h)) for h in reps]
    a = sum(m*j for m, j in zip(mass, J))
    j2 = sum(m*j*j for m, j in zip(mass, J))
    close(j2-ball(F(8, 9))*a)
    masses, numerators, K = [], [], arb(0)
    # pi_X(q,h)=m_X(h)/288; every weighted denominator is retained.
    for part in parts:
        weight = sum(mass[i % nh]/n for i in part)
        numerator = sum(mass[i % nh]*ball(phi[i//nh])*J[i % nh]/n for i in part)
        assert weight > 0
        masses.append(weight)
        numerators.append(numerator)
        K += numerator**2/weight
    close(sum(masses)-1)
    close(sum(numerators))
    native = ball(F(529, 729))*a*a
    assert K-native > 0
    assert a >= ball(F(2, 3))*(-ball(F(2, 15))).exp()
    if epsilon == 0:
        # Independent rational evaluation of the exact uniform-field control.
        exact_K = sum(sum(phi[i//nh]*leakage(reps[i % nh]) for i in part)**2
                      /F(n*nh*len(part)) for part in parts)
        assert exact_K == F(59248, 177147)
        close(a-ball(F(2, 3)))
        close(K-ball(exact_K))
        close(native-ball(F(2116, 6561)))
        close(K-native-ball(F(2116, 177147)))
    return dict(a_X=a, J_second_moment=j2, K_X=K, reducing_slow_weight=native,
        extra_slow_weight=K-native, component_mass_min=min(x.lower() for x in masses),
        component_mass_max=max(x.upper() for x in masses),
        weighted_formula="sum_C (sum_C pi_X Phi J)^2/pi_X(C); pi_X(q,h)=m_X(h)/288",
        meaning="conditional X; not an expectation under nu")


def original_c19_source(shell, L2, deficit, softened):
    """Check the original rectangular consumer, without another spectral solve."""
    sites, edges = shell["geo"]["sites"], shell["geo"]["edges"]
    p, r, y = (sites.index(v) for v in ((17, 17, 17), (13, 13, 23), (13, 23, 13)))
    boundary = sorted(shell["boundary_sites"]())
    keep = [i for i in range(19) if i not in boundary]
    assert (p, r, y) == (14, 6, 7) and boundary == [6, 7, 8]
    assert len(keep) == 16 and p in keep
    degree = Counter(i for i, j, _, _ in edges) + Counter(j for i, j, _, _ in edges)
    assert max(degree.values()) == 18 and degree[p] == degree[r] == degree[y] == 18
    assert all(r not in e and y not in e for e in softened)
    # Count the p column from all sixteen rows, including its diagonal.
    p_edges = [e for e in edges if p in e[:2]]
    soft_count = sum((i, j) in softened and (j if i == p else i) in keep
                     for i, j, _, _ in p_edges)
    unit_count = sum((i, j) not in softened and (j if i == p else i) in keep
                     for i, j, _, _ in p_edges)
    assert (unit_count, soft_count) == (12, 3)
    polynomial = [degree[p]**2+unit_count+soft_count,
                  -2*degree[p]*len(softened)-2*soft_count,
                  len(softened)**2+soft_count]
    assert polynomial == [339, -114, 12]
    B2 = acb_mat([[L2[i, j] for j in range(19)] for i in keep])
    norms = [sum(abs(B2[i, j])**2 for i in range(16)) for j in (p, r, y)]
    close(norms[0]-(339-114*deficit+12*deficit**2))
    for value in norms[1:]:
        close(value-16)
    close(sum(L2[i, i] for i in range(19))-(270-6*deficit))
    shared_c = (270-6*deficit)/18
    close(shared_c-(15-deficit/3))
    t = acb(ball(F(1633, 1634)), ball(F(33, 1634))*arb(3).sqrt())
    ry = next(e for e in edges if e[:2] == (r, y))
    assert ry[2] == 200 and ry[3].real < 0  # Preserve the charge-one central sign.
    close(ry[3]+acb(99, arb(3).sqrt())/arb(9804).sqrt())
    close(-L2[r, y]-t)
    close(-L2[p, r]-1)
    close((L2[p, y]-L2[r, y])/2-(t-1)/2)
    # Every stored source phase defines the stated Hermitian edge projection.
    for i, j, _, _ in edges:
        w = 1-deficit if (i, j) in softened else arb(1)
        phase = -L2[i, j]/w
        assert w > 0 and w < 1+arb("1e-40")
        close(abs(phase)**2-1)
        close(L2[j, i]-L2[i, j].conjugate())
    return dict(shape=[16, 19], deleted_rows=boundary, retained_rows=keep,
        indices=dict(p=p, r=r, y=y), p_column_squared_polynomial=polynomial,
        p_column_retained_unit_edges=unit_count, p_column_retained_soft_edges=soft_count,
        column_squared_norms=norms, shared_c=shared_c,
        mass_polynomial="D_q=L_q(L_q-cI); c=tr(L0)/18=15-delta/3",
        source_edge_projectors_checked=len(edges), t_ry=t,
        commutator_p_y=(t-1)/2)


def original_c19_certificate(shell, gates, inverse, act, source_checks):
    """Exact C19 controls and rational bounds; the uniform operator proof is written.

    The three by three arithmetic below is embedded on p14,r6,y7 in C19,
    with the identity on its other sixteen coordinates. No auxiliary replay,
    numerical Gibbs square roots, trajectories or new eigensolves are used.
    """
    zero, one = (F(0), F(0)), (F(1), F(0))

    def add(x, y):
        return (x[0]+y[0], x[1]+y[1])

    def scale(x, c):
        return (x[0]*c, x[1]*c)

    def times(x, y):
        return (x[0]*y[0]-3*x[1]*y[1], x[0]*y[1]+x[1]*y[0])

    def conjugate(x):
        return (x[0], -x[1])

    def mm(A, B):
        return [[tuple(sum(times(A[i][k], B[k][j])[s] for k in range(3))
                       for s in (0, 1)) for j in range(3)] for i in range(3)]

    def star(A):
        return [[conjugate(A[j][i]) for j in range(3)] for i in range(3)]

    I = [[one if i == j else zero for j in range(3)] for i in range(3)]
    omega = (F(-1, 2), F(1, 2))
    t = (F(1633, 1634), F(33, 1634))
    assert times(t, conjugate(t)) == one
    projectors, unitaries = [], []
    for i, j, phase in ((0, 1, one), (1, 2, t)):
        P = [[zero for _ in range(3)] for _ in range(3)]
        P[i][i] = P[j][j] = scale(one, F(1, 2))
        P[i][j], P[j][i] = scale(phase, F(-1, 2)), scale(conjugate(phase), F(-1, 2))
        assert star(P) == P and mm(P, P) == P
        V = [[add(I[a][b], times(add(omega, scale(one, -1)), P[a][b]))
              for b in range(3)] for a in range(3)]
        assert mm(star(V), V) == I and mm(mm(V, V), V) == I
        projectors.append(P)
        unitaries.append(V)

    def control(V, sigma):
        forward, reverse = mm(mm(V, sigma), star(V)), mm(mm(star(V), sigma), V)
        return [[scale(add(forward[i][j], reverse[i][j]), F(1, 2))
                 for j in range(3)] for i in range(3)]

    sigma0 = [[one if i == j == 0 else zero for j in range(3)] for i in range(3)]
    sigma1 = control(unitaries[0], sigma0)
    sigma2 = control(unitaries[1], sigma1)
    for sigma, expected in ((sigma1, (F(1, 4), F(3, 4), F(0))),
                            (sigma2, (F(1, 4), F(3, 16), F(9, 16)))):
        assert sigma == [[(expected[i], F(0)) if i == j else zero
                          for j in range(3)] for i in range(3)]
    W = mm(unitaries[1], unitaries[0])
    active_trace = tuple(sum(W[i][i][s] for i in range(3)) for s in (0, 1))
    assert active_trace == add(one, scale(omega, F(5, 4)))

    # Total, inverse-consistent MODEL assignment, fixed along every cycle.
    assignment = []
    for a in gates:
        if a > inverse[a]:
            continue
        plus = 4290 if {a, inverse[a]} == {4290, 7} else a
        edge = [6, 7] if {a, inverse[a]} == {3, 10010} else [14, 6]
        assignment.append(dict(plus=plus, minus=inverse[plus], edge=edge))
    assert len(assignment) == 32
    assert sorted(a for row in assignment for a in (row["plus"], row["minus"])) == list(gates)
    assert all(a*inverse[a] == 30030 for a in gates)
    records = []
    for a, b in product((4290, 7), (3, 10010)):
        q1, q2 = act(a, ONE), act(b, act(a, ONE))
        assert dot(ONE, q1) == dot(q1, q2) == F(1, 2)
        for q in (ONE, q1):
            legal = [dot(q, act(k, q)) for k in gates if 0 < dot(q, act(k, q)) < 1]
            assert legal == [F(1, 2)]*24
        records.append(dict(addresses=[a, b], signed_states=[ONE, q1, q2], overlaps=[F(1, 2)]*2))
    basis = [tuple(F(i == j) for i in range(4)) for j in range(4)]
    for e in basis:
        q = e
        for _ in range(3):
            q = act(3, act(4290, q))
        assert q == e
    generic = tuple(F(x, 205) for x in (83, 144, 96, 72))
    target = act(4290, generic)
    assert dot(generic, generic) == 1 and 0 < dot(generic, target) < 1
    assert [a for a in gates if act(a, generic) == target] == [4290]
    assert [a for a in gates if act(a, target) == generic] == [7]

    # Alternating log lower bound certifies exp(1/5)<11/9 exactly.
    log_lower = sum((-1)**(n+1)*F(2, 9)**n/n for n in range(1, 5))
    assert log_lower == F(1316, 6561) and log_lower > F(1, 5)
    assert F(529, 200)**2 < 7  # 1-sqrt(7)/3 < 71/600.
    delta_max = F(23, 25)*F(1, 2**20)/F(1823, 60)
    assert 0 < delta_max < F(1, 100)
    input_lower = F(339)-F(114, 100)+F(12, 10000)
    control_upper, control_root_upper, isometry_upper = F(387, 4), F(197, 20), F(71, 600)
    assert control_root_upper**2 > control_upper
    output_root_upper = control_root_upper+72*isometry_upper
    output_upper = output_root_upper**2
    drop = input_lower-output_upper
    assert (input_lower, output_root_upper, output_upper, drop) == (
        F(844653, 2500), F(1837, 100), F(3374569, 10000), F(4043, 10000))
    assert drop > F(2, 5)
    R = ball(F(1, 5)).exp()
    assert R < ball(F(11, 9))
    isometry_bound = 1-(2-R).sqrt()
    assert isometry_bound < ball(isometry_upper)
    return dict(evidence="conditional MODEL: written uniform operator proof and exact/Arb certificate",
        pins=dict(books="fcacc3dc26336f5534550a19960da3138fb361a1",
                  main="82678c5e0b2e1eb033bd90471e45b5191073110d",
                  experiments="13848163b3236fe2d094433208c37e4797ea1726"),
        preparation="nu_H,beta(dX) p_occ(o) eta(q) m_X(h) rho_X; persistent X,o; rho=exp(-L2/540)/tr",
        assignment=assignment, source_cases=source_checks,
        operator_triangle=dict(H_range=[0, 36], incident_range=[0, 72], epsilon=EPSILON,
            log_11_over_9_lower=log_lower, R_upper_exp=F(1, 5), R_strict_upper=F(11, 9),
            C_lower="(2*ell-u)I/2 > 7*ell*I/18",
            M="M_j=m(g_a^j h) V^(-j) rho V^j, j=0,1,2",
            C="C_plus=(M0+M1-M2)/2; C_minus=(M0+M2-M1)/2",
            A="A_plus=V sqrt(C_plus) M0^(-1/2); A_minus=V* sqrt(C_minus) M0^(-1/2)",
            normalized_effect_sum="M0^(-1/2)(C_plus+C_minus)M0^(-1/2)=I",
            reverse="A_minus(g_a h)=sqrt(m_h rho) A_plus(h)* (m_(g_a h) rho)^(-1/2)",
            symmetry="symmetric KMS/Petz; no GNS/modular covariance or inverse measurement claim",
            filter_bound="(1-sqrt(2-R))/sqrt(2)",
            pair_isometry_bound=isometry_bound, pair_isometry_strict_upper=isometry_upper),
        exact_control=dict(coefficient_field="a+b*sqrt(-3); matrices embedded on p14,r6,y7 in C19",
            t_ry=t, commutator_p_y=scale(add(t, scale(one, -1)), F(1, 2)),
            first_populations=[F(1, 4), F(3, 4), F(0)],
            second_populations=[F(1, 4), F(3, 16), F(9, 16)],
            coherence="all off-diagonal entries vanish in both unread controls",
            active_composite_trace=active_trace, normalized_active_eigenvalue_sum=F(5, 4),
            native_composite_cube="identity on four basis columns; edge-unitary composite has infinite order"),
        response=dict(intervention="reset only quantum C19 input to |p><p|; retain m_X,nu,p,eta",
            q0=ONE, pair_record=[[4290, 7], [3, 10010]], branches=records,
            pair_selection_probability=F(1, 12), record_probability_given_q0=F(1, 144),
            full_record_probability="eta({1})/144 > 0", delta_source_upper=delta_max,
            delta_comparison_upper=F(1, 100), B2_norm_upper=36,
            control_intensity_upper=control_upper, control_root_upper=control_root_upper,
            two_pair_output_root_strict_upper=output_root_upper,
            input_intensity_strict_lower=input_lower, output_intensity_strict_upper=output_upper,
            drop_strict_lower=drop, required_drop=F(2, 5), uniform_in="X,h,finite native mark; arbitrary positive finite w"),
        path_laws=dict(duration="all finite duration cylinders, S_n convolutions, counts/age/residual laws at the same initial cut preserved",
            duration_laplace="E(exp(-s*S_n)|O,o)=[D_O(z+s)/D_O(z)]^n",
            stationary_address="one-step K_z after m/rho average; full addressed histories generally changed",
            equilibrium_return="P(+,- | same pair selected twice)=1/4+||E_minus-I/2||_R^2 > 1/4",
            unique_endpoint_witness=dict(q=generic, target=target, addresses=[4290, 7], overlap=dot(generic, target)),
            word_likelihood="product_j(2*K_z(q_j,a_j))*Q_X(word); Q_X independent of native occurrence",
            native_mark_posterior="p_occ(o)*exp(-z*S_n)*D_O(z)^(-n), normalized, for independent preparation",
            shell_posterior="nu(dX)*Q_X(word), normalized; quantum density uses composed Kraus maps",
            old_memory="previous reducing/Theta/Regge results concern the earlier auxiliary process only"),
        scalar_comparator="r_plus=(m0+m1-m2)/(2*m0), r_minus=(m0+m2-m1)/(2*m0); J_plus=sqrt(r_plus)V, J_minus=sqrt(r_minus)V*; stationary m_X I19/19; no quantum-to-native feedback",
        limits=["no numerical Gibbs matrix or matrix-root replay; uniform claim uses the written Sylvester proof",
                "rho, assignment, instrument and reset are MODEL choices, not selected by RH",
                "stationary B2 mean and fixed mass spectra do not drift; intervention response is distinct",
                "no state-only native group representation; no rational Omega spinor identification",
                "waist history transport does not supply a full-V physical amplitude map",
                "no physical clock/dilation/energy law; finite kicks as native tau tends to zero need additional control",
                "no new Lean/freeze/strict backend/zero-axiom or four-goal closure; goal active through 2027"],
        checks=dict(exact_projectors=2, exact_cubic_unitaries=2, exact_density_controls=2,
            addressed_continuations=4, assigned_addresses=64, native_composite_columns=4,
            unique_endpoint_address_checks=2, all_passed=True))


def serialize(value):
    if isinstance(value, (arb, acb)):
        return value.str(28, more=True)
    if isinstance(value, F):
        return str(value)
    if isinstance(value, dict):
        return {str(k): serialize(v) for k, v in value.items()}
    if isinstance(value, (tuple, list)):
        return [serialize(v) for v in value]
    return value


def main():
    start = perf_counter()
    assert sys.version_info[:2] >= (3, 12) and flint.__version__ == "0.9.0"
    ctx.prec = 192
    H, reps, gates, inverse, act, components, selector, native, proposal, b, c = native_tables()
    memory, joint_parts, phi = memory_tables(H, reps, gates, inverse, act, components, proposal)
    shell, height, ph, delta, support = source_case()
    r, p, softened = geometry_checks(shell)
    reconstruct = run_path(str(ROOT/"ch39-unlabeled-native-connection.py"))
    sites = shell["geo"]["sites"]
    distances = [[sum((x-y)**2 for x, y in zip(a, b)) for b in sites] for a in sites]
    recovered = reconstruct["reconstruct"](distances, sites.index((1, 5, 29)))
    vplus, vectors = field_vectors(H)
    bprob = (abs((adj(vplus)*vectors[b])[0, 0])**2)
    close(bprob-ball(F(1, 9)))
    z = acb.zeta_zero(1).imag  # Native conditional label, distinct from shell gamma8359.
    cases, c19_source_checks = [], []
    for label, clocks, deficit in (("zero_clock_delta0_boundary", {}, arb(0)),
                                   ("source_gamma8359", ph, delta)):
        er, full, C, harmonic, rest, L2 = energy_case(shell, r, p, softened, clocks, deficit, H, reps, vectors, vplus)
        recovered_matrix = reconstruct["matrix"](recovered, 2, [acb(1), clocks.get(724, acb(1)), clocks.get(804, acb(1))], deficit)
        for i, j in product(range(19), repeat=2):
            close(L2[i, j]-recovered_matrix[i, j])
        if label == "source_gamma8359":
            original = shell["laplacian"](2, height, phases=clocks)
            for i, j in product(range(19), repeat=2):
                close(L2[i, j]-original[i, j])
        controls = []
        for epsilon in (F(0), EPSILON):
            table, mass, counts = kernels(er, reps, H, gates, inverse, act, proposal, epsilon)
            changes = [full[h]-full[ONE] for h in (b, c)]
            alphas = [arb(1).min((-ball(epsilon)*d).exp()) for d in changes]
            R = ball(F(4, 9))*sum(alphas)
            origin = reps.index(ONE)
            response_a = sum(prob*ball(leakage(reps[j])) for j, prob in table[4290][origin].items())
            response_d = sum(prob*ball(leakage(reps[j])) for j, prob in table[462][origin].items())
            close(response_a-R)
            close(response_d)
            # Symbolic w ratio stays in the report/result. Numeric query explicitly w=1.
            ratio = (ball(F(49, 18)).log()*z).exp()
            response = R*ratio/(1+ratio)
            derivative = R*ratio*ball(F(49, 18)).log()/(1+ratio)**2
            assert R > 0 and derivative > 0
            if epsilon == 0:
                close(R-ball(F(8, 9)))
            probes = [sparse_checks(comp, reps, table, mass, z, selector) for comp in components]
            controls.append(dict(epsilon=epsilon, complete_deltaE_4290=changes, alpha_b_c=alphas,
                R_X=R, F_X_at_native_lambda1_w1=response, derivative_at_native_lambda1_w1=derivative,
                counts=counts, factor_checks=probes,
                body_field_memory=memory_projection(joint_parts, phi, reps, mass, epsilon)))
        cases.append(dict(name=label, C_r=C, harmonic_coefficients=harmonic, E_rest=rest,
                          incident_energy_table=[dict(h=h, a_pair=amplitude_pair(h), J=leakage(h), E=e)
                                                 for h, e in zip(reps, er)], controls=controls))
        c19_source_checks.append(dict(name=label, **original_c19_source(shell, L2, deficit, softened)))
    contrast = [cases[1]["controls"][1]["complete_deltaE_4290"][i]-cases[0]["controls"][1]["complete_deltaE_4290"][i] for i in (0, 1)]
    assert all(abs(x) > arb("1e-6") for x in contrast)
    response_contrast = cases[1]["controls"][1]["R_X"]-cases[0]["controls"][1]["R_X"]
    assert abs(response_contrast) > arb("1e-9")
    names = ("ch39-three-ray-chiral-boundary.py", "ch39-arc-relative-determinant.py",
             "ch39-first-three-mode-observables.py", "ch39-unlabeled-native-connection.py")
    result = dict(model="actual19 fixed-background native-driven constrained spin1", epsilon=EPSILON,
        epsilon0="control", precision_bits=192, native_w="symbolic strictly positive finite w; numeric member w=1",
        native_mark=dict(kappa=1, lambda_zero_index=1, z=z, complete_p="symbolic; not truncated or resampled"),
        source_baseline="de401d333eeeb74771af6449fa21daf6f0b5f066",
        helper_sha256={name: sha256((ROOT/name).read_bytes()).hexdigest() for name in names},
        native_components=native, integer_selector_states=96, sector_counts=[12]*8,
        body_memory=memory,
        full_source_memory=dict(books="985457f7086ed841e3f9322d9b5a15517118345d",
            experiments="6361cd09223660833000c27aa342bab1a8eaf65b",
            main="7c9317fd489a22e428b0a496163789aac92a991b",
            observable="Phi(q)=4*Re(q)^2-1=4*(1+|W|-U_body)^2-1; F=Phi*J",
            preparation="unchanged eta(q)=h(O)^-6/Z_eta, nu(dX), complete signed occurrence p; persistent X,lambda",
            epoch_pair=[0, "2n"], scale="L_n=log(log n)/log n",
            tail="T(R)=Kp*(log(R/(2*pi))+1)/R+O(log R/R^2); Kp=a0/(pi*Zp)",
            native_gap_constant=F(1, 2644992),
            joint_gap_constant="exp(-4/15)/764190720",
            two_step_comparison_constant="exp(-2/15)/677117952",
            eta_Pell="288*3^-6/Z_eta",
            body_liminf="eta_Pell*(529/729)*Kp*kappa*log(17/16)",
            body_limsup="Kp*kappa*log(2) (w=1)",
            joint_reducing_identity="C_F(n)=E_nu[a_X^2]*C_Phi(n)+E_nu,sum_p ||A_(X,kappa*lambda)^n G_X||^2",
            joint_limsup="N_F*Kp*kappa*log(2), N_F=E_nu E_mX J^2 (w=1)",
            joint_independent_limsup="2*N_F*Kp*kappa*log(2) (two-step observable comparison)",
            pell_joint_leading="Kp*kappa*log(17/16)*integral K_X nu(dX); full-eta Pell contribution multiplies eta_Pell",
            epsilon0_K=F(59248, 177147), epsilon0_reducing=F(2116, 6561),
            epsilon0_extra=F(2116, 177147),
            w_scope="full-source Theta for w=1 or uniform orbitwise max(w)/min(w) bound; pointwise positivity alone gives zero limit and Pell lower boundary",
            proof="written proof plus exact finite arithmetic; no new Lean/freeze/zero-axiom evidence; global leading constants unknown"),
        inverse_address_labels=inverse, support=support, cases=cases,
        source_contrast=dict(deltaE_actual_minus_boundary=contrast, R_actual_minus_boundary=response_contrast),
        conditional_response=dict(qstar=[F(3, 5), 0, F(4, 5), 0], addresses=[4290, 462],
            overlaps=[F(49, 50), F(9, 25)], durations=[-ball(F(49, 50)).log(), -ball(F(9, 25)).log()],
            leakage_b_c=F(8, 9), pole_bond_change=F(5, 3),
            formula="r_z=w(49/50)/w(9/25)*(49/18)^z; F_X=R_X*r_z/(1+r_z)",
            derivative="R_X*r_z*log(49/18)/(1+r_z)^2>0"),
        checks=dict(geometry_edges=135, faces=529, incident=18, rest=117,
            signed_field_states=24, field_classes=12, full_spin1_energy_evaluations=48,
            native_state_address_records=312*64, source_cases=2, epsilon_cases_per_source=2,
            all_passed=True),
        limits=["chosen finite auxiliary model, not scalar d^c mass or physical selection",
                "uniform identities proved in report, finite probes only numerical checks",
                "one registered normalized Regge cut, symbolic Z_s, no shared geometry sewing",
                "no fresh Lean or full-goal completion"],
        original_c19_instrument=original_c19_certificate(shell, gates, inverse, act, c19_source_checks),
        resources=dict(python=platform.python_version(), python_flint=flint.__version__,
            wall_seconds_before_serialization=perf_counter()-start,
            peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            rss_convention="macOS ru_maxrss bytes; one process, no children"))
    out = ROOT/"ch39-active-native-matter.json"
    encoded = json.dumps(serialize(result), ensure_ascii=False, indent=2, allow_nan=False)+"\n"
    out.write_text(encoded)
    print(json.dumps(dict(checks="passed", output=out.name, bytes=len(encoded.encode()),
        wall_seconds=perf_counter()-start, peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss), ensure_ascii=False))


def return_ensemble_certificate(data):
    """One committed source, four normalized return ensembles, one next effect.

    This entry uses stored source enclosures, never source_case/native_tables.
    The geometry module's unused h0 assignment evaluates zeta at import, so
    omit just that assignment and its script entry when loading its definitions.
    Load the original boundary function without its unrelated import chain.
    All loaded function bodies and the distance reconstruction are unchanged.
    """
    ctx.prec = 256
    names = ("ch39-arc-relative-determinant.py", "ch39-three-ray-chiral-boundary.py",
             "ch39-unlabeled-native-connection.py")
    hashes = {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in names}
    assert all(hashes[name] == data["helper_sha256"][name] for name in names)
    path = ROOT/names[0]
    tree = ast.parse(path.read_text())
    tree.body = [node for node in tree.body if not isinstance(node, ast.If)
                 and not (isinstance(node, ast.Assign)
                          and any(isinstance(t, ast.Name) and t.id == "h0" for t in node.targets))]
    geo = {"__name__": "committed_geometry"}
    exec(compile(tree, str(path), "exec"), geo)
    ctx.prec = 256  # The canonical geometry module selects 192 bits at load.
    sites = geo["sites"]
    distances = [[sum((x-y)**2 for x, y in zip(a, b)) for b in sites] for a in sites]
    reconstruct = run_path(str(ROOT/names[2]))
    recovered = reconstruct["reconstruct"](distances, sites.index((1, 5, 29)))
    assert recovered[:5] == (867, (244, 724, 804), 14, {0, 3, 4}, 200)
    shell = {"geo": geo, "soft": {"star": {"orbit": recovered[3]}}}
    path = ROOT/names[1]
    tree = ast.parse(path.read_text())
    tree.body = [node for node in tree.body
                 if isinstance(node, ast.FunctionDef) and node.name == "boundary_sites"]
    exec(compile(tree, str(path), "exec"), shell)
    r, p, softened = geometry_checks(shell)
    keep = [i for i in range(19) if i not in shell["boundary_sites"]()]
    assert (p, r, keep) == (14, 6, [i for i in range(19) if i not in (6, 7, 8)])

    def zero(x):
        # Stored source balls have finite input width; containment replaces the
        # legacy 1e-40 close check only in these new source-interval checks.
        assert x.contains(0) and abs(x) < arb("1e-20"), str(x)

    def matrix_zero(A):
        for x in A.entries():
            zero(x)

    support = data["support"]
    assert (support["zero_index"], support["cutoff_H"]) == (8359, 8463)
    height, delta = arb(support["height"]), arb(support["delta"])
    assert 8462 < height < 8463 and 0 < delta < ball(F(1, 100))
    zero(arb(support["offset"])-ball(F(1823, 60)))
    zero(delta-ball(F(23, 25))*arb(2)**-20/(height**2+ball(F(1823, 60))))
    ph = {}
    for d in (724, 804):
        re, im = support["clocks"][str(d)].removesuffix("j").split(" + ")
        ph[d] = acb(arb(re), arb(im))
        zero(ph[d]-acb(0, (geo["theta"](d)-geo["theta"](244))*height).exp())
        zero(abs(ph[d])**2-1)
    H = reconstruct["matrix"](recovered, 2, [acb(1), ph[724], ph[804]], delta)
    for i, j, d, z in geo["edges"]:
        link, clock, sense, soft = recovered[-1][i, j]
        zero(link-z)
        assert clock == (1 if d == 724 else 2 if d == 804 else 0)
        assert sense == int(bool(clock)) and soft == ((i, j) in softened)
        w = 1-delta if soft else arb(1)
        assert 0 < w < 1+arb("1e-40")
        phase = acb(1) if p in (i, j) else (z*ph.get(d, 1))**2
        zero(H[i, j]+w*phase)
        zero(abs(phase)**2-1)
    matrix_zero(H-adj(H))
    zero(H.trace()-(270-6*delta))
    zero(H[p, r]+1)
    t_ry = acb(ball(F(1633, 1634)), ball(F(33, 1634))*arb(3).sqrt())
    zero(-H[r, 7]-t_ry)
    B2 = acb_mat([[H[i, j] for j in range(19)] for i in keep])
    Q = adj(B2)*B2
    zero(Q[p, p]-(339-114*delta+12*delta**2))
    zero(Q[r, r]-16)
    zero(Q[7, 7]-16)

    source = next(c for c in data["cases"] if c["name"] == "source_gamma8359")
    reps = [tuple(F(x) for x in row["h"]) for row in source["incident_energy_table"]]
    assert len(reps) == len(set(reps)) == 12 and reps == sorted(map(canonical, reps))
    C_r = 18-sum(H[r, j] for j in range(19))
    er = [36-2*(amplitude(h).conjugate()*C_r).real for h in reps]
    for e, row in zip(er, source["incident_energy_table"], strict=True):
        assert 0 < e < 72
        zero(e-arb(row["E"]))
    rest = sum((1-delta if (i, j) in softened else arb(1))
               *(2-2*(acb(1) if p in (i, j) else (z*ph.get(d, 1))**2).real)
               for i, j, d, z in geo["edges"] if r not in (i, j))
    zero(rest-arb(source["E_rest"]))
    weights = [(-e/540).exp() for e in er]
    Zm = sum(weights)
    mass = [w/Zm for w in weights]
    R, R_invroot = (-H/540).exp(), (H/1080).exp()
    Zrho = R.trace().real
    rho = R/Zrho
    I = acb_mat([[int(i == j) for j in range(19)] for i in range(19)])
    P = acb_mat(19, 19)
    P[p, p] = P[r, r] = arb(1)/2
    P[p, r] = P[r, p] = -arb(1)/2
    V = I+P*(acb(-1, arb(3).sqrt())/2-1)
    matrix_zero(P*P-P)
    matrix_zero(adj(V)*V-I)
    matrix_zero(V**3-I)
    L = tuple(F(x, 2) for x in (1, 1, 1, 1))
    right = tuple(F(x, 2) for x in (1, -1, 1, 1))
    assert prod(pr for pr, x in zip(PRIMES, L[1:]+right[1:]) if x > 0) == 4290
    assert data["inverse_address_labels"]["4290"] == 7

    def act(q, reverse=False):
        return mul(mul(inv(L) if reverse else L, q), right if reverse else inv(right))

    g = [reps.index(canonical(act(h))) for h in reps]
    gi = [reps.index(canonical(act(h, True))) for h in reps]
    assert sorted(g) == list(range(12)) and all(g[g[g[i]]] == gi[g[i]] == i for i in range(12))
    for reverse in (False, True):
        q1 = act(ONE, reverse)
        assert act(q1, not reverse) == ONE and dot(ONE, q1) == F(1, 2)
    # The stored native certificate is retained; no native table is rebuilt.
    native = next(c for c in data["native_components"] if c["name"] == "hurwitz")
    assert native["states"] == 24 and native["overlaps"] == {"1/2": 24}
    lower = (-ball(F(1, 5))).exp()
    radius = 2*(1-lower)
    assert 2*lower > 1 and radius < arb(".363")
    degree = 90
    tail = radius**(degree+1)/(arb(2).sqrt()*(1-radius))
    coeff = [F(1)]
    for k in range(1, degree+1):
        coeff.append(coeff[-1]*F(3-2*k, 2*k))

    def positive_root(C):
        Y = 2*C-I
        root = I*ball(coeff[-1])
        for b in reversed(coeff[:-1]):
            root = root*Y+I*ball(b)
        root /= arb(2).sqrt()
        error = arb(0, tail.upper())
        root = acb_mat([[root[i, j]+acb(error, error) for j in range(19)] for i in range(19)])
        matrix_zero(root*root-C)
        return root

    plus, minus, effects, sandwiches = [], [], [], []
    for i in range(12):
        indices = [i, g[i], gi[i]]
        powers = [I, V, adj(V)]
        M = [adj(U)*R*U*weights[j] for U, j in zip(powers, indices)]
        inverse_roots = [adj(U)*R_invroot*U/weights[j].sqrt() for U, j in zip(powers, indices)]
        Cp, Cm = (M[0]+M[1]-M[2])/2, (M[0]+M[2]-M[1])/2
        sp, sm = positive_root(Cp), positive_root(Cm)
        plus.append(V*sp*inverse_roots[0])
        minus.append(adj(V)*sm*inverse_roots[0])
        effect = inverse_roots[0]*Cp*inverse_roots[0]
        matrix_zero(effect+inverse_roots[0]*Cm*inverse_roots[0]-I)
        effects.append(effect)
        sandwiches.append((sp*inverse_roots[1]*sp*inverse_roots[0],
                           sm*inverse_roots[2]*sm*inverse_roots[0]))
    Dp = acb_mat(19, 19)
    Dp[p, p] = 1
    columns, targets, normalizers, block_hashes = [], [], [], []
    for sigma in (rho, Dp):
        for word in (0, 1):
            blocks = []
            for i in range(12):
                B = minus[g[i]]*plus[i] if word == 0 else plus[gi[i]]*minus[i]
                matrix_zero(B-sandwiches[i][word])
                blocks.append(B*sigma*adj(B)*mass[i])
            z = sum(block.trace().real for block in blocks)
            assert z/144 > ball(F(49, 69696))
            blocks = [block/z for block in blocks]
            masses = [block.trace().real for block in blocks]
            zero(sum(masses)-1)
            qmean = sum((Q*block).trace().real for block in blocks)
            target = sum((effect*block).trace().real for effect, block in zip(effects, blocks))/12
            columns.append([arb(1), *masses, qmean])
            targets.append(target)
            normalizers.append(z)
            block_hashes.append(sha256(json.dumps(serialize([b.tolist() for b in blocks]),
                separators=(",", ":")).encode()).hexdigest())
    readout = [[col[i] for col in columns] for i in range(14)]
    M = acb_mat(readout[:4])
    determinant = M.det()
    assert determinant.real > 0 and determinant.imag.contains(0)
    differences = ((1, 0), (2, 0), (3, 1))
    reduced_M = acb_mat([[readout[i][j]-readout[i][k] for j, k in differences]
                        for i in (1, 2, 3)])
    reduced_t = acb_mat([[targets[j]-targets[k] for j, k in differences]])
    h_factor = reduced_t*reduced_M.inv()
    constant = targets[0]-sum(h_factor[0, j]*readout[j+1][0] for j in range(3))
    factor = acb_mat([[constant, *(h_factor[0, j] for j in range(3))]])
    # Inversion magnifies input interval width; the exact identity follows
    # from det(M)>0, while this residual supplies a containment cross-check.
    assert all(x.contains(0) for x in (factor*M-acb_mat([targets])).entries())

    # An exact rational, independent-entry certificate for the printed minor.
    centers = [[F(1)]*4] + [[F(x.mid().str(22, radius=False)) for x in row] for row in readout[1:4]]
    entry_radius = F(1, 10**22)
    intervals = [[(x, x) for x in centers[0]]]
    for centers_row, row in zip(centers[1:], readout[1:4]):
        assert all(arb(str(x), str(entry_radius)).contains(v) for x, v in zip(centers_row, row))
        intervals.append([(x-entry_radius, x+entry_radius) for x in centers_row])
    # Subtract column0 from columns1,2, then column1 from column3.
    # Expansion along the exact normalization row leaves this 3x3 minor.
    reduced = []
    for row in intervals[1:]:
        reduced.append([(row[j][0]-row[k][1], row[j][1]-row[k][0])
                        for j, k in ((1, 0), (2, 0), (3, 1))])
    det_lo = det_hi = F(0)
    for perm in permutations(range(3)):
        lo = hi = F(1)
        for i, j in enumerate(perm):
            a, b = reduced[i][j]
            products = (lo*a, lo*b, hi*a, hi*b)
            lo, hi = min(products), max(products)
        sign = (-1)**sum(perm[i] > perm[j] for i, j in combinations(range(3), 2))
        det_lo += lo if sign == 1 else -hi
        det_hi += hi if sign == 1 else -lo
    assert F(189630, 10**28) < det_lo < det_hi < F(189633, 10**28)
    return dict(evidence="finite interval certificate and written proof; conditional on committed source enclosures",
        source=dict(zero_index=8359, cutoff_H=8463, height=height, delta=delta, clocks=ph,
                    helper_sha256=hashes, source_edges_checked=135, softened_edges=softened,
                    deleted_rows=[6, 7, 8], t_ry=t_ry, shared_c=15-delta/3),
        precision_bits=256, epsilon=EPSILON,
        column_order=["rho,+-", "rho,-+", "Dp,+-", "Dp,-+"],
        h_order=reps, g_zero_based=g, inverse_g_zero_based=gi,
        partitions=dict(incident=Zm, full_classical=(-rest/540).exp()*Zm, quantum=Zrho, E_rest=rest),
        m_X=mass,
        blocks=dict(count=48, shape=[19, 19],
            definition="Y_j,h=m_X(h) B_word(h) sigma B_word(h)*; z_j=sum_h tr Y_j,h; Xi_j,h=Y_j,h/z_j",
            word_order="B_+-(h)=A_-(g h) A_+(h); B_-+(h)=A_+(g^-1 h) A_-(h)",
            return_sandwich="B_+,-=sqrt(C_+,-) M_1,2^(-1/2) sqrt(C_+,-) M0^(-1/2)",
            serialized_interval_sha256=block_hashes),
        root_certificate=dict(common_scale="Mtilde_j=exp(-E_r(g^j h)/540) V^-j exp(-H/540) V^j; M=Mtilde/(Zm Zrho)",
            H_range=[0, 36], incident_range=[0, 72], ell=lower,
            C_range=[(2*lower-1)/2, (2-lower)/2], binomial_degree=degree,
            norm_2C_minus_I_upper=radius, entry_tail_bound=tail,
            inverse_root="Mtilde_j^(-1/2)=exp(E_r(g^j h)/1080) V^-j exp(H/1080) V^j",
            effect_lower_strict=F(7, 22)),
        quantum_word_normalizers=normalizers, pair_factor_word=F(1, 144),
        full_word_probabilities_given_X_q0=[z/144 for z in normalizers],
        source_event_probability="nu_H,beta({X}) eta({1}) z_j/144; source atoms not numerically evaluated",
        word_probability_strict_lower_given_X_q0=F(49, 69696),
        L_row_order="normalization; twelve h masses in h_order; original Q=B2*B2 mean",
        L=readout, Q_means=readout[-1], next_address=4290, pair_factor_next=F(1, 12),
        t=targets, minor=dict(rows_zero_based=[0, 1, 2, 3], determinant=determinant,
            rounded_centers=centers, independent_entry_radius=entry_radius,
            exact_rational_determinant_bounds=[det_lo, det_hi],
            strict_bounds=[F(189630, 10**28), F(189633, 10**28)]),
        exact_factor="M=S L; T=t M^-1 S L on R^4, with S selecting rows0,1,2,3; coefficients below are enclosures",
        factor_coefficients=[factor[0, j] for j in range(4)],
        clock_scope=dict(q=ONE, epoch=2, elapsed="2 log 2", durations="every future duration cylinder is n log 2 on this Hurwitz component",
            occurrence="complete signed persistent p_occ, multiplicities retained; these word likelihoods are independent of o",
            source="X distinct from occurrence; eta, nu_H,beta and their normalizers remain the original laws"),
        model_controls="independent h~m_X and sigma in {rho,Dp} before postselection; classical mixing of normalized heralded Xi is an additional MODEL assumption",
        conclusion="normalization plus three actual h masses identifies the fixed four-ensemble hull; therefore L including Q identifies it and the next literal4290 factors exactly",
        limits=["one source, four postselected ensembles and one next literal effect; no all-history closure",
                "small minor and h differences near1e-9 give no physical noise/sample precision certificate",
                "no physical preparation/coupling selection or new Lean/freeze/strict claim",
                "the broader arbitrary-input mean-fiber counterexample remains valid"])


def return_certificate_main():
    start = perf_counter()
    assert sys.version_info[:2] >= (3, 12) and flint.__version__ == "0.9.0"
    out = ROOT/"ch39-active-native-matter.json"
    data = json.loads(out.read_text())
    preserved = {k: v for k, v in data.items() if k not in ("resources", "return_ensemble_certificate")}
    assert len(preserved) == 21
    data["return_ensemble_certificate"] = serialize(return_ensemble_certificate(data))
    data["resources"] = dict(python=platform.python_version(), python_flint=flint.__version__,
        producer="--return-certificate; retained legacy mathematical fields are not rerun",
        wall_seconds_before_serialization=perf_counter()-start,
        peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        rss_convention="macOS ru_maxrss bytes; one process, no children")
    assert preserved == {k: data[k] for k in preserved}
    assert data["resources"]["wall_seconds_before_serialization"] < 300
    assert data["resources"]["peak_rss_bytes"] < 256*2**20
    encoded = json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False)+"\n"
    assert len(encoded.encode()) <= 2**20
    out.write_text(encoded)
    print(json.dumps(dict(checks="passed", producer="return-certificate", bytes=len(encoded.encode()),
        wall_seconds=perf_counter()-start, peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)))


if __name__ == "__main__":
    if sys.argv[1:] == ["--return-certificate"]:
        return_certificate_main()
    elif not sys.argv[1:]:
        main()
    else:
        raise SystemExit("usage: ch39-active-native-matter.py [--return-certificate]")
