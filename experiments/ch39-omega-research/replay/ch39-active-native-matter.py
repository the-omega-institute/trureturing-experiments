"""actual19 固定背景、原生地址驱动的十二态受限 spin-1 场。

Copyright 2026 The Omega Institute. Apache-2.0 (repository LICENSE).
Source definitions and proof scope: ch39-active-native-matter.md.
Python 3.12 + python-flint 0.9.0; no trajectories, children or dense A^2.
The only generated file is the adjacent compact JSON result.
"""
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
    return dict(joint_states=n*nh, normalizer=D, norm_Af_squared=norm,
                epoch_pairing=inner(f, AAf), sector_norms=norms,
                sparse_passes=4, native_projection_checked_rows=n*nh)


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
    assert sys.version_info[:2] == (3, 12) and flint.__version__ == "0.9.0"
    ctx.prec = 192
    H, reps, gates, inverse, act, components, selector, native, proposal, b, c = native_tables()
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
    cases = []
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
                counts=counts, factor_checks=probes))
        cases.append(dict(name=label, C_r=C, harmonic_coefficients=harmonic, E_rest=rest,
                          incident_energy_table=[dict(h=h, a_pair=amplitude_pair(h), J=leakage(h), E=e)
                                                 for h, e in zip(reps, er)], controls=controls))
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
        resources=dict(python=platform.python_version(), python_flint=flint.__version__,
            wall_seconds_before_serialization=perf_counter()-start,
            peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            rss_convention="macOS ru_maxrss bytes; one process, no children"))
    out = ROOT/"ch39-active-native-matter.json"
    encoded = json.dumps(serialize(result), ensure_ascii=False, indent=2, allow_nan=False)+"\n"
    out.write_text(encoded)
    print(json.dumps(dict(checks="passed", output=out.name, bytes=len(encoded.encode()),
        wall_seconds=perf_counter()-start, peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss), ensure_ascii=False))


if __name__ == "__main__":
    main()
