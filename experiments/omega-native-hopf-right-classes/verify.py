"""Exact replay of the one-class obstruction and both reference-plane witnesses.

No network, generated data, or third-party packages. Run with -I -B and the
directory containing the three digest-bound predecessor inputs.
"""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import gcd, isqrt, lcm
from pathlib import Path
from typing import NamedTuple
import json
import sys


PINS = {
    "verify_same_height.py": "cfad0eb72d8f25c7d350f93e670a0b6af03e49c34dcde58c03110540e8955953",
    "stationary-cap41-native.py": "e3f810b14612eeb84230829b1c68556088527193056ecb90bb387b559722d74c",
    "hopf24-masks.json": "9d1cdc22706a8705cc0a26e39dbd2f5fc47e9a16462e407b22e3b5268c6ae0c2",
}
# Second mask copy, in the pinned mask order. The first copy is imported.
SECOND_STARTS = (
    726, 728, 745, 762, 781, 803, 829, 856, 887, 918, 951, 985,
    1019, 1055, 1332, 1090, 1129, 1369, 1168, 1208, 1249, 1291, 1409,
)
AXES = ((Q(1), Q(0), Q(0)), (Q(0), Q(3, 5), Q(4, 5)))
NORMAL = (Q(0), Q(-4, 5), Q(3, 5))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def conj(x):
    return (x[0], *(-v for v in x[1:]))


def mul(x, y):
    """Independent scalar/vector quaternion multiplication."""
    v = cross(x[1:], y[1:])
    return (x[0]*y[0]-dot(x[1:], y[1:]), *(
        x[0]*y[i+1]+y[0]*x[i+1]+v[i] for i in range(3)
    ))


def outer(x):
    return tuple(tuple(a*b for b in x) for a in x)


def mix(weights, matrices):
    return tuple(tuple(sum(w*m[i][j] for w, m in zip(weights, matrices, strict=True))
                       for j in range(len(matrices[0]))) for i in range(len(matrices[0])))


def load_inputs(directory):
    raw = {}
    for name, digest in PINS.items():
        raw[name] = (directory / name).read_bytes()
        if sha256(raw[name]).hexdigest() != digest:
            raise ValueError(f"Wrong pinned digest: {name}")
    modules = []
    for name in ("verify_same_height.py", "stationary-cap41-native.py"):
        namespace = {"__name__": "__pinned_replay__"}
        exec(compile(raw[name], str(directory / name), "exec"), namespace)
        modules.append(namespace)
    return (*modules, json.loads(raw["hopf24-masks.json"]))


def audit_alphabet(kernel):
    signs = tuple(product((1, -1), repeat=3))
    basis = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
    count = 0
    for alpha, sigma in product(signs, repeat=2):
        left, right = (Q(1, 2), *(Q(t, 2) for t in alpha)), (Q(1, 2), *(Q(t, 2) for t in sigma))
        gate = kernel["gate"](alpha, sigma)
        for x in basis:
            y = mul(mul(left, x), conj(right))
            assert y == kernel["apply"](gate, x)
            relative = mul(conj(x), y)
            assert dot(relative[1:], sigma) == relative[0]-1
            assert kernel["apply"](gate, kernel["apply"](gate, y)) == x
            count += 1
    print(f"Alphabet: {count} independent basis/factor checks across all 64 factor pairs.")


def audit_geometry():
    # Rational one-class equality contacts, including coordinate-plane cases.
    normals = [m for m in product(range(-2, 3), repeat=3)
               if gcd(*m) == 1 and next((t for t in m if t), 0) > 0]
    equality_cases = 0
    for m, sigma in product(normals, product((1, -1), repeat=3)):
        N, h = dot(m, m), dot(m, sigma)
        if h*h != N:
            continue
        assert isqrt(N)**2 == N
        a = tuple(Q(s)-Q(h*v, N) for s, v in zip(sigma, m, strict=True))
        b = cross(m, sigma)
        contacts = [tuple((-a[i]+sign*Q(isqrt(N)*b[i], N))/2 for i in range(3))
                    for sign in (1, -1)]
        assert dot(a, a) == 2
        assert all(dot(w, w) == 1 and dot(m, w) == 0 and dot(sigma, w) == -1 for w in contacts)
        assert dot(*contacts) == 0
        moment = mix((Q(1, 2), Q(1, 2)), [outer(w) for w in contacts])
        assert moment == tuple(tuple((Q(i == j)-Q(m[i]*m[j], N))/2 for j in range(3))
                               for i in range(3))
        equality_cases += 1
    # General 10 sqrt(epsilon) constant: 11/2 + 3 sqrt(2) < 10.
    assert Q(9, 2)**2 > 18
    s_values = {dot(NORMAL, sigma)**2 for sigma in product((1, -1), repeat=3)}
    assert s_values == {Q(1, 25), Q(49, 25)}
    assert min((s-1)**2/400 for s in s_values) == Q(36, 15625)
    eps = Q(1, 32)
    for s, residual in ((Q(1, 25), Q(14081, 160000)), (Q(49, 25), Q(661, 32000))):
        A = 3-s
        coefficient = max(1+A, s)+A/2
        remaining = abs(s-1)/2-coefficient*eps
        assert remaining > 0
        assert remaining**2-4*s*A*(Q(1, 2)+3*eps/2)*eps == residual > 0
    # Expand the relaxed PSD inequality coefficient by coefficient.
    for s, roots in ((Q(1, 25), (Q(4, 45), Q(9, 55))),
                     (Q(49, 25), (Q(1, 15), Q(36, 85)))):
        A, b, h = 3-s, 4-2*s, (s-1)/2
        assert (h*h, 2*h*b-2*s*A, b*b+4*s*A) == ((s-1)**2/4, -4, 16-4*s)
        lo, hi = roots
        assert 0 < lo <= hi <= Q(1, 2)
        assert lo+hi == 4/(16-4*s) and lo*hi == (s-1)**2/(4*(16-4*s))
    print(f"Geometry: {len(normals)} primitive normals, {equality_cases} equality cases; exact floors and relaxed roots.")


def audit_relaxed_arcs(kernel):
    """Exact formula, moment and original-lift controls for seven rational normals."""
    normals = ((1, 0, 0), (0, 1, 0), (0, 0, 1),
               (0, Q(3, 5), Q(4, 5)), (Q(3, 5), Q(4, 5), 0),
               (Q(4, 5), 0, Q(3, 5)), (Q(1, 3), Q(2, 3), Q(2, 3)))
    alpha = (1, 1, 1)
    ell = (Q(1, 2), *(Q(v, 2) for v in alpha))
    count = 0
    for n, original_sigma in product(normals, product((1, -1), repeat=3)):
        assert dot(n, n) == 1
        t = dot(n, original_sigma)
        assert t != 0
        sigma = tuple(v if t > 0 else -v for v in original_sigma)
        b = Q(abs(t))
        s = b*b
        nu = (b-1)**2/(4*(2-b))
        assert nu == (2-(3-s)*b)/(4*(4-s))
        assert 16-4*(16-4*s)*(s-1)**2/4 == 4*s*(3-s)**2
        assert (16-4*s)*nu**2-4*nu+(s-1)**2/4 == 0
        assert 0 <= nu <= Q(1, 2)
        assert 1+nu == (3-b)**2/(4*(2-b))
        assert Q(1, 2)-nu == (3-s)/(4*(2-b))
        a = tuple(sigma[i]-b*n[i] for i in range(3))
        v = cross(n, a)
        C = (3-b)/(4*(2-b))
        ws = [tuple(C*(-a[i]+sign*v[i]+(1-b)*n[i]) for i in range(3))
              for sign in (1, -1)]
        Pi = tuple(tuple(Q(i == j)-n[i]*n[j] for j in range(3)) for i in range(3))
        projected = []
        r = (Q(1, 2), *(Q(v, 2) for v in sigma))
        gate = kernel["gate"](alpha, sigma)
        inverse = kernel["gate"](tuple(-v for v in alpha), tuple(-v for v in sigma))
        for w in ws:
            assert dot(w, sigma) == -nu-1 and dot(w, w) == 1-nu*nu
            q = (-nu, *w)
            qr = mul(q, r)
            assert qr[0] == Q(1, 2) and dot(qr[1:], qr[1:]) == Q(3, 4)
            imaginary_x = tuple(ell[i]+qr[i] for i in range(1, 4))
            if not any(imaginary_x):
                imaginary_x = cross(ell[1:], (1, 0, 0))
            x = (Q(0), *imaginary_x)
            assert any(x) and mul(ell, x) == mul(x, qr)
            y = mul(x, q)
            scale = lcm(*(v.denominator for v in (*x, *y)))
            X, Y = [tuple(int(scale*v) for v in point) for point in (x, y)]
            assert dot(X, X) == dot(Y, Y) > 0
            assert kernel["apply"](gate, X) == Y
            assert kernel["apply"](inverse, Y) == X
            assert tuple(Q(v, dot(X, X)) for v in mul(conj(X), Y)) == q
            projected.append(tuple(w[i]-dot(w, n)*n[i] for i in range(3)))
        moment = mix((1/(2*(1+nu)),)*2, [outer(w) for w in projected])
        assert moment == tuple(tuple((Q(1, 2)-nu)*v for v in row) for row in Pi)
        assert sum(dot(w, n)**2 for w in ws)/(2*(1+nu)) == nu
        count += 1
    # Both double-root corners, including the integral parallel-normal lift.
    for s, nu in ((Q(0), Q(1, 8)), (Q(3), Q(1, 2))):
        assert (16-4*s)*nu**2-4*nu+(s-1)**2/4 == 0
    sigma = (1, 1, 1)
    r = (Q(1, 2), *(Q(v, 2) for v in sigma))
    X, Y = (2, 0, 0, 0), (-1, *(-v for v in sigma))
    assert mul(mul(conj(r), X), conj(r)) == Y
    assert tuple(Q(v, 4) for v in mul(conj(X), Y)) == tuple(-v for v in r)
    assert count == 56
    print(f"General arcs: {count} rational normal/sign controls, exact moments and integral original lifts; both double-root corners.")


def gate_set(kernel, alpha, sigma):
    gates = {0: kernel["ID"], 1: kernel["gate"](alpha, sigma),
             -1: kernel["gate"](tuple(-s for s in alpha), tuple(-s for s in sigma))}
    for matrix in gates.values():
        assert matrix in kernel["LETTERS"]
        assert all(value.denominator == 1 if isinstance(value, Q) else True
                   for row in matrix for value in row)
        assert all(sum(abs(v) for v in row) == 1 for row in matrix)
    return {move: tuple(tuple(int(v) for v in row) for row in matrix) for move, matrix in gates.items()}


class Row(NamedTuple):
    tag: int
    successor: int
    family: int
    move: int


def layout(words, starts, family):
    phases = []
    for word, start in zip(words, starts, strict=True):
        for phase, bit in enumerate(word):
            after = (phase+1) % len(word)
            phases.append((Row(start+phase, start+after, family, word[after]-bit), bit, word[after]))
    assert len(phases) == 710
    return phases


def replay_table(name, kernel, words, layouts, gates, launches, expected_height2):
    """Compare every supported source with every addressed row, in exact integers."""
    rows = sorted((row for phases in layouts for row, _, _ in phases), reverse=True)
    tags = [row.tag for row in rows]
    assert len(set(tags)) == len(tags) and min(tags) >= 2
    assert all(gcd(row.tag, row.successor) == 1 for row in rows)
    sources = []
    states = set()
    for family, endpoints in launches:
        R = dot(endpoints[0], endpoints[0])
        assert all(dot(v, v) == R and gcd(*v) == 1 for v in endpoints)
        assert kernel["apply"](gates[family][1], endpoints[0]) == endpoints[1]
        assert kernel["apply"](gates[family][-1], endpoints[1]) == endpoints[0]
        for intended, bit, next_bit in layouts[family]:
            payload = endpoints[bit]
            state = tuple(intended.tag*v for v in payload)
            target = tuple(intended.successor*v for v in endpoints[next_bit])
            assert state not in states
            states.add(state)
            sources.append((intended.tag, payload, intended, target))
    hold = (1, 0, 0, 0)
    assert hold not in states
    sources.append((1, hold, None, hold))
    comparisons = 0
    for tag, payload, intended, target in sources:
        images = {(f, move): kernel["apply"](matrix, payload)
                  for f, group in enumerate(gates) for move, matrix in group.items()}
        assert all(gcd(*image) == 1 for image in images.values())
        first = None
        for row in rows:
            comparisons += 1
            numerator = tuple(tag*row.successor*v for v in images[row.family, row.move])
            passes = all(v % row.tag == 0 for v in numerator)
            # Independently check the divisibility implication used in the proof.
            assert passes == (tag % row.tag == 0)
            if passes and first is None:
                first = row
                assert tuple(v//row.tag for v in numerator) == target
        assert first == intended
    assert max(dot(v, v) for v in states) == expected_height2
    odd_needed = len(layouts)*sum((len(word)+1)//2 for word in words)
    assert odd_needed == len(layouts)*362
    assert max(tags) == 2*odd_needed+1
    print(f"{name}: {len(rows)+1} rows including hold; {len(states)+1} states including hold; "
          f"{comparisons} addressed state-row comparisons; height squared {expected_height2}; max tag {max(tags)}.")


def reference_moments(predecessor, kernel):
    endpoints = (*predecessor["PAYLOADS"], ((1, -2, -2, 2), (2, 2, 1, 2)))
    directions = []
    for (x, y), R in zip(endpoints, (1, 37, 13), strict=True):
        assert dot(x, x) == dot(y, y) == R and dot(x, y) == 0
        q = tuple(Q(v, R) for v in mul(conj(x), y))
        assert q[0] == 0 and dot(q[1:], NORMAL) == 0
        directions.append(tuple(dot(q[1:], a) for a in AXES))
    assert directions == [(-1, 0), (Q(12, 37), Q(35, 37)), (Q(12, 13), Q(-5, 13))]
    weights = (Q(31, 350), Q(1369, 2800), Q(169, 400))
    assert min(weights) > 0 and sum(weights) == 1
    assert mix(weights, [outer(w) for w in directions]) == ((Q(1, 2), 0), (0, Q(1, 2)))
    old_weights = (1-predecessor["LOW_WEIGHT"], predecessor["LOW_WEIGHT"])
    old = mix(old_weights, [outer(w) for w in directions[:2]])
    assert old[0][0] == old[1][1] == Q(1, 2) and old[0][1] == Q(6, 35)
    relaxed = (((3, 1, -1, 2), (-1, 1, 3, 2)), ((1, 3, 1, -2), (-3, -1, 1, -2)))
    matrices = []
    for x, y in relaxed:
        assert dot(x, x) == dot(y, y) == 15
        relative = tuple(Q(v, 15) for v in mul(conj(x), y))
        c, w = relative[0], relative[1:]
        assert c == Q(-1, 15) and dot(w, (-1, -1, 1)) == c-1
        projection = tuple(dot(w, a) for a in AXES)
        matrices.append(tuple(tuple(2*((1-c*c)*int(i == j)-projection[i]*projection[j])/(1-c)
                                    for j in range(2)) for i in range(2)))
        # Every sampled binary pair is either this mismatch (in either order) or a match.
        assert dot(x, y) == -1
    assert matrices == [((Q(2, 3), Q(-4, 5)), (Q(-4, 5), Q(4, 3))),
                        ((Q(4, 3), Q(4, 5)), (Q(4, 5), Q(2, 3)))]
    assert mix((Q(1, 2), Q(1, 2)), matrices) == ((1, 0), (0, 1))
    assert 2*Q(15, 32)*(1-Q(-1, 15)) == 1
    print("Moments: whole-plane I/2, predecessor off-diagonal 6/35, relaxed normalized I and sharp scalar -1/15.")
    return endpoints, relaxed


def main(directory):
    predecessor, kernel, data = load_inputs(directory)
    audit_alphabet(kernel)
    audit_geometry()
    audit_relaxed_arcs(kernel)
    center, radius = Q(data["span"]), Q(data["radius"])
    assert (center, radius) == (Q(3, 50), Q(1, 10**9)) and kernel["P"] == 41
    spacing = kernel["I"](center-radius, center+radius)/41
    assert spacing.lo > 0 and (23*spacing).hi < Q(1, 20) < kernel["LN2"].lo
    words = [tuple((mask >> phase) & 1 for phase in range(period)) for period, mask in data["masks"]]
    assert len(words) == 23 and sum(map(len, words)) == 710
    assert all(2 <= len(w) <= 41 and 0 < sum(w) < len(w) for w in words)
    target = [kernel["rhs"](lag, spacing) for lag in range(1, 24)]
    assert target[0].lo > 0 and kernel["M"].lo > 0
    # Check the inherited lower-height prerequisites and the entire frozen interval.
    predecessor["verify_height_obstruction"](kernel, target)
    predecessor["verify_mask_weights"](kernel, spacing, target, words)
    # The exact definition mu=D^{-1}d, not midpoint probabilities, supplies equality
    # at each span. The interval call proves positivity and total mass < 9/10.
    endpoints, relaxed = reference_moments(predecessor, kernel)
    phases0 = layout(words, predecessor["BLOCK_STARTS"], 0)
    phases1 = layout(words, SECOND_STARTS, 1)
    shortest_gates = [gate_set(kernel, (1, -1, -1), (1, -1, -1)),
                      gate_set(kernel, (1, 1, 1), (-1, -1, 1))]
    replay_table("Shortest two-class", kernel, words, [phases0, phases1], shortest_gates,
                 [(0, endpoints[0]), (0, endpoints[1]), (1, endpoints[2])], 1449**2*13)
    relaxed_gates = [gate_set(kernel, (1, 1, 1), (-1, -1, 1))]
    replay_table("Relaxed one-class", kernel, words, [phases0], relaxed_gates,
                 [(0, pair) for pair in relaxed], 725**2*15)
    print("PASS: exact finite replay; universal and limiting assertions use the written proof and pinned prerequisites.")


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 2:
        raise SystemExit("Use python3 -I -B verify.py /path/to/pinned")
    main(Path(sys.argv[1]))
