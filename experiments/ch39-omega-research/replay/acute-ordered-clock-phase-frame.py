"""Exact deterministic joint Fourier frame for all acute ordered-clock laws."""

from hashlib import sha256
from itertools import product

from flint import arb, ctx, fmpz_mat
import numpy as np


def mul(q, p):
    a, b, c, d = q
    e, f, g, h = p
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def bar(q):
    return q[0], -q[1], -q[2], -q[3]


def canonical_pair(a, b):
    sign = 1 if next(x for x in a if x) > 0 else -1
    return tuple(sign*x for x in a), tuple(sign*x for x in b)


def compose(g, h):
    a = mul(g[0], h[0])
    b = mul(g[1], h[1])
    assert all(x % 2 == 0 for x in a+b)
    return canonical_pair(tuple(x//2 for x in a), tuple(x//2 for x in b))


def inverse(g):
    return canonical_pair(bar(g[0]), bar(g[1]))


def apply(g, q):
    result = mul(mul(g[0], q), bar(g[1]))
    assert all(x % 4 == 0 for x in result)
    return tuple(x//4 for x in result)


def dot(q, p):
    return sum(a*b for a, b in zip(q, p))


trigrams = [(1,) + sign for sign in product((-1, 1), repeat=3)]
gates = list(product(trigrams, repeat=2))
gate_set = set(gates)
probe = (1, 2, 4, 17)
assert dot(probe, probe) == 310


def acute_edges(target):
    first = gates
    second = {compose(inverse(g), target) for g in gates}
    end = apply(target, probe)
    states = {g: apply(g, probe) for g in set(first) | second}
    edges = []
    for u in first:
        for v in sorted(second):
            if compose(v, inverse(u)) not in gate_set:
                continue
            a, b = states[u], states[v]
            clock = dot(probe, a), dot(a, b), dot(b, end)
            if all(0 < d < 310 for d in clock):
                edges.append((u, v, clock))
    return edges


# All clock supports are fixed by the exact native gate enumeration.
supports = [sorted({edge[2] for edge in acute_edges(target)}) for target in gates]
assert min(map(len, supports)) == 305 and max(map(len, supports)) == 479
union = sorted(set().union(*(set(support) for support in supports)))
assert len(union) == 9490
values = sorted({d for clock in union for d in clock})
assert values == [27,31,44,51,62,69,86,93,104,111,124,128,158,188,196,206,
                  232,248,279,283,291,303]
indices = {clock: i for i, clock in enumerate(union)}

# A simple scalar code is injective in each individual terminal support.
# Exact integer products give the order. Arb certifies the adjacent gaps.
ctx.prec = 100
for support in supports:
    products = sorted(a**10*b**7*c**9 for a,b,c in support)
    for left, right in zip(products, products[1:]):
        assert right > left
        assert (arb(right)/left).log()/26 > arb("0.00000039")
print("The scalar code with weights (10,7,9)/26 separates all supports by >3.9e-7.", flush=True)

# A deterministic list of 384 angular frequency triples. Each coordinate
# lies in [-400, 400]. SHA-256 is just a concise reproducible index map.
N = 384
frequencies = []
for i in range(N):
    digest = sha256(f"omega-acute-clock-0-{i}".encode()).digest()
    numbers = [int.from_bytes(digest[4*j:4*j+4], "big") % 401 for j in range(6)]
    frequencies.append(tuple(numbers[j]-numbers[j+3] for j in range(3)))
assert len(set(frequencies)) == N
assert all(max(map(abs, f)) <= 400 for f in frequencies)

# Quantize the complex phase at scale S with outward Arb error checks.
# Precomputed one-coordinate phase angles avoid repeated logarithms.
S, Q = 2**20, 2**36
ctx.prec = 100
clock_logs = {d: (arb(310)/d).log() for d in values}
integer_phase = np.empty((2*N, len(union)), dtype=np.int64)
for i, frequency in enumerate(frequencies):
    angles = [{d: clock_logs[d]*k for d in values} for k in frequency]
    for j, (a,b,c) in enumerate(union):
        si, co = (angles[0][a]+angles[1][b]+angles[2][c]).sin_cos()
        co, si = co*S, si*S
        cr, sr = round(float(co)), round(float(si))
        assert abs(co-cr) < 1 and abs(si-sr) < 1
        integer_phase[i,j] = cr
        integer_phase[N+i,j] = sr
print("All phase quantizations certified", flush=True)

# On each support the quantized unnormalized Gram is bounded below by
# 16-1/128. The floating factor only proposes C. Its integer residual is
# checked exactly, without relying on numerical spectral computations.
for target, support in enumerate(supports):
    n = len(support)
    phase = integer_phase[:, [indices[clock] for clock in support]]
    # The exact integer products fit in signed int64.
    assert 2*N*(S+1)**2 < 2**63
    A = fmpz_mat(phase.tolist())
    gram = A.transpose()*A
    numeric_gram = np.array(gram.tolist(), dtype=float)/S**2
    factor = np.linalg.cholesky(numeric_gram-16*np.eye(n))
    C = fmpz_mat(np.rint(factor*Q).astype(np.int64).tolist())
    residual = (Q**2//S**2)*gram-C*C.transpose()
    for i in range(n):
        residual[i,i] -= 16*Q**2
    assert max(sum(abs(residual[i,j]) for j in range(n)) for i in range(n))*128 < Q**2
    print(f"target {target} support {n}: exact lower Gram residual passed", flush=True)

# Normalize by sqrt(N). Quantization contributes at most sqrt(2r)/S.
# The nearest signed scaled ordinate perturbation for an angular triple
# is at most 3*log(310/27)*sqrt(r)*G, where G=H_gap*w.
rmax = 479
sigma = ((arb(16)-arb(1)/128)/N).sqrt()-arb(2*rmax).sqrt()/S
assert sigma > arb(1)/5
assert 3*(arb(310)/27).log()*arb(rmax).sqrt()*arb(100)/500000 < arb(1)/25
print("All 64 ordered clock laws: uniform normalized ideal gain > 1/5; actual gain > 4/25 at w<=1/500000 and H_gap=100.")
