"""Rational interval certificate for a diagonal Fourier Hessian of the original Wilson action."""
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import factorial
from pathlib import Path

ROOT = Path(__file__).resolve().parent
N = 169
L = 13
PAIRS = list(combinations(range(4), 2))
FACES = list(combinations(range(5), 2))
STEPS = tuple(tuple(int(i == j) for i in range(4)) for j in range(4)) + ((-1,)*4,)
PINS = {
    "ch39-filtered-action-chiral-budget.md": ("c4dab193e17c1f805f6bed0ed119bd16a869eab7", "60852c5d89953c798106e9a94b30d6328398d3ae8f2a434a90a071947a6577c7"),
    "ch39-equal-action-opposite-indices.md": ("72915bf0ecf7429f6e0a08ac22f38b0f62cb8ee4", "366b1d93dcf1202da5c84efca3f805bb2c395c360115062a7ebff006a7ed0615"),
    "ch39-equal-action-opposite-indices.json": ("72915bf0ecf7429f6e0a08ac22f38b0f62cb8ee4", "dfc438e38c3aaa6c96674d7a063b6c5a2fb50b13c0ab8e311ef744084a82227f"),
    "ch39-stationary-filtered-split-minima.md": ("3031713a39abe5a65b3db9e99c06239f220a3e63", "48bca3778ced22f24fc6b81581509c5b851237acc8072ec805fdfb21990714ea"),
    "ch39-stationary-filtered-split-minima.json": ("3031713a39abe5a65b3db9e99c06239f220a3e63", "809833b175cced91f5b2dd376fd0f7d45af028e71c023452d26a70c2a9a5f8fb"),
    "ch39-real-zero-clock-flat-twists-three-chiral-modes.md": ("d94ab855c99fab8971faa754b5e2d63636e21bea", "499b80d3b275da55e1aaf3f72841c330f3a749621ace9034221feef36b76ea3c"),
}


def load(name):
    return json.loads((ROOT / name).read_bytes())


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def inner(a, b):
    # G0 inverse = I + J.
    return dot(a, b) + sum(a)*sum(b)


def wedge(a, b):
    return tuple(a[i]*b[j]-a[j]*b[i] for i, j in PAIRS)


def evaluate(f, a, b):
    return dot(f, wedge(a, b))


def face_values(f):
    return tuple(evaluate(f, STEPS[i], STEPS[j]) for i, j in FACES)


def norm2(f):
    # Independent four-coordinate inverse-metric minors.
    value = sum(f[a]*f[b]*(int(i == k)+1)*(int(j == l)+1)
                - f[a]*f[b]*(int(i == l)+1)*(int(j == k)+1)
                for a, (i, j) in enumerate(PAIRS) for b, (k, l) in enumerate(PAIRS))
    assert value == sum(x*x for x in face_values(f))
    return value


def pf(f):
    a, b, c, d, e, h = f
    return a*h-b*e+c*d


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def mul(a, b):
    vals = [x*y for x in a for y in b]
    return min(vals), max(vals)


def scale(c, a):
    return mul((c, c), a)


def inv(a):
    assert a[0] > 0
    return 1/a[1], 1/a[0]


def atan_bounds(x):
    # 20 terms (even), next term positive.
    lo = sum((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(20))
    return lo, lo+x**41/F(41)


# Machin's identity pi = 16 arctan(1/5) - 4 arctan(1/239).
pi_exact = add(scale(16, atan_bounds(F(1, 5))), scale(-4, atan_bounds(F(1, 239))))
PI = F(3141592653589793, 10**15), F(3141592653589794, 10**15)
assert PI[0] < pi_exact[0] < pi_exact[1] < PI[1]
TAU2 = scale(4, mul(PI, PI))


def sinc_interval(x):
    # sinc decreases on [0,1]; use alternating Taylor remainder at each endpoint.
    lo, hi = x
    assert 0 <= lo <= hi <= 1
    def poly(t, terms):
        return sum((-1)**j*t**(2*j)/F(factorial(2*j+1)) for j in range(terms))
    return poly(hi, 10), poly(lo, 11)


@lru_cache(None)
def sinc2(k):
    if k % L == 0:
        return (F(int(k == 0)),)*2
    s = sinc_interval(scale(F(abs(k), L), PI))
    return mul(s, s)


@lru_cache(None)
def response(m):
    r = m % N
    if r == 0:
        # -sum_{a,b=0}^{N-1}(a-b)^2/N^2
        value = F(-(N*N-1), 6)
        return value, value
    x = scale(F(min(r, N-r), N), PI)
    s = mul(x, sinc_interval(x))
    return scale(F(1, 2), inv(mul(s, s)))


def bracket(a, digits=6):
    # Outward rounding at the displayed decimal resolution, using exact integers.
    m = 10**digits
    l, h = a
    def decimal(n):
        return ("-" if n < 0 else "") + f"{abs(n)//m}.{abs(n)%m:0{digits}d}"
    return [decimal((l*m).__floor__()), decimal((h*m).__ceil__())]


def pair_hessian(f, k, v):
    # Both lines have identical |f|, z and p'' for equal/opposite flux.
    h = wedge(k, v)
    powers = face_values(f)
    faces = face_values(h)
    K = tuple(dot(k, step) for step in STEPS)
    z = sum(m % N == 0 for m in powers)
    filtered = (F(0), F(0))
    for (i, j), m, a in zip(FACES, powers, faces):
        if a:
            term = mul(response(m), mul(sinc2(K[i]), sinc2(K[j])))
            filtered = add(filtered, scale(a*a, term))
    curly = add((F((17+z*z)*norm2(h)),)*2,
                scale(F(z*norm2(f), N*N), mul(TAU2, filtered)))
    hessian = scale(2, mul(TAU2, curly))
    return hessian, curly


def project(k, v):
    scalar = F(inner(k, v), inner(k, k))
    return tuple(F(x)-scalar*y for x, y in zip(v, k))


def ordered_frame(frame):
    return tuple(sorted(tuple(f) for f in frame))


def main():
    for name, (_, digest) in PINS.items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == digest
    previous = load("ch39-equal-action-opposite-indices.json")
    classified = load("ch39-stationary-filtered-split-minima.json")
    frame = tuple(tuple(f) for f in previous["fluxes"])
    assert frame == tuple(tuple(f) for f in classified["reference"]["fluxes"])
    assert tuple(map(sum, zip(*frame))) == (0,)*6
    assert previous["path_resolution"] == L
    z = [sum(m % N == 0 for m in face_values(f)) for f in frame]
    energies = list(map(norm2, frame))
    weights = [17+n*n for n in z]
    assert z == previous["filter_counts"] == [7, 3, 0, 7, 7]
    assert weights == previous["weights"] == [66, 26, 17, 66, 66]
    assert energies == classified["reference"]["line_plain_energies"] == [3, 15, 18, 3, 3]
    assert dot(energies, weights) == 1290 and sum(map(pf, frame)) == 3
    assert all(response(m)[0] > 0 for f in frame for m in face_values(f) if m)
    assert response(0) == (F(-4760),)*2

    k = (0, 0, 1, 0)
    v = project(k, (0, 0, 0, 1))
    assert v == (0, 0, F(-1,2), 1) and inner(k, v) == 0
    h = wedge(k, v)
    support = [(i+1, j+1) for (i,j), a in zip(FACES,face_values(h)) if a]
    assert support == [(3,4), (3,5), (4,5)] and norm2(h) == 3
    assert all(a == 0 or m == 0 for a, m in zip(face_values(h), face_values(frame[0])))
    hess, reduced = pair_hessian(frame[0], k, v)
    R = sinc2(1)
    reduced_direct = add((F(198),)*2, scale(F(-4760*21,N*N),
                            mul(TAU2, add(scale(2,R), mul(R,R)))))
    assert reduced == reduced_direct
    rayleigh = scale(1/inner(v,v), hess)
    assert hess[1] < -16256 and rayleigh[1] < -10837
    positive, _ = pair_hessian(frame[0], (0,0,13,0), v)
    assert positive[0] > 0

    # Bounded search over signed frequencies with |k_i| <= 1, modulo k -> -k.
    counts = {"negative":0, "positive":0, "undecided":0}
    equal_or_opposite = [(i,j) for i,j in combinations(range(5),2)
                         if frame[i] == frame[j] or frame[i] == tuple(-x for x in frame[j])]
    assert equal_or_opposite == [(0,3),(0,4),(3,4)]
    for mode in product((-1,0,1), repeat=4):
        if mode == (0,)*4 or next(x for x in mode if x) < 0:
            continue
        for i, j in equal_or_opposite:
            for e in STEPS[:4]:
                a = project(mode, e)
                if not any(a):
                    continue
                H, _ = pair_hessian(frame[i], mode, a)
                counts["negative" if H[1]<0 else "positive" if H[0]>0 else "undecided"] += 1

    # Transfer by the integral isometries permuting the fixed five-step set.
    # Check the classified output as data, without repeating its enumeration.
    orbits = {"-3": set(), "3": set()}
    for p in permutations(range(5)):
        basis = [STEPS[i] for i in p[:4]]
        pulled = tuple(tuple(evaluate(f,basis[i],basis[j]) for i,j in PAIRS) for f in frame)
        kk = tuple(dot(k,b) for b in basis)
        vv = tuple(dot(v,b) for b in basis)
        assert inner(kk,vv) == 0 and inner(vv,vv) == inner(v,v)
        # The response depends on squared face values, sign-even p'' and sinc^2.
        assert pair_hessian(pulled[0], kk, vv)[0] == hess
        sign = str(sum(map(pf,pulled)))
        orbits[sign].add(ordered_frame(pulled))
    assert {s:len(o) for s,o in orbits.items()} == {"-3":20, "3":20}
    for sign, orbit in orbits.items():
        assert orbit == {ordered_frame(f) for f in classified["frames_by_signed_index"][sign]}

    return {
        "source_pins": {n: {"commit":c,"sha256":d} for n,(c,d) in PINS.items()},
        "reference": {"fluxes":frame,"face_fluxes":[face_values(f) for f in frame],
                      "z":z,"weights":weights,"Q":energies,"index":3,"E_B":1290},
        "witness": {"frequency":k,"polarization":[str(a) for a in v],"lines_one_based":[1,4],
                    "amplitudes":[1,-1],"support_faces":support,"Q_k_wedge_v":int(norm2(h)),
                    "L2_norm_squared_turn_connection":str(inner(v,v)),
                    "p_second_at_zero":str(response(0)[0]),
                    "sinc_squared":bracket(R),
                    "reduced_H_over_two_tau_squared":bracket(reduced),
                    "E_B_second_derivative":bracket(hess),
                    "E_B_Rayleigh":bracket(rayleigh)},
        "positive_mode": {"frequency":[0,0,13,0],"E_B_second_derivative":bracket(positive)},
        "search": {"max_abs_frequency_component":1,"frequency_sign_quotient":True,
                   "equal_or_opposite_line_pairs":3,"projected_coordinate_polarizations":4,
                   "counts":counts},
        "classified_marked_multisets_with_same_negative_witness_bound":
            {s:len(o) for s,o in orbits.items()},
        "ordered_frames_per_sign": 1200,
        "evidence": "written derivation and exact rational interval replay; no Lean claim",
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
