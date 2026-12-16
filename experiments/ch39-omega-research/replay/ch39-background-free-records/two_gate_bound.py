#!/usr/bin/env python3
"""A lower bound for two D gates on any two rational rays.

Setting of gap_height.py.  A D gate on the ray q = (q0; q1, -q1, 0), with coprime integers
q0, q1, has z = lambda/sqrt(N), lambda = q0 - sqrt(-2) q1 in Z[sqrt(-2)], N = |lambda|^2.
Two D gates on one register pair give A = z z' B(z, z')/9 with B(z, z') = 2 + 4z + 4z' - z z'
(gap_height.py, part 5: hand argument plus exact checks).  The rays need not be a conjugate
pair and N, N' need not be squares.  Let

    Gamma = (4 lb lb' + l l' - 16 l lb' - 16 lb l')^2 - 1296 N N'   in Z[sqrt(-2)],

with l = lambda, lb = conj(lambda).

 1. identity.symbolic: N^2 N'^2 B(z,z') B(-z,z') B(z,-z') B(-z,-z') = Gamma lambda^2 lambda'^2.
    The product is even in z and in z', so it depends on z^2 = lambda/lb only.  The program
    expands both sides as polynomials in four independent variables l, lb, l', lb' and
    finds them equal; this proves the identity.  Taking absolute values,
    |Gamma| = N N' |B(z,z') B(-z,z') B(z,-z') B(-z,-z')|.
 2. identity.specialised: the same identity, evaluated exactly in Q(sqrt(-2)) on the rays
    with |q0|, |q1| <= 6, as a check of the expansion code.
 3. gamma.nonzero_box_40: Gamma != 0 for every pair of rays with |q0|, |q1| <= 40
    (3920 rays; pairs up to the sign of each ray and the order of the two rays, which do
    not change Gamma), and the smallest |Gamma|^2.

Hand step (not checked here): each B(+-z, +-z')/9 is the overlap amplitude of a pair of
D gates, so |B| <= 9; Gamma is a nonzero element of Z[sqrt(-2)], so |Gamma| >= 1.
Together |B(z,z')| >= 1/(729 N N'), that is |A| >= 1/(6561 N N').  Part 3 checks
Gamma != 0 only inside the box; outside it nonvanishing rests on the hand argument that
every B is nonzero (register_pairs.py, claim).

Standard library only.  Prints one JSON document; exit status 0 on success.
"""
from fractions import Fraction as Fr
import itertools
import json
import math
import sys

RESULT = {}
FAILED = []


def check(name, ok, value=None):
    RESULT[name] = {"ok": bool(ok)} if value is None else {"ok": bool(ok), "value": value}
    if not ok:
        FAILED.append(name)


# ---------- polynomials with integer coefficients: {exponent tuple: coefficient} ----------

def p_mul(a, b):
    out = {}
    for ea, ca in a.items():
        for eb, cb in b.items():
            e = tuple(x + y for x, y in zip(ea, eb))
            out[e] = out.get(e, 0) + ca * cb
    return {e: c for e, c in out.items() if c}


def p_add(*ps):
    out = {}
    for p in ps:
        for e, c in p.items():
            out[e] = out.get(e, 0) + c
    return {e: c for e, c in out.items() if c}


def p_scale(a, k):
    return {e: k * c for e, c in a.items() if k * c}


def mono(*e):
    return {tuple(e): 1}


# ---------- part 1: the identity as a polynomial identity ----------
# B as a polynomial in (z, z'); exponents (i, j)
ok = True
prod = {(0, 0): 1}
for s, t in itertools.product((1, -1), repeat=2):
    B = {(0, 0): 2, (1, 0): 4 * s, (0, 1): 4 * t, (1, 1): -s * t}
    prod = p_mul(prod, {e: c for e, c in B.items() if c})
ok &= all(i % 2 == 0 and j % 2 == 0 and i <= 4 and j <= 4 for i, j in prod)
# variables (l, lb, m, mb) = (lambda, conj lambda, lambda', conj lambda'); z^2 = l/lb, N = l lb.
# N^2 N'^2 z^i z'^j = l^(2 + i/2) lb^(2 - i/2) m^(2 + j/2) mb^(2 - j/2)
lhs = {}
for (i, j), c in prod.items():
    e = (2 + i // 2, 2 - i // 2, 2 + j // 2, 2 - j // 2)
    lhs[e] = lhs.get(e, 0) + c
lhs = {e: c for e, c in lhs.items() if c}
t = p_add(p_scale(mono(0, 1, 0, 1), 4), mono(1, 0, 1, 0), p_scale(mono(1, 0, 0, 1), -16), p_scale(mono(0, 1, 1, 0), -16))
gamma = p_add(p_mul(t, t), p_scale(mono(1, 1, 1, 1), -1296))
rhs = p_mul(gamma, mono(2, 0, 2, 0))
ok &= lhs == rhs
check("identity.symbolic", ok, {"terms_of_the_product": len(prod), "terms_of_each_side": len(lhs)})


# ---------- Q(sqrt(-2)) ----------

def r_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def r_mul(a, b):
    return (a[0] * b[0] - 2 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def r_conj(a):
    return (a[0], -a[1])


def r_norm(a):
    return a[0] * a[0] + 2 * a[1] * a[1]


def r_scale(a, k):
    return (k * a[0], k * a[1])


def gamma_of(l, m):
    lb, mb = r_conj(l), r_conj(m)
    t = r_add(r_add(r_scale(r_mul(lb, mb), 4), r_mul(l, m)),
              r_add(r_scale(r_mul(l, mb), -16), r_scale(r_mul(lb, m), -16)))
    return r_add(r_mul(t, t), (-1296 * r_norm(l) * r_norm(m), 0))


def rays(box):
    """coprime (q0, q1), |q_i| <= box, one of each pair +-q"""
    out = []
    for q0 in range(0, box + 1):
        for q1 in range(-box, box + 1):
            if math.gcd(q0, q1) == 1 and (q0 > 0 or q1 > 0):
                out.append((q0, q1))
    return out


# ---------- part 2: the identity on small rays, exactly ----------
ok = True
small = rays(6)
count = 0
for (a, b), (c, d) in itertools.product(small, repeat=2):
    l, m = (a, -b), (c, -d)
    N, Np = r_norm(l), r_norm(m)
    Z = (Fr(r_mul(l, l)[0], N), Fr(r_mul(l, l)[1], N))            # z^2 = lambda^2 / N
    W = (Fr(r_mul(m, m)[0], Np), Fr(r_mul(m, m)[1], Np))
    val = (Fr(0), Fr(0))
    for (i, j), cf in prod.items():
        term = (Fr(cf), Fr(0))
        for _ in range(i // 2):
            term = r_mul(term, Z)
        for _ in range(j // 2):
            term = r_mul(term, W)
        val = r_add(val, term)
    left = r_scale(val, N * N * Np * Np)
    right = r_mul(gamma_of(l, m), r_mul(r_mul(l, l), r_mul(m, m)))
    ok &= left == right
    count += 1
check("identity.specialised", ok, {"rays": len(small), "pairs": count})

# ---------- part 3: Gamma is never zero in the box ----------
ok = True
box = rays(40)
best = None
hist = {}
pairs = 0
for i, (a, b) in enumerate(box):
    l = (a, -b)
    for (c, d) in box[i:]:
        g = r_norm(gamma_of(l, (c, -d)))
        pairs += 1
        if g == 0:
            ok = False
        hist[g] = hist.get(g, 0) + 1
        if best is None or g < best[0]:
            best = (g, [[a, b], [c, d]])
smallest = sorted(hist)[:5]
root = math.isqrt(best[0])
check("gamma.nonzero_box_40", ok,
      {"rays_with_sign": 2 * len(box), "rays_up_to_sign": len(box), "unordered_pairs_checked": pairs,
       "smallest_abs_gamma_squared": best[0], "smallest_abs_gamma_is_integer": root * root == best[0],
       "attained_at": best[1], "five_smallest_abs_gamma_squared": smallest})

print(json.dumps({"ok": not FAILED, "failed": FAILED, "checks": RESULT}, indent=1, sort_keys=True))
sys.exit(1 if FAILED else 0)
