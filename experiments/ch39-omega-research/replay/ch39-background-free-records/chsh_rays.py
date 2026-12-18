#!/usr/bin/env python3
"""CHSH on the singlet when each correlation comes from a rational relative ray.

The four correlations are E(a_i, b_j) = cos theta_ij for unit vectors a1, a2, b1, b2,
and S = E11 + E12 + E21 - E22.  A relative ray [m:n] (coprime m, n >= 0) is the angle
theta with tan(theta/2) = n/m, so cos theta = (m^2 - n^2)/(m^2 + n^2) and sin theta are
rational.  Write g = m + i n; then theta = 2 arg g.

Realisability (hand result, used as stated): four angles in [0, pi] are the angles of a
CHSH configuration in three dimensions exactly when each is at most the sum of the other
three and the sum of any three minus the fourth is at most 2 pi.  Every comparison of
angle sums below is exact: near a boundary the sign is read off a product of the g's in
Z[i]; away from it a float with a margin of 1e-9 decides.

 1. family.deficit_identity: for the coplanar perpendicular family of section 39.12,
    S = 2(a + b)/c for a primitive Pythagorean triple (a, b, c), and 8 - S^2 =
    4 (a - b)^2/c^2.  Checked on all primitive triples with c <= 5000.
 2. layer_three.chsh_ladder: hypotenuses c = 5^i 13^j only (the third-layer reading).
    All primitive triples with such c <= 10^13; record holders of S.  The ladder is 14/5
    for 5 <= c < 169 and 478/169 for 169 <= c < 5^11 13^4.
 3. reading_a.ladder: each correlation a/c is Pythagorean with reduced denominator c <= M,
    M = 1..30, any geometry.  The maximum is 14/5 for 5 <= M < 29 and 82/29 from M = 29.
    reading_a.arbitrary_rationals: if the correlations may be any rationals with
    denominator <= M (sines irrational), the maximum at M = 7 is already above 14/5.
    reading_a.arbitrary_rationals_ladder: the exact maximum for such correlations, M = 3..17,
    by an exhaustive search over all rationals in [-1, 1] with reduced denominator <= M
    (no restriction on their range).  Angle sums are compared with floats when they differ
    by more than 1e-9, otherwise by the exact sign of the sine of the difference in
    Q(sqrt(1 - E_j^2)).  Maxima: 8/3, 11/4, 14/5 (M = 5, 6), 197/70 (7..9), 7099/2520 (10),
    311/110 (11..15), 61751/21840 (16, 17).
 4. reading_b.ladder: each relative ray has height max(m, n) <= M, M = 1..45, any geometry.
    The maximum is 14/5 for M = 3..6, 82/29 for 7..16, 478/169 for 17..40 and 2786/985 for
    41..45.  Each maximum is attained by a coplanar configuration, which the program also
    builds from rational vectors and checks.
 5. family.height_ladder: inside the coplanar perpendicular family, heights up to 3000.
    The maximum changes at heights 3, 7, 17, 41, 99, 239, 577, 1393, where it is
    2 H_(2k-1)/P_(2k-1) with Pell numbers P_k and H_k = P_k + P_(k-1).  pell.identities:
    H_k^2 - 2 P_k^2 = (-1)^k and 10 P_(2k-1) - H_(k+1)^2 = H_(k-2)^2 (H_0 = 1), k <= 40.
 6. inner_products.criterion: two rational unit vectors have inner product c exactly when
    1 - c^2 is a sum of two rational squares.  All rational unit vectors with denominator
    <= 25: every inner product meets the criterion; and every rational c with denominator
    <= 25 that meets it is attained by a pair in the set.

Standard library only.  Prints one JSON document; exit status 0 on success.
"""
from fractions import Fraction as Fr
import bisect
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


# ---------- part 1: the deficit identity on the family ----------
ok = True
triples = 0
for m in range(2, 71):
    for n in range(1, m):
        if (m - n) % 2 == 1 and math.gcd(m, n) == 1 and m * m + n * n <= 5000:
            a, b, c = m * m - n * n, 2 * m * n, m * m + n * n
            S = Fr(2 * (a + b), c)
            ok &= 8 - S * S == Fr(4 * (a - b) ** 2, c * c)
            triples += 1
check("family.deficit_identity", ok, {"primitive_triples": triples})


# ---------- part 2: hypotenuses 5^i 13^j ----------

def g_mul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def g_pow(x, k):
    out = (1, 0)
    for _ in range(k):
        out = g_mul(out, x)
    return out


LIM = 10 ** 13
rows = []
for i in range(0, 20):
    for j in range(0, 13):
        c = 5 ** i * 13 ** j
        if c == 1 or c > LIM:
            continue
        for s5 in ((2, 1), (2, -1)):
            for s13 in ((3, 2), (3, -2)):
                if (i == 0 and s5 == (2, -1)) or (j == 0 and s13 == (3, -2)):
                    continue
                m, n = g_mul(g_pow(s5, i), g_pow(s13, j))
                a, b = abs(m * m - n * n), abs(2 * m * n)
                if math.gcd(a, b) == 1:
                    rows.append((c, a, b, i, j))
rows.sort()
best = None
ladder = []
for c, a, b, i, j in rows:
    S = Fr(2 * (a + b), c)
    if best is None or S > best:
        best = S
        ladder.append({"c": c, "exponents_of_5_13": [i, j], "a": min(a, b), "b": max(a, b), "S": str(S)})
ok = [(s["c"], s["S"]) for s in ladder][:3] == [(5, "14/5"), (169, "478/169"), (5 ** 11 * 13 ** 4, ladder[2]["S"])]
ok &= len(ladder) >= 3 and ladder[1]["c"] == 169 and ladder[2]["c"] == 5 ** 11 * 13 ** 4
check("layer_three.chsh_ladder", ok, {"largest_c": LIM, "triples": len(rows), "records": ladder})


# ---------- the exact search over four relative rays ----------
HALF_PI = math.pi / 2


def ray_angle(g):
    return math.atan2(g[1], g[0])                    # half angle a = theta/2 in [0, pi/2]


def corr(g):
    m, n = g
    return Fr(m * m - n * n, m * m + n * n)


def g_conj(x):
    return (x[0], -x[1])


def cmp_half(plus, minus, c):
    """sign of sum(arg g, g in plus) - sum(arg g, g in minus) - c pi/2, exactly"""
    x = sum(ray_angle(g) for g in plus) - sum(ray_angle(g) for g in minus) - c * HALF_PI
    if abs(x) > 1e-9:
        return 1 if x > 0 else -1
    P = (1, 0)
    for g in plus:
        P = g_mul(P, g)
    for g in minus:
        P = g_mul(P, g_conj(g))
    for _ in range(c % 4):
        P = g_mul(P, (0, -1))                         # times i^-1
    assert P[0] > 0
    return (P[1] > 0) - (P[1] < 0)


def feasible(g1, g2, g3, g4):
    """the realisability conditions for the angles 2 arg g_i, all exact"""
    gs = [g1, g2, g3, g4]
    for k in range(4):
        others = gs[:k] + gs[k + 1:]
        if cmp_half(others, [gs[k]], 0) < 0:         # theta_k <= sum of the others
            return False
        if cmp_half(others, [gs[k]], 2) > 0:         # sum of three - fourth <= 2 pi
            return False
    return True


def rotate_quarter(g, sign):
    """ray of the angle 90 deg - theta (sign -1) or 90 deg + theta (sign +1), reduced"""
    m, n = g
    h = (m + n, m - n) if sign < 0 else (m - n, m + n)
    if h[0] < 0 or h[1] < 0:
        return None
    d = math.gcd(h[0], h[1])
    return (h[0] // d, h[1] // d)


def maximum(rays):
    """largest S over four rays from the set; returns (S, rays, coplanar)"""
    rays = sorted(rays, key=ray_angle)
    ang = [ray_angle(g) for g in rays]
    cosf = [math.cos(2 * a) for a in ang]
    present = set(rays)
    # lower bound: the classical value and the coplanar perpendicular family inside the set
    best = (Fr(2), ((1, 0), (1, 0), (1, 0), (1, 0)))
    for g in rays:
        if ang[0] <= ray_angle(g) <= math.pi / 4 + 1e-12:
            u, v = rotate_quarter(g, -1), rotate_quarter(g, 1)
            if u in present and v in present and feasible(g, g, u, v):
                S = 2 * corr(g) + corr(u) - corr(v)
                if S > best[0]:
                    best = (S, (g, g, u, v))
    bf = float(best[0])
    n = len(rays)
    for i in range(n):
        for j in range(i, n):
            s2 = ang[i] + ang[j]
            if cosf[i] + cosf[j] + 2 * math.sin(s2) < bf - 1e-9:
                continue
            for k in range(j, n):
                s3 = s2 + ang[k]
                upper = min(s3, math.pi + ang[i] - ang[j] - ang[k], HALF_PI)
                p = bisect.bisect_right(ang, upper + 1e-9) - 1
                while p >= 0 and (cmp_half([rays[i], rays[j], rays[k]], [rays[p]], 0) < 0
                                  or cmp_half([rays[i]], [rays[j], rays[k], rays[p]], -2) < 0):
                    p -= 1                            # a4 <= a1+a2+a3 and a4 <= pi + a1 - a2 - a3
                if p < 0:
                    continue
                if cosf[i] + cosf[j] + cosf[k] - math.cos(2 * ang[p]) < bf - 1e-9:
                    continue
                if not feasible(rays[i], rays[j], rays[k], rays[p]):
                    continue
                S = corr(rays[i]) + corr(rays[j]) + corr(rays[k]) - corr(rays[p])
                if S > best[0]:
                    best = (S, (rays[i], rays[j], rays[k], rays[p]))
                    bf = float(S)
    g = best[1]
    coplanar = cmp_half(list(g[:3]), [g[3]], 0) == 0
    return best[0], g, coplanar


def coplanar_witness(g):
    """b2 at angle -theta2, a1 at 0, b1 at theta1, a2 at theta1 + theta3, as rational
    unit vectors in the plane; returns the four exact inner products"""
    def unit(h):
        sq = g_mul(h, h)
        nn = h[0] * h[0] + h[1] * h[1]
        return (Fr(sq[0], nn), Fr(sq[1], nn))
    g1, g2, g3, g4 = g
    a1 = (Fr(1), Fr(0))
    b1 = unit(g1)
    b2 = unit(g_conj(g2))
    a2 = unit(g_mul(g1, g3))
    dot = lambda p, q: p[0] * q[0] + p[1] * q[1]
    return [dot(a1, b1), dot(a1, b2), dot(a2, b1), dot(a2, b2)]


def rays_upto(R):
    return [(m, n) for m in range(0, R + 1) for n in range(0, R + 1) if (m, n) != (0, 0) and math.gcd(m, n) == 1]


def brute_maximum(rays):
    """the same maximum without pruning: every multiset of three rays and every fourth ray"""
    best = None
    for t in itertools.combinations_with_replacement(rays, 3):
        for g4 in rays:
            if feasible(*t, g4):
                S = corr(t[0]) + corr(t[1]) + corr(t[2]) - corr(g4)
                if best is None or S > best:
                    best = S
    return best


def ladder(ray_sets, label):
    out = []
    prev = None
    ok = True
    for M, rays in ray_sets:
        S, g, coplanar = maximum(rays)
        if coplanar:
            ok &= coplanar_witness(g) == [corr(g[0]), corr(g[1]), corr(g[2]), corr(g[3])]
        if S != prev:
            out.append({label: M, "S_max": str(S), "rays": [list(x) for x in g], "coplanar": coplanar})
            prev = S
    return ok, out


# ---------- part 3: reading A, Pythagorean correlations with denominator <= M ----------

def denominator(g):
    return corr(g).denominator


sets = []
for M in range(1, 31):
    R = math.isqrt(2 * M) + 1
    sets.append((M, [g for g in rays_upto(R) if denominator(g) <= M]))
ok, steps = ladder(sets, "M")
ok &= [(s["M"], s["S_max"]) for s in steps if s["M"] >= 5] == [(5, "14/5"), (29, "82/29")]
ok &= all(brute_maximum(rays) == maximum(rays)[0] for M, rays in sets[:13])
check("reading_a.ladder", ok, {"largest_M": 30, "brute_force_cross_check_up_to_M": 13, "steps": steps})

# arbitrary rational correlations: three correlations 5/7 and a fourth -2/3 at M = 7.
# cos(3 phi) = 4c^3 - 3c for c = 5/7; arccos(-2/3) <= 3 arccos(5/7) <= pi iff cos(3 phi) <= -2/3.
c = Fr(5, 7)
c3 = 4 * c ** 3 - 3 * c
ok = c3 <= Fr(-2, 3) and 3 * c - Fr(-2, 3) > Fr(14, 5)
check("reading_a.arbitrary_rationals", ok,
      {"correlations": ["5/7", "5/7", "5/7", "-2/3"], "cos_of_three_angles": str(c3), "S": str(3 * c - Fr(-2, 3))})

def sgn(x):
    return (x > 0) - (x < 0)


# ---------- part 3b: reading A with any rational correlations of denominator <= M ----------
# Exact signs in Q(s_1, ..., s_4) with s_j = sqrt(1 - E_j^2): an element is a dict from a
# frozenset of indices to a rational coefficient of prod_{j in set} s_j.

def f_mul(x, y, r):
    out = {}
    for a, ca in x.items():
        for b, cb in y.items():
            k = a ^ b
            c = ca * cb
            for j in a & b:
                c *= r[j]
            if c:
                out[k] = out.get(k, 0) + c
    return {k: v for k, v in out.items() if v}


def f_sign(x, r):
    x = {k: v for k, v in x.items() if v}
    if not x:
        return 0
    used = set().union(*x)
    if not used:
        return sgn(x[frozenset()])
    v = min(used)
    A = {k: c for k, c in x.items() if v not in k}
    B = {k - {v}: c for k, c in x.items() if v in k}
    sa, sb = f_sign(A, r), f_sign(B, r)
    if sb == 0:
        return sa
    if sa == 0 or sa == sb:
        return sb
    AA = f_mul(A, A, r)
    for k, c in f_mul(B, B, r).items():
        AA[k] = AA.get(k, 0) - r[v] * c
    return sa * f_sign(AA, r)


def angle_sum_sign(E, signs, even_pi):
    """exact sign of sum_j signs_j arccos(E_j) - even_pi * pi, even_pi in {0, 2}"""
    th = [math.acos(float(e)) for e in E]
    d = sum(s * t for s, t in zip(signs, th)) - even_pi * math.pi
    if abs(d) > 1e-9:
        return 1 if d > 0 else -1
    r = [1 - e * e for e in E]
    C, S = {frozenset(): Fr(1)}, {}
    for j, (e, s) in enumerate(zip(E, signs)):
        if s == 0:
            continue
        sj = {frozenset([j]): Fr(s)} if r[j] else {}
        e = {frozenset(): Fr(e)}
        C, S = ({k: v for k, v in _add(f_mul(C, e, r), f_mul(S, sj, r), -1).items()},
                _add(f_mul(S, e, r), f_mul(C, sj, r), 1))
    return f_sign(S, r)                     # sin of a difference that is near 0


def _add(x, y, c):
    out = dict(x)
    for k, v in y.items():
        out[k] = out.get(k, 0) + c * v
    return {k: v for k, v in out.items() if v}


def quad_ok(E):
    """the stated criterion for the four angles arccos(E_j)"""
    for i in range(4):
        sg = [-1] * 4
        sg[i] = 1
        if angle_sum_sign(E, sg, 0) > 0:                   # theta_i > sum of the others
            return False
        sg = [1] * 4
        sg[i] = -1
        if angle_sum_sign(E, sg, 2) > 0:                   # three minus one > 2 pi
            return False
    return True


def rationals(M):
    return sorted({Fr(a, d) for d in range(1, M + 1) for a in range(-d, d + 1)})


def arbitrary_maximum(M):
    """largest S = E11 + E12 + E21 - E22 over correlations in rationals(M), all four angles
    satisfying the criterion.  The criterion is symmetric in the four angles, so E11 <= E12 <= E21
    (multisets); triples are taken in decreasing order of their sum and the search stops when
    sum + 1 cannot beat the best (E22 >= -1).  For each triple the program walks E22 upward from
    the most negative value whose angle is within 1e-9 of the float upper limit, and takes the
    first one that passes the exact criterion; angles above that limit fail the criterion."""
    vals = rationals(M)
    th = {e: math.acos(float(e)) for e in vals}
    triples = sorted(itertools.combinations_with_replacement(vals, 3), key=lambda t: -sum(t))
    best = None
    for t in triples:
        s3 = sum(t)
        if best is not None and s3 + 1 <= best[0]:
            break
        a, b, c = (th[e] for e in t)
        upper = min(a + b + c, 2 * math.pi - a - b + c, 2 * math.pi - a - c + b, 2 * math.pi - b - c + a, math.pi)
        for e4 in vals:
            if th[e4] > upper + 1e-9:
                continue
            S = s3 - e4
            if best is not None and S <= best[0]:
                break
            if quad_ok(list(t) + [e4]):
                best = (S, list(t) + [e4])
                break
    return best


CLAIM_ARB = {3: "8/3", 4: "11/4", 5: "14/5", 6: "14/5", 7: "197/70", 8: "197/70", 9: "197/70", 10: "7099/2520",
             11: "311/110", 12: "311/110", 13: "311/110", 14: "311/110", 15: "311/110", 16: "61751/21840",
             17: "61751/21840"}
ok = True
steps = []
prev = None
for M in range(3, 18):
    S, E = arbitrary_maximum(M)
    ok &= str(S) == CLAIM_ARB[M]
    if S != prev:
        steps.append({"M": M, "S_max": str(S), "E11_E12_E21_E22": [str(e) for e in E]})
        prev = S
check("reading_a.arbitrary_rationals_ladder", ok, {"M_range": [3, 17], "steps": steps})

# ---------- part 4: reading B, relative rays of height <= M ----------
sets = [(M, rays_upto(M)) for M in range(1, 46)]
ok = all(brute_maximum(rays) == maximum(rays)[0] for M, rays in sets[:7])
check("reading_b.pruned_equals_brute_force", ok, {"M_range": [1, 7], "rays_at_largest_M": len(sets[6][1])})
ok, steps = ladder(sets, "M")
want = [(3, "14/5"), (7, "82/29"), (17, "478/169"), (41, "2786/985")]
ok &= [(s["M"], s["S_max"]) for s in steps if s["M"] >= 3] == want
check("reading_b.ladder", ok, {"largest_M": 45, "steps": steps})

# ---------- part 5: the coplanar family up to height 3000, and the Pell identities ----------
H = 3000
best_at = {}
for m in range(1, H + 1):
    for n in range(0, m):
        if math.gcd(m, n) != 1:
            continue
        d = math.gcd(m + n, m - n)
        h = max(m, (m + n) // d)
        if h > H:
            continue
        a, b, c = m * m - n * n, 2 * m * n, m * m + n * n
        key = (abs(a - b), c)                         # minimise |a - b|/c, i.e. maximise S
        cur = best_at.get(h)
        if cur is None or key[0] * cur[1] < cur[0] * key[1]:
            best_at[h] = key
records = []
cur = None
for h in sorted(best_at):
    key = best_at[h]
    if cur is None or key[0] * cur[1] < cur[0] * key[1]:
        cur = key
        records.append(h)
P = [1, 0]                                            # P_-1, P_0, P_1, ...
for _ in range(90):
    P.append(2 * P[-1] + P[-2])


def Pk(k):
    return P[k + 1]


def Hk(k):
    return Pk(k) + Pk(k - 1)


ok = records[1:] == [Hk(k) for k in range(2, 10)]
values = []
for k in range(2, 10):
    h = Hk(k)
    key = best_at[h]
    S = Fr(2, 1) * (1 + 0)                             # placeholder, replaced below
    # recover S from the record: S = 2(a+b)/c with |a-b| = key[0], c = key[1], a^2 + b^2 = c^2
    a_minus_b, c = key
    a_plus_b = math.isqrt(2 * c * c - a_minus_b * a_minus_b)
    ok &= a_plus_b * a_plus_b == 2 * c * c - a_minus_b * a_minus_b
    S = Fr(2 * a_plus_b, c)
    ok &= S == Fr(2 * Hk(2 * k - 1), Pk(2 * k - 1))
    values.append({"height": h, "S": str(S)})
check("family.height_ladder", ok, {"largest_height": H, "record_heights": records, "values": values})
ok = all(Hk(k) ** 2 - 2 * Pk(k) ** 2 == (-1) ** k for k in range(0, 41))
ok &= all(10 * Pk(2 * k - 1) - Hk(k + 1) ** 2 == Hk(k - 2) ** 2 for k in range(2, 41))
check("pell.identities", ok, {"k_range": [2, 40], "H_0": Hk(0)})

# ---------- part 6: which inner products two rational directions can have ----------


def sum_two_squares(n):
    """n >= 0 is a sum of two integer squares"""
    if n == 0:
        return True
    p = 2
    while p * p <= n:
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            if p % 4 == 3 and e % 2:
                return False
        p += 1
    return not (n > 1 and n % 4 == 3)


def criterion(c):
    """1 - c^2 is a sum of two rational squares"""
    x = 1 - c * c
    return x >= 0 and sum_two_squares(x.numerator * x.denominator)


DMAX = 25
vecs = []
for d in range(1, DMAX + 1, 2):
    for a in range(-d, d + 1):
        for b in range(-d, d + 1):
            r = d * d - a * a - b * b
            if r < 0:
                continue
            c = math.isqrt(r)
            if c * c == r:
                for cc in {c, -c}:
                    if math.gcd(math.gcd(a, b), math.gcd(cc, d)) == 1:
                        vecs.append((a, b, cc, d))
seen = set()
for (a, b, c, d), (e, f, g, h) in itertools.combinations_with_replacement(vecs, 2):
    num, den = a * e + b * f + c * g, d * h
    t = math.gcd(num, den)
    seen.add((num // t, den // t))
ok = all(criterion(Fr(n, d)) for n, d in seen)
small = [Fr(n, d) for d in range(1, DMAX + 1) for n in range(-d, d + 1) if math.gcd(n, d) == 1]
meets = [c for c in small if criterion(c)]
ok &= all((c.numerator, c.denominator) in seen for c in meets)
ok &= not criterion(Fr(5, 7)) and criterion(Fr(2, 3)) and criterion(Fr(6, 7))
check("inner_products.criterion", ok,
      {"unit_vectors": len(vecs), "distinct_inner_products": len(seen),
       "rationals_with_denominator_at_most_25": len(small), "of_them_meeting_the_criterion": len(meets),
       "examples": {"5/7": criterion(Fr(5, 7)), "2/3": criterion(Fr(2, 3)), "6/7": criterion(Fr(6, 7))}})

print(json.dumps({"ok": not FAILED, "failed": FAILED, "checks": RESULT}, indent=1, sort_keys=True))
sys.exit(1 if FAILED else 0)
