"""Toolkit: exact quaternions, even-in-w sextic monomials, ranks.

Written from the definitions in the problem statement, without looking at
the first author's quat.py.  Everything is exact (int / Fraction / flint).
"""
from fractions import Fraction as Fr
from itertools import product, combinations, permutations
from math import gcd
import flint


def qmul(a, b):
    aw, ax, ay, az = a
    bw, bx, by, bz = b
    return (aw * bw - ax * bx - ay * by - az * bz,
            aw * bx + ax * bw + ay * bz - az * by,
            aw * by - ax * bz + ay * bw + az * bx,
            aw * bz + ax * by - ay * bx + az * bw)


def conj(a):
    return (a[0], -a[1], -a[2], -a[3])


def nrm(a):
    return sum(t * t for t in a)


def ray(q):
    """canonical primitive integer representative of a rational ray"""
    den = 1
    for t in q:
        t = Fr(t)
        den = den * t.denominator // gcd(den, t.denominator)
    v = [int(Fr(t) * den) for t in q]
    g = 0
    for t in v:
        g = gcd(g, t)
    v = [t // g for t in v]
    for t in v:
        if t:
            if t < 0:
                v = [-s for s in v]
            break
    return tuple(v)


def rayc(q):
    """ray modulo inversion q -> conj q"""
    return min(ray(q), ray(conj(q)))


E = [(0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]      # e_0,e_1,e_2 = i,j,k
ONE = (1, 0, 0, 0)
H = (1, 1, 1, 1)                                    # 2h
K4 = [ONE] + E
U8 = [(1, a, b, c) for a in (1, -1) for b in (1, -1) for c in (1, -1)]
T12 = [ray(t) for t in K4 + U8]


def group_O():
    gens = [(1, 1, 0, 0), (1, 0, 1, 0)]
    S = {ONE}
    todo = [ONE]
    while todo:
        a = todo.pop()
        for g in gens:
            r = ray(qmul(a, g))
            if r not in S:
                S.add(r)
                todo.append(r)
    return sorted(S)


O24 = group_O()
OT = [o for o in O24 if o not in T12]

# all 84 monomials and the 50 with even w-degree
MON84 = [(a, b, c, 6 - a - b - c) for a in range(7) for b in range(7 - a)
         for c in range(7 - a - b)]
MON50 = [m for m in MON84 if m[0] % 2 == 0]


def ev(q, mons=MON50):
    p = [[1] * 7 for _ in range(4)]
    for i in range(4):
        for k in range(1, 7):
            p[i][k] = p[i][k - 1] * q[i]
    return [p[0][m[0]] * p[1][m[1]] * p[2][m[2]] * p[3][m[3]] for m in mons]


def dfact(n):
    r = 1
    while n > 1:
        r *= n
        n -= 2
    return r


def haar(m):
    """integral over the unit 3-sphere of the monomial m (degree 6)"""
    if any(t % 2 for t in m):
        return Fr(0)
    r = 1
    for t in m:
        r *= dfact(t - 1)
    return Fr(r, 4 * 6 * 8)


HAAR50 = [haar(m) for m in MON50]
HAAR84 = [haar(m) for m in MON84]
H192 = [int(192 * t) for t in HAAR50]


def rankZ(rows):
    return flint.fmpz_mat(rows).rank()


def rankQ(rows):
    return flint.fmpq_mat([[flint.fmpq(Fr(t).numerator, Fr(t).denominator)
                            for t in r] for r in rows]).rank()


def rankp(rows, p):
    return flint.nmod_mat(len(rows), len(rows[0]),
                          [int(t) % p for r in rows for t in r], p).rank()


def rot(q):
    """integer matrix |q|^2 * rotation x -> q x q^{-1}"""
    M = []
    for e in E:
        v = qmul(qmul(q, e), conj(q))
        M.append(v[1:])
    # columns are images
    return [[M[j][i] for j in range(3)] for i in range(3)]


def perm3(M):
    return sum(M[0][p[0]] * M[1][p[1]] * M[2][p[2]]
               for p in permutations(range(3)))


def per(q):
    """permanent of the rotation matrix of the ray q"""
    return Fr(perm3(rot(q)), nrm(q) ** 3)


# rational half angles:  tan(phi/2) = r  ->  (cos(phi/2), sin(phi/2)) ~ (1,r)
def gn(n, a, b):
    """ray of a + b e_n"""
    v = [a, 0, 0, 0]
    v[n + 1] = b
    return tuple(v)


def hpow(e):
    e %= 3
    if e == 0:
        return ONE
    if e == 1:
        return H
    return ray(qmul(H, H))


if __name__ == "__main__":
    assert len(T12) == 12 and len(set(T12)) == 12
    assert len(O24) == 24 and set(T12) <= set(O24)
    assert len(MON84) == 84 and len(MON50) == 50
    # Haar = average over the 24 octahedral rays, all 84 monomials
    bad = 0
    for i, m in enumerate(MON84):
        s = sum(Fr(ev(o, [m])[0], nrm(o) ** 3) for o in O24) / 24
        if s != HAAR84[i]:
            bad += 1
    print("84 monomials: Haar moment == mean over O, mismatches:", bad)
    # T alone is not enough
    bad = sum(1 for i, m in enumerate(MON84)
              if sum(Fr(ev(o, [m])[0], nrm(o) ** 3) for o in T12) / 12
              != HAAR84[i])
    print("control, mean over T, mismatches:", bad)
    print("h e_n h^-1 = e_{n+1}:",
          all(ray(qmul(qmul(H, E[n]), conj(H))) == ray(E[(n + 1) % 3])
              and qmul(qmul(H, E[n]), conj(H))[(n + 1) % 3 + 1] > 0
              for n in range(3)))
    print("O\\T:", OT)
