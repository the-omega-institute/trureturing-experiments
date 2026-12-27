"""Third reader: shared pieces, written from the definitions only.

Rays are primitive integer quaternions with a sign convention.  An address is the ray of x*conj(y)
for an ordered pair of labels.  A law is a real function on the addresses whose 84 sextic moments
are the Haar ones.  With nu(a) = mu(a)/|a|^6 the equations have integer entries.
No file access, no network, no child processes.
"""
from fractions import Fraction as Fr
from math import gcd

import flint

P61 = (1 << 61) - 1  # prime


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a * e - b * f - c * g - d * h,
            a * f + b * e + c * h - d * g,
            a * g - b * h + c * e + d * f,
            a * h + b * g - c * f + d * e)


def conj(x):
    return (x[0], -x[1], -x[2], -x[3])


def norm(x):
    return sum(t * t for t in x)


def ray(x):
    g = 0
    for t in x:
        g = gcd(g, t)
    if g == 0:
        raise ValueError("zero quaternion")
    for t in x:
        if t:
            if t < 0:
                g = -g
            break
    return tuple(t // g for t in x)


ONE, QI, QJ, QK = (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
K4 = [ONE, QI, QJ, QK]
H1 = (1, 1, 1, 1)
HP = [ONE, H1, ray(mul(H1, H1))]          # rays of 1, h, h^2
OLD = [(1, s1, s2, s3) for s1 in (1, -1) for s2 in (1, -1) for s3 in (1, -1)]
assert ray(mul(H1, HP[2])) == ONE
assert sorted(OLD) == sorted(ray(mul(HP[e], k)) for e in (1, 2) for k in K4)
TET = sorted(set(ray(mul(HP[e], k)) for e in range(3) for k in K4))
assert len(TET) == 12


def label(g, e, k=ONE):
    """ray of (a+bi) * k * h^e  (k in K4)"""
    return ray(mul(mul((g[0], g[1], 0, 0), k), HP[e]))


EXPS = [(i, j, k, 6 - i - j - k) for i in range(7) for j in range(7 - i) for k in range(7 - i - j)]
assert len(EXPS) == 84


def dfact(n):
    r = 1
    while n > 1:
        r *= n
        n -= 2
    return r


def haar192(e):
    """192 * integral over S^3 of q^e, |e| = 6 (4*6*8 = 192)."""
    if any(t % 2 for t in e):
        return 0
    r = 1
    for t in e:
        r *= dfact(t - 1) if t else 1
    return r


HAAR = [haar192(e) for e in EXPS]
# the integral of |q|^6 is 1
def _check_total():
    from itertools import product
    tot = 0
    # |q|^6 = sum over multinomials of (q0^2+..)^3
    from math import factorial
    for a, b, c in product(range(4), repeat=3):
        d = 3 - a - b - c
        if d < 0:
            continue
        coef = factorial(3) // (factorial(a) * factorial(b) * factorial(c) * factorial(d))
        tot += coef * haar192((2 * a, 2 * b, 2 * c, 2 * d))
    assert tot == 192


_check_total()

_mono = {}


def monos(a):
    """the 84 monomials at the integer quaternion a"""
    v = _mono.get(a)
    if v is None:
        pw = []
        for t in a:
            r = [1]
            for _ in range(6):
                r.append(r[-1] * t)
            pw.append(r)
        v = [pw[0][i] * pw[1][j] * pw[2][k] * pw[3][l] for (i, j, k, l) in EXPS]
        if len(_mono) < 400000:
            _mono[a] = v
    return v


def addresses(new):
    """dict ray -> list of ordered label pairs (as indices), labels = OLD + new"""
    lab = OLD + list(new)
    d = {}
    for i, x in enumerate(lab):
        for j, y in enumerate(lab):
            d.setdefault(ray(mul(x, conj(y))), []).append((i, j))
    return d


def int_rank(rows):
    return flint.fmpz_mat(rows).rank()


def law_exists(rays, exact=False):
    """Haar vector in the span of the address vectors?  Returns (bool, rank)."""
    cols = [monos(a) for a in rays]
    if exact:
        M = flint.fmpz_mat([list(c) for c in cols])
        A = flint.fmpz_mat([list(c) for c in cols] + [HAAR])
    else:
        M = flint.nmod_mat([[t % P61 for t in c] for c in cols], P61)
        A = flint.nmod_mat([[t % P61 for t in c] for c in cols] + [[t % P61 for t in HAAR]], P61)
    r = M.rank()
    return A.rank() == r, r


def split_label(y):
    """y in S*T as (e, (a, b), k): ray y = (a+bi) k h^e, k in {1, j}; None if y is not in S*T."""
    for e in range(3):
        for k in (ONE, QJ):
            t = mul(mul(y, conj(HP[e])), conj(k))
            if t[2] == 0 and t[3] == 0:
                r = ray(t)
                return e, (r[0], r[1]), k
    return None


def cs(g):
    """cos and sin of the rotation angle of a+bi, exact"""
    a, b = g
    n = a * a + b * b
    return Fr(a * a - b * b, n), Fr(2 * a * b, n)


def same_mod_pi(g1, g2):
    """rotation angles equal mod pi  <=>  g1*conj(g2) is a multiple of 1 or i"""
    a = g1[0] * g2[0] + g1[1] * g2[1]
    b = g1[1] * g2[0] - g1[0] * g2[1]
    return a == 0 or b == 0


def predicted(ys):
    """condition of Theorem 3 / 3' for a list of labels in S*T"""
    sp = [split_label(y) for y in ys]
    es = [t[0] for t in sp]
    gs = [t[1] for t in sp]
    n = len(ys)
    return len(set(es)) == n == 3 and not any(
        same_mod_pi(gs[i], gs[j]) for i in range(n) for j in range(i))


def rot(q):
    """rotation matrix v -> q v q^-1, exact fractions; columns are the images of i, j, k"""
    n = norm(q)
    cols = []
    for v in (QI, QJ, QK):
        w = mul(mul(q, v), conj(q))
        assert w[0] == 0
        cols.append([Fr(t, n) for t in w[1:]])
    return [[cols[c][r] for c in range(3)] for r in range(3)]


if __name__ == "__main__":
    # controls: the eight old labels have no law; the note's first example has 58 rays and rank 56
    d = addresses([])
    assert sorted(d) == TET
    ok, r = law_exists(sorted(d), exact=True)
    print("old labels: rays", len(d), "rank", r, "law", ok)
    good = not ok
    for gs in (((12, 5), (4, 3), (4, -3)), ((4, 3), (4, -3), (12, 5))):
        ys = [label(g, e) for e, g in enumerate(gs)]
        d = addresses(ys)
        ok, r = law_exists(sorted(d), exact=True)
        ok2, r2 = law_exists(sorted(d))
        print(gs, ys, "rays", len(d), "rank", r, "law", ok, "| mod p:", ok2, r2)
        good &= ok and ok2 and r == r2 == 56
    print("RESULT: as stated" if good else "RESULT: FAILED")
